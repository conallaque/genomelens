#!/usr/bin/env Rscript
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
# lynch_published_check.R: independent-language recomputation of the arithmetic in Kastrinos 2021 (PMID 33839100), Table 2, from the table's
# own printed totals (tests/fixtures/published/kastrinos2021_table2.tsv, read as strings and parsed here). Base R only; reads nothing from this
# engine except, optionally, the engine's own figures for comparison. Usage:
#   Rscript tools/lynch_published_check.R TABLE2.tsv [ENGINE.csv]
# For each gene: classify every strategy (strongly dominated, extendedly dominated, on the efficiency frontier), order the frontier, compute each
# ICER along it, find the optimal strategy (the highest QALYs with an ICER no greater than the threshold, the source's definition), check it is
# also the strategy with the highest net monetary benefit against the frontier's reference strategy, and compute the optimal strategy's NMB
# (threshold x incremental QALYs - incremental cost) against the next efficient strategy and against the least intensive strategy listed.
# Each printed ICER is set beside the recomputed one, allowing for the rounding of QALYs to three decimals. This reproduces the ARITHMETIC OF
# THE PRINTED TOTALS; it does not rebuild the source's Markov model. ENGINE.csv is written by tools/lynch_published_fixture.py.
args <- commandArgs(trailingOnly = TRUE)
# The threshold in the source's own 2019 dollars ($100,000, the Vanness point estimate's one-figure rounding), which the frontier is
# read against, and the BLS CPI-U medical care factor (CUUR0000SAM annual averages: 2019 = 498.413, 2026 = 592.570, the mean of the
# nine months published so far, preliminary) that restates each NMB to the engine's 2026 price year (decision D-038).
wtp <- 100000
pf <- 592.570 / 498.413
nmb <- function(d) pf * (wtp * d[["dq"]] - d[["dc"]])
t2 <- read.delim(args[1], comment.char = "#", stringsAsFactors = FALSE, check.names = FALSE, quote = "")
usd <- function(s) as.numeric(gsub("[$,]", "", s))
analyze <- function(g) {
  q <- as.numeric(g$QALYs); cst <- usd(g$Cost); n <- length(q)
  strong <- sapply(seq_len(n), function(i) any(sapply(setdiff(seq_len(n), i), function(j)
    cst[j] <= cst[i] && q[j] >= q[i] && (cst[j] < cst[i] || q[j] > q[i]))))
  alive <- order(cst); alive <- alive[!strong[alive]]
  ext <- integer(0)
  repeat {
    drop <- 0
    if (length(alive) >= 3) for (k in 2:(length(alive) - 1)) {
      a <- alive[k - 1]; b <- alive[k]; c <- alive[k + 1]
      if ((cst[b] - cst[a]) / (q[b] - q[a]) > (cst[c] - cst[b]) / (q[c] - q[b])) { drop <- k; break }
    }
    if (drop == 0) break
    ext <- c(ext, alive[drop]); alive <- alive[-drop]
  }
  status <- ifelse(strong, "D", ifelse(seq_len(n) %in% ext, "E", "F"))
  steps <- NULL
  if (length(alive) > 1) for (k in 2:length(alive)) {
    a <- alive[k - 1]; b <- alive[k]
    dq <- q[b] - q[a]; dc <- cst[b] - cst[a]
    pr <- if (g$ICER[b] %in% c("--", "Dominated")) NA else usd(g$ICER[b])
    lo <- dc / (dq + 0.001); hi <- dc / (dq - 0.001)
    steps <- rbind(steps, data.frame(strategy = g$strategy_as_printed[b], icer = dc / dq, printed = pr,
                                     reproduced = !is.na(pr) && (lo - 1 <= pr) && (pr <= hi + 1), stringsAsFactors = FALSE))
  }
  elig <- c(alive[1], if (length(alive) > 1) alive[2:length(alive)][steps$icer <= wtp])
  opt <- elig[which.max(q[elig])]
  nmb_ref <- wtp * (q - q[alive[1]]) - (cst - cst[alive[1]])
  k <- which(alive == opt)
  nxt <- if (k > 1) { p <- alive[k - 1]; c(dq = q[opt] - q[p], dc = cst[opt] - cst[p]) } else NULL
  least <- c(dq = q[opt] - q[1], dc = cst[opt] - cst[1])
  list(optimal = g$strategy_as_printed[opt], best_nmb = which.max(nmb_ref) == opt, status = status, steps = steps,
       nxt = nxt, nxt_name = if (k > 1) g$strategy_as_printed[alive[k - 1]] else NA, least = least, least_name = g$strategy_as_printed[1],
       flags_match = all((g$ICER == "Dominated") == (status != "F") & (g$ICER == "--") == (seq_len(n) == alive[1])))
}
res <- lapply(split(t2, factor(t2$gene, levels = unique(t2$gene))), analyze)
bad <- 0
for (gn in names(res)) {
  a <- res[[gn]]
  cat(sprintf("%s: optimal %s (highest NMB: %s; classification matches the printed column: %s)\n", gn, a$optimal, a$best_nmb, a$flags_match))
  if (!is.null(a$steps)) for (i in seq_len(nrow(a$steps))) cat(sprintf("    ICER %s: printed %s, recomputed %s  %s\n", a$steps$strategy[i],
      format(a$steps$printed[i], big.mark = ",", nsmall = 2), format(round(a$steps$icer[i], 2), big.mark = ",", nsmall = 2),
      if (a$steps$reproduced[i]) "reproduced" else "NOT REPRODUCED"))
  if (!is.null(a$nxt)) cat(sprintf("    NMB against the next efficient strategy (%s): %.2f  (dQALY %+.3f, dCost %+.2f)\n", a$nxt_name,
                                   nmb(a$nxt), a$nxt["dq"], a$nxt["dc"])) else
    cat("    NMB against the next efficient strategy: none (the optimal strategy is the frontier's reference)\n")
  cat(sprintf("    NMB against the least intensive strategy (%s): %.2f  (dQALY %+.3f, dCost %+.2f)\n", a$least_name,
              nmb(a$least), a$least["dq"], a$least["dc"]))
  bad <- bad + (!a$flags_match) + (!a$best_nmb)
}
unrep <- sum(sapply(res, function(a) if (is.null(a$steps)) 0 else sum(!a$steps$reproduced)))
cat(sprintf("printed ICERs not reproduced from the printed totals: %d\n", unrep))
if (length(args) > 1) {
  eng <- read.csv(args[2], stringsAsFactors = FALSE, colClasses = "character")
  for (i in seq_len(nrow(eng))) {
    e <- eng[i, ]; a <- res[[e$gene]]
    nunrep <- if (is.null(a$steps)) 0 else sum(!a$steps$reproduced)
    ok <- c(optimal = e$optimal == a$optimal,
            least_nmb = abs(as.numeric(e$nmb_least) - nmb(a$least)) < 0.01,
            next_nmb = (e$nmb_next == "" && is.null(a$nxt)) || (!is.null(a$nxt) && e$nmb_next != "" && abs(as.numeric(e$nmb_next) - nmb(a$nxt)) < 0.01),
            classes = e$classes == paste(a$status, collapse = ""),
            unreproduced = as.integer(e$icers_not_reproduced) == nunrep)
    for (w in names(ok)) if (!ok[[w]]) { bad <- bad + 1; cat(sprintf("DISAGREE %s: %s\n", e$gene, w)) }
  }
  cat(if (bad == 0) "engine figures agree with the recomputation\n" else sprintf("%d disagreement(s)\n", bad))
}
if (bad > 0) quit(status = 1)
