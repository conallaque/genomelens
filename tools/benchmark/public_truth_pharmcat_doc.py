# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write validation/public_truth/pharmcat_concordance.md from the committed results (numbers are read, not typed). Lane E, T1, 2026-12-04.

    python3 -m tools.benchmark.public_truth_pharmcat_doc [--out FILE]
"""
from __future__ import annotations

import argparse
import collections
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "validation" / "public_truth" / "results"
PC_OK = ("concordant", "concordant_ambiguous", "concordant_panel")
PC_MORE = ("concordant_pharmcat_more_specific", "pharmcat_extra_allele", "pharmcat_label_shows_two_alleles")


def fair_table(d: dict) -> tuple[list[str], collections.Counter]:
    S = d["summary"]
    L = ["| Gene | n | (a) exact: PharmCAT | (a) exact: GenomeLens | (b) phenotype right: PharmCAT | (b) phenotype right: GenomeLens | (c) alleles GeT-RM names / PharmCAT can express / GenomeLens can express |",
         "|---|---|---|---|---|---|---|"]
    tot = collections.Counter()

    def ph(v, t):
        c = v["phenotype"][t]
        ok = c.get("ok", 0)
        den = ok + c.get("wrong", 0) + c.get("indeterminate", 0) + c.get("none_stated", 0)
        extra = [f"{c[k]} {k.replace('_', ' ')}" for k in ("indeterminate", "none_stated") if c.get(k)]
        return f"{ok} of {den}" + (f" ({', '.join(extra)})" if extra else "")
    for g, v in S.items():
        pe, ge = v["exact"]["pharmcat"].get("match", 0), v["exact"]["genomelens"].get("match", 0)
        L.append(f"| {g} | {v['n']} | {pe} | {ge} | {ph(v, 'pharmcat')} | {ph(v, 'genomelens')} | {v['alleles_named_by_getrm']} / {v['expressible_by_pharmcat']} / {v['expressible_by_genomelens']} |")
        tot["n"] += v["n"]
        tot["pe"] += pe
        tot["ge"] += ge
    return L, tot


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=ROOT / "validation/public_truth/pharmcat_concordance.md")
    a = ap.parse_args(argv)
    pc = json.loads((R / "pharmcat_getrm.json").read_text())
    fair = json.loads((R / "fair_head_to_head.json").read_text())
    held = json.loads((R / "fair_heldout_baseline_summary.json").read_text())
    man = json.loads((ROOT / "validation/public_truth/heldout_manifest.json").read_text())
    sha = (ROOT / "validation/public_truth/heldout_manifest.sha256").read_text().strip()
    cmp_ = pc["compared_with_genomelens"]
    L: list[str] = []
    w = L.append
    w("# PharmCAT v3.4.0 against GeT-RM, with GenomeLens beside it (lane E, T1 Part 1, 2026-12-04)")
    w("")
    w("Public data only: GeT-RM reference genomes in 1000 Genomes 30x, DRAGEN 3.7.6 hg38 gVCFs. Measurement only: no caller, recommendation or curated row was changed. Runners: `tools/benchmark/public_truth_pharmcat.py` and `public_truth_fair.py`. "
      "PharmCAT v3.4.0 (MPL-2.0) and Java 17 (Temurin) were installed by the coordinator on the owner's instruction through `tools/install_pinned_tool.py` (SHA-256 checked, license recorded) under `$GENOMELENS_TOOLS_DIR`.")
    w("")
    w("## The two sample sets")
    w("")
    w(f"The 148 GeT-RM samples with truth for these ten genes were split once by a rule that picks no sample by hand (`tools/benchmark/public_truth_split.py`): a sample is held out if `sha256('getrm-heldout-v1:' + sample)` is divisible by 3. "
      f"**Development set: {fair['samples']} samples**, the ones the fixing lane may look at and tune against. **Held-out set: {len(man['samples'])} samples**, listed with their truth in `heldout_manifest.json` (SHA-256 `{sha}`, checked by a test), scored twice only: "
      "once before the PGx calling fixes (the baseline below, on main with no fix) and once after all of them land, with this same scorer for both tools. Per-sample held-out results are kept out of the repository and are not shared with the fixing lane; only per-gene totals are committed.")
    w("")
    w("What the held-out set is and is not. The 148 samples were run, and their per-sample results seen by the fixing lane, before the split existed, so the held-out set is *less exposed, not unseen*; it measures generalization across samples of the same cohort and the same GeT-RM assays, not across populations or datasets. "
      "No fully unseen set exists yet for these genes: the other 33 GeT-RM samples in 1000 Genomes 30x have a CYP2D6 consensus only, and NA07357 has truth for all ten genes but no DRAGEN gVCF (it could be called from its 30x CRAM). GIAB HG002 to HG007 have no star-allele truth (their benchmark is small variants), so they can show agreement between tools, not accuracy.")
    w("")
    w(f"## PharmCAT against GeT-RM: development set ({pc['samples']} samples)")
    w("")
    w("| Gene | Samples | PharmCAT agrees with GeT-RM | PharmCAT has an extra allele or is more specific | Differs | Not mapped / no call | GenomeLens (same pairs): agrees with GeT-RM |")
    w("|---|---|---|---|---|---|---|")
    for g, b in pc["by_gene"].items():
        n = sum(b.values())
        agree = sum(v for k, v in b.items() if k in PC_OK)
        more = sum(v for k, v in b.items() if k in PC_MORE)
        diff = b.get("discordant", 0)
        c = cmp_[g]
        glok = c.get("both_agree_with_getrm", 0) + c.get("pharmcat_discordant_genomelens_agrees", 0)
        sc = sum(v for k, v in c.items() if k != "genomelens_not_scored")
        w(f"| {g} | {n} | {agree} | {more} | {diff} | {n - agree - more - diff} | {glok} of {sc} |")
    w("")
    w("Scoring rules for this table (PharmCAT by exact allele name over its full panel; GenomeLens by `public_truth_score`, at the sites it reads): a GeT-RM \"or\" or parenthesized allele allows any alternative; PharmCAT's CYP2C19 reference allele *38 is GeT-RM's *1; SLCO1B1 *1A is *1 and *1B is *37; "
      "GeT-RM's SLCO1B1 *1 does not assert 388A>G is absent, so a PharmCAT *37 there is \"more specific\"; UGT1A1 is compared on *28 (PharmCAT's *80 stands for it), *37, *6 and *27 (*60 is not on PharmCAT's panel); DPYD is compared at the variants the consensus names, extra PharmCAT variants are \"more specific\", "
      "and a consensus that names more variants than PharmCAT's two-allele label can show is a display limit. CYP2D6 (PharmCAT needs an outside call) and NAT2 (not on its panel) are left out.")
    w("")
    w("**NUDT15 `*2`.** GeT-RM's `*2` is aliased to `*3` for both tools. PharmVar lists the former `*2` as a suballele of `*3`: `NUDT15*3.002` (legacy label `*2`, PharmVar ID PV03044; 55_56insGAGTCG rs746071566 with 7973C>T rs116855232), "
      "so the two names are the same allele family (page https://www.pharmvar.org/gene/NUDT15, version 6.2.29, last updated Sep 22 2026, read 2026-12-04). CPIC's definition of `*3` carries the same two variants (confirmed by Lane B (2) from CPIC's allele location values).")
    w("")
    w("**HG002** (GIAB v4.2.1 benchmark VCF, variants only, no reference blocks): where both tools commit they agree (CYP3A5 `*3/*3`, VKORC1 TT); GenomeLens says Indeterminate for genes with unread sites where PharmCAT, run with `--absent-to-ref`, says `*1/*1`, a policy difference for absent sites and not a disagreement of calls. CYP2B6: PharmCAT `*2/*5`, GenomeLens `*1/*2`. HG003 and HG004 were not run.")
    w("")
    w("## Fair head-to-head: the same rule for both tools, panel limits count as misses")
    w("")
    w("(a) is the exact diplotype the tool itself states, against the consensus: a GeT-RM allele the tool has no site for is a miss for both tools, a tool that states no diplotype (a phenotype or an activity score only) misses, and a tool that lists alternatives misses. "
      "(b) is the phenotype the tool itself states, against CPIC's phenotype for the consensus diplotype (CYP2C9 and DPYD from CPIC activity scores with the allele function sets in `public_truth_fair.py`; VKORC1 from the genotype); \"indeterminate\" and \"none stated\" are counted apart, not as wrong, and a consensus CPIC does not translate is left out. "
      "(c) counts the alleles GeT-RM names in the gene that each tool's definitions can express.")
    w("")
    w(f"### Development set ({fair['samples']} samples)")
    w("")
    T, tot = fair_table(fair)
    L.extend(T)
    w("")
    w(f"Overall exact diplotype: PharmCAT {tot['pe']} of {tot['n']}, GenomeLens {tot['ge']} of {tot['n']} (DPYD counted by variant counts).")
    w("")
    w("#### Every GenomeLens exact-diplotype miss, by gene and cause (development set)")
    w("")
    w("| Gene | Misses | Cause (samples) |")
    w("|---|---|---|")
    for g in fair["summary"]:
        c = collections.defaultdict(int)
        alt_truth = sum(1 for x in fair["rows"] if x["gene"] == g and x["genomelens"].get("truth_among_alternatives"))
        alt_n = sum(1 for x in fair["rows"] if x["gene"] == g and x["genomelens"]["outcome"] == "alternatives_listed")
        for r in fair["rows"]:
            if r["gene"] == g and "cause" in r["genomelens"]:
                cause = r["genomelens"]["cause"]
                if g == "SLCO1B1" and cause == "call_differs":
                    cause = "388A>G (rs2306283; *37/*1B and the *15 haplotype) not read, so *5 stands for *15 and *37 is never named"
                if cause == "alternatives_listed":
                    cause = f"phasing: two diplotypes listed and neither named (the truth is one of them in {alt_truth} of {alt_n})"
                c[cause] += 1
        w(f"| {g} | {sum(c.values())} | " + ("; ".join(f"{k}: {v}" for k, v in sorted(c.items(), key=lambda kv: -kv[1])) if c else "") + " |")
    w("")
    w(f"### Held-out set, baseline before any fix ({held['samples']} samples; per-gene totals only)")
    w("")
    T, htot = fair_table(held)
    L.extend(T)
    w("")
    w(f"Overall exact diplotype on the held-out set: PharmCAT {htot['pe']} of {htot['n']}, GenomeLens {htot['ge']} of {htot['n']}. The per-sample file is sealed outside the repository (SHA-256 of the baseline file recorded in `results/fair_heldout_baseline_summary.json`).")
    w("")
    w("### What the tables say")
    w("")
    w("PharmCAT states a diplotype for every gene; GenomeLens states one for CYP2C19, CYP3A5, SLCO1B1, NUDT15 and (as alternatives) CYP2B6, and for CYP2C9, TPMT, UGT1A1, DPYD and VKORC1 states only a phenotype and an activity score, so under the exact-diplotype rule it cannot match there at all. "
      "Where it does state one, its misses are alleles it has no site for and SLCO1B1's missing 388A>G. On phenotype, GenomeLens gives the normal phenotype for people carrying an allele it does not read, which is the harmful direction; PharmCAT says Indeterminate rather than wrong when an allele's function is unknown. "
      "GenomeLens is ahead of PharmCAT on DPYD phenotype (PharmCAT reports Indeterminate for the many variants of unknown function the GeT-RM individuals carry) and states a VKORC1 sensitivity where PharmCAT states none. "
      "The answer to the owner's question is therefore: not yet, on the exact-diplotype rule, and the held-out baseline shows the same gap as the development set.")
    w("")
    w("Caveats: GeT-RM's `*1` means no tested allele found, so an allele a tool finds beyond the consensus (SLCO1B1 `*37`, CYP2B6 `*5`) counts as a miss for both tools here although it may be real; the DPYD phenotype truth is built from CPIC activity scores with the variant sets named in `public_truth_fair.py` and treats any other named variant as normal function, so it is approximate; GeT-RM's own errors are not separated out.")
    w("")
    w("## Open question: DPYD NA07048 and NA07055 (ledger E-725, E-735)")
    w("")
    w("GeT-RM lists `*1/*1` for both; the reads show c.2846A>T (rs67376798, chr1:97,082,391 on GRCh38) heterozygous in both, GenomeLens reports it, and PharmCAT also finds it. Whether GeT-RM is wrong or simply did not test the site is **not settled**. Evidence that would settle it:")
    w("")
    w("1. The assay behind GeT-RM's DPYD entry for these two Coriell lines: which variants the source study (and any later re-test) actually tested. If c.2846A>T was not on the panel, `*1/*1` means untested and the two tools are right.")
    w("2. The GeT-RM consolidated table's per-gene notes and the original characterization report for DPYD, which state the methods and tested variant list.")
    w("3. A third, independent caller on the same reads (another PGx caller or a plain pileup at chr1:97,082,391 from the 30x CRAMs), and the read-level evidence: depth, allele balance and strand balance at that base for both samples.")
    w("4. A long-read or Sanger confirmation of the site in these two lines, if one is public (Coriell catalog entries for NA07048 and NA07055, or published re-sequencing).")
    w("5. Whether GeT-RM's DPYD assay could see the site at all: two other GeT-RM DPYD consensus rows name c.2846A>T (HG00118 and NA06991), so the variant was on a panel for at least those lines; whether the same panel was run on NA07048 and NA07055 is the open point.")
    w("")
    w("Until one of these is in hand both samples stay recorded as discordances in `known_findings.json` and are not counted against either tool as a miss of a truth that may itself be wrong.")
    # the unseen set (aggregates only; the truth and per-sample results are sealed outside the repository)
    base = json.loads((ROOT / "validation/public_truth/results/unseen_baseline_f69a1980.summary.json").read_text())["summary"]
    cur = json.loads((ROOT / "validation/public_truth/results/unseen_main_a831.summary.json").read_text())["summary"]
    review = json.loads((ROOT / "validation/public_truth/results/unseen_pharmcat_miss_review.json").read_text())
    man = json.loads((ROOT / "validation/public_truth/unseen_manifest.json").read_text())
    w("")
    w("## The unseen set: samples no tool or lane has seen (24 HPRC release-2 samples; truth computed from phased assemblies, not lab-typed)")
    w("")
    w(f"{len(man['assembly_samples'])} samples outside the 148, truth from their two haplotype assemblies (CPIC definitions, `{man['definitions_sha256'][:12]}`); {man['called']} of {man['sample_gene_pairs']} sample-gene pairs were called and the rest left unresolved and excluded. "
      "The manifest is sealed (`unseen_manifest.json`, SHA-256 in `unseen_manifest.sha256`); the truth and per-sample results are kept outside the repository. Exact diplotype, the same scorer for both tools.")
    w("")
    w("| Gene | n | PharmCAT | GenomeLens at `f69a1980` | GenomeLens at `a831a6640` |")
    w("|---|---|---|---|---|")
    tot = [0, 0, 0, 0]
    for g, v in base.items():
        row = (v["n"], v["exact"]["pharmcat"].get("match", 0), v["exact"]["genomelens"].get("match", 0), cur[g]["exact"]["genomelens"].get("match", 0))
        tot = [x + y for x, y in zip(tot, row, strict=True)]
        w(f"| {g} | {row[0]} | {row[1]} | {row[2]} | {row[3]} |")
    w(f"| **Total** | {tot[0]} | {tot[1]} | {tot[2]} | {tot[3]} |")
    w("")
    w("The first run of this table sliced GenomeLens's inputs only to the sites the star-allele tables read, so alleles such as CYP2C19 `*3` and `*35`, CYP3A5 `*7` and DPYD c.85T>C read as absent (found by Lane B (2)). Both GenomeLens columns above are from re-runs with every CPIC defining position of the frozen definitions inside the slice; PharmCAT's inputs were never affected.")
    w("")
    w("PharmCAT's own misses and the two NA07357 differences, classified from the raw reads and the definitions:")
    w("")
    for grp in ("assembly_set_misses", "cram_sample_differences"):
        for e in review[grp]:
            w(f"- {e['gene']} ({e['n']}): **{e['class']}**. {e['why']}.")
    w("")
    a.out.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(a.out, len(L), "lines")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
