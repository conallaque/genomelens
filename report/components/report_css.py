# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The stylesheet of the main HTML report (moved verbatim out of the document template in
`report/assemble.py`, restructure Phase 4b).

Layer: L3 presentation.
"""

REPORT_CSS = """/* ==== RESET & ROOT ====
   CONTRAST (external review, 2026-11-24, P1-2): every text token reaches 4.5:1 (WCAG 2.1 AA, normal text) on the page and card
   backgrounds of its theme (`tests/unit/test_contrast_e6.py` reads this block); a dimmed state (a locus not called, a card not
   assessable) is drawn in the muted token, never by opacity (opacity lowers the contrast of whatever it covers). */
*,*::before,*::after{box-sizing:border-box;margin:0;padding:0}
:root{
  --bg:#0d1117;--bg2:#161b22;--bg3:#21262d;--bg4:#30363d;
  --bdr:#30363d;--txt:#e6edf3;--muted:#8b949e;--dim:#838e99;
  --acc:#58a6ff;--acc2:#79c0ff;--grn:#3fb950;--ora:#d29922;
  --red:#ff7b72;--yel:#e3b341;--pur:#bc8cff;--blu:#58a6ff;--pink:#f472b6;
  --font:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,sans-serif;
  --mono:"SF Mono","Fira Code",Consolas,monospace;
  --r:8px;
}
/* PAPER IS LIGHT, WHATEVER THE BROWSER'S SCHEME (E-411, E-315). A browser set to dark mode keeps the dark theme when it prints: the body is forced white and black in the print block below, but every element
   colored by a token kept its dark-theme value, so the caveat box's bold lead printed light on a light box, muted text and links printed pale on white, and black text sat on dark cards (1,896 of the
   synthetic report's 7,489 text elements were below 4.5:1 printed from a dark browser, 14 from a light one). So the light theme's tokens and its light-page rules apply in print, and the rules
   that paint something dark for a dark page are for the screen only. `test_print_dark_e14.py` holds all three. */
@media(prefers-color-scheme:light),print{
  :root{
    --bg:#ffffff;--bg2:#f6f8fa;--bg3:#eaeef2;--bg4:#d0d7de;
    --bdr:#d0d7de;--txt:#1f2328;--muted:#57606a;--dim:#636b74;
    --acc:#085ec4;--acc2:#0550ae;--grn:#177232;--ora:#835800;
    --red:#ba1f29;--yel:#835800;--pur:#7548c9;--blu:#0550ae;--pink:#be185d;
  }
}
html{scroll-behavior:smooth}
body{font-family:var(--font);background:var(--bg);color:var(--txt);
  line-height:1.65;font-size:15px}
a{color:var(--acc);text-decoration:none}
a:hover{color:var(--acc2);text-decoration:underline}
/* Links in running text are told apart by more than color (WCAG 1.4.1; axe "link-in-text-block"): the blue differs from the text by 1.2 to 2.6 to 1, under the 3 to 1 color alone needs. Navigation links keep their look. */
p a,li a,dd a,td a,.sum-cell a,.econ-sub a,.disc a{text-decoration:underline;text-underline-offset:2px}
/* a box that scrolls sideways takes the keyboard (`report/accessibility.py` gives it tabindex 0): show where the focus is */
[tabindex="0"]:focus-visible{outline:2px solid var(--acc);outline-offset:2px}
code{font-family:var(--mono);font-size:0.85em;background:var(--bg3);
  padding:1px 5px;border-radius:4px}

/* ==== LAYOUT ==== */
.wrap{max-width:1120px;margin:0 auto;padding:0 24px 80px}

/* ==== STICKY HEADER ==== */
.hdr{background:var(--bg2);border-bottom:1px solid var(--bdr);
  padding:18px 24px;position:sticky;top:0;z-index:100;
  box-shadow:0 2px 10px rgba(0,0,0,.35)}
.hdr-inner{max-width:1120px;margin:0 auto;
  display:flex;justify-content:space-between;align-items:center;
  gap:12px;flex-wrap:wrap}
.hdr-title{font-size:19px;font-weight:700;letter-spacing:-.3px}
.hdr-meta{font-size:12px;color:var(--muted)}
.hdr-mode{margin-top:8px;padding:6px 10px;border-left:3px solid var(--acc);background:var(--bg2);font-size:13px;line-height:1.5}

/* ==== DISCLAIMER ==== */
.disc{background:rgba(88,166,255,.07);border:1px solid var(--bdr);
  border-left:4px solid var(--acc);border-radius:var(--r);
  padding:14px 18px;margin:28px 0;font-size:13px;color:var(--muted)}
.disc strong{color:var(--txt)}

/* ==== STATS BAR ==== */
.stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));
  gap:12px;margin-bottom:28px}
.stat{background:var(--bg2);border:1px solid var(--bdr);border-radius:var(--r);
  padding:16px;text-align:center}
.stat-n{font-size:34px;font-weight:800;color:var(--acc)}
.stat-l{font-size:11px;color:var(--muted);text-transform:uppercase;
  letter-spacing:.6px;margin-top:4px}

/* ==== TOC ==== */
.toc{background:var(--bg2);border:1px solid var(--bdr);border-radius:var(--r);
  padding:18px;margin-bottom:32px}
/* the contents heading is an h2 (the page's h1 is its title, and a heading level may not be skipped), drawn as the h3 it was */
.toc h3,.toc h2{font-size:11px;text-transform:uppercase;letter-spacing:.8px;
  color:var(--muted);margin-bottom:10px;padding-bottom:0;border-bottom:0}
.toc-links{display:flex;flex-wrap:wrap;gap:7px}
.nl{font-size:12px;background:var(--bg3);border:1px solid var(--bdr);
  border-radius:20px;padding:3px 11px;color:var(--txt);transition:background .18s}
.nl:hover{background:var(--bg4);text-decoration:none}

/* ==== SECTIONS ==== */
section{margin-bottom:48px}
h2{font-size:21px;font-weight:700;margin-bottom:14px;padding-bottom:8px;
  border-bottom:1px solid var(--bdr);letter-spacing:-.3px}

/* ==== APOE ==== */
.apoe-section{border-radius:var(--r);padding:22px 26px;margin-bottom:36px;
  border:1px solid var(--bdr)}
.apoe-section h2{border-bottom-color:transparent}
/* a block with inline pieces, not a flex row (E-328): Chromium's PDF outline drops the spaces between a flex container's items, so the name read "APOE Genotype:E3/E4Above Average" */
.apoe-section h2 .apoe-gt{vertical-align:middle;margin-left:5px}
.apoe-section h2 .apoe-rl{vertical-align:middle;margin-left:3px}
.apoe-gt{font-size:27px;font-weight:800}
.apoe-rl{font-size:13px;font-weight:600;padding:3px 11px;border-radius:20px;
  background:rgba(255,255,255,.1)}
.apoe-desc{font-size:15px;line-height:1.75;margin-bottom:10px}
.apoe-note{font-size:12px;color:var(--muted);font-style:italic}
.apoe-green{background:linear-gradient(135deg,rgba(63,185,80,.12),rgba(63,185,80,.04));
  border-color:rgba(63,185,80,.35)}
.apoe-blue{background:linear-gradient(135deg,rgba(88,166,255,.12),rgba(88,166,255,.04));
  border-color:rgba(88,166,255,.35)}
.apoe-yellow{background:linear-gradient(135deg,rgba(227,179,65,.12),rgba(227,179,65,.04));
  border-color:rgba(227,179,65,.35)}
.apoe-orange{background:linear-gradient(135deg,rgba(248,153,0,.13),rgba(248,153,0,.04));
  border-color:rgba(248,153,0,.4)}
.apoe-red{background:linear-gradient(135deg,rgba(248,81,73,.16),rgba(248,81,73,.05));
  border-color:rgba(248,81,73,.45)}
.apoe-gray{background:var(--bg2);border-color:var(--bdr)}

/* ==== EXEC SUMMARY ==== */
.exec-section{background:var(--bg2);border:1px solid var(--bdr);
  border-radius:var(--r);padding:22px 26px;margin-bottom:36px}
.ai-pill{font-size:10px;background:rgba(188,140,255,.2);color:var(--pur);
  padding:2px 7px;border-radius:10px;font-weight:600;vertical-align:middle;
  margin-left:6px}
.exec-content p,.ai-content p{margin-bottom:10px;line-height:1.75;font-size:14px}
.exec-content ul,.ai-content ul{padding-left:20px;margin-bottom:10px}
.exec-content li,.ai-content li{margin-bottom:5px;font-size:14px;line-height:1.6}
.exec-content h4,.ai-content h4{margin:14px 0 6px;font-size:14px;
  color:var(--acc);border:none;padding:0}
.exec-content strong,.ai-content strong{color:var(--txt)}

/* ==== CATEGORY ==== */
.cat-h2{font-size:19px}

/* ==== TABLE ==== */
.tbl-wrap{overflow-x:auto;border-radius:var(--r);border:1px solid var(--bdr);
  margin-bottom:18px}
.snp-tbl{width:100%;border-collapse:collapse;font-size:13px}
.snp-tbl th{background:var(--bg3);color:var(--muted);font-weight:600;
  font-size:10.5px;text-transform:uppercase;letter-spacing:.5px;
  padding:9px 13px;text-align:left;white-space:nowrap;
  border-bottom:1px solid var(--bdr)}
.snp-tbl td{padding:9px 13px;border-bottom:1px solid var(--bdr);vertical-align:top}
.snp-tbl tr:last-child td{border-bottom:none}
.snp-tbl tr:hover{background:var(--bg2)}
.risk-row{background:rgba(248,81,73,.04)}
.risk-row:hover{background:rgba(248,81,73,.09)!important}
.rsid-cell{font-family:var(--mono);font-size:12px;white-space:nowrap}
/* A UniProt accession in the neurodevelopment section is set in the text face: a monospace fallback face such as Courier draws the
   letter O that opens accessions such as O15409 like a zero. A zero is slashed where the face supports it. */
.im-acc{font-family:var(--font);font-size:12px;white-space:nowrap;font-variant-numeric:slashed-zero}
.gt-cell{font-family:var(--mono);font-weight:700;font-size:14px}
.sum-cell{font-size:12px;color:var(--muted);max-width:280px;line-height:1.5}
.var-detail{margin-top:6px}
.var-detail>summary{cursor:pointer;font-size:11px;font-weight:600;color:var(--acc);list-style:none;user-select:none}
.var-detail>summary::-webkit-details-marker{display:none}
.var-detail>summary::before{content:"\\25B8 ";font-size:10px}
.var-detail[open]>summary::before{content:"\\25BE "}
.var-detail-body{margin-top:6px;padding:8px 10px;background:var(--card2,rgba(127,127,127,.06));border-left:2px solid var(--acc);border-radius:4px}
.rec-line{font-size:12px;line-height:1.55;color:var(--txt);margin:4px 0}
.rec-line .rec-label{display:inline-block;font-weight:700;font-size:10px;letter-spacing:.04em;text-transform:uppercase;color:var(--muted);margin-right:6px}
.rec-cov{color:var(--ora)}
.rec-xref{margin:4px 0 0 0;padding-left:16px}
.rec-xref li{margin:3px 0}

/* ==== BADGES ==== */
.badge{display:inline-block;padding:2px 8px;border-radius:10px;
  font-size:11px;font-weight:600}
.badge-high{background:rgba(248,81,73,.2);color:var(--red)}
.badge-moderate{background:rgba(210,153,34,.2);color:var(--ora)}
.badge-low{background:rgba(63,185,80,.2);color:var(--grn)}

/* ==== RISK INDICATORS ==== */
.risk-none{color:var(--grn);font-size:12px;white-space:nowrap}
.risk-one{color:var(--ora);font-size:12px;white-space:nowrap;font-weight:600}
.risk-two{color:var(--red);font-size:12px;white-space:nowrap;font-weight:700}

/* ==== AI BLOCK ==== */
.ai-section{background:var(--bg2);border:1px solid var(--bdr);
  border-left:3px solid var(--pur);border-radius:var(--r);
  padding:18px 22px;margin-top:2px}
.ai-title{font-size:12px;font-weight:700;color:var(--pur);
  text-transform:uppercase;letter-spacing:.6px;margin-bottom:12px}

/* ==== RECOMMENDATIONS ==== */
.rec-section{background:var(--bg2);border:1px solid var(--bdr);
  border-radius:var(--r);padding:22px 26px}
.rec-list{padding-left:20px}
.rec-list li{margin-bottom:9px;line-height:1.65;font-size:14px}
.rec-list li strong{color:var(--acc)}

/* ==== METHOD ==== */
.meth-section{background:var(--bg2);border:1px solid var(--bdr);
  border-radius:var(--r);padding:22px 26px}
.meth-section p{margin-bottom:10px;font-size:14px;color:var(--muted);
  line-height:1.7}
.meth-section strong{color:var(--txt)}

/* A FIXED PALE GRAY ON A LIGHT BACKGROUND (P1-2): renderers write color:#8a94a3 (and #9aa4b0) inline for secondary text. On white that is 2.9:1
   and 2.5:1. In light mode the two are drawn a step darker (4.6:1 on white, 4.4:1 on the cards' grays); in dark mode on the dark page
   they are left alone (5.6:1), and the light cards of dark mode are handled in the layout stylesheet. */
@media(prefers-color-scheme:light),print{
  :is([style^="color:#8a94a3" i],[style*=";color:#8a94a3" i],[style*="; color:#8a94a3" i]){color:#66707c!important}
  :is([style^="color:#9aa4b0" i],[style*=";color:#9aa4b0" i],[style*="; color:#9aa4b0" i]){color:#66707c!important}
}

/* ==== FOOTER ==== */
.ftr{text-align:center;padding:28px;color:var(--dim);font-size:12px;
  border-top:1px solid var(--bdr);margin-top:40px}
.ftr-cite{margin-top:12px;color:var(--muted);font-size:12px;line-height:1.5}
.ftr-copy{margin-top:4px;color:var(--dim);font-size:11px}

/* ==== KEY FINDINGS ==== */
.kf-section{background:var(--bg2);border:1px solid var(--bdr);border-left:4px solid var(--acc);
  border-radius:var(--r);padding:18px 22px;margin:20px 0}
.kf-section h2{font-size:18px;margin-bottom:6px}
.kf-intro{font-size:13px;color:var(--muted);margin-bottom:10px}
.kf-list{padding-left:18px;font-size:14px;line-height:1.55}
.kf-list li{margin:5px 0}
.kf-links{margin-top:10px;font-size:13px}

/* ==== COVERAGE AND CONFIDENCE (external review, 2026-11-24, P1-3) ==== */
.cov-section,.cc-section,.fr-box{background:var(--bg2);border:1px solid var(--bdr);border-left:4px solid var(--acc);
  border-radius:var(--r);padding:18px 22px;margin:20px 0}
.fr-box h3{font-size:15px;margin-bottom:8px}
.fr-tbl{width:100%;border-collapse:collapse;font-size:13px}
.fr-tbl th,.fr-tbl td{padding:6px 10px;border-bottom:1px solid var(--bdr);vertical-align:top;text-align:left}
.fr-tbl th{width:30%;font-weight:700;color:var(--muted)}
.fr-note{margin-top:8px;font-size:12.5px;color:var(--muted)}
.cov-section h2,.cc-section h2{font-size:18px;margin-bottom:6px}
.cov-intro,.cc-intro{font-size:13px;color:var(--muted);margin-bottom:10px}
.cov-tbl,.cc-tbl{width:100%;border-collapse:collapse;font-size:13px}
.cov-tbl th,.cov-tbl td,.cc-tbl th,.cc-tbl td{padding:8px 10px;border-bottom:1px solid var(--bdr);vertical-align:top;text-align:left}
.cov-tbl thead th,.cc-tbl thead th{background:var(--bg3);color:var(--muted);font-size:10.5px;text-transform:uppercase;letter-spacing:.5px}
.cov-tbl tbody th{font-weight:700;white-space:nowrap}
.cc-tbl tbody th{font-weight:600;text-align:left}
.cc-section p{font-size:13.5px;margin:8px 0}
.cc-note{color:var(--muted);font-size:12.5px}
.cov-n{font-weight:700;font-size:15px}
.cov-chip{display:inline-block;padding:1px 9px;border-radius:10px;font-weight:700}
.cov-h3,.cc-h3{font-size:14px;font-weight:700;color:var(--muted);text-transform:uppercase;letter-spacing:.6px;margin:16px 0 8px}
.cov-more{margin-top:10px;font-size:13px}

/* The ledger's print form (2026-12-01): one short card per row on paper; the full table stays on screen. */
.econ-ledger-cards{display:none;list-style:none;padding:0;margin:0}
.econ-ledger-card{border:1px solid var(--line,#d0d7de);border-radius:6px;padding:6px 8px;margin:6px 0}
/* ==== PRINT ==== */
@media print{
  .econ-ledger-table{display:none!important}
  .econ-ledger-cards{display:block}
  .econ-ledger-card{break-inside:avoid;font-size:8pt}
  .hdr{position:static;box-shadow:none}
  /* The header's title line is one unbreakable row (the layout stylesheet sets nowrap on the title and the date): with the longer version label of v2.0 it was 710 px in a 688 px page. On paper it may wrap. */
  .hdr-line{flex-wrap:wrap}
  /* The coverage block's question column: the cells of a table break a word where they must, and this column came out so narrow that "Confidence" and "confirmation" broke in the middle on page 4 of the summary. */
  .cov-tbl th[scope="row"]{min-width:8.5em;overflow-wrap:normal}
  /* GENE SYMBOLS AND IDENTIFIERS STAY WHOLE WHERE THERE IS ROOM (E30, ledger E-329). `overflow-wrap:anywhere` lets a table shrink every column to a few letters, so the summary's drug-by-gene grid printed
     "CYP2 / D6", "CYP2C / 19" and "SLCO1 / B1" (a split CYP2C9 and CYP2C19 read alike) and the carrier table "Genotyp / e". `break-word` breaks a word only when nothing else fits, and these two tables
     have few columns, so their words stay whole; the wide tables elsewhere keep `anywhere`, which is what keeps them on the page (`tools/dev/print_overflow.py` measures both). */
  #pgx-actionable .ag-tbl th,#pgx-actionable .ag-tbl td,#carrier-status .snp-tbl th,#carrier-status .snp-tbl td{overflow-wrap:break-word}
  /* THE PER-FINDING TABLE'S NAME COLUMNS KEEP THEIR WORDS WHOLE (E-33, 2026-12-02: "supplementat / ion", "hypersensit / ivity risk", "carbamaze"). Its 16
     columns squeeze the first two to a few letters under `anywhere`; they take a floor of eight characters and break a word only when nothing else fits. */
  #health-economics .econ-tbl td:nth-child(-n+2),#health-economics .econ-tbl th:nth-child(-n+2){min-width:8em;overflow-wrap:break-word}
  .toc,.nl{display:none}
  body{background:#fff;color:#000;font-size:11pt}
  .apoe-section,.exec-section,.ai-section,.rec-section,.meth-section{
    border:1px solid #ccc!important;background:#f9f9f9!important}
  h2,h3,h4,summary{page-break-after:avoid;break-after:avoid}
  /* A whole category kept on one page left most of the page before it blank; keep rows and cards whole instead. */
  .db-drug-item,.actionable-item{break-inside:avoid}
  .db-drug-other summary::after{content:" \2014  listed in the HTML report";color:#57606a}
  a{color:#000;text-decoration:underline}
  /* EVERY TABLE FITS THE PAGE (external review, 2026-11-24, P1-1). On a screen a table wider than its box scrolls (`.tbl-wrap` is
     overflow-x:auto); on paper nothing scrolls, so the rightmost columns were cut off: 40 of the synthetic report's tables, among them the
     brain-development gene table's "Common variants nearby" column. In print the wrap shows the whole table, the table takes the page's
     width, and cells wrap (a long identifier breaks where it must). A narrow column keeps a floor so its words stay whole; a table of
     eight or more columns has no room for one and is set smaller. `tools/dev/print_overflow.py` measures the result. */
  .tbl-wrap,.sx-rs-scroll{overflow:visible!important}
  table{width:100%!important;max-width:100%!important}
  th,td{white-space:normal!important;overflow-wrap:anywhere;word-break:normal;min-width:4.6em}
  .snp-tbl th,.snp-tbl td,.econ-table th,.econ-table td,.ag-tbl th,.ag-tbl td,.alg-tbl th,.alg-tbl td,.pvt th,.pvt td,.ma-t th,.ma-t td{
    padding:3px 4px!important;font-size:7.5pt!important}
  .sum-cell{max-width:none!important}
  /* G7 (E-33 / A-05 / H-33 / Q-11, measured on the PDF of a public genome: 7 pages in which more than half the lines were one word, "Reduce / d analgesi / a" and "VERDIC / T"). The rule above lets any cell break
     anywhere, which is what keeps every table on the page and is also what cut a six-column table's words into fragments. A table of six columns or fewer (and the PGx table, set smaller) now keeps its words whole where there is room
     (`break-word`); the wide tables keep `anywhere`, and so do the gene-detection variant tables (`gd-vars`), whose long HGVS strings need it; the condition summary and "not read" tables of the same section are prose and break only where nothing else fits (H-13: \"Inheritanc / e\", \"moderat / e\"). The badges inside a cell (provenance label, evidence grade, confidence) may
     wrap: their nowrap held a column wide enough to push the PGx table off the page. The references table has an identifier column that never breaks and a column of prose, so it gets fixed column shares. On the
     same PDF: pages 229 to 224, one-word lines 1,752 to 1,050, no page over half one-word lines, no table wider than the page, no rsID or PMID broken (`tools/dev/print_overflow.py`). */
  table:not(:has(th:nth-child(7))):not(:has(td:nth-child(7))):not(.gd-vars):not(.ref-tbl) :is(th,td){overflow-wrap:break-word}
  table.pgx-ct :is(th,td){overflow-wrap:break-word}
  td .prov-label,td .evi,td .conf-badge,td .conf-row,td .badge{white-space:normal!important}
  table.pgx-ct :is(th,td){font-size:7.5pt!important;padding:3px 4px!important}
  .ref-tbl{table-layout:fixed}
  .ref-tbl th:nth-child(1),.ref-tbl td:nth-child(1){width:14%}
  .ref-tbl th:nth-child(2),.ref-tbl td:nth-child(2){width:20%}
  .ref-tbl th:nth-child(3),.ref-tbl td:nth-child(3){width:14%}
  .ref-tbl th:nth-child(4),.ref-tbl td:nth-child(4){width:34%;overflow-wrap:break-word}
  .ref-tbl th:nth-child(5),.ref-tbl td:nth-child(5){width:18%}
  table:has(th:nth-child(8)) :is(th,td),table:has(td:nth-child(8)) :is(th,td){min-width:0;font-size:6.5pt!important}
  svg{max-width:100%!important;height:auto}
  /* IDENTIFIERS STAY WHOLE ON PAPER (review round R8-13, ledger E-331). The generic table rule above lets a cell break anywhere, and on the synthetic report's PDF that cut 69 rsIDs and 19 PMIDs
     in two ("rs429 / 358", "PMID:834644 / 3"); a reader who copies one gets another identifier. An rsID link never breaks, nor does the cell that holds it, and the references table's PMID
     links wrap between links, not inside one. The two columns that print an rsID as plain text, the references table's "Gene / Variant" and the curated tables' "Variant", break a word only
     where nothing else fits, as the two tables of E-329 do. Every other column keeps `anywhere`, which is what keeps the wide tables on the page: the same rule for every table, or for the
     headers, clipped nine tables of the comprehensive report. `tools/dev/print_overflow.py` counts split identifiers beside clipped tables. */
  .rsid-cell,.rsid-cell a,.ref-pmids a{white-space:nowrap!important;overflow-wrap:normal!important}
  .ref-tbl td:nth-child(2){overflow-wrap:break-word}
  .snp-tbl:not(:has(th:nth-child(8))) td:nth-child(3){overflow-wrap:break-word}
  /* THE PROFESSIONAL REPORT'S PHARMACOGENOMICS SECTION PRINTS ITS TABLE AND NOT ITS FOLDS (E7). The layout stylesheet prints every fold of the full section open,
     which is a third of the comprehensive report; the compact section keeps the same folds in the page, collapsed in print (they open on screen). */
  .pgx-compact details:not([open])::details-content{content-visibility:hidden!important;display:none!important}
  .pgx-compact details:not([open])>:not(summary){display:none!important}
}

/* ==== RESPONSIVE ==== */
@media(max-width:768px){
  .wrap{padding:0 14px 60px}
  .hdr-inner{flex-direction:column;align-items:flex-start}
  .stat-n{font-size:26px}
  .apoe-gt{font-size:22px}
}

/* ==== Y-DNA HAPLOGROUP ==== */
.ydna-section{background:var(--bg2);border:1px solid var(--bdr);
  border-radius:var(--r);padding:22px 26px;margin-bottom:36px}
.ydna-badge{font-size:12px;font-weight:600;padding:3px 10px;
  border-radius:12px;vertical-align:middle;margin-left:8px}
.ydna-badge-green{background:rgba(63,185,80,.2);color:var(--grn)}
.ydna-badge-amber{background:rgba(210,153,34,.2);color:var(--ora)}
.ydna-badge-blue{background:rgba(88,166,255,.2);color:var(--acc)}
.ydna-badge-gray{background:var(--bg3);color:var(--muted)}

/* breadcrumb path */
.ydna-path-wrap{background:var(--bg);border:1px solid var(--bdr);
  border-radius:var(--r);padding:16px 18px;margin-bottom:16px}
.ydna-path-label{font-size:10px;text-transform:uppercase;letter-spacing:.7px;
  color:var(--muted);margin-bottom:10px}
.ydna-crumbs{display:flex;flex-wrap:wrap;align-items:center;gap:0;
  font-family:var(--mono);font-size:13px;margin-bottom:10px}
.crumb-arrow{color:var(--muted);margin:0 6px;font-size:16px;line-height:1}
.crumb-ok{display:inline-flex;flex-direction:column;align-items:center;
  background:rgba(63,185,80,.12);border:1px solid rgba(63,185,80,.35);
  color:var(--grn);font-weight:700;border-radius:6px;padding:4px 10px;
  min-width:52px;text-align:center;cursor:default}
.crumb-gap{display:inline-flex;flex-direction:column;align-items:center;
  background:rgba(210,153,34,.1);border:1px dashed rgba(210,153,34,.45);
  color:var(--ora);font-weight:600;border-radius:6px;padding:4px 10px;
  min-width:52px;text-align:center;cursor:default}
.crumb-snp{font-size:9px;font-weight:400;color:var(--muted);margin-top:2px}
.ydna-path-note{font-size:11px;color:var(--muted);margin-top:6px}

/* info blocks */
.ydna-gap{background:rgba(210,153,34,.08);border:1px solid rgba(210,153,34,.3);
  border-radius:var(--r);padding:12px 16px;margin:12px 0;font-size:13px}
.ydna-branches{background:var(--bg3);border:1px solid var(--bdr);
  border-radius:var(--r);padding:14px 16px;margin:12px 0;font-size:13px}
.ydna-branches ul{padding-left:18px;margin-top:6px}
.ydna-branches li{margin-bottom:6px;line-height:1.55}
.ydna-migration{background:linear-gradient(135deg,rgba(88,166,255,.06),
  rgba(188,140,255,.06));border:1px solid rgba(88,166,255,.25);
  border-radius:var(--r);padding:16px 20px;margin:14px 0}
.ydna-migration-title{font-size:11px;text-transform:uppercase;letter-spacing:.7px;
  color:var(--acc);font-weight:700;margin-bottom:8px}
.ydna-migration p{font-size:14px;line-height:1.75;color:var(--txt)}
.ydna-further{background:rgba(188,140,255,.07);border:1px solid rgba(188,140,255,.25);
  border-radius:var(--r);padding:14px 18px;margin:12px 0;font-size:13px;
  color:var(--txt)}
.ydna-further p{margin-top:6px;line-height:1.6;white-space:pre-line;font-size:13px}
.ydna-ancient{background:linear-gradient(135deg,rgba(63,185,80,.06),rgba(88,166,255,.05));
  border:1px solid rgba(63,185,80,.25);border-radius:var(--r);
  padding:14px 18px;margin:14px 0}
.ydna-ancient-title{font-size:11px;text-transform:uppercase;letter-spacing:.7px;
  color:var(--grn);font-weight:700;margin-bottom:8px}
.ydna-ancient p{font-size:13px;line-height:1.7;color:var(--txt)}

/* ==== mtDNA (mirrors Y-DNA styling) ==== */
.mtdna-section{background:var(--bg2);border:1px solid var(--bdr);
  border-radius:var(--r);padding:22px 26px;margin-bottom:36px}
.mtdna-badge{font-size:12px;font-weight:600;padding:3px 10px;
  border-radius:12px;vertical-align:middle;margin-left:8px}
.mtdna-badge-pink{background:rgba(248,81,249,.18);color:#e879f9}
.mtdna-badge-gray{background:var(--bg3);color:var(--muted)}
.mtdna-result{background:var(--bg);border:1px solid var(--bdr);
  border-radius:var(--r);padding:16px 18px;margin-bottom:16px}
.mtdna-call{font-family:var(--mono);font-size:22px;font-weight:800;
  color:#e879f9;margin-bottom:6px}
.mtdna-evidence{font-size:12px;color:var(--muted);margin-top:6px}
.mtdna-migration{background:linear-gradient(135deg,rgba(248,81,249,.07),
  rgba(188,140,255,.06));border:1px solid rgba(248,81,249,.25);
  border-radius:var(--r);padding:16px 20px;margin:14px 0}
.mtdna-migration-title{font-size:11px;text-transform:uppercase;letter-spacing:.7px;
  color:#e879f9;font-weight:700;margin-bottom:8px}
.mtdna-migration p{font-size:14px;line-height:1.75;color:var(--txt);margin-bottom:8px}

/* ==== Cross-Category Interactions ==== */
.cross-cat-section{background:linear-gradient(135deg,rgba(188,140,255,.07),
  rgba(88,166,255,.05));border:1px solid rgba(188,140,255,.3);
  border-radius:var(--r);padding:22px 26px;margin-bottom:36px}
.cross-cat-intro{font-size:13px;color:var(--muted);margin-bottom:14px;
  font-style:italic}
.cross-cat-content p{margin-bottom:10px;line-height:1.75;font-size:14px}
.cross-cat-content h4{margin:18px 0 8px;font-size:14px;color:var(--pur);
  border:none;padding:0;font-weight:700}
.cross-cat-content strong{color:var(--txt)}
.cross-cat-content ul{padding-left:20px;margin-bottom:10px}
.cross-cat-content li{margin-bottom:5px;font-size:14px;line-height:1.6}

/* ==== Cross-reference badge on SNP rows ==== */
.xref-badge{display:inline-block;font-size:10px;background:rgba(188,140,255,.18);
  color:var(--pur);padding:1px 7px;border-radius:10px;margin-left:6px;
  font-weight:600;cursor:default;vertical-align:middle}
.xref-row{background:rgba(188,140,255,.04)}
.xref-row:hover{background:rgba(188,140,255,.09)!important}

/* ==== Pro pill / version chip ==== */
.pro-pill{font-size:10px;background:linear-gradient(135deg,#3b82f6,#8b5cf6);
  color:#fff;padding:2px 8px;border-radius:10px;font-weight:700;
  vertical-align:middle;margin-left:8px;letter-spacing:.5px}
.hdr-version{font-size:10px;color:var(--muted);font-weight:500;margin-left:6px}
.hdr-qc{font-size:11px;padding:2px 8px;border-radius:10px;font-weight:600}
.nl-pro{background:linear-gradient(135deg,rgba(59,130,246,.18),rgba(139,92,246,.18))!important;
  border-color:rgba(139,92,246,.4)!important;color:var(--txt)!important}

/* ==== QC SECTION ==== */
.qc-section{margin-bottom:36px}
.qc-grade-card{display:flex;gap:24px;background:var(--bg2);border:1px solid var(--bdr);
  border-radius:var(--r);padding:20px 24px;margin-bottom:20px;align-items:flex-start}
.qc-grade{font-size:32px;font-weight:800;padding:14px 22px;border-radius:var(--r);
  white-space:nowrap;letter-spacing:-.5px}
.qc-grade-excellent{background:rgba(63,185,80,.16);color:var(--grn);border:1px solid rgba(63,185,80,.4)}
.qc-grade-good{background:rgba(88,166,255,.16);color:var(--acc);border:1px solid rgba(88,166,255,.4)}
.qc-grade-fair{background:rgba(210,153,34,.16);color:var(--ora);border:1px solid rgba(210,153,34,.4)}
.qc-grade-limited{background:rgba(248,81,73,.16);color:var(--red);border:1px solid rgba(248,81,73,.4)}
.qc-grade-text{flex:1}
.qc-grade-note{font-size:14px;margin-bottom:10px;line-height:1.55}
.qc-grade-stats{font-size:12px;color:var(--muted);margin-bottom:4px;line-height:1.55}
.qc-grade-stats strong{color:var(--txt)}
.qc-h3{font-size:14px;font-weight:700;color:var(--muted);text-transform:uppercase;
  letter-spacing:.6px;margin:18px 0 10px}
.qc-tbl{width:100%;border-collapse:collapse;font-size:12px}
.qc-tbl th{background:var(--bg3);font-size:10.5px;text-transform:uppercase;
  letter-spacing:.5px;padding:8px 12px;text-align:left;color:var(--muted)}
.qc-tbl td{padding:8px 12px;border-bottom:1px solid var(--bdr);vertical-align:middle}
.qc-domain-name{font-weight:600;white-space:nowrap}
.qc-bar-wrap{display:inline-block;width:140px;height:8px;background:var(--bg3);
  border-radius:4px;overflow:hidden;vertical-align:middle;margin-right:8px}
.qc-bar{height:100%;border-radius:4px}
.qc-bar-full{background:var(--grn)}
.qc-bar-good{background:var(--acc)}
.qc-bar-fair{background:var(--ora)}
.qc-bar-poor{background:var(--red)}
.qc-bar-label{font-size:11px;color:var(--muted)}
.qc-chips{display:flex;flex-wrap:wrap;gap:4px}
.qc-var-on,.qc-var-off{display:inline-block;font-size:10px;padding:2px 7px;
  border-radius:8px;font-family:var(--mono);font-weight:600}
.qc-var-on{background:rgba(63,185,80,.16);color:var(--grn)}
.qc-var-off{background:rgba(248,81,73,.12);color:var(--red);text-decoration:line-through;
  text-decoration-color:rgba(248,81,73,.5)}
.qc-var-nif{display:inline-block;font-size:10px;padding:2px 7px;border-radius:8px;font-family:var(--mono);font-weight:600;
  background:var(--card-2,rgba(140,150,165,.14));color:var(--muted,#8a94a3)}
.qc-nif-count{color:var(--muted,#8a94a3);font-size:.85em}

/* ==== PRS SECTION ==== */
.prs-section{margin-bottom:42px}
.prs-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:12px}
.prs-caveat{background:rgba(210,153,34,.07);border-left:3px solid var(--ora);
  border-radius:6px;padding:12px 16px;font-size:12.5px;color:var(--muted);
  line-height:1.65;margin-bottom:18px}
.prs-caveat strong{color:var(--ora)}
.prs-headline{background:rgba(248,81,73,.08);border:1px solid rgba(248,81,73,.3);
  border-radius:var(--r);padding:14px 18px;margin-bottom:18px;font-size:14px}
.prs-headline strong{color:var(--red)}
.prs-headline ul{padding-left:22px;margin-top:6px}
.prs-headline li{margin-bottom:4px;font-size:13px}
.prs-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(360px,1fr));gap:14px}
.prs-card{background:var(--bg2);border:1px solid var(--bdr);border-radius:var(--r);
  padding:18px 20px;display:flex;flex-direction:column;gap:10px}
.prs-card-na{color:var(--muted)}
.prs-card-head{display:flex;justify-content:space-between;align-items:flex-start;
  gap:12px;flex-wrap:wrap}
.prs-name{font-size:15px;font-weight:700;line-height:1.3}
.prs-short{font-size:10px;background:var(--bg3);padding:2px 7px;border-radius:8px;
  color:var(--muted);font-weight:600;margin-left:6px;vertical-align:middle}
.prs-tier{font-size:11px;font-weight:700;padding:4px 10px;border-radius:10px;
  white-space:nowrap;text-transform:uppercase;letter-spacing:.5px}
.tier-high{background:rgba(248,81,73,.2);color:var(--red)}
.tier-elevated{background:rgba(210,153,34,.2);color:var(--ora)}
.tier-average{background:rgba(88,166,255,.18);color:var(--acc)}
.tier-below{background:rgba(63,185,80,.18);color:var(--grn)}
.tier-low{background:rgba(63,185,80,.22);color:var(--grn)}
.prs-desc{font-size:12.5px;color:var(--muted);line-height:1.6}
.prs-na{font-size:12px;color:var(--muted);font-style:italic;margin-top:8px}
.prs-track{position:relative;height:10px;background:linear-gradient(90deg,
  rgba(63,185,80,.4) 0%,rgba(88,166,255,.4) 20%,rgba(88,166,255,.4) 80%,
  rgba(210,153,34,.4) 95%,rgba(248,81,73,.4) 100%);border-radius:5px;margin:6px 0}
.prs-track-pointer{position:absolute;top:-3px;width:3px;height:16px;
  background:var(--txt);transform:translateX(-50%);border-radius:1px}
.prs-details{display:flex;gap:14px;font-size:12px;flex-wrap:wrap}
.prs-lab{color:var(--muted)}
.prs-context{font-size:12px;color:var(--muted);line-height:1.6;background:var(--bg);
  border:1px solid var(--bdr);border-radius:6px;padding:10px 12px}
.prs-context strong{color:var(--txt)}
.prs-ref{font-size:11px;color:var(--dim);margin-top:4px}
.prs-variants{margin:8px 0}
.prs-variants>summary{cursor:pointer;font-size:11px;font-weight:600;color:var(--acc)}
.prs-variants table{margin-top:6px;font-size:11px}
.prs-missing{font-size:11px;color:var(--ora);margin-top:6px;line-height:1.5}
.prs-estimate{font-size:12px;color:var(--txt);line-height:1.55;background:var(--bg);border:1px solid var(--bdr);border-left:3px solid var(--acc);border-radius:4px;padding:7px 10px;margin:6px 0}
.prs-estimate .est-tier{font-size:10px;font-weight:700;text-transform:uppercase;letter-spacing:.5px;background:var(--bg3);color:var(--muted);padding:2px 7px;border-radius:8px;white-space:nowrap}
.prs-estimate small{display:block;color:var(--muted);font-size:11px;margin-top:3px}

/* ==== PGX SECTION ==== */
.pgx-section{margin-bottom:42px}
.pgx-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:12px}
.pgx-caveat{background:rgba(210,153,34,.07);border-left:3px solid var(--ora);
  border-radius:6px;padding:12px 16px;font-size:12.5px;color:var(--muted);
  line-height:1.65;margin-bottom:18px}
.pgx-actionable{background:rgba(248,81,73,.06);border:1px solid rgba(248,81,73,.25);
  border-radius:var(--r);padding:16px 20px;margin-bottom:22px}
.pgx-actionable h3{font-size:13px;text-transform:uppercase;letter-spacing:.6px;
  color:var(--red);margin-bottom:10px;font-weight:700}
.actionable-list{list-style:none;padding:0}
.actionable-item{padding:10px 0;border-bottom:1px solid var(--bdr)}
.actionable-item:last-child{border-bottom:none}
.actionable-head{display:flex;gap:8px;align-items:center;flex-wrap:wrap;margin-bottom:5px}
.actionable-gene{font-weight:700}
.actionable-drug{color:var(--acc);font-weight:600}
.actionable-rec{font-size:13px;line-height:1.55;color:var(--txt)}
.pgx-drug-database{margin-top:18px}
.pgx-drug-database h3{font-size:13px;text-transform:uppercase;letter-spacing:.6px;color:var(--muted);margin-bottom:6px}
.db-intro{font-size:13px;color:var(--muted);margin-bottom:8px}
.db-drug-list{list-style:none;padding:0}
.db-drug-item{padding:10px 0;border-bottom:1px solid var(--bdr);break-inside:avoid}
.db-drug-item:last-child{border-bottom:none}
.db-drug-head{display:flex;gap:8px;align-items:baseline;flex-wrap:wrap}
.db-drug-name{font-weight:700}
.db-drug-gene{color:var(--acc);font-weight:600;font-size:13px}
.db-drug-match,.db-drug-snps,.db-drug-guide{font-size:12px;color:var(--muted)}
.db-drug-snps{font-family:var(--mono)}
.db-drug-call{font-size:13px;margin:4px 0}
.db-drug-basis{font-size:12px;margin:2px 0 4px;color:var(--muted)}
.db-drug-estimate{font-size:12px;margin:2px 0 4px}
.db-drug-mine{margin:6px 0;padding:8px 10px;border-left:3px solid var(--acc);background:var(--bg2);border-radius:4px}
.db-drug-mine-h{font-size:11px;text-transform:uppercase;letter-spacing:.5px;color:var(--muted);margin-bottom:2px}
.db-drug-recs{padding-left:18px;font-size:13px;line-height:1.5}
.db-drug-recs li{margin:3px 0}
.db-drug-nomatch{font-size:12.5px;color:var(--muted);margin:4px 0}
.db-drug-other{margin-top:4px;font-size:13px}
.db-drug-other summary{cursor:pointer;color:var(--acc);font-size:12.5px}
.db-drug-rec,.db-drug-phenos{font-size:13px;line-height:1.5}
.pgx-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:14px}
.pgx-card{background:var(--bg2);border:1px solid var(--bdr);border-radius:var(--r);
  padding:18px 22px}
.pgx-card-head{margin-bottom:12px}
.pgx-gene-name{font-size:18px;font-weight:800;letter-spacing:-.3px}
.pgx-gene-long{font-size:11px;color:var(--muted);text-transform:uppercase;
  letter-spacing:.5px;margin-top:2px}
.pgx-score{display:flex;align-items:center;gap:10px;margin-bottom:8px;flex-wrap:wrap}
.pgx-activity-label{font-size:11px;color:var(--muted);text-transform:uppercase;
  letter-spacing:.4px}
.pgx-activity{font-size:18px;font-weight:800;font-family:var(--mono);color:var(--acc)}
.pgx-activity-base{font-size:11px;color:var(--dim)}
.pgx-pheno{display:inline-block;font-size:12px;font-weight:700;padding:4px 11px;
  border-radius:14px;letter-spacing:.3px}
.pheno-pm{background:rgba(248,81,73,.18);color:var(--red)}
.pheno-im{background:rgba(210,153,34,.18);color:var(--ora)}
.pheno-nm{background:rgba(63,185,80,.18);color:var(--grn)}
.pheno-rm{background:rgba(88,166,255,.18);color:var(--acc)}
.pheno-um{background:rgba(188,140,255,.18);color:var(--pur)}
.pheno-indeterminate{background:var(--bg3);color:var(--muted);border:1px dashed var(--bdr)}
.pgx-callability{font-size:11px;color:var(--muted);margin-bottom:10px}
/* Shared confidence badge used by every score section */
.conf-row{display:flex;align-items:baseline;gap:8px;flex-wrap:wrap;margin:8px 0}
.conf-badge{font-size:10px;font-weight:700;text-transform:uppercase;letter-spacing:.4px;
  padding:2px 8px;border-radius:10px;white-space:nowrap}
.conf-high{background:rgba(63,185,80,.18);color:var(--grn)}
.conf-moderate{background:rgba(210,153,34,.18);color:var(--ora)}
.conf-low{background:rgba(248,81,73,.16);color:var(--red)}
.conf-none{background:var(--bg3);color:var(--muted);border:1px dashed var(--bdr)}
.conf-na{background:var(--bg3);color:var(--muted)}
.conf-note{font-size:11px;color:var(--muted);line-height:1.45}
.prs-lowconf,.anc-ambiguous{font-size:11.5px;color:var(--ora);background:rgba(210,153,34,.08);
  border-left:3px solid var(--ora);padding:6px 10px;border-radius:4px;margin:6px 0;line-height:1.45}
.anc-bars-label{font-size:11px;color:var(--muted);margin:10px 0 4px}
.ga-sub-meta{font-size:10.5px;color:var(--muted);margin-top:2px;font-variant-numeric:tabular-nums}
.hla-tag-missing{color:var(--muted);text-decoration:line-through}
.ref-clinvar{font-size:11px;color:var(--muted);font-weight:600}
.la-ll{font-size:10.5px;color:var(--muted);margin-top:2px;font-variant-numeric:tabular-nums}
.pk-intro{font-size:12.5px;color:var(--txt);line-height:1.6;margin:6px 0}
.pk-caveat{font-size:11.5px;color:var(--muted);line-height:1.55;background:var(--bg2);border:1px solid var(--bdr);border-left:3px solid var(--acc);padding:8px 12px;border-radius:5px;margin:8px 0}
.pk-caveat strong{color:var(--txt)}
.pk-h3{font-size:13px;text-transform:uppercase;letter-spacing:.5px;margin:16px 0 8px;font-weight:700}
.pk-lvl{display:inline-block;padding:1px 7px;border-radius:9px;font-size:10.5px;font-weight:700}
.pk-lvl-high{background:rgba(34,153,84,.15);color:var(--grn,#2e8b57)}
.pk-lvl-low{background:rgba(127,127,127,.13);color:var(--muted)}
.pk-pgx{font-size:10px;color:var(--acc);font-weight:600}
.pk-lowtail{margin-top:12px}
.pk-lowtail>summary{cursor:pointer;font-size:11.5px;font-weight:600;color:var(--ora);line-height:1.5}
.pk-none{font-size:12px;color:var(--muted)}
.imp-badge{display:inline-block;font-size:9.5px;font-weight:700;padding:1px 5px;border-radius:8px;background:rgba(147,112,219,.18);color:#7c5cbf;letter-spacing:.02em;vertical-align:middle}
.td-intro{font-size:12.5px;color:var(--txt);line-height:1.6;margin:6px 0}
.td-caveat{font-size:11.5px;color:var(--muted);line-height:1.55;background:var(--bg2);border:1px solid var(--bdr);border-left:3px solid var(--acc);padding:8px 12px;border-radius:5px;margin:8px 0}
.td-caveat strong{color:var(--txt)}
.td-h3{font-size:13px;text-transform:uppercase;letter-spacing:.5px;margin:16px 0 8px;font-weight:700;color:var(--red,#c0392b)}
.td-brand{font-size:10px;color:var(--muted)}
.td-lvl{display:inline-block;padding:1px 6px;border-radius:8px;font-size:10px;font-weight:700;margin-right:3px}
.td-cpic{background:rgba(34,153,84,.16);color:var(--grn,#2e8b57)}
.td-clin{background:rgba(127,127,127,.13);color:var(--muted)}
.td-fold{margin-top:12px}
.td-fold>summary{cursor:pointer;font-size:12px;font-weight:600;color:var(--acc);line-height:1.5}
.td-none{font-size:12px;color:var(--muted)}
.anc-margin{font-size:11px;color:var(--muted);margin:6px 0;line-height:1.45}
.anc-margin em{color:var(--txt);font-style:normal;font-weight:600}
.anc-aims{margin-top:8px}
.anc-aims>summary{cursor:pointer;font-size:11px;font-weight:600;color:var(--acc)}
.anc-aims table{margin-top:6px;font-size:11px}
.anc-aim-redundant{color:var(--muted)}
.ydna-disclaimer{font-size:11px;color:var(--muted);font-style:italic;margin-top:14px;
  padding-top:10px;border-top:1px solid var(--bdr);line-height:1.5}
.pgx-details summary{cursor:pointer;font-size:12px;color:var(--muted);padding:4px 0;
  user-select:none}
.pgx-details summary:hover{color:var(--txt)}
.pgx-tbl{width:100%;border-collapse:collapse;font-size:11.5px}
.pgx-tbl th{background:var(--bg3);font-size:10px;text-transform:uppercase;
  letter-spacing:.4px;padding:6px 10px;text-align:left;color:var(--muted)}
.pgx-tbl td{padding:6px 10px;border-bottom:1px solid var(--bdr)}
.pgx-ct th,.pgx-ct td{vertical-align:top;text-align:left}
.pgx-ct tbody th{font-weight:700;white-space:nowrap}
.pgx-ct small{display:inline-block;margin-top:2px;color:var(--muted)}
.pgx-ct-unread td{color:var(--muted)}
.pgx-uncalled,.pgx-uncalled .pgx-na{color:var(--muted)}
.pgx-impact{font-family:var(--mono);font-weight:700}
.pgx-na{color:var(--dim);font-style:italic}
.pgx-drugs{margin-top:14px}
.pgx-drugs-title{font-size:11px;text-transform:uppercase;letter-spacing:.5px;
  color:var(--muted);font-weight:700;margin-bottom:8px}
.pgx-drug-row{background:var(--bg);border:1px solid var(--bdr);border-radius:6px;
  padding:10px 12px;margin-bottom:8px}
.pgx-drug-name{font-weight:700;font-size:13px;margin-bottom:6px;color:var(--acc)}
.pgx-rec-line{font-size:12px;margin-bottom:3px;line-height:1.55}
.pgx-rec-pheno{display:inline-block;font-size:10px;font-weight:700;padding:1px 6px;
  border-radius:6px;background:var(--bg3);color:var(--muted);margin-right:6px;
  font-family:var(--mono);min-width:32px;text-align:center}
.pgx-rec-text{color:var(--muted)}
.pgx-rec-active{background:rgba(88,166,255,.08);padding:6px 8px;border-radius:5px;
  border-left:2px solid var(--acc)}
.pgx-rec-active .pgx-rec-pheno{background:var(--acc);color:var(--bg)}
.pgx-rec-active .pgx-rec-text{color:var(--txt);font-weight:500}
/* E-455: the line an estimate points to, marked apart from a measured call's */
.pgx-rec-estimated{background:var(--bg3);padding:6px 8px;border-radius:5px;
  border-left:2px dashed var(--muted)}
.pgx-rec-estimated .pgx-rec-text{color:var(--txt)}
/* E-273: an unresolved phase is a safety statement, not a footnote */
.pgx-phase{border-left:3px solid var(--ora)}
/* E-272: the row that says why a called copy added nothing to the score */
.pgx-masked td{color:var(--muted);padding-top:0;border-top:none}
.pgx-caveat{font-size:11px;color:var(--muted);font-style:italic;margin-top:10px;
  padding:8px 10px;background:var(--bg3);border-radius:5px;line-height:1.6}
.pgx-guideline{font-size:11px;color:var(--dim);margin-top:10px}

/* ==== INTERACTIONS ==== */
.inter-section{margin-bottom:42px}
.inter-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:8px}
.inter-stats{font-size:12px;color:var(--muted);margin-bottom:14px}
.inter-list{display:flex;flex-direction:column;gap:12px}
.inter-finding{background:var(--bg2);border:1px solid var(--bdr);border-left:4px solid var(--ora);
  border-radius:var(--r);padding:14px 18px}
.inter-head{display:flex;align-items:center;gap:10px;flex-wrap:wrap;margin-bottom:8px}
.inter-sev{font-size:10px;font-weight:800;letter-spacing:.6px;padding:3px 9px;
  border-radius:8px}
.sev-high{background:var(--red);color:#fff}
.sev-mod{background:var(--ora);color:#fff}
.sev-low{background:var(--acc);color:#fff}
.inter-title{font-size:15px;font-weight:700}
.inter-vars{margin-bottom:10px;display:flex;gap:6px;flex-wrap:wrap}
.inter-var{font-size:11px;background:var(--bg3);padding:2px 8px;border-radius:8px}
.inter-body{font-size:13px;line-height:1.65}
.inter-interp{margin-bottom:8px;color:var(--txt)}
.inter-action{color:var(--txt)}
.inter-interp strong,.inter-action strong{color:var(--acc)}

/* ==== CARRIER ==== */
.carr-section{margin-bottom:42px}
.carr-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.carr-h3{font-size:13px;text-transform:uppercase;letter-spacing:.6px;
  margin:18px 0 10px;font-weight:700}
.carr-aff{color:var(--red)}
.carr-car{color:var(--ora)}
.carr-nc,.carr-ut{font-size:12px;color:var(--muted);line-height:1.6;margin-top:14px;
  padding:10px 14px;background:var(--bg2);border:1px solid var(--bdr);border-radius:6px}
.carr-nc strong,.carr-ut strong{color:var(--txt)}
.carr-freq{font-size:11px;color:var(--muted);margin-top:4px}
.carr-freq em{color:var(--txt);font-style:normal;font-weight:600}
.carr-caveat{font-size:11px;color:var(--ora);margin-top:4px;line-height:1.5}

/* ==== TRAITS ==== */
.traits-section{margin-bottom:42px}
.traits-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.traits-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:10px}
.trait-card{background:var(--bg2);border:1px solid var(--bdr);border-radius:var(--r);
  padding:14px 16px;display:flex;flex-direction:column;gap:5px}
.trait-na,.trait-na .trait-result,.trait-na .trait-evidence,.trait-na .conf-n\\/a{color:var(--muted)}
.trait-name{font-size:11px;text-transform:uppercase;letter-spacing:.6px;
  color:var(--muted);font-weight:700}
.trait-result{font-size:14px;font-weight:700;line-height:1.4}
.trait-evidence{font-size:11px;color:var(--dim);font-family:var(--mono)}
.trait-detail{font-size:12px;color:var(--muted);line-height:1.6;
  background:var(--bg);border-left:2px solid var(--acc);padding:6px 10px;
  border-radius:4px;margin-top:4px}
.trait-conf{font-size:10px;text-transform:uppercase;letter-spacing:.6px;
  margin-top:4px}
.conf-high{color:var(--grn)}
.conf-moderate{color:var(--acc)}
.conf-low{color:var(--ora)}
.conf-n\\/a{color:var(--dim)}
.conf-error{color:var(--red)}

/* ==== COUNSELING ==== */
.couns-section{margin-bottom:42px;background:linear-gradient(135deg,
  rgba(248,81,73,.05),rgba(210,153,34,.04));border:1px solid rgba(248,81,73,.2);
  border-radius:var(--r);padding:22px 26px}
.couns-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.couns-list{display:flex;flex-direction:column;gap:12px}
.couns-finding{background:var(--bg2);border:1px solid var(--bdr);border-left:3px solid var(--red);
  border-radius:6px;padding:12px 16px}
.couns-trigger{font-size:14px;font-weight:700;margin-bottom:6px;color:var(--red)}
.couns-urgency,.couns-specialist{font-size:12px;color:var(--muted);margin-bottom:3px}
.couns-urgency strong,.couns-specialist strong{color:var(--txt)}
.couns-reason{font-size:12.5px;color:var(--muted);line-height:1.6;margin-top:6px}

/* ==== REFERENCES ==== */
.ref-section{margin-bottom:42px}
.ref-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.ref-tbl{width:100%;border-collapse:collapse;font-size:12px}
.ref-tbl th{background:var(--bg3);font-size:10px;text-transform:uppercase;
  letter-spacing:.4px;padding:8px 12px;text-align:left;color:var(--muted)}
.ref-tbl td{padding:8px 12px;border-bottom:1px solid var(--bdr);vertical-align:top}
.ref-cat-row td{background:var(--bg2);font-size:11px;text-transform:uppercase;
  letter-spacing:.5px;color:var(--muted);padding:8px 12px!important}
.ref-level{display:inline-block;font-size:10px;font-weight:700;padding:2px 7px;
  border-radius:8px;white-space:nowrap}
.lvl-cpic-a{background:rgba(63,185,80,.2);color:var(--grn)}
.lvl-cpic-b{background:rgba(63,185,80,.14);color:var(--grn)}
.lvl-cpic-c{background:rgba(63,185,80,.1);color:var(--grn)}
.lvl-clin{background:rgba(88,166,255,.2);color:var(--acc)}
.lvl-clin-mod{background:rgba(88,166,255,.14);color:var(--acc)}
.lvl-gwas-a{background:rgba(188,140,255,.18);color:var(--pur)}
.lvl-pop{background:rgba(210,153,34,.15);color:var(--ora)}
.lvl-other{background:var(--bg3);color:var(--muted)}
.ref-pmids{font-size:11px;line-height:1.7}
.ref-pmids a{margin-right:6px;font-family:var(--mono)}
.ref-no-pmid{color:var(--dim);font-style:italic}

/* ==== V3 sections ==== */
.nl-v3{background:linear-gradient(135deg,rgba(16,185,129,.18),rgba(59,130,246,.18))!important;
  border-color:rgba(16,185,129,.4)!important;color:var(--txt)!important}

/* ==== IMPUTATION ==== */
.impute-section{margin-bottom:36px;background:var(--bg2);border:1px solid var(--bdr);
  border-left:4px solid #10b981;border-radius:var(--r);padding:20px 24px}
.impute-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.impute-stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));
  gap:12px;margin:14px 0}
.impute-stat{background:var(--bg);border:1px solid var(--bdr);border-radius:6px;
  padding:12px;text-align:center}
.impute-stat-imp{border-color:rgba(16,185,129,.4)}
.impute-n{font-size:24px;font-weight:800;color:#10b981}
.impute-l{font-size:11px;color:var(--muted);text-transform:uppercase;letter-spacing:.5px;margin-top:4px}
.impute-warn{background:rgba(210,153,34,.07);border-left:3px solid var(--ora);
  border-radius:5px;padding:10px 14px;margin-top:10px;font-size:12.5px;color:var(--muted)}

/* ==== EXPANDED PGS (reuses .prs-* classes) ==== */
.epgs-section{margin-bottom:42px}
.epgs-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.epgs-warn{background:rgba(210,153,34,.07);border-left:3px solid var(--ora);
  border-radius:5px;padding:10px 14px;font-size:12.5px;color:var(--muted)}

/* ==== ANCESTRY ==== */
.anc-section{margin-bottom:42px;background:var(--bg2);border:1px solid var(--bdr);
  border-radius:var(--r);padding:20px 24px}
.anc-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:10px}
.anc-caveat{background:rgba(210,153,34,.05);border-left:3px solid var(--ora);
  border-radius:5px;padding:10px 14px;font-size:12px;color:var(--muted);
  margin-bottom:16px;line-height:1.65}
.anc-plot{text-align:center;margin:16px 0}
.anc-plot img{max-width:100%;border-radius:6px;border:1px solid var(--bdr);
  background:#fff}
.anc-bars{display:flex;flex-direction:column;gap:6px;margin-top:10px}
.anc-row{display:grid;grid-template-columns:160px 1fr 60px;gap:10px;align-items:center;
  font-size:13px}
.anc-pop{font-weight:600}
.anc-bar-wrap{height:14px;background:var(--bg3);border-radius:7px;overflow:hidden}
.anc-bar{height:100%;border-radius:7px;transition:width .4s}
.anc-bar-eur{background:#3b82f6}
.anc-bar-afr{background:#10b981}
.anc-bar-eas{background:#f59e0b}
.anc-bar-sas{background:#ef4444}
.anc-bar-amr{background:#a855f7}
.anc-pct{text-align:right;font-family:var(--mono);font-weight:600}
.anc-foot{font-size:11px;color:var(--dim);margin-top:8px;text-align:right}

/* ==== MEDICATIONS ==== */
.med-section{margin-bottom:42px;background:linear-gradient(135deg,
  rgba(16,185,129,.04),rgba(59,130,246,.03));border:1px solid rgba(16,185,129,.25);
  border-radius:var(--r);padding:22px 26px}
.med-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.med-list{display:flex;flex-direction:column;gap:12px}
.med-card{background:var(--bg2);border:1px solid var(--bdr);border-radius:8px;
  padding:14px 18px}
.med-unknown{color:var(--muted);border-style:dashed}
.med-head{display:flex;gap:8px;align-items:baseline;flex-wrap:wrap;margin-bottom:10px;
  padding-bottom:8px;border-bottom:1px solid var(--bdr)}
.med-drug{font-size:16px;font-weight:800;color:#10b981}
.med-generic,.med-note{font-size:12px;color:var(--muted);font-style:italic}
.med-msg{font-size:13px;color:var(--muted);line-height:1.6}
.med-finding{padding:8px 0;border-top:1px solid var(--bdr);font-size:13px}
.med-finding:first-of-type{border-top:none}
.med-finding-line{display:flex;gap:8px;flex-wrap:wrap;align-items:baseline;margin-bottom:4px}
.med-gene{font-weight:700;font-family:var(--mono);font-size:13px}
.med-pheno{display:inline-block;font-size:11px;font-weight:700;padding:2px 9px;
  border-radius:10px}
.med-as{font-size:11px;color:var(--muted);font-family:var(--mono)}
.med-pathway{font-size:11.5px;color:var(--muted);margin-bottom:4px}
.med-rec{font-size:13px;line-height:1.6;color:var(--txt)}
.med-guide{font-size:11px;color:var(--dim);margin-top:4px}
.pheno-na{background:var(--bg3);color:var(--muted)}

/* ==== V4: collapsible category sections ==== */
details.cat-section{margin-bottom:18px;border-radius:var(--r);
  border:1px solid var(--bdr);background:var(--bg2);overflow:hidden}
details.cat-section[open]{padding-bottom:18px}
.cat-summary{padding:14px 22px;cursor:pointer;list-style:none;
  display:flex;align-items:center;justify-content:space-between;gap:12px;
  font-size:18px;font-weight:700;border-bottom:1px solid transparent;
  user-select:none;transition:background .15s}
.cat-summary::-webkit-details-marker{display:none}
.cat-summary:hover{background:var(--bg3)}
details.cat-section[open] .cat-summary{border-bottom-color:var(--bdr)}
.cat-summary::after{content:"▾";font-size:14px;color:var(--muted);
  transition:transform .15s;margin-left:auto}
details.cat-section[open] .cat-summary::after{transform:rotate(180deg)}
.cat-h2-inline{font-size:18px;font-weight:700;letter-spacing:-.3px}
.cat-count{font-size:11px;font-weight:600;color:var(--muted);
  text-transform:uppercase;letter-spacing:.4px}
details.cat-section .tbl-wrap{margin:18px 22px 0}
details.cat-section .ai-section{margin:18px 22px 0}

/* ==== V4: nav-link variant counts ==== */
.nl-count{display:inline-block;background:var(--bg);color:var(--muted);
  font-size:9px;padding:1px 5px;border-radius:8px;margin-left:4px;
  font-weight:700;vertical-align:middle;font-family:var(--mono)}
.nl-v4{background:linear-gradient(135deg,rgba(244,114,182,.18),rgba(168,85,247,.18))!important;
  border-color:rgba(168,85,247,.4)!important;color:var(--txt)!important}

/* ==== V4: Wellness section ==== */
.wellness-section{margin-bottom:42px}
.wellness-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:18px}
details.wellness-cat{margin-bottom:14px;background:var(--bg2);
  border:1px solid var(--bdr);border-radius:var(--r);overflow:hidden}
details.wellness-cat summary{cursor:pointer;list-style:none;
  padding:12px 18px;display:flex;justify-content:space-between;
  align-items:center;font-size:15px;font-weight:700;
  background:linear-gradient(135deg,rgba(244,114,182,.04),rgba(168,85,247,.03));
  user-select:none}
details.wellness-cat summary::-webkit-details-marker{display:none}
details.wellness-cat summary:hover{filter:brightness(1.1)}
.wellness-cat-name{color:var(--pur)}
.wellness-cat-count{font-size:11px;color:var(--muted);font-weight:600;
  text-transform:uppercase;letter-spacing:.5px}
.wellness-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(320px,1fr));
  gap:10px;padding:14px 18px 18px}
.wellness-card{background:var(--bg);border:1px solid var(--bdr);
  border-left:3px solid #a855f7;border-radius:6px;padding:12px 14px}
.wellness-trait{font-size:11px;font-weight:700;color:var(--muted);
  text-transform:uppercase;letter-spacing:.5px;margin-bottom:5px}
.wellness-result{font-size:14px;font-weight:700;line-height:1.4;margin-bottom:6px}
.wellness-action{font-size:12.5px;color:var(--txt);line-height:1.55;
  background:var(--bg2);border-left:2px solid #a855f7;padding:6px 10px;
  border-radius:4px;margin-bottom:6px}
.wellness-action strong{color:var(--pur)}
.wellness-evidence{font-size:10.5px;color:var(--dim);font-family:var(--mono)}

/* ==== V5 PREMIUM — common ==== */
.nl-v5{background:linear-gradient(135deg,rgba(245,158,11,.18),rgba(239,68,68,.18))!important;
  border-color:rgba(239,68,68,.4)!important;color:var(--txt)!important}

/* ==== V5: HLA ==== */
.hla-section{margin-bottom:42px}
.hla-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:12px}
.hla-caveat-block{background:rgba(210,153,34,.07);border-left:3px solid var(--ora);
  padding:10px 14px;border-radius:5px;font-size:12.5px;color:var(--muted);
  margin-bottom:14px;line-height:1.65}
.hla-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(380px,1fr));gap:12px}
.hla-card{background:var(--bg2);border:1px solid var(--bdr);border-radius:8px;padding:14px 18px}
.hla-head{display:flex;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:6px}
.hla-allele{font-weight:800;font-size:15px;color:var(--ora)}
.hla-status{font-size:10px;font-weight:700;padding:2px 8px;border-radius:10px;
  text-transform:uppercase;letter-spacing:.5px}
.hla-pos{background:rgba(239,68,68,.18);color:var(--red)}
.hla-neg{background:rgba(63,185,80,.18);color:var(--grn)}
.hla-na{background:var(--bg3);color:var(--muted)}
.hla-conf{font-size:10px;color:var(--muted);font-family:var(--mono)}
.hla-freq{font-size:11px;color:var(--muted);margin-bottom:6px}
.hla-tags{display:flex;gap:5px;flex-wrap:wrap;margin-bottom:8px}
.hla-tag{font-size:10px;background:var(--bg3);padding:2px 7px;border-radius:6px}
.hla-clinical{background:var(--bg);border-left:3px solid #f59e0b;padding:8px 12px;
  border-radius:4px;margin-bottom:6px}
.hla-clinical-label{font-size:10px;font-weight:700;color:var(--ora);text-transform:uppercase;
  letter-spacing:.4px;margin-bottom:3px}
.hla-clinical-text{font-size:12.5px;line-height:1.55;color:var(--txt)}
.hla-caveat{font-size:11px;color:var(--ora);margin-top:6px;font-style:italic}
.hla-transplant,.hla-infection{margin-top:14px;font-size:13px;color:var(--muted);
  background:var(--bg2);border:1px solid var(--bdr);border-radius:6px;padding:10px 14px}
.hla-transplant summary,.hla-infection summary{cursor:pointer;font-weight:600}
.hla-transplant p,.hla-infection p,.hla-infection ul{padding:8px 0 0;line-height:1.7}
.hla-infection li{margin-bottom:4px}

/* ==== V5: ROH ==== */
.roh-section{margin-bottom:42px}
.roh-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.roh-stats{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));
  gap:10px;margin-bottom:14px}
.roh-stat{background:var(--bg2);border:1px solid var(--bdr);border-radius:6px;padding:12px;
  text-align:center}
.roh-n{font-size:22px;font-weight:800;color:var(--ora)}
.roh-l{font-size:10.5px;color:var(--muted);text-transform:uppercase;letter-spacing:.4px;
  margin-top:4px}
.roh-context{background:rgba(245,158,11,.06);border-left:3px solid #f59e0b;
  padding:12px 16px;border-radius:5px;font-size:13.5px;line-height:1.7;margin-bottom:14px}
.roh-ideogram{background:#fafafa;border:1px solid var(--bdr);border-radius:8px;
  padding:14px;margin-bottom:14px;overflow:auto}
@media screen and (prefers-color-scheme:dark){.roh-ideogram{background:#0d1117}}
.roh-table summary{cursor:pointer;font-weight:600;padding:10px;background:var(--bg2);
  border:1px solid var(--bdr);border-radius:6px}
tr.roh-long td{background:rgba(248,81,73,.08)}
tr.roh-med td{background:rgba(210,153,34,.05)}

/* ==== V5: Local Ancestry ==== */
.la-section{margin-bottom:42px}
.la-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:10px}
.la-caveat-block{font-size:12px;color:var(--muted);font-style:italic;line-height:1.6;
  margin-bottom:12px;background:var(--bg3);padding:10px 14px;border-radius:5px}
.la-summary{display:flex;gap:12px;flex-wrap:wrap;margin-bottom:14px;font-size:13px}
.la-call{padding:6px 10px;background:var(--bg2);border:1px solid var(--bdr);border-radius:6px}
.la-sp{display:inline-block;font-weight:700;padding:1px 7px;border-radius:8px;font-size:11px;color:#fff}
.la-sp-eur{background:#2563eb}
.la-sp-afr{background:#b45309}
.la-sp-eas{background:#047857}
.la-sp-sas{background:#7c3aed}
.la-sp-amr{background:#dc2626}
.la-sp-unk{background:#64748b}
.la-paint{background:#fafafa;border:1px solid var(--bdr);border-radius:8px;padding:14px;
  margin-bottom:12px;overflow:auto}
@media screen and (prefers-color-scheme:dark){.la-paint{background:#0d1117}}
.la-deviant{margin-top:8px;background:var(--bg2);border:1px solid var(--bdr);
  border-radius:6px;padding:10px 14px}
.la-deviant summary{cursor:pointer;font-weight:600;font-size:13px}
.la-deviant ul{padding:8px 0 0 18px;font-size:12.5px;line-height:1.6}
.la-deviant li{margin-bottom:4px}

/* ==== V5: PheWAS ==== */
.phewas-section{margin-bottom:42px}
.phewas-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:12px}
.phewas-headline{background:rgba(245,158,11,.06);border-left:3px solid #f59e0b;
  padding:12px 16px;border-radius:5px;font-size:13px;margin-bottom:14px}
.phewas-headline ul{padding-left:22px;margin-top:6px}
.phewas-headline li{margin-bottom:4px}
details.phewas-cat{margin-bottom:10px;background:var(--bg2);border:1px solid var(--bdr);
  border-radius:6px}
.ph-detail{margin-top:6px}
.ph-detail>summary{cursor:pointer;font-size:11px;font-weight:600;color:var(--acc)}
.ph-ref,.ph-z{font-size:11px;color:var(--muted);margin:4px 0}
.ph-ref em,.ph-z em{color:var(--txt);font-style:normal;font-weight:600}
.ph-detail table{margin-top:6px;font-size:11px}
.ph-missing{font-size:11px;color:var(--ora);margin-top:6px;line-height:1.5}
details.phewas-cat summary{cursor:pointer;list-style:none;padding:11px 16px;
  display:flex;justify-content:space-between;font-weight:700}
details.phewas-cat summary::-webkit-details-marker{display:none}
.phewas-cat-name{color:var(--ora)}
.phewas-cat-count{font-size:11px;color:var(--muted);font-weight:600}

/* ==== V5: MR ==== */
.mr-section{margin-bottom:42px}
.mr-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:8px}
.mr-caveat-block{font-size:12px;color:var(--muted);font-style:italic;line-height:1.6;
  margin-bottom:14px;background:rgba(210,153,34,.06);padding:10px 14px;
  border-left:3px solid var(--ora);border-radius:5px}
.mr-list{display:flex;flex-direction:column;gap:12px}
.mr-finding{background:var(--bg2);border:1px solid var(--bdr);border-left:4px solid #ef4444;
  border-radius:6px;padding:12px 16px}
.mr-head{display:flex;align-items:center;gap:8px;flex-wrap:wrap;margin-bottom:6px}
.mr-exposure{font-weight:700;font-size:14px}
.mr-arrow{color:var(--muted)}
.mr-outcome{font-weight:700;font-size:14px;color:var(--red)}
.mr-stats{display:flex;gap:14px;font-size:12px;color:var(--muted);
  margin-bottom:6px;flex-wrap:wrap}
.mr-stats strong{color:var(--txt)}
.mr-rr{display:inline-block;padding:1px 8px;border-radius:8px;font-weight:700;font-size:11px}
.mr-coverage{font-family:var(--mono);font-size:11px}
.mr-explain{font-size:12.5px;line-height:1.65;color:var(--txt);margin-top:4px}
.mr-ref{font-size:10.5px;color:var(--dim);margin-top:6px}

/* ==== V5: Genetic Age ==== */
.ga-section{margin-bottom:42px;background:linear-gradient(135deg,
  rgba(245,158,11,.08),rgba(239,68,68,.05));border:1px solid rgba(245,158,11,.35);
  border-radius:8px;padding:22px 26px}
.ga-headline{display:flex;align-items:center;gap:18px;margin-bottom:14px;break-inside:avoid}
.ga-headline-pct{font-size:60px;font-weight:800;color:var(--ora);line-height:1;
  letter-spacing:-1.5px;font-family:var(--mono)}
.ga-pct-th{font-size:24px;color:var(--muted);font-weight:600}
.ga-headline-meta{font-size:13px;line-height:1.55}
.ga-years{font-size:18px;font-weight:700;color:var(--acc);margin-top:4px}
.ga-narr{font-size:14px;line-height:1.75;margin-bottom:14px}
.ga-subs{display:flex;gap:10px;margin-bottom:12px;flex-wrap:wrap}
.ga-sub{flex:1;min-width:160px;background:var(--bg2);border:1px solid var(--bdr);
  border-radius:5px;padding:10px}
.ga-sub-name{font-size:11px;color:var(--muted);text-transform:uppercase;letter-spacing:.4px}
.ga-sub-val{font-size:18px;font-weight:700;color:var(--ora);margin-top:3px}
.ga-disc{font-size:11px;color:var(--muted);font-style:italic;line-height:1.65}

/* ==== V5: PGx Simulation ==== */
.sim-section{margin-bottom:42px}
.sim-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:14px}
.sim-list{display:flex;flex-direction:column;gap:12px}
.sim-drug{background:var(--bg2);border:1px solid var(--bdr);border-radius:8px;
  padding:14px 18px}
.sim-head{display:flex;justify-content:space-between;align-items:center;
  margin-bottom:10px;flex-wrap:wrap;gap:8px}
.sim-name{font-size:16px;font-weight:800;color:var(--red)}
.sim-gene-pill{font-size:10px;background:var(--bg3);padding:3px 9px;border-radius:10px;
  color:var(--muted);font-family:var(--mono)}
.sim-metrics{display:grid;grid-template-columns:repeat(3,1fr);gap:10px;margin-bottom:10px}
.sim-metric{background:var(--bg);border:1px solid var(--bdr);border-radius:5px;
  padding:10px;text-align:center}
.sim-metric-name{font-size:10px;color:var(--muted);text-transform:uppercase;
  letter-spacing:.4px;margin-bottom:4px}
.sim-metric-val{font-size:20px;font-weight:800;font-family:var(--mono)}
.sim-genes{margin-bottom:10px;font-size:12.5px;line-height:1.7}
.sim-gene-line{margin-bottom:4px}
.sim-gene-metrics{font-size:11px;color:var(--muted);font-variant-numeric:tabular-nums}
.sim-ddi summary{cursor:pointer;font-size:12px;color:var(--muted);font-weight:600}
.sim-ddi ul{padding:8px 0 0 20px;font-size:12px;color:var(--muted)}
.sim-ddi li{margin-bottom:4px;line-height:1.55}

/* ==== V5: Reproductive ==== */
.rep-section{margin-bottom:42px}
.rep-intro{font-size:13px;color:var(--muted);line-height:1.7;margin-bottom:10px}
.rep-roh-context{background:rgba(245,158,11,.08);border-left:3px solid #f59e0b;
  padding:10px 14px;border-radius:5px;font-size:13px;margin-bottom:14px;line-height:1.65}
.rep-list{display:flex;flex-direction:column;gap:12px}
.rep-scenario{background:var(--bg2);border:1px solid var(--bdr);
  border-left:4px solid #f472b6;border-radius:8px;padding:12px 16px}
.rep-head{display:flex;gap:8px;align-items:baseline;flex-wrap:wrap;margin-bottom:4px}
.rep-gene{font-weight:800;font-size:14px;color:var(--pink)}
.rep-variant{font-size:12px;color:var(--muted)}
.rep-inh{font-size:10px;text-transform:uppercase;letter-spacing:.4px;color:var(--muted);
  background:var(--bg3);padding:2px 7px;border-radius:8px}
.rep-disease{font-size:13.5px;font-weight:600;margin-bottom:8px}
.rep-pop-tbl{margin-bottom:8px}
.rep-dom,.rep-x{font-size:12.5px;color:var(--muted);font-style:italic;
  background:var(--bg3);padding:8px 12px;border-radius:4px;margin-bottom:6px}
.rep-advice,.rep-outlook{font-size:12.5px;color:var(--txt);line-height:1.6;margin-top:4px}
.rep-advice strong,.rep-outlook strong{color:var(--pink)}
/* ==== Health Economics ==== */
.econ-section{margin:30px 0}
.econ-intro{font-size:13px;color:var(--muted);line-height:1.6;margin-bottom:14px;max-width:760px}
.econ-tbl{width:100%;border-collapse:collapse;font-size:12.5px}
.econ-tbl th{text-align:left;padding:8px 10px;background:var(--bg3);color:var(--muted);
  font-size:11px;text-transform:uppercase;letter-spacing:.5px;border-bottom:1px solid var(--bdr)}
.econ-tbl td{padding:9px 10px;border-bottom:1px solid var(--bdr);vertical-align:top}
.econ-benefit{font-size:11.5px;color:var(--muted);margin-top:3px;line-height:1.5}
.econ-sub{font-size:10.5px;color:var(--muted);text-transform:uppercase;letter-spacing:.4px}
.econ-roi{color:var(--grn);font-size:14px;white-space:nowrap}
.econ-headline{background:var(--bg2);border:1px solid var(--bdr);border-left:3px solid var(--grn);
  border-radius:var(--r);padding:14px 18px;margin-bottom:16px}
.econ-headline h3{font-size:13px;text-transform:uppercase;letter-spacing:.6px;
  color:var(--muted);margin-bottom:8px}
.econ-headline-list{margin:0;padding-left:18px;font-size:13px;line-height:1.7}
.econ-conf{font-size:10px;text-transform:uppercase;letter-spacing:.4px;padding:2px 7px;
  border-radius:8px;background:var(--bg3);color:var(--muted)}
.econ-conf-high{background:rgba(63,185,80,.18);color:var(--grn)}
.econ-conf-moderate{background:rgba(210,153,34,.18);color:var(--ora)}
.econ-conf-low{background:var(--bg3);color:var(--dim)}
/* Result-level qualification. Color tracks defensibility, so the semantic
   distinction is visible at a glance and not only in the JSON. Deliberately
   not the same palette as econ-conf-*: those describe ROI strength, these
   describe how much the number is worth believing. */
.econ-qual-zero{border-left:4px solid var(--ora);background:rgba(210,153,34,.10);padding:10px 14px;margin:10px 0;border-radius:4px}
.econ-qual-evidence_qualified{background:rgba(63,185,80,.18);color:var(--grn)}
.econ-qual-partially_supported{background:rgba(210,153,34,.18);color:var(--ora)}
.econ-qual-assumption_driven{background:rgba(210,153,34,.10);color:var(--ora)}
.econ-qual-synthetic{background:rgba(139,148,158,.18);color:var(--dim);
  border:1px dashed var(--dim)}
.econ-qual-unverified_implementation{background:rgba(248,81,73,.10);color:var(--red)}
.econ-qual-legacy_unqualified{background:var(--bg3);color:var(--dim)}
.econ-qual-unresolved{background:var(--bg3);color:var(--dim);
  border:1px solid rgba(139,148,158,.35)}
.econ-qual-refused{background:rgba(248,81,73,.18);color:var(--red)}
.econ-qual-unstated{background:rgba(248,81,73,.18);color:var(--red);
  border:1px solid var(--red)}
.econ-panel{margin-top:20px;background:var(--bg2);border:1px solid var(--bdr);
  border-radius:var(--r);padding:16px 18px}
.econ-panel h3{font-size:14px;margin-bottom:12px;display:flex;align-items:center;gap:10px}
.econ-pop{font-size:11px;font-weight:500;color:var(--muted);background:var(--bg3);
  padding:2px 9px;border-radius:8px}
.econ-cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(140px,1fr));gap:10px}
.econ-card{background:var(--bg3);border-radius:6px;padding:12px;text-align:center}
.econ-card-v{font-size:18px;font-weight:700;color:var(--acc2)}
.econ-card-l{font-size:11px;color:var(--muted);margin-top:4px}
.econ-model{font-size:12px;color:var(--muted);line-height:1.6;margin-top:12px}
.econ-disclaimer{font-size:11.5px;color:var(--dim);line-height:1.6;margin-top:16px;
  font-style:italic;border-top:1px solid var(--bdr);padding-top:12px}"""
