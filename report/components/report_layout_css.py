# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The main report's page layout (C9, 2026-11-23): a one-line sticky header, the contents column, the five parts.

Layer: L3 presentation. `report/assemble.py` puts it in its own `<style data-section-only="report-layout">` block after
`REPORT_CSS`, so a page built from the main report's sections (the consolidated economics page, `pipeline/common.py`)
leaves it out and keeps its own layout: that is why the header rules here may restyle `REPORT_CSS`'s `.hdr`. The rest name
markup only the main report writes (`.rc-*`, `.part*`, `.hdr-line`, `.hdr-sub`). The colors are `REPORT_CSS`'s own
variables, so light and dark mode follow it.

THE CONTENTS COLUMN. On a window at least 1480 px wide (a 14-inch MacBook's default is 1512) the contents sit in the
margin left of the 1,120 px text column, fixed below the header and scrolling on their own; narrower, they stay where the
chip list was, above the summary, as one row of links per part. No script: the column does not track where you are.
"""

from core.evidence_hierarchy import EVIDENCE_SCALE_CSS

#: The light theme's tokens (the values `REPORT_CSS` gives a light page), for a block or a page whose own colors are fixed light-theme values
#: and so must be drawn light whatever the browser's scheme: the light cards below, and the consolidated economics page (`pipeline/common.py`).
LIGHT_TOKENS = ("--bg:#ffffff;--bg2:#f6f8fa;--bg3:#eaeef2;--bg4:#d0d7de;--bdr:#d0d7de;--txt:#1f2328;--muted:#57606a;--dim:#636b74;"
                "--acc:#085ec4;--acc2:#0550ae;--grn:#177232;--ora:#835800;--red:#ba1f29;--yel:#835800;--pur:#7548c9;--blu:#0550ae;--pink:#be185d;")

LAYOUT_CSS = EVIDENCE_SCALE_CSS + """/* ==== C9 LAYOUT: header, contents column, parts ==== */
.hdr{padding:9px 24px}
.hdr-inner{flex-wrap:nowrap}
.hdr-line{display:flex;align-items:baseline;gap:14px;min-width:0}
.hdr-title{font-size:17px;white-space:nowrap}
.hdr-when{font-size:12px;color:var(--muted);white-space:nowrap}
.hdr-sub{font-size:12px;color:var(--muted);margin:14px 0 0}
.hdr-sub .hdr-build{font-size:.92em;color:var(--dim);margin-top:2px;
  font-family:ui-monospace,SFMono-Regular,Menlo,monospace}

.rc-nav{background:var(--bg2);border:1px solid var(--bdr);border-radius:var(--r);padding:14px 16px;margin:0 0 28px}
.rc-nav h3,.rc-nav h2{font-size:11px;text-transform:uppercase;letter-spacing:.8px;color:var(--muted);margin-bottom:8px;padding-bottom:0;border-bottom:0}
.rc-nav .toc-links{display:block}
.rc-part{display:flex;flex-wrap:wrap;align-items:baseline;gap:4px 12px;padding:6px 0;border-top:1px solid var(--bdr)}
.rc-part:first-of-type{border-top:0}
.rc-part-title{font-size:12px;font-weight:700;color:var(--txt);min-width:150px}
.rc-group{font-size:11px;color:var(--muted)}
.rc-nav .nl{background:none!important;border:0;border-radius:0;padding:0;font-size:12.5px;color:var(--acc)}
.rc-nav .nl:hover{background:none!important;text-decoration:underline}
.rc-nav .nl-count{display:none}
@media screen and (min-width:1480px){
  .rc-nav{position:fixed;top:58px;left:max(8px,calc(50% - 744px));width:168px;max-height:calc(100vh - 70px);
    overflow-y:auto;margin:0;padding:10px 12px;z-index:50;background:transparent;border:0;border-radius:0}
  .rc-part{display:block;padding:8px 0 6px}
  .rc-part-title{display:block;min-width:0;margin-bottom:3px}
  .rc-group{display:block;margin:5px 0 1px;text-transform:uppercase;letter-spacing:.5px;font-size:10px}
  .rc-nav .nl{display:block;line-height:1.35;padding:2px 0 2px 8px;border-left:2px solid transparent;color:var(--muted)}
  .rc-nav .nl:hover{color:var(--txt);border-left-color:var(--acc);text-decoration:none}
  /* the section on screen (F2 (d): set by the page's screen-only script; without it, nothing is marked) */
  .rc-nav a[aria-current]{color:var(--txt);font-weight:650;border-left-color:var(--acc)}
}

.dt-tiles{margin:0 0 18px}
.dt-tile{display:block;color:var(--txt);transition:border-color .15s}
.dt-tile:hover{border-color:var(--acc);text-decoration:none;color:var(--txt)}
.dt-l{font-size:13px;color:var(--muted);margin-top:4px;line-height:1.35}
.qc-counts h2{font-size:17px}

.part-head{margin:64px 0 26px;padding:18px 0 10px;border-top:3px solid var(--acc)}
.part:first-of-type .part-head{margin-top:8px}
.part-n{display:block;font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:1px;color:var(--acc)}
.part-title{display:block;font-size:26px;font-weight:800;letter-spacing:-.4px;color:var(--txt)}
.part-note{display:block;font-size:13px;color:var(--muted);margin-top:2px}

/* the pharmacogenomics section's lead (report/pages/pgx.py, build_drug_gene_grid_html) and its folds */
.pgx-ataglance{margin:14px 0 18px}
.pgx-ataglance h3{font-size:16px;margin-bottom:4px}
.ag-intro{font-size:13px;color:var(--muted);margin-bottom:8px;line-height:1.5}
.ag-key{padding:0 6px;border-radius:4px;white-space:nowrap}
.ag-tbl{border-collapse:collapse;font-size:12.5px;width:100%}
.ag-tbl th,.ag-tbl td{border:1px solid var(--bdr);padding:3px 6px;text-align:center;white-space:nowrap}
.ag-tbl thead th{background:var(--bg3);font-size:11.5px}
.ag-tbl tbody th{text-align:left;font-weight:500;white-space:normal;min-width:180px}
.ag-change{background:rgba(210,153,34,.28);font-weight:700}
.ag-none{background:rgba(63,185,80,.16)}
.ag-unread{background:var(--bg3);color:var(--muted)}
/* the key's own swatches carry the text color, not the intro's muted gray, which fell to 3.8:1 on the amber swatch in dark mode (E8b) */
.ag-key{color:var(--txt)}
/* a grid cell's state color sits on its swatch; the inherited muted gray fell to 3.8:1 on the amber cell in dark mode */
.ag-change,.ag-none{color:var(--txt)}
.pgx-fold{margin:12px 0;border:1px solid var(--bdr);border-radius:var(--r);padding:8px 12px}
.pgx-fold>summary{cursor:pointer;font-weight:600;font-size:14px}
.la-fold{margin:12px 0;border:1px solid var(--bdr);border-radius:var(--r);padding:8px 12px}
.la-fold>summary{cursor:pointer;font-size:14px}

/* LIGHT CARDS IN DARK MODE (C9, a defect the owner's ideas of 2026-10-31 list: "the dark-mode value cards"). These
   sections draw their text in fixed light-theme colors, inline, on no background of their own, so on the dark page it
   was navy on near-black: the value cards measured a contrast of 1.4, and 1,676 text elements in these seven fell below
   3 (2026-11-23, the synthetic report at 1512x982). In dark mode each is drawn as a light card, with the light palette
   inside it, so both its fixed colors and its theme colors read; in light mode nothing changes. `LIGHT_CARD_SECTIONS`
   in this module lists them. */
@media not all and (prefers-color-scheme:light){
  #model-audit-appendix,#canonical-economics,#modeled-total,#hypothetical-values,#economic-categories,
  #runs-of-homozygosity,#life-stage-playbook,#ancient-dna,#neurochemistry,#environmental-optimization,#ancestral-story,
  #family-planning,#immunogenetics,#polygenic-traits,#deep-ancestry,#health-economics,#other-modeled-values,#holistic-synthesis{
    --bg:#ffffff;--bg2:#f6f8fa;--bg3:#eaeef2;--bg4:#d0d7de;--bdr:#d0d7de;--txt:#1f2328;--muted:#57606a;--dim:#636b74;
    --acc:#085ec4;--acc2:#0550ae;--grn:#177232;--ora:#835800;--red:#ba1f29;--yel:#835800;--pur:#7548c9;--blu:#0550ae;--pink:#be185d;
    background:var(--bg);color:var(--txt);border-radius:var(--r);padding:18px 22px;color-scheme:light}
  /* the fixed pale grays of secondary text, a step darker on a light card (P1-2; see the same rule in the report stylesheet) */
  :is(#model-audit-appendix,#canonical-economics,#modeled-total,#hypothetical-values,#economic-categories,#runs-of-homozygosity,
      #life-stage-playbook,#ancient-dna,#neurochemistry,#environmental-optimization,#ancestral-story,#family-planning,#immunogenetics,
      #polygenic-traits,#deep-ancestry,#health-economics,#other-modeled-values,#holistic-synthesis)
    :is([style^="color:#8a94a3" i],[style*=";color:#8a94a3" i],[style*="; color:#8a94a3" i],[style^="color:#9aa4b0" i],
        [style*=";color:#9aa4b0" i],[style*="; color:#9aa4b0" i]){color:#66707c!important}
}

/* ==== F1 RESULTS DESIGN (Lane F, 2026-11-27): the first screen, one heading scale, the evidence scale, finding rows ====
   Presentation only: no rule hides or adds text (the colon of a finding row is hidden to the eye only, as a screen reader and copied
   text keep it). Colors are the theme's tokens, so light, dark and print follow `REPORT_CSS`. */
/* the disclaimer's two paragraphs (one blank line apart, as the <br><br> that joined them drew) */
.disc-p + .disc-p{margin-top:1em}
/* a heading a contents link lands on clears the sticky header (E-451: all 76 links landed under it) */
main [id]{scroll-margin-top:64px}
@media screen{
  .hdr{padding:10px 24px}
  .hdr-sub{display:flex;flex-wrap:wrap;align-items:baseline;gap:4px 18px;margin-top:12px}
  .hdr-sub .hdr-build{margin-top:0}
  .hdr-mode{flex-basis:100%;margin-top:6px}
  .disc{margin:16px 0 8px;padding:12px 18px;font-size:12.5px;line-height:1.55}
  .part-head{margin:56px 0 18px}
  #part-summary > .part-head{margin-top:20px;padding-top:12px}
  #part-summary .part-title{font-size:22px}
  .dt-tiles{grid-template-columns:repeat(4,1fr);gap:10px;margin:0 0 14px}
  .dt-tile{display:flex;align-items:center;gap:12px;text-align:left;padding:10px 14px}
  .dt-tile .stat-n{font-size:26px;line-height:1.1;min-width:2.2ch}
  .dt-tile .stat-n{flex:0 0 auto}
  .dt-tile .dt-l{flex:1 1 0;min-width:0}
  .dt-l{margin-top:0;font-size:12.5px;line-height:1.3}
}
/* the fourth tile's second line: the analytical coverage beside the file's grade (F2 (a)) */
.dt-sub{display:block;margin-top:3px;font-size:11.5px;line-height:1.35;color:var(--muted)}
@media screen and (min-width:1100px){
  .disc{display:grid;grid-template-columns:1.35fr 1fr;gap:0 32px}
  .disc-p + .disc-p{margin-top:0}
}
@media screen and (max-width:700px){
  .dt-tiles{grid-template-columns:repeat(2,1fr)}
}
/* one heading scale (the sections drew their h2 at seven sizes, 17 to 21 px) */
main section h2:not(.toc h2){font-size:22px;letter-spacing:-.3px;line-height:1.3}
/* readable prose: about 80 characters a line; tables and cards keep the full column */
main section > p,main section > ol,.kf-intro,.kf-list{max-width:80ch}

.cov-legend .evi{margin:2px!important}

/* the key findings: one row per kind of finding */
.kf-list{list-style:none;padding:0}
.kf-list li{padding:10px 0;border-top:1px solid var(--bdr)}
.kf-list li:first-child{border-top:0}
.kf-list li > strong:first-child{display:block;margin-bottom:2px}
/* a curated row whose rsID is not the variant it names (R8-05): the flag sits under the row's summary, in the caution color */
.id-note{display:block;margin-top:6px;font-size:12.5px;line-height:1.45;color:var(--ora);font-weight:600}
/* a row that was not assessed (E-181): the reason under its summary, and a Risk Alleles cell that is not the green of a measured zero */
.unres-note{display:block;margin-top:6px;font-size:12.5px;line-height:1.45;color:var(--ora)}
.risk-unassessed{color:var(--ora);font-size:12px;font-weight:600;white-space:nowrap}
/* a row whose strand is not confirmed: an expected count, its readings and its frequency source, marked as an estimate */
.risk-est{color:var(--ora);font-size:12px;font-weight:600;white-space:nowrap;font-style:italic}
.est-note{display:block;margin-top:6px;font-size:12.5px;line-height:1.45;color:var(--ora)}
.est-note .est-cite{display:block;font-size:11px;color:var(--muted);margin-top:2px}
/* a value's provenance label (the owner's four labels), beside the value */
/* a genotype tier 1 inferred, not read (HV-19) */
.gt-inferred{display:block;font-size:10.5px;color:var(--muted);white-space:normal;margin-top:2px}
.prov-tag{display:block;margin-top:2px;font-size:10.5px;font-weight:600;color:var(--muted);letter-spacing:.2px}
/* what this report read (B8): two columns; a checksum or a long source may break anywhere, so it prints inside the page */
.prov-tbl{width:100%;border-collapse:collapse;font-size:12.5px}
.prov-tbl th,.prov-tbl td{padding:6px 10px;border-bottom:1px solid var(--bdr);text-align:left;vertical-align:top}
.prov-tbl thead th{background:var(--bg3);font-size:11px;text-transform:uppercase;letter-spacing:.5px;color:var(--muted)}
.prov-tbl tbody th{font-weight:600;width:34%}
.prov-tbl td{overflow-wrap:anywhere}
/* code inside the recommendations' fixed light boxes (E8b): a background that suits both a light box and the dark page, and the
   box's own text color, so it no longer sits dark-on-dark in dark mode */
.rec-section code{background:rgba(127,127,127,.16);color:inherit}
/* the companion pages under the key findings (F2): plain text color, so it prints as readably as the paragraph above it */
.kf-also{margin-top:8px;font-size:13px;color:var(--txt)}

/* the recommendations as finding rows on a screen: gene and grade on the left, the advice on the right */
@media screen{
  .rec-list{list-style:none;padding:0;margin-top:8px;border:1px solid var(--bdr);border-radius:var(--r)}
  .rec-list > li{display:grid;grid-template-columns:minmax(220px,300px) 1fr;gap:4px 20px;padding:11px 16px;
    border-top:1px solid var(--bdr);margin:0}
  .rec-list > li:first-child{border-top:0}
  .rec-list > li:nth-child(even){background:var(--bg2)}
  .rec-head{display:flex;flex-direction:column;align-items:flex-start;gap:4px}
  .rec-head .evi{margin:0!important}
  .rec-body{line-height:1.6;max-width:80ch}
  .rec-colon{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%);white-space:nowrap}
}
@media screen and (max-width:700px){
  .rec-list > li{grid-template-columns:1fr}
}

@media print{
  .rc-nav{display:none}
  /* The folds are for the screen: the PDF is the report's standalone record, and printed the gene cards, the drug-database
     list and the painting before they were folded (a closed <details> prints only its summary). So a fold prints open. */
  .pgx-fold::details-content,.la-fold::details-content{content-visibility:visible;display:block}
  /* folds that hold computed values (the hidden-values work, HV-06 to HV-56; the owner's rule of 2026-11-29: every calculated value is visible):
     the PDF prints them open, the screen keeps the click */
  .print-open::details-content,.pk-lowtail::details-content,.td-fold::details-content,.prs-variants::details-content,
  .ph-detail::details-content{content-visibility:visible;display:block}
  /* the part's label, its title and its note are one heading: a page may not end between them (the summary printed "PART 6" at the foot of a page and its title on the next, E-329) */
  .part-head{margin-top:18pt;break-after:avoid;break-inside:avoid}
}
"""

#: The PharmCAT second-opinion table (report/pages/pharmcat.py), appended to the layout rules.
PHARMCAT_CSS = """/* PharmCAT second opinion (report/pages/pharmcat.py): each flag sits on its swatch in the text color, for contrast in both schemes */
.pcat{margin:18px 0 8px}
.pcat h3{font-size:16px;margin-bottom:4px}
.pcat-intro,.pcat-src{font-size:13px;color:var(--txt);line-height:1.5;margin:4px 0}
.pcat-src{font-size:12px}
.pcat-counts{font-size:13px;font-weight:600;margin:6px 0}
.pcat-scroll{overflow-x:auto}
.pcat-tbl{border-collapse:collapse;font-size:12.5px;width:100%}
.pcat-tbl th,.pcat-tbl td{border:1px solid var(--bdr);padding:4px 6px;text-align:left;vertical-align:top}
.pcat-tbl thead th{background:var(--bg3);font-size:11.5px}
.pcat-flag{font-weight:700;white-space:nowrap;color:var(--txt);padding:0 6px;border-radius:4px}
.pcat-agrees{background:rgba(63,185,80,.16)}
.pcat-disagrees{background:rgba(210,153,34,.28)}
.pcat-not_compared{background:var(--bg3)}
.pcat-why,.pcat-note{display:block;font-size:11.5px;color:var(--txt);margin-top:2px}
"""
LAYOUT_CSS += PHARMCAT_CSS

#: The sections drawn as light cards in dark mode (see the rule in `LAYOUT_CSS`), by id.
LIGHT_CARD_SECTIONS = ("model-audit-appendix", "canonical-economics", "modeled-total", "hypothetical-values",
                       "economic-categories", "runs-of-homozygosity", "life-stage-playbook", "ancient-dna", "neurochemistry",
                       "environmental-optimization", "ancestral-story", "family-planning", "immunogenetics", "polygenic-traits",
                       "deep-ancestry", "health-economics", "other-modeled-values", "holistic-synthesis")

__all__ = ["LAYOUT_CSS", "LIGHT_CARD_SECTIONS"]
