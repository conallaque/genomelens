# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A plain-language "start here" page for the person a DNA report is about (D12, 2026-11-23).

Layer: a page generator that sits beside the pipeline, not in it. It reads a finished run folder (`tier1_results.json`, and
`report.html` only to find which sections the report has) and writes one self-contained HTML file. It runs no analysis,
adds no finding and states no number the report does not already hold; every figure on the page is a count of a list the
report shows. A ranked variant counts as a finding here only where the report counts it, where the person carries the risk
allele (`report.dosage.carries_risk_copies`, the rule behind the report's tile and its Key findings list; E-450). The wiring into a run (a stage that calls `write_page`, a link from the run index and the local web page) is a
patch outside this lane; see Lane D's notes.

WRITING. The page carries a person's results, so it is written through the emission boundary (`emit_text`, writer
`report.start_here`), like every other page. Inside a run the boundary is already established and `write_page` uses it. Called
alone (the command below), `write_page` establishes it with the run folder as the private root; a destination outside that
folder is allowed only because `--out` named it, and is recorded as an operator-attested export.

    python -m report.start_here RUN_FOLDER [--out FILE]

WHO IT IS FOR. A reader with no genetics background who has just opened the report and does not know where to begin. The
page says, in this order: what the report is and is not; the four numbers worth knowing; four steps to take first, each
saying when to talk to a clinician; the words the report uses; where each part of the report is; what it cannot tell you.

READING LEVEL. The text is held to `report.reading_level.TARGETS` (Flesch-Kincaid grade 8 or lower, reading ease 60 or
higher, an average sentence of 16 words or fewer, none over 28) by a test that renders the page for every branch of its
own wording (each file grade, no findings and many, no medicine genes and several). A reading-level score does not know
which words are hard for this reader; the words the page has to use (gene, variant, genotype) are defined in the glossary
on the page itself.

WHAT IT WILL NOT DO. It does not rank findings, say what one means, or tell the reader what to take or stop; it tells the
reader to ask a clinician, which is what the report's own disclaimers already say. A count that is zero is said to be zero,
and a part of the report the run does not have is left out of the page rather than linked.

LAYOUT. One column of text lines at most 44 em wide (about 80 characters), a wider band for the four numbers, light and dark
themes, a print style, no script and nothing loaded from the web. It was checked at 1512 by 982 (a laptop), and at narrower
widths down to a phone.
"""
from __future__ import annotations

import argparse
import html
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

from core.artifact_emission import ArtifactKind, EmissionDenied, emit_text, establish, establishment
from report.dosage import carries_risk_copies

PAGE_NAME = "start_here.html"
#: how many gene names the second step names before it says "and N more": a long list is no easier to act on than the report's
GENES_SHOWN = 6
REPORT_NAME = "report.html"

#: the report's own file-grade labels (core/qc.py) in plain words, each saying only what the report's note for it says
GRADE_WORDS = {
    "Excellent": "The file is of high quality. The grade is about the file only, not about each result.",
    "Good": "The file is good, and some key places in it were not covered.",
    "Fair": "The file is middling. Some risk scores and medicine results will be incomplete.",
    "Limited": "The file has little in it. Many results could not be read, so take care with every one.",
}
_UNKNOWN_GRADE = "The report did not grade the file."

#: (section id in report.html, the words a reader would look for, one plain line). Linked only when the id is present.
WHERE = (
    ("key-findings", "Key findings at a glance", "The findings the report ranks as most important."),
    ("quality-control", "Data quality", "How much of your file could be read."),
    ("pharmacogenomics", "Medicines and your genes", "How your genes may change the way you handle some medicines."),
    ("counseling-triggers", "Reasons to see a specialist", "Who to see, and how soon, for the findings that call for it."),
    ("carrier-status", "Carrier status", "Changes you may carry that matter mostly for family planning."),
    ("polygenic-risk-scores", "Risk scores", "Scores that add up many small DNA differences."),
    ("ancestry", "Ancestry", "Where your DNA patterns are most common. For interest."),
    ("canonical-economics", "Cost estimates", "Model estimates of what findings may be worth. For planning, not for tests."),
    ("methodology", "How the report was made", "The methods behind every part."),
    ("references", "Sources", "The papers and guidelines the report relies on."),
)

#: the words the report uses, in the plain words this page uses for them
GLOSSARY = (
    ("Gene", "A stretch of DNA that holds one instruction for your body."),
    ("Variant", "A spot where your DNA differs from the most common version."),
    ("Genotype", "The pair of letters you carry at one spot, one from each parent."),
    ("Risk allele", "The version of a letter that studies link to a higher chance of something."),
    ("Significance", "The report's own ranking of how much a finding matters: high, moderate or low."),
    ("Confidence", "How sure the report is about a result. Low means treat it as a first guess."),
    ("Risk score", "A number that adds up many small DNA differences. It describes a group, not you."),
    ("Carrier", "A person who has one copy of a change that causes a condition only when two copies are present."),
    ("Not read", "The test could not look at that spot. This is not the same as a normal result."),
)


@dataclass
class StartFacts:
    """What the page says about this run; every field is a count or a label the report already holds."""
    grade: str = ""
    matched: int = 0
    generated: str = ""
    high: list[dict] = field(default_factory=list)          # the high-significance findings the person carries: gene, name, genotype
    moderate: int = 0
    low: int = 0
    unresolved: int = 0                                      # findings the file could not settle
    screen_calls: list[str] = field(default_factory=list)    # HV-07: the gene detection's pathogenic calls (`gene_detection.json`), by condition
    genes_read: list[str] = field(default_factory=list)      # medicine-related genes with a result
    genes_unread: list[str] = field(default_factory=list)    # medicine-related genes the file could not settle
    sections: set[str] = field(default_factory=set)          # section ids the report has
    report_name: str = REPORT_NAME


def facts_from_run(folder: Path) -> StartFacts:
    """Read the facts from a run folder. `tier1_results.json` is required; `report.html` is read only for its section ids."""
    folder = Path(folder)
    path = folder / "tier1_results.json"
    if not path.exists():
        raise FileNotFoundError(f"{path} not found: this page is made from a finished run's tier-1 results")
    data = json.loads(path.read_text(encoding="utf-8"))
    facts = StartFacts(grade=str(data.get("qc_grade") or ""), matched=int(data.get("total_matched") or 0),
                       generated=str(data.get("generated") or ""))
    for v in data.get("variants") or []:
        sig = str(v.get("significance") or "").lower()
        # A finding, to the report, is a ranked variant the person carries (`carries_risk_copies`, applied by `report.assemble._step_categories`
        # to make the "High Significance" figure and the Key findings list). A row ranked high that the person does not carry, or that could not
        # be assessed, is in neither. Counting every row ranked high put 13 on this page against the report's 9 on the synthetic chip, under
        # the same words (E-450, 2026-11-27).
        carries = carries_risk_copies(v)
        if sig == "high" and carries:
            facts.high.append({"gene": str(v.get("gene") or ""), "name": str(v.get("variant_name") or v.get("rsid") or ""),
                               "genotype": str(v.get("my_genotype") or ""),
                               # E-423: the curated row's rsID is not the variant it names (`core/tier1.py`, `identity_note`)
                               "flagged": bool(v.get("identity_note"))})
        elif sig == "moderate" and carries:
            facts.moderate += 1
        elif sig == "low" and carries:
            facts.low += 1
        if v.get("unresolved") or v.get("strand_estimate"):   # a strand-estimated row is not settled either (E-181): it stays in this count
            facts.unresolved += 1
    for gene, g in sorted((data.get("pgx_summary") or {}).items()):
        (facts.genes_unread if g.get("indeterminate") else facts.genes_read).append(gene)
    # HV-07: a pathogenic call from the whole-genome gene detection is named here too; it is counted apart from the curated findings.
    gd = folder / "gene_detection.json"
    if gd.exists():
        try:
            conds = (json.loads(gd.read_text(encoding="utf-8")).get("conditions") or {}).values()
        except (OSError, ValueError):
            conds = []
        facts.screen_calls = sorted(str(c.get("short") or c.get("name") or "") for c in conds if c.get("status") == "pathogenic_detected")
    report = folder / REPORT_NAME
    if report.exists():
        facts.sections = set(re.findall(r'<section[^>]*\sid="([^"]+)"', report.read_text(encoding="utf-8")))
    return facts


# ── wording ──────────────────────────────────────────────────────────────────

def _n(count: int, one: str, many: str) -> str:
    return f"{count} {one if count == 1 else many}"


def _link(facts: StartFacts, section: str, text: str) -> str:
    """A link into the report when the run has that section, otherwise the plain words."""
    if section in facts.sections:
        return f'<a href="{html.escape(facts.report_name)}#{section}">{html.escape(text)}</a>'
    return html.escape(text)


def step_texts(facts: StartFacts) -> list[tuple[str, str]]:
    """The four steps: (a short title, the body as HTML). Each body says when to talk to a clinician."""
    grade = facts.grade or "not graded"
    weak = facts.grade in ("Fair", "Limited")
    quality = _link(facts, "quality-control", "data quality part")
    s1 = (f"Your file was graded {html.escape(grade)}. "
          + (f"Read the {quality} first. A weak read can hide results." if weak else
             f"The {quality} says what was and was not covered. Have a look before you rely on a result."))
    nh = len(facts.high)
    keys = _link(facts, "key-findings", "Key findings at a glance")
    if nh:
        genes = sorted({f["gene"] for f in facts.high if f["gene"]})
        shown = ", ".join(html.escape(g) for g in genes[:GENES_SHOWN])
        more = len(genes) - GENES_SHOWN
        s2 = (f"{_n(nh, 'finding is', 'findings are')} marked high significance. They are listed under {keys}. "
              + (f"The genes include {shown}" + (f", and {more} more" if more > 0 else "") + ". " if genes else "")
              + "Write down each gene name. Ask a doctor or a genetic counselor what each one means for you. ")
        nf = sum(1 for f in facts.high if f.get("flagged"))
        if nf:     # E-423: flag, do not neutralize; the report prints the reason under the row
            s2 += (f"{_n(nf, 'of these rows is', 'of these rows are')} flagged. The DNA letters read there may belong to "
                   "another place than the gene the row names. The report says why, under the row. ")
    else:
        s2 = f"No finding is marked high significance. {keys} still lists what was found. "
    if facts.screen_calls:
        s2 += (f"The whole-genome screen also found a pathogenic variant for {_n(len(facts.screen_calls), 'condition', 'conditions')}: "
               + ", ".join(html.escape(c) for c in facts.screen_calls) + ". This screen uses ClinVar review stars and is not a diagnosis. "
               "Ask for it to be confirmed in an accredited lab. ")
    s2 += ("The report also lists " + _link(facts, "counseling-triggers", "reasons to see a specialist")
           + ", if it has any.")
    nr, nu = len(facts.genes_read), len(facts.genes_unread)
    meds = _link(facts, "pharmacogenomics", "medicines section")
    s3 = (f"If you take any medicine, show the {meds} to your pharmacist or doctor. They can compare it with your list of "
          "medicines. Do not change a dose on your own. ")
    if nr or nu:
        s3 += (f"The report read {_n(nr, 'medicine-related gene', 'medicine-related genes')}"
               + (f" and could not read {nu} well." if nu else "."))
    s4 = ("Ancestry, traits, wellness and cost estimates are for interest and planning. They are not tests for a disease. "
          "Come back to them whenever you like.")
    return [("Check how well your file was read", s1), ("Look at the high-significance findings", s2),
            ("Check your medicines", s3), ("Read the rest when you are ready", s4)]


def tiles(facts: StartFacts) -> list[tuple[str, str, str]]:
    """The four numbers: (the figure, what it counts, one plain line)."""
    nr, nu = len(facts.genes_read), len(facts.genes_unread)
    unread = nu + facts.unresolved
    return [
        (html.escape(facts.grade or "None"), "File grade", GRADE_WORDS.get(facts.grade, _UNKNOWN_GRADE)),
        (str(len(facts.high)), "High-significance findings",
         "The report ranks each finding high, moderate or low. Read the high ones first."),
        (f"{nr} of {nr + nu}" if nr + nu else "0", "Medicine genes read",
         "A pharmacist can compare these with the medicines you take." if nr else
         "No medicine-related gene could be read well in this file."),
        (str(unread), "Results not read well",
         "A result that is missing is not a clear result. The test could not say."),
    ]


# ── page ─────────────────────────────────────────────────────────────────────

CSS = """
:root{color-scheme:light dark;--bg:#fbfaf7;--card:#fff;--ink:#1d2430;--soft:#4b5565;--line:#d9dde3;--accent:#1f5f8b;
--accent-ink:#fff;--warn-bg:#fff4dc;--warn-line:#d9a21b;--ok:#216e39;--shadow:0 1px 2px rgba(20,30,50,.08)}
/* the dark tokens are for the screen: on paper the page is always light (E33, ledger E-330: from a browser in dark mode the print tokens below, on :root, lost to these on specificity and the page printed black links on a dark ground) */
@media screen and (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#14181f;--card:#1c222c;--ink:#e8ecf2;--soft:#aab4c3;
--line:#34404f;--accent:#7db7e6;--accent-ink:#0f1722;--warn-bg:#2d2610;--warn-line:#c9a227;--ok:#7fd49a;--shadow:none}}
@media screen{:root[data-theme="dark"]{--bg:#14181f;--card:#1c222c;--ink:#e8ecf2;--soft:#aab4c3;--line:#34404f;--accent:#7db7e6;
--accent-ink:#0f1722;--warn-bg:#2d2610;--warn-line:#c9a227;--ok:#7fd49a;--shadow:none}}
*{box-sizing:border-box}html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--ink);font:18px/1.6 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
a{color:var(--accent);text-underline-offset:3px}a:focus-visible,.skip:focus{outline:3px solid var(--accent);outline-offset:3px}
.skip{position:absolute;left:-999px;top:8px;background:var(--card);padding:8px 14px;border-radius:6px;z-index:5}
.skip:focus{left:12px}
.wrap{max-width:1040px;margin:0 auto;padding:0 28px}
header.top{padding:48px 0 12px}
.eyebrow{margin:0 0 6px;color:var(--soft);font-size:15px;letter-spacing:.06em;text-transform:uppercase}
h1{margin:0 0 10px;font-size:46px;line-height:1.1;letter-spacing:-.01em}
.lede{margin:0;max-width:34em;font-size:21px;color:var(--soft)}
h2{margin:0 0 14px;font-size:27px;line-height:1.25}
h3{margin:0 0 4px;font-size:20px;line-height:1.3}
section{margin:40px 0}
.prose{max-width:38em}
.box{background:var(--warn-bg);border:1px solid var(--warn-line);border-left-width:6px;border-radius:10px;padding:18px 24px}
.box h2{font-size:22px;margin-bottom:8px}.box ul{margin:0;padding-left:1.2em}.box li{margin:4px 0}
.tiles{display:grid;grid-template-columns:repeat(4,1fr);gap:16px;margin:0;padding:0;list-style:none}
.tile{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:18px 20px;box-shadow:var(--shadow)}
.tile .fig{font-size:34px;font-weight:650;line-height:1.1}.tile .what{margin:4px 0 8px;font-weight:600;font-size:16px}
.tile p{margin:0;color:var(--soft);font-size:16px;line-height:1.45}
ol.steps{list-style:none;counter-reset:s;margin:0;padding:0;max-width:44em}
ol.steps>li{counter-increment:s;position:relative;padding:0 0 22px 62px;margin:0}
ol.steps>li::before{content:counter(s);position:absolute;left:0;top:0;width:44px;height:44px;border-radius:50%;
background:var(--accent);color:var(--accent-ink);font-weight:700;font-size:21px;display:grid;place-items:center}
ol.steps p{margin:0}
dl.words{display:grid;grid-template-columns:max-content 1fr;gap:10px 28px;margin:0;max-width:44em}
dl.words dt{font-weight:650}dl.words dd{margin:0}
ul.where{list-style:none;margin:0;padding:0;display:grid;grid-template-columns:1fr 1fr;gap:12px 28px;max-width:60em}
ul.where li{padding:12px 16px;background:var(--card);border:1px solid var(--line);border-radius:10px}
ul.where .t{font-weight:650;display:block}ul.where .d{display:block;color:var(--soft);font-size:16px;line-height:1.45}
ul.plain{margin:0;padding-left:1.2em;max-width:44em}ul.plain li{margin:6px 0}
footer{margin:48px 0 56px;padding-top:18px;border-top:1px solid var(--line);color:var(--soft);font-size:16px}
@media (max-width:980px){.tiles{grid-template-columns:repeat(2,1fr)}}
@media (max-width:640px){body{font-size:17px}h1{font-size:36px}.lede{font-size:19px}.wrap{padding:0 18px}
.tiles{grid-template-columns:1fr}ul.where{grid-template-columns:1fr}dl.words{grid-template-columns:1fr;gap:2px}
dl.words dd{margin-bottom:10px}ol.steps>li{padding-left:54px}}
@media print{:root{--bg:#fff;--card:#fff;--ink:#000;--soft:#222;--line:#999;--warn-bg:#fff;--shadow:none}
body{font-size:12pt}.skip{display:none}.wrap{max-width:none;padding:0}section{margin:18px 0;break-inside:avoid}
.tiles{grid-template-columns:repeat(4,1fr)}a{color:#000}ul.where li,.tile{break-inside:avoid}}
"""


def render(facts: StartFacts) -> str:
    """The page as HTML for `facts`. Pure: the same facts give the same page."""
    esc = html.escape
    tile_html = "".join(
        f'<li class="tile"><div class="fig">{fig}</div><div class="what">{esc(what)}</div><p>{esc(line)}</p></li>'
        for fig, what, line in tiles(facts))
    steps_html = "".join(f"<li><h3>{esc(title)}</h3><p>{body}</p></li>" for title, body in step_texts(facts))
    words_html = "".join(f"<dt>{esc(t)}</dt><dd>{esc(d)}</dd>" for t, d in GLOSSARY)
    where = [(sec, title, line) for sec, title, line in WHERE if sec in facts.sections]
    where_html = ("".join(
        f'<li><a class="t" href="{esc(facts.report_name)}#{sec}">{esc(title)}</a><span class="d">{esc(line)}</span></li>'
        for sec, title, line in where) if where else "")
    where_block = (f'<section id="where" aria-labelledby="h-where"><h2 id="h-where">Where to find things</h2>'
                   f'<ul class="where">{where_html}</ul></section>') if where else ""
    when = f" ({esc(facts.generated)})" if re.search(r"\d", facts.generated) else ""
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Start here</title>
<style>{CSS}</style>
</head>
<body>
<a class="skip" href="#steps">Skip to the steps</a>
<div class="wrap">
<header class="top">
<p class="eyebrow">Your DNA report</p>
<h1>Start here</h1>
<p class="lede">This page takes about five minutes. It tells you what to read first, and what to do before you act on anything you read.</p>
</header>
<main>
<section id="before" class="box" aria-labelledby="h-before">
<h2 id="h-before">Before you read anything</h2>
<ul>
<li>This report is a screening tool. It is not a diagnosis.</li>
<li>Do not start, stop or change a medicine because of this report. Talk to your doctor or pharmacist first.</li>
<li>Ask a clinical lab to confirm any result before you make a health decision because of it.</li>
</ul>
</section>
<section id="numbers" aria-labelledby="h-numbers">
<h2 id="h-numbers">Your report in four numbers</h2>
<ul class="tiles">{tile_html}</ul>
</section>
<section id="steps" aria-labelledby="h-steps">
<h2 id="h-steps">What to do first</h2>
<ol class="steps">{steps_html}</ol>
</section>
<section id="words" aria-labelledby="h-words">
<h2 id="h-words">Words you will see</h2>
<dl class="words">{words_html}</dl>
</section>
{where_block}
<section id="limits" aria-labelledby="h-limits">
<h2 id="h-limits">What this report cannot tell you</h2>
<ul class="plain">
<li>It cannot tell you that you are healthy. A result that is missing may only mean the test could not see that spot.</li>
<li>It cannot tell you what will happen to you. Genes are one part of health. Habits, age and family history matter too.</li>
<li>Ancestry and trait results are estimates.</li>
<li>Cost figures are model estimates for planning. They are not bills or quotes.</li>
</ul>
</section>
<section id="privacy" aria-labelledby="h-privacy">
<h2 id="h-privacy">Your privacy</h2>
<p class="prose">The report was made on this computer from the file you gave it. Share a page only if you choose to. Do not post your DNA file or this report in a public place.</p>
</section>
</main>
<footer>Made from your report{when}. This page adds no new findings. It only points you to what the report already says.</footer>
</div>
</body>
</html>
"""


def write_page(folder: Path, name: str = PAGE_NAME, *, out: Path | None = None) -> Path:
    """Make the page for the run in `folder` and write it, through the emission boundary, to `folder/name` or to `out`."""
    folder = Path(folder)
    page = render(facts_from_run(folder))
    dest = Path(out) if out else folder / name
    if establishment() is None:                       # called alone, outside a run: this folder is the private root
        establish(established_by="report.start_here", private_roots=[folder])
    outside = out is not None and folder.resolve() not in dest.resolve().parents
    return emit_text(dest, page, writer_id="report.start_here", artifact_kind=ArtifactKind.HTML_REPORT,
                     attested_export=outside)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("folder", type=Path, help="a finished run's folder")
    ap.add_argument("--out", type=Path, help="write here instead of FOLDER/start_here.html")
    args = ap.parse_args(argv)
    try:
        facts = facts_from_run(args.folder)
    except FileNotFoundError as e:
        print(f"error: {e}")
        return 2
    del facts
    try:
        out = write_page(args.folder, out=args.out)
    except EmissionDenied as e:                       # a BaseException on purpose; say why and stop
        print(f"error: not written: {e}")
        return 3
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
