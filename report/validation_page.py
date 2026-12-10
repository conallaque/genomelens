# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""validation.html: how well each part of the program works, from the validation records kept with it (E39).

Layer: a page generator beside the pipeline, written by the documents stage like `start_here.html`. It reads the committed records and nothing else: it makes no measurement, adds no figure and types none. The same records give the
same page. Each section says what was measured, against what, how it came out, which build and date made the record, and what the measurement does not show.

    python -m report.validation_page --out DIR                  write the page into DIR

WHAT IT READS, AND WHAT THE READER IS TOLD ABOUT EACH. A record that is not in an installed copy is named as "not in this install"; the section stays and says so.
  - `data/validation/giab_concordance/*.json`: the program's concordance with the NIST GIAB v4.2.1 truth sets of three genomes, in two configurations, as `tools/research/build_giab_concordance_summary.py` reduced them. Shown as
    counts of counts ("169 of 169 explicit truth records", never a bare percentage), beside the loci requested, the loci eligible, the loci the program refused and the loci it left unresolved.
  - `validation/hard_gene_validation_*.json` (the latest): CYP2D6 diplotypes and HLA alleles called from reads against published truth.
  - `data/validation/outcome_targets.json`, through `econ.qualification.validation_record`: every comparison of a model with a published model, a published figure or an observed outcome, with its result.
  - `data/validation/prs_panel_fit.json`: each polygenic panel's own score on 1000 Genomes.
  - `validation/change_audit_record.json`: the change audit of the last batch, when a build commits one.
  - `docs/LIMITATIONS.md`: the limitations register's rows.
EVERY RECORDED MISS is one defined set, `recorded_misses(facts)`: the ledger's misses, the hard-gene samples scored as anything but a match and the HLA calls with an allele missed, each polygenic panel's misses, and any truth-set mismatch.
"""
from __future__ import annotations

import argparse
import html
import json
import re
from pathlib import Path

from core import build_stamp
from core.artifact_emission import (
    ArtifactKind,
    ArtifactSensitivity,
    emit_text,
    establish,
    establishment,
)
from report import standalone_page
from report.reader_text import reader_text

ROOT = Path(__file__).resolve().parents[1]
PAGE_NAME = "validation.html"
GIAB_NAMES = tuple(f"hg00{n}-{kind}" for n in (2, 3, 4) for kind in ("current-HEAD", "flagmatched"))
KIND_ORDER = ("verification", "cross_validity", "external_validity", "predictive_validity", "calibration_target", "recomputation_of_printed_arithmetic")
KIND_WORDS = {"verification": "Does the program reproduce what a published model prints?", "cross_validity": "Does it agree with another model of the same decision?",
              "external_validity": "Does it agree with what was observed in people?", "predictive_validity": "Does it predict what happened afterward?",
              "calibration_target": "Fitted to a figure (matches by construction, never counted as a check)",
              "recomputation_of_printed_arithmetic": "Does a published source's own arithmetic hold, and does the program's restatement of it?"}
SAMPLE_ROLES = {"HG002": "son", "HG003": "father", "HG004": "mother"}
NOT_IN_INSTALL = "This record is not in this install."


# ── the records ──────────────────────────────────────────────────────────────────────────────────────────────────────
def _json(path: Path) -> dict | list | None:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _limits(root: Path) -> list[tuple[str, str, str]] | None:
    """The register's rows: number, limit, what it means for a reader (the first three columns of its table)."""
    try:
        text = (root / "docs" / "LIMITATIONS.md").read_text(encoding="utf-8")
    except OSError:
        return None
    rows = []
    for line in text.splitlines():
        cols = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cols) >= 3 and re.fullmatch(r"\d+", cols[0]):
            rows.append((cols[0], cols[1], cols[2]))
    return rows or None


def facts(root: Path = ROOT) -> dict:
    """Everything the page says, read from the records under `root`. A record that is absent is `None` and the page says so."""
    giab = {name: _json(root / "data" / "validation" / "giab_concordance" / f"{name}.json") for name in GIAB_NAMES}
    hard_files = sorted((root / "validation").glob("hard_gene_validation_*.json")) if (root / "validation").is_dir() else []
    ledger = _json(root / "data" / "validation" / "outcome_targets.json")
    record = None
    if ledger is not None and root == ROOT:
        from econ.qualification import validation_record
        record = validation_record.build()
    return {"giab": giab, "hard_genes": _json(hard_files[-1]) if hard_files else None, "hard_genes_file": hard_files[-1].name if hard_files else None,
            "ledger": ledger["entries"] if isinstance(ledger, dict) else None, "record": record,
            "panels": _json(root / "data" / "validation" / "prs_panel_fit.json"), "audit": _json(root / "validation" / "change_audit_record.json"),
            "limits": _limits(root)}


def recorded_misses(f: dict) -> list[dict]:
    """The one defined set the page lists as "every recorded miss", computed from the records and from nothing typed."""
    out: list[dict] = []
    for e in f["ledger"] or []:
        if e["result"] == "miss":
            out.append({"where": "models against sources and outcomes", "what": _name(e), "how": f"{found(e)} (judged by: {_clean(e['tolerance_rule'])})" if found(e) else f"judged by: {_clean(e['tolerance_rule'])}"})
    hard = f["hard_genes"]
    if hard:
        for s in hard["samples"]:
            if s["score"] != "match":
                out.append({"where": "genes called from reads", "what": f"{s['sample']}: CYP2D6 truth ({_truth(s)}), called {s['cyp2d6_called']}", "how": f"the record scores it {s['score'].replace('_', ' ')}"})
            if s["hla_alleles_matched"] < 6:
                out.append({"where": "genes called from reads", "what": f"{s['sample']}: HLA types", "how": f"{s['hla_alleles_matched']} of 6 alleles matched the published types"})
    for name, panel in ((f["panels"] or {}).get("panels") or {}).items():
        for text in panel.get("misses", []):
            out.append({"where": "polygenic scores", "what": name, "how": f"{_clean(text)} (the normal-curve percentile the program used before; kept as found)"})
        for text in panel.get("exact_model_misses", []):
            out.append({"where": "polygenic scores", "what": name, "how": _clean(text)})
    for name, rec in f["giab"].items():
        if rec and (rec["genotype_concordance"]["mismatches"] or rec["genotype_concordance"]["normalization_failures"]):
            out.append({"where": "reading the file against a truth set", "what": name, "how": f"{rec['genotype_concordance']['mismatches']} mismatches, {rec['genotype_concordance']['normalization_failures']} that could not be compared"})
    return out


# ── the page ─────────────────────────────────────────────────────────────────────────────────────────────────────────
#: What marks a note written for the people who built the program: a lane or a ledger id, a module constant, a file of the repository, a protocol number, a code span, a snake_case name.
_INTERNAL = (r"lane-[a-z]\b|\bLane [A-E]\b|\b[A-E]\d{2}[a-z]?\b|\b[A-Z]-\d{3}\b|\b[A-Za-z_]+\.[A-Z][A-Z_]{2,}\b|\b[\w-]+\.(?:md|py|json)\b|\bprotocol \d|`|\b[a-z]+_[a-z]+_[a-z_]+\b")
#: The program's own model keys, in the words its own labels use for them. A key not named here is left as it is, and the shipped-page test fails on it, so a new record gets a name before it ships.
_READER_KEYS = {"carrier_hboc": "BRCA1/BRCA2 carriers", "carrier_fh": "familial hypercholesterolemia variant carriers", "carrier_lynch": "Lynch syndrome variant carriers"}
_KEY = re.compile(r"\b(" + "|".join(_READER_KEYS) + r")\b")
_TEST_PATH = re.compile(r"\btests/[\w./-]+\.py\b")


def _clean(text) -> str:
    """A record's own prose for a reader: a parenthetical that holds an internal reference is dropped, and so is a leading `identifier:` on a label; a test file named in the text becomes "its test" and a model key becomes the
    words the program's labels use for it. The record itself is not changed."""
    text = re.sub(r"^[a-z0-9]+(?:_[a-z0-9]+)+:\s*", "", str(text))
    previous = None
    while previous != text:
        previous = text
        text = re.sub(rf"\s*\([^()]*(?:{_INTERNAL})[^()]*\)", "", text)
    text = _KEY.sub(lambda m: _READER_KEYS[m.group(1)], _TEST_PATH.sub("its test", text))
    return " ".join(text.split())


def _e(x) -> str:
    return html.escape(str(x))


def _n(x: int) -> str:
    return f"{x:,}"


def _chip(result: str) -> str:
    mark = {"pass": "&#10003;", "consistent": "&#8776;", "miss": "&#10007;"}.get(result, "")
    return f'<span class="chip {_e(result)}"><span aria-hidden="true">{mark}</span> {_e(result)}</span>'


def _pct(x: float) -> str:
    return f"{x * 100:.1f}%"


def found(entry: dict) -> str:
    """What one ledger entry found, in a line, from its `observed` record and by its shape (the entry's own long note is written for the people who built it)."""
    return _clean(_found(entry))


def _found(entry: dict) -> str:
    o, parts = entry.get("observed") or {}, []
    if not isinstance(o, dict):
        return ""
    if "checked" in o and "matched" in o:
        return f"{o['matched']} of {o['checked']} printed results matched"
    groups = {k: v for k, v in o.items() if isinstance(v, dict) and "n" in v}
    if groups and all("share" in v for v in groups.values()):
        return "share by group: " + ", ".join(f"{k} {_pct(v['share'])}" for k, v in groups.items())
    if groups and all("odds_top_fraction" in v for v in groups.values()):
        return "odds of the top 5% by group: " + ", ".join(f"{k} {v['odds_top_fraction']:.2f}" for k, v in groups.items())
    if groups and all("odds_flagged_by_engine_score" in v for v in groups.values()):
        return "odds of the flagged group by group: " + ", ".join(f"{k} {v['odds_flagged_by_engine_score']:.2f}" for k, v in groups.items())
    if "deaths_averted" in o:
        return f"deaths averted {o['deaths_averted']:g}, life-years {o['life_years']:g}"
    if "printed_icers_reproduced" in o:
        return f"{o['printed_icers_reproduced']} of {o['printed_icers_reproduced'] + o['printed_icers_not_reproduced']} printed ratios reproduced"
    if "engine_qaly_gain_lower_in" in o:
        return f"the program's gain is lower than the source's in {', '.join(o['engine_qaly_gain_lower_in'])} and agrees at the source's precision in {len(o['agree_at_printed_precision'])} of {o['genes']} genes"
    if "value" in o and isinstance(o["value"], int | float):
        t = entry.get("target") or {}
        want = ""
        if isinstance(t.get("value"), int | float):
            want = f"; the source's figure is {t['value']:g}" + (f" (interval {t['interval'][0]:g} to {t['interval'][1]:g})" if isinstance(t.get("interval"), list) and len(t["interval"]) == 2 else "")
        return f"the program gave {o['value']:g}{want}"
    for key, value in o.items():
        if isinstance(value, int | float | str) and not isinstance(value, bool) and len(parts) < 4:
            parts.append(f"{key.replace('_', ' ')}: {value}")
    return "; ".join(parts)


def _truth(sample: dict) -> str:
    """The CYP2D6 truth as the record states it: how it is stated (an exact diplotype, one of several, alleles the call must include or must not) and what it is."""
    truth = sample["cyp2d6_truth"]
    text = "; ".join(str(t) for t in (truth if isinstance(truth, list) else [truth]))
    kind = str(sample.get("truth_kind", "")).replace("_", " ")
    return f"{kind}: {text}" if kind else text


def _name(entry: dict) -> str:
    return _clean(entry.get("statement_name") or entry["label"])


def _table(caption: str, head: list[tuple[str, bool]], rows: list[list[str]], label: str) -> str:
    """A table inside a keyboard-reachable scrolling region. `head` is (text, numeric); cells are already HTML."""
    numeric = ' class="n"'
    th = "".join(f'<th scope="col"{numeric if num else ""}>{_e(text)}</th>' for text, num in head)
    body = "".join("<tr>" + "".join(f"<td{numeric if head[i][1] else ''}>{cell}</td>" for i, cell in enumerate(row)) + "</tr>" for row in rows)
    return (f'<div class="scroll" role="region" aria-label="{_e(label)}" tabindex="0"><table><caption>{_e(caption)}</caption>'
            f"<thead><tr>{th}</tr></thead><tbody>{body}</tbody></table></div>")


def _missing(what: str) -> str:
    return f'<p class="note">{_e(what)} {NOT_IN_INSTALL}</p>'


def _section(key: str, title: str, inner: str) -> str:
    return f'<section id="{key}" aria-labelledby="h-{key}"><h2 id="h-{key}">{_e(title)}</h2>{inner}</section>'


def _read_me(f: dict) -> str:
    statement = ((f["record"] or {}).get("statement") or "").rsplit(". ", 1)[-1].strip().rstrip(".")
    no_validation = f"{statement}." if statement.startswith("No model has been externally validated") else "No model has been externally validated against observed outcomes."
    return (
        '<section id="read-me" class="box" aria-labelledby="h-read-me"><h2 id="h-read-me">Before you read the numbers</h2><ul>'
        "<li>This page is about the program, measured on public data: three public genomes, public sequencing reads and published models. It is not a measurement of your file. "
        "A consumer chip file is read by the same program, but none of the genome-wide checks below was run on a chip file.</li>"
        "<li><b>Verified</b> means the code does what its notes say, under tests. It does not mean validated. A result matched to a published model matched that model's output, not what happened to people. "
        f"{_e(no_validation)}</li>"
        "<li>A miss is shown as it came out. Nothing here was tuned toward its target, and a section that has no record says so.</li>"
        "<li>Each record was made on the build and the date it names. None was re-measured for the build that wrote this page, except the comparisons of models, which the tests recompute from the code on every run.</li>"
        '<li>The limits of the program are in the last section, and the first page of your report gives the limits of your own file.</li>'
        "</ul></section>")


def _giab(f: dict) -> str:
    records = f["giab"]
    if not any(records.values()):
        return _section("truth-sets", "Reading the DNA file: agreement with public truth sets", _missing("The GIAB concordance records."))
    rows = []
    for name in GIAB_NAMES:
        rec = records[name]
        genome, config = name.split("-", 1)
        label = f"{genome.upper()} ({SAMPLE_ROLES.get(genome.upper(), 'a public genome')})"
        if rec is None:
            rows.append([_e(label), _e(config), "not in this install", "", "", "", ""])
            continue
        gc, rc = rec["genotype_concordance"], rec["reference_callability"]
        rows.append([_e(label), _e("primary" if not rec["mask"]["vouches_for_indels"] else "flag-matched"),
                     f"{_n(gc['matches'])} of {_n(gc['denominator'])}", _n(gc["mismatches"]),
                     f"{_n(rc['resolver_agreed_reference'])} of {_n(rc['bed_supported_absences'])}", _n(rec["absent_but_refused"]["n"]), _n(rec["unresolved_total"])])
    first = next(r for r in records.values() if r)
    b = first["benchmark"]
    runs = {}
    for name, rec in records.items():
        if rec:
            run = rec["run"]
            runs[name] = (f"build {run['engine_commit_short']}" + (", a working tree with uncommitted changes" if run["engine_tree_dirty"] else "") + f", run {run['run_utc'][:10]}")
    run_lines = "".join(f"<li>{_e(name)}: {_e(text)}</li>" for name, text in runs.items())
    primary = next((r for r in records.values() if r and not r["mask"]["vouches_for_indels"]), None)
    why = primary["absent_but_refused"]["why"] if primary else ""
    table = _table("Each genome against its truth set, in two configurations",
                   [("Genome", False), ("Configuration", False), ("Explicit truth records matched", True), ("Mismatches", True), ("Reference calls that agreed", True), ("Loci refused", True), ("Unresolved", True)],
                   rows, "Concordance with the public truth sets")
    return _section("truth-sets", "Reading the DNA file: agreement with public truth sets", (
        '<div class="prose"><p>The program was run on the benchmark calls of three genomes from one family (a son and both parents) published by the Genome in a Bottle consortium, and its call at each locus it asks about was '
        f"compared with the published truth. {_n(first['requested_loci'])} loci were requested; {_n(first['autosomal_benchmark_eligible'])} of them are autosomal and eligible for the benchmark. "
        f"The truth set is {_e(b['truth_version'])} on {_e(b['assembly'])}; scope: {_e(b['scope'])}.</p></div>" + table +
        '<div class="prose"><p class="note"><b>Two configurations are shown, because they answer differently.</b> In the primary configuration the callable-region mask does not vouch for indels, so a locus '
        f'with no truth record is sometimes refused: in the record\'s words, "{_e(_clean(why))}". In the flag-matched configuration the mask vouches for indels, as in the earlier records, and those loci count as reference. '
        "A refused locus is not a mismatch and not a success: the program declined to answer.</p>"
        "<h3>What this does not show</h3><ul class=\"plain\"><li>These are benchmark calls of three people from one family, not a population, and not a consumer chip file: a chip holds a small fraction of these loci.</li>"
        "<li>The truth sets cover chromosomes 1 to 22 only: no X, Y or mitochondrial locus was checked.</li>"
        "<li>Agreement with a truth set shows the program reads these genotypes the way the benchmark does. It does not show that a finding built on a genotype is right for the person.</li></ul>"
        f"<h3>Which build made each record</h3><ul class=\"plain\">{run_lines}</ul>"
        "<p class=\"note\">These records were made on the builds above and were not re-measured for the build that wrote this page.</p></div>"))


def _hard(f: dict) -> str:
    hard = f["hard_genes"]
    if not hard:
        return _section("hard-genes", "Genes that need special callers: CYP2D6 and the HLA types", _missing("The hard-gene validation record."))
    rows = [[_e(s["sample"]), _e(_truth(s)), _e(s["cyp2d6_called"]), _chip("pass" if s["score"] == "match" else "miss") + f' <span class="note">{_e(s["score"].replace("_", " "))}</span>',
             f"{s['hla_alleles_matched']} of 6"] for s in hard["samples"]]
    table = _table(f"{hard['n']} public genomes: CYP2D6 diplotype and HLA types called from sequencing reads", [("Sample", False), ("CYP2D6 truth, as the record states it", False), ("CYP2D6 called", False), ("Result", False), ("HLA alleles matched", True)],
                   rows, "CYP2D6 and HLA validation")
    return _section("hard-genes", "Genes that need special callers: CYP2D6 and the HLA types", (
        f'<div class="prose"><p>CYP2D6 and the HLA genes cannot be read from a chip, so the program calls them from sequencing reads with specialist tools. They were checked on {_n(hard["n"])} public genomes: '
        f"for CYP2D6, {_n(hard['cyp2d6_diplotype_matches'])} of {_n(hard['n'])} genomes agree with the published truth as the record states it (an exact diplotype for some, a list of alleles the call must or must not include for others), and {_n(hard['hla_alleles_matched'])} of {_n(hard['hla_alleles'])} HLA alleles match the published types. "
        "The truth for CYP2D6 is the published result of the specialist tool's own paper and for HLA the published 1000 Genomes types.</p></div>" + table +
        f'<div class="prose"><p class="note">Made on {_e(hard["engine"])}, dated {_e(hard["date"])}, and not re-measured for the build that wrote this page. Data: {_e(hard["data"])}. '
        "A chip file does not get these read-based calls: see the limits below.</p></div>"))


def _ledger(f: dict) -> str:
    entries = f["ledger"]
    if entries is None:
        return _section("models", "Published models and observed outcomes", _missing("The outcome ledger."))
    by_kind: dict[str, list[dict]] = {}
    for e in entries:
        by_kind.setdefault(e["kind"], []).append(e)
    parts = []
    for kind in KIND_ORDER:
        group = by_kind.get(kind, [])
        tally = ", ".join(f"{sum(1 for e in group if e['result'] == r)} {r}" for r in ("pass", "consistent", "miss") if any(e["result"] == r for e in group)) or "none filed"
        parts.append(f"<h3>{_e(kind.replace('_', ' ').capitalize())}: {_e(KIND_WORDS[kind])}</h3><p class=\"note\">{len(group)} filed: {_e(tally)}.</p>")
        if group:
            parts.append(_table(f"{kind.replace('_', ' ')} entries", [("Check", False), ("Result", False), ("How it was judged", False), ("What was found", False)],
                                [[_e(_name(e)), _chip(e["result"]), _e(_clean(e["tolerance_rule"])), _e(found(e))] for e in group], f"{kind.replace('_', ' ')} comparisons"))
    record = f["record"]
    statement = f'<h3>What the program\'s own validation statement says</h3><div class="prose"><p>{_e(record["statement"])}</p></div>' if record else ""
    return _section("models", "Published models and observed outcomes", (
        '<div class="prose"><p>Each economic model was set beside the published model it was built from, beside other models of the same decision and beside what was observed in people. '
        "The kinds below follow the ISPOR-SMDM task force's vocabulary. A pass means agreement within the stated tolerance; a miss is outside it; consistent means inside the other source's interval but not the same quantity. "
        "A fitted figure matches by construction and is not counted as a check.</p></div>" + "".join(parts) + statement))


def _panels(f: dict) -> str:
    data = f["panels"]
    if not data:
        return _section("scores", "Polygenic scores measured on 1000 Genomes", _missing("The polygenic panel record."))
    first = next(iter(data["panels"].values()))
    total, europeans = sum(g["n"] for g in first["groups"].values()), first["groups"]["EUR"]["n"]
    rule = data.get("rule") or {}

    def span(share: float, interval: list) -> str:
        return f"{share * 100:.1f}% ({interval[0] * 100:.1f}% to {interval[1] * 100:.1f}%)"
    verdicts, shares = [], []
    for name, panel in data["panels"].items():
        eur = panel["groups"]["EUR"]
        verdicts.append([_e(name), _n(panel["n_variants"]), f"{eur['sd_z']:.2f}", _chip("pass" if panel["fits_europeans"] else "miss"), _chip("pass" if panel["exact_model_fills_europeans"] else "miss")])
        shares.append([_e(name), span(eur["share_ge_80"], eur["wilson_80"]), span(eur["share_ge_95"], eur["wilson_95"]),
                       span(eur["exact_share_ge_80"], eur["exact_wilson_80"]), span(eur["exact_share_ge_95"], eur["exact_wilson_95"])])
    verdict_table = _table(f"Does the panel's own score behave in {_n(europeans)} Europeans? Two rules, two verdicts",
                           [("Panel", False), ("Variants", True), ("Spread of the score (1 is right)", True), ("By the rule fixed before the measurement", False), ("By the rule chosen afterward (post hoc)", False)],
                           verdicts, "Polygenic panel fit, by rule")
    share_table = _table("The shares behind the verdicts: Europeans at or above the 80th percentile (20% expected) and the 95th (5% expected), with 95% intervals",
                         [("Panel", False), ("80th, normal curve", True), ("95th, normal curve", True), ("80th, exact distribution", True), ("95th, exact distribution", True)],
                         shares, "Polygenic panel shares")
    before, after = rule.get("fits_europeans"), rule.get("exact_model_fills_europeans (post-hoc)")
    rules = ((f'<p class="note"><b>The rule fixed before the measurement</b>, in the record\'s words: "{_e(_clean(before))}".</p>' if before else "")
             + (f'<p class="note"><b>The rule chosen afterward</b>, in the record\'s words: "{_e(_clean(after))}". It was written after the first result, so it is not a test of the panels.</p>' if after else ""))
    return _section("scores", "Polygenic scores measured on 1000 Genomes", (
        f'<div class="prose"><p>Each polygenic panel is a short curated list of variants. Its score for each of the {_n(total)} public 1000 Genomes genomes was measured, and the share of Europeans '
        "that falls at or above a percentile is compared with the share that percentile means by definition. The program now reads percentiles from the exact distribution of the score; it read them from a normal curve before.</p></div>"
        + verdict_table + share_table + f'<div class="prose">{rules}<p class="note">The percentile is centered on European allele frequencies, so the other groups of the same record are not shown as fits: read the record for them. '
        "These are curated-variant approximations, not clinical-grade scores. This record was made from the panels as they stood when it was built, and was not re-measured for the build that wrote this page.</p></div>"))


def _audit(f: dict) -> str:
    rec = f["audit"]
    intro = ('<div class="prose"><p>The change audit compares what two builds of the program write for the same genomes and asks for a named cause for every difference. A difference with no cause is an error, '
             "and an audit that finds nothing unexplained does not by itself show that nothing is wrong.</p></div>")
    if not rec:
        return _section("audit", "The change audit", intro + '<div class="prose"><p class="note">This build holds no change-audit record, so this page cannot show the last audit\'s result. '
                        "The audit is a tool the builders run; it is not part of this install.</p></div>")
    def number(value) -> str:
        return _n(value) if isinstance(value, int) and not isinstance(value, bool) else _e(value)
    causes = rec.get("causes")
    rows = [("Builds compared", f"{_e(rec['build_before'])} and {_e(rec['build_after'])}" if rec.get("build_before") and rec.get("build_after") else None),
            ("Date", _e(rec["date"]) if rec.get("date") else None)]
    rows += [(key.capitalize(), number(rec.get(key, "not recorded"))) for key in ("genomes", "differences", "explained", "unexplained")]
    rows.append(("Named causes", number(len(causes)) if isinstance(causes, list) else None))
    facts_rows = "".join(f"<dt>{label}</dt><dd>{value}</dd>" for label, value in rows if value is not None)
    return _section("audit", "The change audit", intro + f'<dl class="facts">{facts_rows}</dl>'
                    '<div class="prose"><p class="note">Each cause is written for the people who build the program, so this page gives how many there are, not their wording.</p></div>')


def _misses(f: dict) -> str:
    misses = recorded_misses(f)
    if not misses:
        return _section("misses", "Every recorded miss", '<div class="prose"><p>No miss is recorded in the records this page could read.</p></div>')
    return _section("misses", "Every recorded miss", (
        f'<div class="prose"><p>{len(misses)} results outside tolerance are recorded: comparisons of models, genes called from reads that did not match, polygenic panels that do not fit, and any truth-set mismatch. Some are two readings of the same check (a polygenic percentile read by the normal curve and by the exact distribution), so this counts results, not different problems. '
        "They are listed together so that none has to be found in a section that is mostly passes.</p></div>"
        + _table("Misses, in the order of the sections above", [("Where", False), ("What", False), ("How it missed", False)], [[_e(m["where"]), _e(m["what"]), _e(m["how"])] for m in misses], "Recorded misses, by section")))


def _limits_section(f: dict) -> str:
    rows = f["limits"]
    if not rows:
        return _section("limits", "Limits", _missing("The limitations register."))
    return _section("limits", "Limits", ('<div class="prose"><p>What the program does not do, from the limitations register that ships with it. Its numbers are measured on the committed synthetic chip and are in the register; '
                                         "the first page of your own report gives your file's.</p></div>"
                                         + _table("The limitations register", [("#", True), ("Limit", False), ("What it means for a reader", False)], [[_e(n), _e(limit), _e(means)] for n, limit, means in rows], "Limitations")))


def _sources(f: dict) -> str:
    records = [("GIAB truth-set concordance", "data/validation/giab_concordance/", any(f["giab"].values())), ("Genes called from reads", f["hard_genes_file"] or "validation/hard_gene_validation_*.json", bool(f["hard_genes"])),
               ("Outcome ledger", "data/validation/outcome_targets.json", f["ledger"] is not None), ("Polygenic panel fit", "data/validation/prs_panel_fit.json", bool(f["panels"])),
               ("Change audit record", "validation/change_audit_record.json", bool(f["audit"])), ("Limitations register", "docs/LIMITATIONS.md", bool(f["limits"]))]
    rows = [[_e(name), f"<code>{_e(path)}</code>", "in this install" if present else "not in this install"] for name, path, present in records]
    return _section("sources", "Where each record comes from", _table("The records this page reads", [("Record", False), ("File", False), ("Here", False)], rows, "Sources"))


def render(f: dict, *, marker: str = "") -> str:
    """The page for `f`. Pure: the same facts give the same page."""
    body = "\n".join((_read_me(f), _giab(f), _hard(f), _ledger(f), _panels(f), _audit(f), _misses(f), _limits_section(f), _sources(f)))
    footer = ("Every figure on this page is read from a record kept with the program. This page makes no measurement of your file. " + (f"Written by {_e(marker)}." if marker else ""))
    return standalone_page.shell(title="How well each part works", eyebrow="What the program was measured against",
                                 lede="The program's agreement with public truth sets and published models, and every comparison that came out wrong, read from the records kept with it.",
                                 skip_to="truth-sets", skip_text="Skip to the measurements", body=body, footer=footer)


def write_page(folder: Path, name: str = PAGE_NAME, *, root: Path = ROOT) -> Path:
    """Make the page and write it, through the emission boundary, to `folder/name`. It holds no run data, so it is declared as having no personal content."""
    folder = Path(folder)
    if establishment() is None:                       # called alone, outside a run: this folder is the private root
        establish(established_by="report.validation_page", private_roots=[folder])
    page = reader_text(render(facts(root), marker=build_stamp.build_stamp()["marker"]))   # the write boundary every page goes through
    return emit_text(folder / name, page, writer_id="report.validation_page", artifact_kind=ArtifactKind.HTML_REPORT,
                     sensitivity=ArtifactSensitivity.NO_PERSONAL_CONTENT, rationale="a page read from the validation records kept with the program: it holds no run data")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Write validation.html from the committed validation records.")
    ap.add_argument("--out", required=True, help="the folder to write the page into")
    args = ap.parse_args(argv)
    print(write_page(Path(args.out)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
