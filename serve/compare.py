# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Compare two runs of this runs folder: what changed in what they found, and what about the runs can explain it.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L5 entry, beside `serve/runs.py`. Product code: it reads the two runs' own records and imports only `core/` and `serve/`, never `tools/` (the diff engine is `core/record_diff.py`, the same
one the change audit uses, so the audit and the page cannot disagree about what a difference is).

A person who runs the analysis again (a newer program, a newer ClinVar release, another age) asks what moved, and why. The answer has four parts:

  * `why`: what about the two runs differs and can explain a difference, each with what it can change: the genome file, the program's build, the ClinVar release, another reference table
    the model reads, an option of the form. It lists candidates, not proven causes. When nothing recorded about the two runs differs and the results do, it says so (runs of the same program on
    the same file are meant to give the same results, so that is worth reporting);
  * `headline`: the published headline figures and counts of each run side by side, as the records state them (nothing is added up here);
  * `findings`: the findings that are new in the later run, the ones that are gone, and the ones whose figures, evidence or action changed, found by the finding's own identity;
  * `other`: every other field that differs, grouped by the field and counted, with a few examples of each.

PRIVACY. The comparison is about one person's results. It is read from the two runs' own `output/` folders, returned to the caller over the local, authenticated connection, and kept nowhere: it is
not written to disk and not logged. It carries finding names and figures, never a file path, and never the genome file's hash (only whether the two files are the same).
"""
from __future__ import annotations

import datetime as _dt
import email.utils
import json
import re
from pathlib import Path
from typing import Any

from core.record_diff import diff_json, is_number

from .runs import SECTIONS, InputError, RunStore, main_input_name

ECON = "economics-payload.json"
TIER1 = "tier1_results.json"
WATCH = "variant_watch.json"
MANIFEST = "run_manifest.json"
#: The records whose differences are listed (the manifest only names the build).
RECORDS = (ECON, TIER1, WATCH)
#: A record bigger than this is not read (the 40 MB gene-detection record is not one of the four).
MAX_BYTES = 64 << 20
#: How many groups of other differences, examples of each, and findings of each kind a comparison lists; the totals are always counted.
MAX_GROUPS = 60
MAX_EXAMPLES = 3
MAX_FINDINGS = 100
#: How many characters of a value a comparison quotes.
SHOW = 160

_ITEM = re.compile(r"\[[^\]]*\]")
_FINDING_PATH = re.compile(r"^findings\[(.+?)\](?:\.(.*))?$", re.S)

#: Option labels, from the form itself.
_LABELS = {dest: label for _section, fields in SECTIONS for dest, label in fields}

#: What a changed option can change (the page's own words; an option not listed says nothing about its effect).
_AGE_SEX = "Figures that depend on the person's age, sex or build (risk percentiles, costs, values) can change."
_OPTION_EFFECTS = {
    "age": _AGE_SEX, "sex": _AGE_SEX, "weight_kg": _AGE_SEX, "height_cm": _AGE_SEX,
    "latitude": "Vitamin D and sun-exposure figures can change.",
    "ancestry": "Ancestry-dependent figures (polygenic scores, carrier frequencies) can change.",
    "medications": "The medication review and its drug-gene findings can change.",
    "current_drugs": "The medication review and its drug-gene findings can change.",
    "planned_drugs": "The medication review and its drug-gene findings can change.",
    "already_known": "A finding the person already knows is treated differently.",
    "model": "Only the AI text changes, not a number or a finding.",
    "no_module_ai": "Only the AI text changes, not a number or a finding.",
    "narrative": "Only the narrative text changes, not a number or a finding.",
    "report_mode": "How much of the main report is written changes; no number, verdict or evidence grade does.",
    "pdf": "Only whether PDF copies are written changes.",
    "carrier_report": "Whether the carrier report is written changes.",
    "emergency_card": "Whether the emergency card is written changes.",
    "fhir": "Whether the FHIR export is written changes.",
    "assay_scope": "What the file is taken to cover changes what can be called and what is reported as not covered.",
    "assume_build": "The genome build the file is read as changes which positions its variants are at.",
    "sample": "A different sample of a multi-sample file is a different person's variants.",
    "commercial_safe": "Which data sources may be used changes, and so which predictors contribute.",
    "licensed_sources": "Which data sources may be used changes.",
    "seed": "The random draws of the uncertainty analysis change.",
    "impute": "Imputed genotypes are added or not.",
    "impute_min_r2": "Which imputed genotypes are kept changes.",
}

_PROGRAM = ("The program that made the results changed: a later build can compute a number differently, add a check, or word a finding differently.")
_UNCOMMITTED = ("Both runs name the same commit, but at least one was made from a checkout with uncommitted changes, so the two may not have run the same code.")
_CLINVAR = "ClinVar published a newer release: findings that rest on it can appear, disappear or be reclassified."
_REFERENCE = "A reference table the model reads is a different version: figures that use it can move."
_GENOME = "The two runs read different genome files, so their results describe different data."
_NO_CONTEXT = ("Nothing recorded about the two runs differs (the genome file, the program, the reference data and the options are the same), yet their results do. "
               "Runs of the same program on the same file are meant to give the same results, so this is worth reporting.")

_REFERENCE_LABELS = {
    "clinvar": "ClinVar", "clinpgx_cpic": "ClinPGx and CPIC drug-gene data", "cpic_cc0": "CPIC guideline content", "carrier_frequencies": "Carrier frequencies",
    "us_life_table": "US life table", "ssa_life_table": "Social Security life table", "cpi_medical_care": "Medical-care price index",
}
_BRIEF_KEYS = ("snapshot_date", "date_accessed", "retrieved", "data_year", "source_last_modified", "dataset_id", "artifact")

#: The headline rows: (label, record, path to the value, kind). The two totals are the report's own published pair (`qualified_economics.headline`), taken as published.
_HEADLINE = (
    ("Evidence-qualified total (model estimate)", ECON, ("qualified_economics", "headline", "evidence_qualified_total"), "money"),
    ("Assumption-driven total (model estimate)", ECON, ("qualified_economics", "headline", "assumption_driven_total"), "money"),
    ("Findings", ECON, ("findings",), "count"),
    ("Findings without a price", ECON, ("unpriced_findings",), "count"),
    ("Variants matched", TIER1, ("total_matched",), "number"),
    ("Data quality grade", TIER1, ("qc_grade",), "text"),
    ("APOE genotype", TIER1, ("apoe_genotype",), "text"),
    ("Y haplogroup", TIER1, ("y_haplogroup",), "text"),
    ("Mitochondrial haplogroup", TIER1, ("mt_haplogroup",), "text"),
)

#: The fields of a finding whose change is listed by name: (field, label, kind). Any other field of a changed finding is only counted.
_FINDING_FIELDS = (
    ("health_economic_value", "Health-economic value", "money"), ("canonical_expected_nmb", "Expected net monetary benefit", "money"),
    ("expected_qaly_gain", "Expected QALY gain", "number"), ("medical_cost_averted", "Medical cost averted", "money"),
    ("intervention_cost", "Intervention cost", "money"), ("net_cash", "Net cash", "money"),
    ("evidence_confidence", "Evidence confidence", "text"), ("provenance_tier", "Evidence tier", "text"),
    ("action_summary", "Recommended action", "text"), ("is_monetized", "Priced", "text"),
    ("reason_not_monetized", "Why it is not priced", "text"), ("value_withheld_by_policy", "Value withheld by policy", "text"),
)


#: Fields that fingerprint the person's file: whether two files are the same is said, the hash itself is never quoted (they are removed from the records before they are compared).
_HASH_KEYS = frozenset({"file_hash", "input_hash", "input_sha256", "sha256"})


def _scrub(value: Any) -> Any:
    """A record without the fields that fingerprint the person's file, at any depth."""
    if isinstance(value, dict):
        return {k: _scrub(v) for k, v in value.items() if str(k) not in _HASH_KEYS}
    if isinstance(value, list):
        return [_scrub(v) for v in value]
    return value


def _dig(obj: Any, *keys: str) -> Any:
    for key in keys:
        if not isinstance(obj, dict):
            return None
        obj = obj.get(key)
    return obj


def _show(value: Any) -> Any:
    """A value as the comparison quotes it: numbers and short text as they are, anything longer cut."""
    if value is None or isinstance(value, bool) or is_number(value):
        return value
    text = value if isinstance(value, str) else json.dumps(value, sort_keys=True, ensure_ascii=False, default=str)
    return text if len(text) <= SHOW else text[: SHOW - 1] + "…"


def _read(folder: Path, name: str) -> tuple[Any, str]:
    """(the record, "") or (None, why not): missing, too large or unreadable."""
    path = folder / "output" / name
    try:
        if not path.is_file():
            return None, "missing"
        if path.stat().st_size > MAX_BYTES:
            return None, "too large"
        return json.loads(path.read_text(encoding="utf-8")), ""
    except (OSError, ValueError):
        return None, "unreadable"


class _Side:
    """One run, as the comparison reads it."""

    def __init__(self, store: RunStore, run_id: str):
        try:
            self.run = store.read(run_id)
            self.folder = store.folder(run_id)
        except (KeyError, OSError, ValueError):
            raise InputError("That run is no longer here.") from None
        if self.run.get("state") != "succeeded" or not store.has_results(run_id):
            raise InputError("A run can be compared once it has finished and has results.")
        self.records: dict[str, Any] = {}
        self.problems: dict[str, str] = {}
        for name in (*RECORDS, MANIFEST):
            self.records[name], self.problems[name] = _read(self.folder, name)

    @property
    def econ(self) -> Any:
        return self.records[ECON]

    @property
    def tier1(self) -> Any:
        return self.records[TIER1]

    @property
    def genome(self) -> str:
        return main_input_name(self.run.get("inputs") or {})

    @property
    def build(self) -> str:
        text = _dig(self.records[MANIFEST], "build") or _dig(self.econ, "metadata", "build_id") or ""
        return re.sub(r"^GENOMELENS-BUILD:\s*", "", str(text)).strip()

    @property
    def commit(self) -> str:
        """The commit the build names, without the mark a checkout with uncommitted changes carries ("df068728+dirty 2026-11-28T00:46:35-05:00")."""
        return self.build.split("+", 1)[0].split()[0] if self.build else ""

    @property
    def uncommitted(self) -> str:
        """"" for a clean build; for a checkout with uncommitted changes the moment it was stamped (the mark is `+dirty <time>`)."""
        return self.build.split("+dirty", 1)[1].strip() or "yes" if "+dirty" in self.build else ""

    @property
    def build_text(self) -> str:
        """The build as the comparison says it: the commit, and "with uncommitted changes" when the checkout had some."""
        return f"{self.commit} with uncommitted changes" if self.uncommitted else self.build

    @property
    def report_version(self) -> str:
        return str(_dig(self.tier1, "report_version") or _dig(self.records[MANIFEST], "report_version") or "")

    @property
    def clinvar(self) -> str:
        """The ClinVar release the run read, as a date ("Nov 16, 2026"), from its variant watch, else from the reference versions its economics record."""
        stamp = _dig(self.records[WATCH], "clinvar", "source_last_modified")
        if not stamp:
            builds = _dig(self.econ, "modeled_total", "reference_versions", "clinvar")
            if isinstance(builds, dict):
                stamp = next((v.get("source_last_modified") for v in builds.values() if isinstance(v, dict) and v.get("source_last_modified")), None)
        return _date_text(stamp)

    @property
    def input_hash(self) -> str:
        return str(_dig(self.tier1, "file_hash") or "")

    def digest(self) -> dict:
        return {"id": self.run["id"], "created": self.run.get("created"), "finished": self.run.get("finished"), "genome": self.genome, "build": self.build,
                "report_version": self.report_version, "clinvar": self.clinvar, "currency": _dig(self.econ, "metadata", "currency") or "",
                "records": {name: ("present" if not self.problems[name] else self.problems[name]) for name in RECORDS}}


def _date_text(stamp: Any) -> str:
    """"Mon, 16 Nov 2026 21:45:31 GMT" or "2026-11-16" as "Nov 16, 2026"; any other text as it is."""
    text = str(stamp or "").strip()
    if not text:
        return ""
    try:
        when = email.utils.parsedate_to_datetime(text)
    except (TypeError, ValueError, IndexError):
        when = None
    if when is None and re.fullmatch(r"\d{4}-\d{2}-\d{2}.*", text):
        try:
            when = _dt.datetime.fromisoformat(text[:10])
        except ValueError:
            when = None
    return f"{when:%b} {when.day}, {when.year}" if when else text


def _brief(component: Any) -> str:
    """A reference component as one short text: its date or year when it has one."""
    if isinstance(component, dict):
        for key in _BRIEF_KEYS:
            value = component.get(key)
            if value not in (None, "", [], {}):
                if isinstance(value, list):
                    return ", ".join(str(x) for x in value)
                return _date_text(value) if "date" in key or key in ("retrieved", "source_last_modified") else str(_show(value))
        for value in component.values():                          # a dict of builds: the first that says something
            text = _brief(value)
            if text:
                return text
        return ""
    if isinstance(component, list):
        return ", ".join(str(x) for x in component)
    return str(_show(component)) if component not in (None, "") else ""


def _norm(value: Any) -> Any:
    """An option as it is compared: nothing set (absent, empty, false) is one value; a number and its text are one value."""
    if value is None or value is False or value == "" or value == [] or value == () or value == {}:
        return None
    if isinstance(value, list | tuple):
        return tuple(str(x).strip() for x in value)
    if is_number(value) and float(value) == int(value):
        return str(int(value))
    return str(value).strip()


# ── the four parts ────────────────────────────────────────────────────────────

def _why(a: _Side, b: _Side) -> tuple[bool | None, list[dict]]:
    """Whether the two runs read the same genome file, and what about them differs."""
    same = (a.input_hash == b.input_hash) if (a.input_hash and b.input_hash) else None
    items: list[dict] = []

    def add(key: str, label: str, before: Any, after: Any, effect: str) -> None:
        items.append({"key": key, "label": label, "a": before, "b": after, "effect": effect})

    if same is False:
        add("genome", "Genome file", a.genome, b.genome, _GENOME)
    if a.build and b.build and a.commit != b.commit:
        add("program", "Program version", f"{a.build_text} (report format {a.report_version})" if a.report_version else a.build_text,
            f"{b.build_text} (report format {b.report_version})" if b.report_version else b.build_text, _PROGRAM)
    elif a.build and b.build and a.build != b.build and (a.uncommitted or b.uncommitted):
        add("program", "Program version", a.build_text, b.build_text, _UNCOMMITTED)       # the same commit, but a checkout with uncommitted changes may have changed between the two runs
    elif a.report_version and b.report_version and a.report_version != b.report_version:
        add("program", "Report format", a.report_version, b.report_version, _PROGRAM)
    if a.clinvar and b.clinvar and a.clinvar != b.clinvar:
        add("clinvar", "ClinVar release", a.clinvar, b.clinvar, _CLINVAR)
    refs_a, refs_b = (_dig(s.econ, "modeled_total", "reference_versions") for s in (a, b))
    if isinstance(refs_a, dict) and isinstance(refs_b, dict):
        for component in sorted(set(refs_a) | set(refs_b)):
            if component == "clinvar" or not diff_json(refs_a.get(component), refs_b.get(component)):
                continue
            before, after = (_brief(refs.get(component)) or "not recorded" for refs in (refs_a, refs_b))
            if before == after:                                           # the same date or year on another file: say which file (a reference table's checksum is not personal)
                before, after = (f"{text} (checksum {str(_dig(refs.get(component), 'sha256') or 'not recorded')[:8]})" for text, refs in ((before, refs_a), (after, refs_b)))
            add(f"reference:{component}", _REFERENCE_LABELS.get(component, component), before, after, _REFERENCE)
    options_a, options_b = (s.run.get("options") or {} for s in (a, b))
    for dest in sorted(set(options_a) | set(options_b), key=lambda d: (list(_LABELS).index(d) if d in _LABELS else len(_LABELS), d)):
        if _norm(options_a.get(dest)) != _norm(options_b.get(dest)):
            add(f"option:{dest}", _LABELS.get(dest, dest), _show(options_a.get(dest)), _show(options_b.get(dest)), _OPTION_EFFECTS.get(dest, ""))
    return same, items


def _count(value: Any) -> int | None:
    return len(value) if isinstance(value, list) else None


def _headline(a: _Side, b: _Side) -> list[dict]:
    rows = []
    for label, record, path, kind in _HEADLINE:
        values = []
        for side in (a, b):
            value = _dig(side.records[record], *path)
            values.append(_count(value) if kind == "count" else value)
        if values[0] is None and values[1] is None:
            continue
        row = {"label": label, "kind": "number" if kind == "count" else kind, "a": _show(values[0]), "b": _show(values[1]),
               "changed": bool(diff_json(values[0], values[1])), "delta": None}
        if is_number(values[0]) and is_number(values[1]):
            row["delta"] = round(values[1] - values[0], 6)
        rows.append(row)
    return rows


def _finding_name(finding: Any, finding_id: str) -> str:
    if isinstance(finding, dict):
        name = finding.get("display_name") or " ".join(str(x) for x in (finding.get("gene"), finding.get("variant")) if x)
        if name:
            return str(_show(name))
    return finding_id


def _finding_card(finding_id: str, finding: Any) -> dict:
    finding = finding if isinstance(finding, dict) else {}
    finding_id = str(finding.get("finding_id") or finding_id)               # a list with one side empty is matched by position: the item's own id is better than its index
    return {"id": finding_id, "name": _finding_name(finding, finding_id), "gene": _show(finding.get("gene")), "category": _show(finding.get("category")),
            "value": _show(finding.get("health_economic_value")), "confidence": _show(finding.get("evidence_confidence"))}


def _findings(diffs: list[tuple[str, str, Any, Any]], a_econ: Any, b_econ: Any) -> tuple[dict, list[tuple[str, str, Any, Any]], int]:
    """The findings that are new, gone or changed, from the economics record's differences; the differences that are not about a finding; and how many differences were about one."""
    added: list[dict] = []
    removed: list[dict] = []
    changed: dict[str, dict] = {}
    rest: list[tuple[str, str, Any, Any]] = []
    fields = {field: (label, kind) for field, label, kind in _FINDING_FIELDS}
    by_id = {str(f.get("finding_id")): f for econ in (a_econ, b_econ) for f in (_dig(econ, "findings") or []) if isinstance(f, dict)}
    for path, kind, before, after in diffs:
        m = _FINDING_PATH.match(path)
        if not m:
            rest.append((path, kind, before, after))
            continue
        finding_id, field = m.group(1), m.group(2)
        if field is None and kind == "added":
            added.append(_finding_card(finding_id, after))
        elif field is None and kind == "removed":
            removed.append(_finding_card(finding_id, before))
        else:
            entry = changed.setdefault(finding_id, {**_finding_card(finding_id, by_id.get(finding_id)), "changes": [], "other_fields": 0})
            if field in fields:
                label, value_kind = fields[field]
                change = {"field": field, "label": label, "kind": value_kind, "a": _show(before), "b": _show(after), "delta": None}
                if is_number(before) and is_number(after):
                    change["delta"] = round(after - before, 6)
                entry["changes"].append(change)
            else:
                entry["other_fields"] += 1
    order = {field: i for i, (field, _label, _kind) in enumerate(_FINDING_FIELDS)}
    for entry in changed.values():
        entry["changes"].sort(key=lambda c: order.get(c["field"], 99))
    listed = sorted(changed.values(), key=lambda e: (-len(e["changes"]), e["name"]))
    return ({"added": added[:MAX_FINDINGS], "removed": removed[:MAX_FINDINGS], "changed": listed[:MAX_FINDINGS],
             "counts": {"added": len(added), "removed": len(removed), "changed": len(changed)}}, rest, len(diffs) - len(rest))


def _groups(file_diffs: list[tuple[str, tuple[str, str, Any, Any]]]) -> tuple[list[dict], int]:
    """Every difference that is not about a finding, grouped by file, field (list items written `[*]`) and kind, the biggest first."""
    groups: dict[tuple[str, str, str], list[tuple[str, Any, Any]]] = {}
    for name, (path, kind, before, after) in file_diffs:
        groups.setdefault((name, _ITEM.sub("[*]", path) or "<whole record>", kind), []).append((path, before, after))
    listed = [{"file": name, "field": pattern, "kind": kind, "count": len(rows),
               "examples": [{"path": p, "a": _show(x), "b": _show(y)} for p, x, y in rows[:MAX_EXAMPLES]]}
              for (name, pattern, kind), rows in groups.items()]
    listed.sort(key=lambda g: (-g["count"], g["file"], g["field"], g["kind"]))
    return listed[:MAX_GROUPS], max(0, len(listed) - MAX_GROUPS)


def _plain(value: Any, kind: str, currency: str) -> str:
    if value is None or value == "":
        return "not set"
    if kind == "money" and is_number(value):
        return f"{'-' if value < 0 else ''}{'$' if currency in ('', 'USD') else currency + ' '}{abs(value):,.0f}"
    if is_number(value):
        return f"{value:,}" if isinstance(value, int) else f"{value:,.2f}"
    return str(value)


def _summary(same: bool | None, why: list[dict], headline: list[dict], findings: dict, total: int, currency: str) -> list[str]:
    lines = []
    if same is True:
        lines.append("Both runs read the same genome file.")
    elif same is False:
        lines.append("The two runs read different genome files.")
    for item in why:
        if item["key"] == "genome":
            continue
        if item["a"] == item["b"]:                                           # the same words on both sides (a build that may not be the same code): say that, not "became"
            lines.append(f"{item['label']}: {_plain(item['a'], 'text', currency)} in both runs, but they may not have run the same code.")
        else:
            lines.append(f"{item['label']}: {_plain(item['a'], 'text', currency)} became {_plain(item['b'], 'text', currency)}.")
    counts = findings["counts"]
    if any(counts.values()):
        lines.append(f"{counts['added']} finding{'s' if counts['added'] != 1 else ''} added, {counts['removed']} gone, {counts['changed']} changed.")
    for row in headline:
        if row["changed"]:
            lines.append(f"{row['label']}: {_plain(row['a'], row['kind'], currency)} became {_plain(row['b'], row['kind'], currency)}.")
    lines.append("Nothing in the compared records differs." if total == 0 else f"{total:,} field{' differs' if total == 1 else 's differ'} in all.")
    if total and not why and same is not False:
        lines.append(_NO_CONTEXT)
    return lines


def _notes(a: _Side, b: _Side) -> list[str]:
    """What could not be compared, and what that leaves out."""
    out = []
    for name in RECORDS:
        before, after = a.problems[name], b.problems[name]
        if not (before or after):
            continue
        if name == WATCH:
            out.append(f"{WATCH} is not in both runs (a run without ClinVar data, or one made before the variant watch began, has none), so ClinVar's own reclassifications are not listed.")
            continue
        where = " and ".join(x for x in (f"{before} in the first run" if before else "", f"{after} in the second run" if after else "") if x)
        out.append(f"{name} is {where}, so it is not compared.")
    return out


def compare_runs(store: RunStore, a_id: str, b_id: str) -> dict:
    """What differs between two finished runs, `a` the one to compare from and `b` the one to compare to (see the module's docstring). Raises `InputError` for a run that is gone, has not
    finished, has no results, or is the same run twice."""
    if a_id == b_id:
        raise InputError("Choose two different runs to compare.")
    a, b = _Side(store, a_id), _Side(store, b_id)
    same, why = _why(a, b)
    diffs = {name: diff_json(_scrub(a.records[name]), _scrub(b.records[name])) for name in RECORDS if a.records[name] is not None and b.records[name] is not None}
    findings, diffs[ECON], n_finding_diffs = _findings(diffs.get(ECON, []), a.econ, b.econ)
    total = n_finding_diffs + sum(len(d) for d in diffs.values())
    groups, more = _groups([(name, d) for name in RECORDS for d in diffs.get(name, [])])
    headline = _headline(a, b)
    digests = (a.digest(), b.digest())
    other_total = sum(len(d) for d in diffs.values())
    return {"a": digests[0], "b": digests[1], "same_genome": same, "why": why, "summary": _summary(same, why, headline, findings, total, digests[0]["currency"] or digests[1]["currency"]),
            "headline": headline, "findings": findings, "other": {"groups": groups, "more_groups": more, "total": other_total}, "differences": total, "notes": _notes(a, b)}
