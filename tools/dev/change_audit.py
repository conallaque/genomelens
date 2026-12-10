# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A change audit: what differs between two saved cohort runs of the same genomes, and why (Lane C, phase 3, 2026-11-24).

Layer: outside the product (developer tooling), standard library only. The release candidate must not change a number, a finding or a label for a reason nobody
can name: the unit tests cannot see a silent regression across fifty real genomes, and this can. Two folders of saved output, made from the SAME inputs by the old code
(the `v1.11` tag) and the new code, are compared genome by genome, and **every difference must be explained by a named cause; a difference with no cause is an error**.

    python -m tools.dev.change_audit compare BEFORE AFTER --causes 'build-notes/change-audit/causes-*.md' --out REPORT_DIR [--files a.json,b.json] [--all-json] [--order] [--ids ids.txt | --common]
                                   [--record RECORD.json --build-before TAG --build-after COMMIT [--date YYYY-MM-DD]]      also write the small record a page can show (counts and cause titles only)
    python -m tools.dev.change_audit causes 'build-notes/change-audit/causes-*.md'          check the catalogs parse, and list the causes
    python -m tools.dev.change_audit paths FILE.json [--grep TEXT]                          the field paths a record has, as a cause is written against them (with counts and types)
    python -m tools.dev.change_audit status RUN_ROOT [--ids ids.txt]                        which samples of a run are done, failed or missing (and their input hashes)

WHAT IS A GENOME. A folder of a run: BEFORE/<group>/<sample>/ holds that sample's outputs (`tier1_results.json`, `economics-payload.json`, `partner_export.json`, ...); the sample is
its path under the root. Both runs must hold the same samples, and each sample's input must be the same: `tier1_results.json` carries `file_hash` (the input's own hash), the cohort
runner's `summary.json` carries `input_sha256` (the SHA-256 of the input file, which the runner checked against `file_hash`), and an optional `inputs.tsv` at a root (sample, tab, SHA-256
of the input file) is compared too. A sample in one run only, or an input that differs, is an error and nothing else is said about it.

WHAT IS COMPARED. The JSON outputs that carry the figures and the findings (default: `economics-payload.json`, `tier1_results.json`, `partner_export.json`, `partner_export_v2.json`,
`variant_watch.json`, `allergy.json`, `keratoconus.json`; `--all-json` takes every JSON file, including the 40 MB gene-detection record, and the cohort runner's own `summary.json`,
which holds the run's commit, label and timings and so differs by nature), field by field. A list whose items
carry an identity (`finding_id`, `id`, `rsid`, `pathway_id`, `economic_pathway_id`, `condition_id`, `gene`, `name`, `key`, `decision`, `decision_key`, `label`, `finding`; the first that every item of BOTH lists has, uniquely) is matched by it,
so a finding that appears or disappears is ONE difference, at its list item; any other list is matched by content (the same item pairs with the same item, each once), and what is left by position, so an
item inserted in the middle is one difference and not a shift of everything after it. A reordering is no difference unless `--order` is given, which adds one difference, of kind `reordered`, at the
list's own path for each list whose common items changed their relative order (a ranking: use it for the headline lists; it needs a cause of its own, `kinds: reordered`). Numbers are equal within a relative
1e-9. Fields that are different on every RUN of the same code by nature (timestamps, durations, the run's own date) are ignored (`VOLATILE`); a stamp that changes only with the code (`metadata.build_id`,
`engine_commit`) is not: it shows as a difference and has a cause. A file that exists in one run only is a difference too
(path `<file>`). The HTML pages are not read: what they say is built from these records.

A CAUSE is written by the lane that knows it, in a catalog `causes-*.md` (any Markdown, with fenced blocks tagged `cause`):

    ```cause
    id: A-DOLLARS-2026
    title: Dollar figures restated to 2026 US dollars (D-038, D-039)
    files: economics-payload.json                      comma-separated file-name globs
    paths: findings[*].intervention_cost, reference_case.*cost*      comma-separated globs on the path, with every list item written [*]
        kinds: changed                                     changed, added, removed or reordered (comma-separated; default: the first three)
    ratio: 1.00..1.30                                  optional: for a changed number, after / before must lie in this range
    delta: -1..-1                                      optional: for a changed number, after - before must lie in this range (a count that falls by exactly one, whatever it was)
    samples: couple_parents/HG006                      optional: comma-separated globs on the sample id (`couple_parents/HG006`, or `HG006` alone); the cause explains only those genomes
    detail: one or two sentences, the decision or commit
    ```

`*` in a glob matches anything, dots and brackets included. A path glob is tried against the field's path with every list item written `[*]` AND against its raw path (`findings[F-12].cost`), so a
cause can name ONE list item: `findings[F-12].*`, or `findings[*DPYD*].*` for every item whose key contains DPYD (a glob with `[*]` still means any item, also beside a named one:
`entries[*].heor.external_cea[allopurinol_jutkowitz].caveat`). A difference is explained by every cause that matches its file, its path, its kind and (when given) its ratio, its delta and its samples. The report lists the
causes with how many differences each explained, any cause that explained nothing (stale), and every difference with no cause. The exit code is 1 when there is an unexplained
difference or an error, so that it can gate a release.
"""
from __future__ import annotations

import argparse
import datetime
import functools
import glob
import json
import re
import statistics
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from core.record_diff import VOLATILE, diff_json
from core.record_diff import is_number as _is_number

DEFAULT_FILES = ("economics-payload.json", "tier1_results.json", "partner_export.json", "partner_export_v2.json", "variant_watch.json", "allergy.json", "keratoconus.json")
_ITEM = re.compile(r"\[[^\]]*\]")
_SHOW = 140
#: floating-point slack when after - before is compared with a cause's `delta` band (a count that fell by one is -1.0 to within this)
_DELTA_TOLERANCE = 1e-9


@dataclass(frozen=True, eq=False)
class Diff:
    sample: str
    file: str
    path: str                 # `findings[F-12].intervention_cost`, or `` for a whole file
    kind: str                 # changed | added | removed
    before: object = None
    after: object = None

    @property
    def pattern(self) -> str:
        """The path with every list item written `[*]`, which is what a cause is written against."""
        return _ITEM.sub("[*]", self.path)

    @property
    def ratio(self) -> float | None:
        if self.kind == "changed" and _is_number(self.before) and _is_number(self.after) and self.before not in (0, 0.0):
            return self.after / self.before
        return None

    @property
    def delta(self) -> float | None:
        """after - before for a changed number (a count that fell by one is -1 whatever the count was), else None."""
        if self.kind == "changed" and _is_number(self.before) and _is_number(self.after):
            return float(self.after) - float(self.before)
        return None


@functools.cache
def _glob(pattern: str) -> re.Pattern[str]:
    """A glob as a regular expression: `*` is anything, the marker `[*]` is itself (a list item), and everything else is literal; the whole path must match."""
    parts = pattern.split("[*]")
    return re.compile(r"\[\*\]".join(".*".join(re.escape(piece) for piece in part.split("*")) for part in parts), re.S)


@functools.cache
def _glob_raw(pattern: str) -> re.Pattern[str]:
    """A glob as a regular expression for the RAW path (`findings[F-12].cost`): `*` is anything, and the marker `[*]` is any ONE list item, so a glob can mix the marker with a named item:
    `entries[*].heor.external_cea[allopurinol_jutkowitz].caveat` is that item inside any entry."""
    parts = pattern.split("[*]")
    return re.compile(r"\[[^\]]*\]".join(".*".join(re.escape(piece) for piece in part.split("*")) for part in parts), re.S)


@dataclass
class Cause:
    id: str
    title: str
    files: tuple[str, ...]
    paths: tuple[str, ...]
    kinds: tuple[str, ...] = ("changed", "added", "removed")
    ratio: tuple[float, float] | None = None
    detail: str = ""
    source: str = ""
    explained: int = 0
    delta: tuple[float, float] | None = None      # after - before for a changed number (a count that falls by exactly one: -1..-1)
    samples: tuple[str, ...] = ()                 # globs on the sample id; empty means every genome

    def matches(self, diff: Diff) -> bool:
        if diff.kind not in self.kinds or not any(_glob(g).fullmatch(diff.file) for g in self.files):
            return False
        if self.samples and not any(_glob(g).fullmatch(diff.sample) or _glob(g).fullmatch(diff.sample.rsplit("/", 1)[-1]) for g in self.samples):
            return False
        target = diff.pattern or "<file>"
        if not any(_glob(g).fullmatch(target) or (diff.path and _glob_raw(g).fullmatch(diff.path)) for g in self.paths):
            return False
        if self.ratio is not None:
            ratio = diff.ratio
            if ratio is None or not self.ratio[0] <= ratio <= self.ratio[1]:
                return False
        if self.delta is not None:
            delta = diff.delta
            return delta is not None and self.delta[0] - _DELTA_TOLERANCE <= delta <= self.delta[1] + _DELTA_TOLERANCE
        return True


@dataclass
class Audit:
    diffs: list[Diff] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    samples: list[str] = field(default_factory=list)
    compared_files: int = 0


def _short(value: object) -> str:
    text = json.dumps(value, sort_keys=True, ensure_ascii=False, default=str)
    return text if len(text) <= _SHOW else text[:_SHOW - 1] + "…"


#: a `ratio` band wider than this (relative to its low end) is not an exact factor
WIDE_BAND = 0.01
#: a `delta` band wider than this (in the number's own units) is not an exact change: a count that falls by one is `-1..-1`
WIDE_DELTA = 1.0


def _wide_ratio(c: Cause) -> bool:
    return bool(c.ratio and c.ratio[0] > 0 and c.ratio[1] / c.ratio[0] - 1 > WIDE_BAND)


def _wide_delta(c: Cause) -> bool:
    return bool(c.delta and c.delta[1] - c.delta[0] > WIDE_DELTA)


def wide_bands(causes: list[Cause]) -> list[Cause]:
    """The causes with a numeric `ratio` band wider than WIDE_BAND or a `delta` band wider than WIDE_DELTA. A restatement factor or a unit conversion is exact, so its band is a tenth of a percent, and a count
    that falls by one is `-1..-1`; a wide band explains a second change as readily as the first."""
    return [c for c in causes if _wide_ratio(c) or _wide_delta(c)]


def band_lint(c: Cause) -> str:
    """The words of one LINT line: which band is wide and by how much."""
    said = []
    if c.ratio and _wide_ratio(c):
        said.append(f"ratio {c.ratio[0]}..{c.ratio[1]} is {c.ratio[1] / c.ratio[0] - 1:.1%} wide: a deterministic change carries its exact factor")
    if c.delta and _wide_delta(c):
        said.append(f"delta {c.delta[0]}..{c.delta[1]} is {c.delta[1] - c.delta[0]:g} wide: a count that changes by a known amount carries that exact delta")
    return "; ".join(said)


# ── the catalogs ─────────────────────────────────────────────────────────────────────────────────────────────────────

_BLOCK = re.compile(r"^```cause[ \t]*\n(.*?)^```[ \t]*$", re.M | re.S)
#: the fields a cause block may have; any other is an error, because a misspelled `ratio` or `delta` would be ignored and the cause would then explain every change on its paths
_CAUSE_FIELDS = frozenset({"id", "title", "files", "paths", "kinds", "ratio", "delta", "samples", "detail"})


def _split(text: str) -> tuple[str, ...]:
    return tuple(p.strip() for p in text.split(",") if p.strip())


def _band(fields: dict[str, str], name: str, source: str) -> tuple[float, float] | None:
    """The `low..high` band a cause gives for `ratio` or `delta` (None when it gives none); ValueError names the cause and the field when the band cannot be read or has low above high."""
    text = fields.get(name)
    if not text:
        return None
    low, sep, high = text.partition("..")
    try:
        band = (float(low), float(high))
    except ValueError:
        raise ValueError(f"{source or 'catalog'}, {fields['id']}: {name} must be `low..high`, not {text!r}") from None
    if not sep or band[0] > band[1]:
        raise ValueError(f"{source or 'catalog'}, {fields['id']}: {name} must be `low..high` with low <= high")
    return band


def parse_causes(text: str, source: str = "") -> list[Cause]:
    """The causes written in one catalog; ValueError names a block that cannot be read or has no id, files or paths."""
    causes = []
    for number, match in enumerate(_BLOCK.finditer(text), 1):
        fields: dict[str, str] = {}
        for line in match.group(1).splitlines():
            if line.strip() and not line.lstrip().startswith("#"):
                key, sep, value = line.partition(":")
                if not sep:
                    raise ValueError(f"{source or 'catalog'}, cause block {number}: {line!r} is not `key: value`")
                fields[key.strip().lower()] = re.sub(r"\s+#.*$", "", value).strip()
        unknown = sorted(set(fields) - _CAUSE_FIELDS)
        if unknown:
            raise ValueError(f"{source or 'catalog'}, cause block {number}: unknown field {', '.join(unknown)} (a misspelled band would be ignored and the cause would explain anything); the fields are {', '.join(sorted(_CAUSE_FIELDS))}")
        missing = [k for k in ("id", "files", "paths") if not fields.get(k)]
        if missing:
            raise ValueError(f"{source or 'catalog'}, cause block {number}: missing {', '.join(missing)}")
        kinds = _split(fields.get("kinds", "changed, added, removed"))
        bad = [k for k in kinds if k not in ("changed", "added", "removed", "reordered")]
        if bad:
            raise ValueError(f"{source or 'catalog'}, {fields['id']}: unknown kind {bad}")
        ratio = _band(fields, "ratio", source)
        delta = _band(fields, "delta", source)
        causes.append(Cause(fields["id"], fields.get("title", ""), _split(fields["files"]), _split(fields["paths"]), kinds, ratio, fields.get("detail", ""), source, delta=delta, samples=_split(fields.get("samples", ""))))
    ids = [c.id for c in causes]
    if len(ids) != len(set(ids)):
        raise ValueError(f"{source or 'catalog'}: a cause id is used twice: {sorted({i for i in ids if ids.count(i) > 1})}")
    return causes


def load_causes(patterns: list[str]) -> list[Cause]:
    """Every cause of every catalog file the patterns name (a pattern may be a file or a glob); the same id in two catalogs is an error."""
    causes: list[Cause] = []
    for pattern in patterns:
        for name in sorted(glob.glob(str(Path(pattern).expanduser()))):
            causes += parse_causes(Path(name).read_text(encoding="utf-8"), Path(name).name)
    seen: dict[str, str] = {}
    for c in causes:
        if c.id in seen:
            raise ValueError(f"cause {c.id} is in {seen[c.id]} and in {c.source}")
        seen[c.id] = c.source
    return causes


# ── the two runs ─────────────────────────────────────────────────────────────────────────────────────────────────────

def find_samples(root: Path) -> dict[str, Path]:
    """{sample: folder}: every folder under `root` that holds a `tier1_results.json` or an `economics-payload.json`; the sample is its path under the root."""
    found: dict[str, Path] = {}
    for marker in ("tier1_results.json", "economics-payload.json"):
        for path in sorted(root.rglob(marker)):
            found.setdefault(path.parent.relative_to(root).as_posix() or ".", path.parent)
    return found


def _read_inputs(root: Path) -> dict[str, str]:
    table = root / "inputs.tsv"
    if not table.is_file():
        return {}
    return {line.split("\t")[0]: line.split("\t")[1].strip() for line in table.read_text().splitlines() if line.count("\t") >= 1}


def _input_hash(folder: Path) -> str | None:
    try:
        return str(json.loads((folder / "tier1_results.json").read_text()).get("file_hash") or "") or None
    except (OSError, ValueError):
        return None


def _input_sha(folder: Path) -> str | None:
    try:
        return str(json.loads((folder / "summary.json").read_text()).get("input_sha256") or "") or None
    except (OSError, ValueError):
        return None


def compare(before: Path, after: Path, files: tuple[str, ...] | None = DEFAULT_FILES, all_json: bool = False, order: bool = False, ids: set[str] | None = None) -> Audit:
    """Compare two runs; see the module's description. `files=None` or `all_json` takes every JSON file of each sample; `order` also reports a list whose items changed their relative order;
    `ids` limits the comparison to the samples with these names (the others are not looked at, so a run of one genome can be compared with a root of fifty)."""
    audit = Audit()
    a, b = find_samples(before), find_samples(after)
    if ids is not None:
        a, b = ({s: f for s, f in found.items() if Path(s).name in ids} for found in (a, b))
    for sample in sorted(set(a) - set(b)):
        audit.errors.append(f"{sample}: in the first run only")
    for sample in sorted(set(b) - set(a)):
        audit.errors.append(f"{sample}: in the second run only")
    inputs_a, inputs_b = _read_inputs(before), _read_inputs(after)
    for sample in sorted(set(a) & set(b)):
        ha, hb = _input_hash(a[sample]), _input_hash(b[sample])
        if ha and hb and ha != hb:
            audit.errors.append(f"{sample}: the two runs read different inputs (file_hash {ha} against {hb})")
            continue
        sa, sb = _input_sha(a[sample]), _input_sha(b[sample])
        if sa and sb and sa != sb:
            audit.errors.append(f"{sample}: the two runs read different inputs (summary.json input_sha256 {sa[:12]} against {sb[:12]})")
            continue
        if sample in inputs_a and sample in inputs_b and inputs_a[sample] != inputs_b[sample]:
            audit.errors.append(f"{sample}: inputs.tsv names different input hashes ({inputs_a[sample][:12]} against {inputs_b[sample][:12]})")
            continue
        audit.samples.append(sample)
        names = {p.name for p in list(a[sample].glob("*.json")) + list(b[sample].glob("*.json"))} if (all_json or files is None) else set(files)
        for name in sorted(names):
            fa, fb = a[sample] / name, b[sample] / name
            if not fa.is_file() and not fb.is_file():
                continue
            audit.compared_files += 1
            if not fa.is_file() or not fb.is_file():
                audit.diffs.append(Diff(sample, name, "", "added" if fb.is_file() else "removed"))
                continue
            try:
                ja, jb = json.loads(fa.read_text(encoding="utf-8")), json.loads(fb.read_text(encoding="utf-8"))
            except ValueError as e:
                audit.errors.append(f"{sample}/{name}: not readable as JSON ({e})")
                continue
            audit.diffs += [Diff(sample, name, p, k, x, y) for p, k, x, y in diff_json(ja, jb, order=order)]
    return audit


def field_paths(record: object) -> dict[str, dict[str, int]]:
    """{pattern: {type name: how many}} for every leaf of a parsed record, a pattern being the path a cause is written against (keys joined with `.`, every list item `[*]`)."""
    found: dict[str, dict[str, int]] = {}

    def walk(x: object, path: str) -> None:
        if isinstance(x, dict) and x:
            for key, value in x.items():
                if str(key) not in VOLATILE:
                    walk(value, f"{path}.{key}" if path else str(key))
        elif isinstance(x, list) and x:
            for item in x:
                walk(item, f"{path}[*]")
        else:
            kind = "null" if x is None else "bool" if isinstance(x, bool) else "number" if _is_number(x) else "text" if isinstance(x, str) else "empty list" if isinstance(x, list) else "empty object"
            counts = found.setdefault(path or "<file>", {})
            counts[kind] = counts.get(kind, 0) + 1

    walk(record, "")
    return found


def parse_ids(text: str) -> list[str]:
    """The sample ids of an ids file: lines `group: id id id ...`, comments with `#`; the ids in order."""
    ids: list[str] = []
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if ":" in line:
            ids += line.partition(":")[2].split()
    return ids


def run_status(root: Path, ids: list[str] | None = None) -> tuple[list[tuple[str, str, str, str]], list[str]]:
    """What a cohort run holds: ([(sample, state, seconds, input sha), ...], the ids it lacks). A sample is `ok` when its `summary.json` says status ok and exit 0 and the input hash
    the runner checked (`hash_ok`); anything else that has a `summary.json` is `failed`; a folder with no summary is `unfinished`."""
    rows: list[tuple[str, str, str, str]] = []
    seen: set[str] = set()
    for folder in sorted({p.parent for p in root.rglob("run.log")} | {p.parent for p in root.rglob("summary.json")}):
        sample = folder.name
        seen.add(sample)
        try:
            s = json.loads((folder / "summary.json").read_text())
        except (OSError, ValueError):
            rows.append((sample, "unfinished", "", ""))
            continue
        good = s.get("status") == "ok" and s.get("exit") == 0 and s.get("hash") == "hash_ok"
        rows.append((sample, "ok" if good else "failed", str(s.get("seconds", "")), str(s.get("input_sha256", ""))[:12]))
    return rows, [i for i in (ids or []) if i not in seen]


def explain(audit: Audit, causes: list[Cause]) -> tuple[dict[Diff, list[str]], list[Diff]]:
    """{difference: ids of the causes that explain it} and the differences nothing explains."""
    explained: dict[Diff, list[str]] = {}
    unexplained: list[Diff] = []
    for d in audit.diffs:
        hits = [c for c in causes if c.matches(d)]
        for c in hits:
            c.explained += 1
        if hits:
            explained[d] = [c.id for c in hits]
        else:
            unexplained.append(d)
    return explained, unexplained


# ── the report ───────────────────────────────────────────────────────────────────────────────────────────────────────

def _group(diffs: list[Diff]) -> dict[tuple[str, str, str], list[Diff]]:
    groups: dict[tuple[str, str, str], list[Diff]] = defaultdict(list)
    for d in diffs:
        groups[(d.file, d.pattern or "<file>", d.kind)].append(d)
    return groups


def _movement(rows: list[Diff]) -> str:
    ratios = [r.ratio for r in rows if r.ratio is not None]
    if not ratios:
        return ""
    return f"ratio min {min(ratios):.4g}, median {statistics.median(ratios):.4g}, max {max(ratios):.4g}"


def render(audit: Audit, causes: list[Cause], explained: dict[Diff, list[str]], unexplained: list[Diff], max_rows: int = 40) -> str:
    lines = ["# Change audit", "",
             f"{len(audit.samples)} genomes compared ({audit.compared_files} files); {len(audit.diffs)} differences: **{len(audit.diffs) - len(unexplained)} explained, "
             f"{len(unexplained)} with no cause**; {len(audit.errors)} errors.", ""]
    if audit.errors:
        lines += ["## Errors (not differences: the comparison could not be made)", ""] + [f"- {e}" for e in audit.errors] + [""]
    lines += ["## Differences with no cause (each one is an error for the ledger)", ""]
    if not unexplained:
        lines += ["None.", ""]
    else:
        lines += ["| File | Path | Kind | Genomes | Instances | Example (genome: before -> after) | Movement |", "|---|---|---|---|---|---|---|"]
        groups = sorted(_group(unexplained).items(), key=lambda kv: (-len({d.sample for d in kv[1]}), kv[0]))
        for (file, pattern, kind), rows in groups[:max_rows]:
            ex = rows[0]
            lines.append(f"| `{file}` | `{pattern}` | {kind} | {len({d.sample for d in rows})} | {len(rows)} | {ex.sample}: `{_short(ex.before)}` -> `{_short(ex.after)}` | {_movement(rows)} |")
        if len(groups) > max_rows:
            lines.append(f"\n({len(groups) - max_rows} more groups; every difference is in `differences.tsv`.)")
        lines.append("")
    lines += ["## Causes and what each explained", "", "| Cause | Explained | Title | Source |", "|---|---|---|---|"]
    lines += [f"| `{c.id}` | {c.explained} | {c.title} | {c.source} |" for c in causes] or ["| (no catalog was given) | | | |"]
    stale = [c.id for c in causes if c.explained == 0]
    lines += ["", f"Causes that explained nothing (stale, or the change did not happen): {', '.join(stale) if stale else 'none'}.", "", "## Explained differences, by field", "",
              "| File | Path | Kind | Genomes | Instances | Causes | Movement |", "|---|---|---|---|---|---|---|"]
    for (file, pattern, kind), rows in sorted(_group(list(explained)).items(), key=lambda kv: -len(kv[1]))[:max_rows]:
        ids = sorted({i for r in rows for i in explained[r]})
        lines.append(f"| `{file}` | `{pattern}` | {kind} | {len({d.sample for d in rows})} | {len(rows)} | {', '.join(ids)} | {_movement(rows)} |")
    return "\n".join(lines) + "\n"


def write_report(out: Path, audit: Audit, causes: list[Cause], explained: dict[Diff, list[str]], unexplained: list[Diff]) -> None:
    out.mkdir(parents=True, exist_ok=True)
    (out / "report.md").write_text(render(audit, causes, explained, unexplained), encoding="utf-8")
    rows = ["sample\tfile\tpath\tkind\tcauses\tbefore\tafter"]
    for d in audit.diffs:
        rows.append("\t".join([d.sample, d.file, d.path, d.kind, ",".join(explained.get(d, [])) or "UNEXPLAINED", _short(d.before), _short(d.after)]))
    (out / "differences.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    (out / "samples.txt").write_text("\n".join(audit.samples) + "\n", encoding="utf-8")


#: The version of the record `--record` writes (`validation/change_audit_record.json`).
RECORD_FORMAT = 1
#: A genome identifier of the public sets the audit runs on (a 1000 Genomes, Genome in a Bottle or Personal Genome Project name).
_GENOME_ID = re.compile(r"\b(?:HG|NA|GM)\d{3,6}\b|\bhu[0-9A-Fa-f]{6}\b")
#: Text that is a place on a disk, not a description.
_A_PATH = re.compile(r"/(?:Users|private|var|tmp|home|Volumes)/|~/")
#: What a build label may be: a tag or a short commit, never a path.
_LABEL = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,39}")
_DATE = re.compile(r"\d{4}-\d{2}-\d{2}")
#: The one entry that stands for every cause written for a single genome (its id or its title names the genome).
FOLDED_ID = "PER-GENOME"
FOLDED_TITLE = "Changes whose cause is written for one genome (each is named in the audit's own report, not in this record)"


def audit_record(audit: Audit, causes: list[Cause], explained: dict[Diff, list[str]], unexplained: list[Diff], build_before: str, build_after: str, date: str) -> dict:
    """The record of one audit that a page can show: how many genomes were compared, how many fields differ, how many of those carry a named cause and how many do not, and each cause that
    explained something with its title and the number it explained. Counts and the titles of the causes, nothing else: no genome identifier, no path, no value, so that it can be committed
    and shown. A cause written for ONE genome (its id or its title holds a public sample id, one of the sample ids of this audit, or a place on a disk) is not listed; the differences such
    causes explain are counted once, in the single entry `PER-GENOME`, which names none. A build label that is not a tag or a short commit, or a date that is not one, is refused."""
    for what, label in (("build_before", build_before), ("build_after", build_after)):
        if not _LABEL.fullmatch(label):
            raise ValueError(f"{what} must be a tag or a short commit (letters, digits, dot, dash, underscore), not {label!r}")
    if not _DATE.fullmatch(date):
        raise ValueError(f"the date must be YYYY-MM-DD, not {date!r}")
    names = {part for sample in audit.samples for part in (sample, sample.rsplit("/", 1)[-1]) if part}

    def names_one(text: str) -> bool:
        return bool(_GENOME_ID.search(text) or _A_PATH.search(text) or any(re.search(rf"(?<![A-Za-z0-9]){re.escape(n)}(?![A-Za-z0-9])", text) for n in names))

    shown = [c for c in causes if c.explained > 0]
    folded = {c.id for c in shown if names_one(c.id) or names_one(c.title)}
    entries = [{"id": c.id, "title": c.title, "explained": c.explained} for c in shown if c.id not in folded]
    if folded:
        entries.append({"id": FOLDED_ID, "title": FOLDED_TITLE, "explained": sum(1 for ids in explained.values() if folded.intersection(ids))})
    entries.sort(key=lambda e: (-e["explained"], e["id"]))
    return {"format": RECORD_FORMAT, "date": date, "build_before": build_before, "build_after": build_after,
            "genomes": len(audit.samples), "differences": len(audit.diffs), "explained": len(audit.diffs) - len(unexplained), "unexplained": len(unexplained), "causes": entries}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compare", help="compare two saved cohort runs")
    c.add_argument("before", type=Path)
    c.add_argument("after", type=Path)
    c.add_argument("--causes", action="append", default=[], help="a catalog file or glob (repeatable)")
    c.add_argument("--out", type=Path, required=True)
    c.add_argument("--files", default=",".join(DEFAULT_FILES), help="comma-separated JSON file names to compare")
    c.add_argument("--all-json", action="store_true", help="every JSON file of each sample (the gene-detection record is 40 MB)")
    c.add_argument("--order", action="store_true", help="also report a list whose items changed their relative order (a ranking), as a difference of kind `reordered`")
    c.add_argument("--ids", type=Path, help="compare only the samples named in this ids file (the format of `status --ids`)")
    c.add_argument("--common", action="store_true", help="compare only the samples that are finished (`ok`) in BOTH runs, to look at a run in progress; the final audit must not use it")
    c.add_argument("--record", type=Path, help="also write the small record of this audit (counts and cause titles only; needs --build-before and --build-after); nothing is written when the comparison had errors")
    c.add_argument("--build-before", help="the tag or short commit of the BEFORE build, for the record")
    c.add_argument("--build-after", help="the tag or short commit of the AFTER build, for the record")
    c.add_argument("--date", default=None, help="the date of the audit for the record, YYYY-MM-DD (default: today)")
    pa = sub.add_parser("paths", help="list the field paths of a JSON record, as a cause is written against them")
    pa.add_argument("file", type=Path)
    pa.add_argument("--grep", default="", help="only the paths containing this text (case does not matter)")
    k = sub.add_parser("causes", help="check that the catalogs parse and list them")
    k.add_argument("patterns", nargs="+")
    k.add_argument("--lint", action="store_true", help=f"also list the causes whose `ratio` band is wider than {WIDE_BAND:.0%} or whose `delta` band is wider than {WIDE_DELTA:g}: a deterministic change should carry its exact factor or delta")
    st = sub.add_parser("status", help="which samples of a cohort run are done, failed or missing")
    st.add_argument("root", type=Path)
    st.add_argument("--ids", type=Path, help="a file of `group: id id ...` lines naming every sample the run should hold")
    args = ap.parse_args(argv)
    if args.cmd == "compare" and args.record and not (args.build_before and args.build_after):
        ap.error("--record needs --build-before and --build-after")
    if args.cmd == "paths":
        try:
            record = json.loads(args.file.read_text(encoding="utf-8"))
        except (OSError, ValueError) as e:
            print(f"{args.file}: not readable as JSON ({e})", file=sys.stderr)
            return 2
        for pattern, counts in sorted(field_paths(record).items()):
            if args.grep.lower() in pattern.lower():
                print(f"{sum(counts.values()):6d}  {'/'.join(sorted(counts)):<12s}  {pattern}")
        return 0
    if args.cmd == "status":
        rows, missing = run_status(args.root, parse_ids(args.ids.read_text()) if args.ids else None)
        for sample, state, seconds, sha in rows:
            print(f"{sample:12s} {state:11s} {seconds:>7s} s  {sha}")
        counts = {s: sum(1 for r in rows if r[1] == s) for s in ("ok", "failed", "unfinished")}
        print(f"{counts['ok']} ok, {counts['failed']} failed, {counts['unfinished']} unfinished, {len(missing)} missing" + (f": {' '.join(missing)}" if missing else ""))
        return 0 if not (counts["failed"] or counts["unfinished"] or missing) else 1
    try:
        if args.cmd == "causes":
            found = load_causes(args.patterns)
            for cause in found:
                print(f"{cause.id}\t{cause.source}\t{cause.title}")
            if args.lint:
                for cause in wide_bands(found):
                    print(f"LINT\t{cause.id}\t{cause.source}\t{band_lint(cause)}")
            return 0
        causes = load_causes(args.causes)
    except ValueError as e:
        print(f"catalog error: {e}", file=sys.stderr)
        return 2
    ids = set(parse_ids(args.ids.read_text())) if args.ids else None
    if args.common:
        done = [{s for s, state, _, _ in run_status(root)[0] if state == "ok"} for root in (args.before, args.after)]
        skipped = (set.union(*done) - set.intersection(*done)) if ids is None else ((set.union(*done) & ids) - set.intersection(*done))
        ids = set.intersection(*done) if ids is None else set.intersection(*done) & ids
        print(f"--common: {len(ids)} samples are finished in both runs; {len(skipped)} are not and are not compared" + (" (" + " ".join(sorted(skipped)) + ")" if skipped else ""))
    audit = compare(args.before, args.after, tuple(f for f in args.files.split(",") if f), args.all_json, args.order, ids)
    explained, unexplained = explain(audit, causes)
    write_report(args.out, audit, causes, explained, unexplained)
    print(f"{len(audit.samples)} genomes; {len(audit.diffs)} differences, {len(unexplained)} with no cause; {len(audit.errors)} errors; report in {args.out}")
    if args.record:
        if audit.errors:
            print(f"no record written: the comparison had {len(audit.errors)} errors, so it is not a record of an audit", file=sys.stderr)
            return 1
        try:
            summary = audit_record(audit, causes, explained, unexplained, args.build_before, args.build_after, args.date or datetime.date.today().isoformat())
        except ValueError as e:
            print(f"no record written: {e}", file=sys.stderr)
            return 2
        args.record.parent.mkdir(parents=True, exist_ok=True)
        args.record.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"record: {args.record} ({len(summary['causes'])} causes)")
    return 1 if (unexplained or audit.errors) else 0


if __name__ == "__main__":
    sys.exit(main())
