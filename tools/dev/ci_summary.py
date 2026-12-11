# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write synthetic runs' results as Markdown for the GitHub Actions run page.

Layer: outside the product (developer tooling). CI's end-to-end steps run the pipeline on the repository's synthetic inputs
(the consumer-chip test genome and a sequencing-style gVCF of the same made-up person, each with the made-up labs in
data/test_labs.json) and keep each console log; this turns the logs and each run's `run_manifest.json` into Markdown that the
workflow appends to `$GITHUB_STEP_SUMMARY`, so GitHub shows it on the run's page. `compare` puts two runs side by side and
keeps the results that differ; `run` shows one run's key results, every result line it printed (by stage, with timestamps
and file paths removed) and the reports it wrote. Every input is made up, and the reports themselves are not uploaded.

    python -m tools.dev.ci_summary run OUTDIR --log RUN.LOG --title TITLE [--about TEXT]
    python -m tools.dev.ci_summary compare --run LABEL OUTDIR RUN.LOG --run LABEL OUTDIR RUN.LOG --title TITLE [--about TEXT]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import textwrap
from pathlib import Path

STAMP = re.compile(r"^\[\d{2}:\d{2}:\d{2}\] ?")
STAGE = re.compile(r"^Stage (\d+) of (\d+): (.*)$")
#: a line that only says where a file was written (the reports table lists the files)
SAVED_ONLY = re.compile(r"\bsaved: \S+$|^(Report|Emergency card|Start-here page|Validation page) saved\b")
#: the results the comparison lists first
KEY_RESULTS = frozenset({"Stages reached", "QC", "Clinical variants (ClinVar)", "PGx", "Carrier status", "Bloodwork", "HLA",
                         "Traits", "Allergy genetics", "Health economics", "Value of Information", "Per-finding verdicts from the modeled total",
                         "Research models", "Economic-impact analysis saved", "APOE Genotype", "Y-DNA Haplogroup", "mtDNA Haplogroup",
                         "Levine Phenotypic Age", "Biological age", "Variants matched", "Risk alleles found", "Reports written"})
#: run timings, which differ between any two runs and say nothing about the input
TIMING = re.compile(r"\(\d+(\.\d+)? s; ")
#: a number standing alone (26, 200,028, 5.26), never the digits inside a name such as CYP2C19, E3/E4 or rs117910193
NUM = re.compile(r"(?<![\w.])\d[\d,]*(?:\.\d+)?(?!\w)")
#: an absolute file path of two or more parts; a URL never matches (its slashes follow a colon, a word or a slash)
ABS_PATH = re.compile(r"(?<![\w:/.])/(?:[^\s/:\"'<>|()]+/)+([^\s/:\"'<>|()]+)")


def cell(text: str) -> str:
    """Text safe inside a Markdown table cell."""
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace("|", "\\|").strip()


def parse(log_text: str, outdir: Path) -> tuple[list[tuple[str, str]], list[tuple[str, str]], str]:
    """The run's closing results (label, value), every result line by stage (stage, line) and the stages completed."""
    here = Path.cwd()
    prefixes = sorted({str(outdir.resolve()) + "/", str(outdir) + "/", str(here.resolve()) + "/", str(here) + "/"}, key=len, reverse=True)
    closing: list[tuple[str, str]] = []
    lines: list[tuple[str, str]] = []
    stage, last, in_closing = "", "", False
    for raw in log_text.splitlines():
        text = STAMP.sub("", raw.rstrip())
        for prefix in prefixes:
            text = text.replace(prefix, "")
        text = ABS_PATH.sub(r"\1", text)             # any other absolute path (the runner's temp folder) shows as its file name
        body = text.strip()
        if not body or set(body) <= {"="} or body.endswith("...") or body.startswith(("DNA Analysis Tool", "Done! Open ")):
            continue
        m = STAGE.match(body)
        if m:
            last = f"{m.group(1)} of {m.group(2)}"
            stage = f"{m.group(1)} · {textwrap.shorten(re.split(r'[;.]', m.group(3))[0], 60, placeholder=' …')}"
            continue
        if body.startswith("Every file from this run"):
            in_closing = True
            continue
        if in_closing:
            for part in body.split(" | "):
                label, _, value = part.partition(":")
                if value.strip():
                    closing.append((label.strip(), value.strip()))
                elif closing:                         # a line with no label (the synthetic-input caveat under the age) belongs to the item above
                    closing[-1] = (closing[-1][0], f"{closing[-1][1]}; {part.strip()}")
            continue
        if stage and not SAVED_ONLY.search(body):
            lines.append((stage, body))
    return closing, lines, last


def _manifest(outdir: Path) -> list[dict]:
    try:
        outputs = json.loads((outdir / "run_manifest.json").read_text(encoding="utf-8")).get("outputs", [])
    except (OSError, ValueError):
        outputs = []
    return [o for o in outputs if (outdir / str(o.get("name", ""))).is_file()]


def summarize(outdir: Path, log_text: str, title: str, about: str = "") -> str:
    """The Markdown summary of one run."""
    closing, lines, last = parse(log_text, outdir)
    written = _manifest(outdir)
    out = [f"## {title}", ""]
    if about:
        out += [about, ""]
    out += ["| Result | Value |", "|---|---|", f"| Stages reached | {cell(last or 'not found in the log')} |"]
    out += [f"| {cell(label)} | {cell(value)} |" for label, value in closing]
    out += [f"| Reports written | {len(written)} |", ""]
    if lines:
        out += [f"<details open><summary>Every result line, by stage ({len(lines)})</summary>", "",
                "| Stage | Result |", "|---|---|"]
        shown = ""
        for stage, line in lines:
            out.append(f"| {cell(stage) if stage != shown else ''} | {cell(line)} |")
            shown = stage
        out += ["", "</details>", ""]
    if written:
        out += [f"<details><summary>Reports this run wrote ({len(written)})</summary>", "",
                "| Report | File |", "|---|---|"]
        out += [f"| {cell(str(o.get('title') or o['name']))} | `{o['name']}` |" for o in written]
        out += ["", "</details>", ""]
    return "\n".join(out) + "\n"


def facts(outdir: Path, log_text: str) -> dict[str, tuple[str, str]]:
    """key -> (label, value) for every result of a run, in order. The key lines two runs up by ignoring standalone counts and
    the input-type tag; the label and value stay as the run printed them, so a count in a label is compared and shown too."""
    closing, lines, last = parse(log_text, outdir)
    out: dict[str, tuple[str, str]] = {"stages": ("Stages reached", last), "reports": ("Reports written", str(len(_manifest(outdir))))}
    seen: dict[str, int] = {}
    for _stage, body in lines:
        label, sep, value = body.partition(":")
        if sep and len(label) <= 70:
            base, value = re.sub(r"\s*\((chip|wgs|vcf|array|sequencing)\)", "", label.strip(), flags=re.I), value.strip()
        else:
            base, value = "Note", body
        key = NUM.sub("#", base if base != "Note" else "note:" + body)
        seen[key] = seen.get(key, 0) + 1
        out[f"{key}~{seen[key]}"] = (base, value)
    for label, value in closing:
        out[f"closing:{label}"] = (label, value)
    return out


def _shown(label: str, value: str, counts_differ: bool) -> str:
    """A run's cell: its value, led by the counts in its own label when the two runs' labels differ in them."""
    nums = NUM.findall(label) if counts_differ else []
    return (", ".join(nums) + " · " if nums else "") + value


def compare(runs: list[tuple[str, Path, str]], title: str, about: str = "") -> str:
    """Two runs side by side: the results that differ (or appear in one run only)."""
    (la, da, ta), (lb, db, tb) = runs
    fa, fb = facts(da, ta), facts(db, tb)
    keys = list(fa) + [k for k in fb if k not in fa]
    rows = []
    for k in keys:
        a, b = fa.get(k), fb.get(k)
        counts_differ = bool(a and b and a[0] != b[0])
        va = _shown(a[0], a[1], counts_differ) if a else "—"
        vb = _shown(b[0], b[1], counts_differ) if b else "—"
        if k == "stages" or TIMING.sub("(", va) != TIMING.sub("(", vb):
            raw = (a or b)[0]
            rows.append((raw, NUM.sub("N", raw) if counts_differ else raw, va, vb))
    key_rows = [(shown, va, vb) for raw, shown, va, vb in rows if raw in KEY_RESULTS]
    rows = [(shown, va, vb) for _raw, shown, va, vb in rows]
    head = f"| Result | {cell(la)} | {cell(lb)} |"
    out = [f"## {title}", ""]
    if about:
        out += [about, ""]
    out += ["### Key differences", "", head, "|---|---|---|"]
    out += [f"| {cell(label)} | {cell(va) or '—'} | {cell(vb) or '—'} |" for label, va, vb in key_rows]
    out += ["", f"<details open><summary>Every result that differs ({len(rows)}; identical results are left out)</summary>", "",
            head, "|---|---|---|"]
    out += [f"| {cell(label)} | {cell(va) or '—'} | {cell(vb) or '—'} |" for label, va, vb in rows]
    out += ["", "</details>", ""]
    return "\n".join(out) + "\n"


def _read(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    one = sub.add_parser("run", help="one run's results")
    one.add_argument("outdir", type=Path, help="the folder the run wrote its reports to")
    one.add_argument("--log", type=Path, required=True, help="the run's console log")
    two = sub.add_parser("compare", help="two runs side by side")
    two.add_argument("--run", nargs=3, action="append", required=True, metavar=("LABEL", "OUTDIR", "LOG"),
                     help="a run's label, report folder and console log (give two)")
    for p in (one, two):
        p.add_argument("--title", required=True, help="the heading")
        p.add_argument("--about", default="", help="one sentence under the heading: what was run")
    args = ap.parse_args(argv)
    try:
        if args.cmd == "run":
            sys.stdout.write(summarize(args.outdir, _read(args.log), args.title, args.about))
        else:
            if len(args.run) != 2:
                ap.error("compare takes exactly two --run")
            runs = [(label, Path(d), _read(Path(log))) for label, d, log in args.run]
            sys.stdout.write(compare(runs, args.title, args.about))
    except OSError as exc:
        print(f"cannot read a run log: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
