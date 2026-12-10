# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Golden synthetic run: proves a behavior-preserving change left every output identical.

Layer: outside the product (developer tooling). Runs the CI command on the repository's synthetic test genome
(`data/test_genome.txt`, not a real person) with the local model off, blanks only volatile fields (timestamps, the run's
date and year, the build id's commit hash and time, the output folder path, and the ClinVar release's date and row count,
which the weekly refresh moves), and compares SHA-256 checksums with `validation/golden/synthetic_no_ai.sha256`.

    python -m tools.dev.golden check                  run and compare with the record (about 40 seconds)
    python -m tools.dev.golden check --keep DIR       also keep the normalized outputs in DIR for diffing
    python -m tools.dev.golden check --bare           the same on a fresh clone, which has no reference data
    python -m tools.dev.golden record                 rewrite the record (only after a reviewed, intended value change)
    python -m tools.dev.golden record --bare          rewrite the bare record, in a checkout with no reference data
    python -m tools.dev.golden normalize RUN OUT      normalize an existing run folder
    python -m tools.dev.golden check --report-mode summary     the same for one report mode (comprehensive is the default; the other two are `professional` and `summary`)
    python -m tools.dev.golden record --report-mode summary    seed or rewrite that mode's record (`validation/golden/synthetic_no_ai_summary.sha256`, and `..._summary_bare.sha256` with --bare)

The outputs depend on the locally installed reference data (`reference/`), so the record is valid for one machine's
reference set. A fresh clone has none: its run leaves out what needs the downloads (the PGS Catalog scores, the
ClinVar table details), so it has its own record, `validation/golden/synthetic_no_ai_bare.sha256`, which holds for
the Python environment that made it (another Python or library version may format some numbers differently). Each mode
refuses a checkout that does not match it, so a full record is never compared with, or overwritten by, a bare run.
A mismatch means behavior changed: rerun on the previous commit with `--keep` and diff the two folders.
"""
from __future__ import annotations

import argparse
import hashlib
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "validation" / "golden" / "synthetic_no_ai.sha256"
BARE_RECORD = ROOT / "validation" / "golden" / "synthetic_no_ai_bare.sha256"
REFERENCE = ROOT / "reference"
#: the three report modes (`core/report_modes.py`); the comprehensive one is the default and keeps the original record names
MODES = ("comprehensive", "professional", "summary")
GENOME = "data/test_genome.txt"
SKIP = {"console.log"}

VOLATILE = [
    (re.compile(r"GENOMELENS-BUILD: [0-9a-f]{7,40}(\+dirty)? \S+"), "GENOMELENS-BUILD: <commit> <time>"),
    (re.compile(r"\b[0-9a-f]{7,40}(\+dirty)?(?= \d{4}-\d{2}-\d{2}T)"), "<commit>"),
    (re.compile(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(\.\d+)?([+-]\d{2}:\d{2}|Z)?"), "<timestamp>"),
    (re.compile(r"(January|February|March|April|May|June|July|August|September|October|November|December) "
                r"\d{1,2}, \d{4} at \d{1,2}:\d{2}"), "<date-time>"),
    # A date with no time, in the reports' format: in these outputs, only the run's date (the emergency card, the
    # findings-first cover). After the date-time pattern, so a stamp with a time is blanked whole. ISO dates without
    # a time are content (source and data dates) and stay.
    (re.compile(r"(January|February|March|April|May|June|July|August|September|October|November|December) "
                r"\d{1,2}, \d{4}"), "<date>"),
    # The ClinVar release the run read, in `economics-payload.json`'s `reference_versions` (`econ/parameters/
    # reference_versions.py`: source_last_modified, distilled, rows, in that order, for each build). The weekly refresh
    # (`com.genomelens.clinvar`, Mondays) replaces the tables and moves these two values, which says nothing about the code,
    # so they are blanked (2026-11-23, C11). Only this block: each pattern needs its neighbor key, so a value of the
    # same name anywhere else, or the block with another shape, is content and stays (the check then fails, not passes).
    (re.compile(r'("source_last_modified": ")[^"]+(",\s*"distilled": )'), r"\1<release date>\2"),
    (re.compile(r'("distilled": "[^"]*",\s*"rows": )\d+'), r"\1<release rows>"),
    # The same three ClinVar values where the main report prints them, in "What this report read" (`report/pages/provenance.py`, B8):
    # each sits in its own `<span class="prov-clinvar">`, and only there is it blanked.
    (re.compile(r'(<span class="prov-clinvar">)[^<]*(</span>)'), r"\1<clinvar release>\2"),
    # The run's year in the main report's footer: the copyright line and the suggested citation (`report/assemble.py`).
    (re.compile(r'(<div class="ftr-copy">(?:Copyright )?&copy; )\d{4}\b'), r"\1<year>"),
    (re.compile(r"(<strong>Suggested citation:</strong> [^<(]*\()\d{4}(\))"), r"\1<year>\2"),
]


def record_path(mode: str = "comprehensive", *, bare: bool = False) -> Path:
    """The record of one report mode: the comprehensive record keeps its own names (`RECORD`, `BARE_RECORD`), the others carry the mode in theirs."""
    if mode == "comprehensive":
        return BARE_RECORD if bare else RECORD
    return ROOT / "validation" / "golden" / f"synthetic_no_ai_{mode}{'_bare' if bare else ''}.sha256"


def run(outdir: Path, mode: str = "comprehensive") -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, "analyze.py", GENOME, "--no-ai", "--output", str(outdir / "report.html")]
    if mode != "comprehensive":
        cmd += ["--report-mode", mode]
    with open(outdir / "console.log", "w") as log:
        done = subprocess.run(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    if done.returncode != 0:
        raise SystemExit(f"the synthetic run failed (exit {done.returncode}); see {outdir / 'console.log'}")


def normalize(run_dir: Path) -> dict[str, str]:
    out = {}
    for f in sorted(p for p in run_dir.rglob("*") if p.is_file() and p.name not in SKIP):
        text = f.read_text(errors="replace").replace(str(run_dir.resolve()), "<outdir>").replace(str(run_dir), "<outdir>")
        for rx, rep in VOLATILE:
            text = rx.sub(rep, text)
        out[str(f.relative_to(run_dir))] = text
    return out


def checksums(files: dict[str, str]) -> dict[str, str]:
    return {name: hashlib.sha256(text.encode()).hexdigest() for name, text in files.items()}


def reference_data_present() -> bool:
    """Downloaded reference data lives in folders under `reference/` (`python setup.py`); git keeps only plain files
    there, so a fresh clone has no folder in it."""
    return REFERENCE.is_dir() and any(p.is_dir() for p in REFERENCE.iterdir())


def broken_reference_links() -> list[str]:
    """Links in `reference/` to a shared store that point at nothing: a checkout that lost its data, not a fresh
    clone."""
    if not REFERENCE.is_dir():
        return []
    return sorted(p.name for p in REFERENCE.iterdir() if p.is_symlink() and not p.exists())


def read_record(path: Path = RECORD) -> dict[str, str]:
    rows = [line.split("  ", 1) for line in path.read_text().splitlines() if line and not line.startswith("#")]
    return {name: digest for digest, name in rows}


def fresh_run(mode: str = "comprehensive") -> dict[str, str]:
    with tempfile.TemporaryDirectory(prefix="genomelens-golden-") as tmp:
        run(Path(tmp) / "run", mode)
        return normalize(Path(tmp) / "run")


def keep(files: dict[str, str], where: Path) -> None:
    for name, text in files.items():
        (where / name).parent.mkdir(parents=True, exist_ok=True)
        (where / name).write_text(text)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check"); c.add_argument("--keep", type=Path)
    c.add_argument("--bare", action="store_true", help="compare with the record of a run with no reference data")
    c.add_argument("--report-mode", choices=MODES, default="comprehensive", help="the report mode to run and compare (default: comprehensive)")
    r = sub.add_parser("record")
    r.add_argument("--bare", action="store_true", help="write the record of a run with no reference data")
    r.add_argument("--report-mode", choices=MODES, default="comprehensive", help="the report mode to run and record (default: comprehensive)")
    n = sub.add_parser("normalize"); n.add_argument("run_dir", type=Path); n.add_argument("out_dir", type=Path)
    args = ap.parse_args(argv)

    if args.cmd == "normalize":
        keep(normalize(args.run_dir), args.out_dir)
        return 0
    if broken := broken_reference_links():
        print("these links in reference/ point at nothing, so this checkout is neither complete nor a fresh clone: "
              + ", ".join(broken))
        return 2
    if args.bare and reference_data_present():
        print("reference data is installed under reference/; --bare is for a checkout without it, such as a fresh "
              f"clone. Here, run `python -m tools.dev.golden {args.cmd}` without --bare.")
        return 2
    if not args.bare and not reference_data_present():
        print("no reference data under reference/ (a fresh clone?): this record needs it. "
              f"Run `python -m tools.dev.golden {args.cmd} --bare` instead.")
        return 2
    mode = args.report_mode
    record = record_path(mode, bare=args.bare)
    if args.cmd == "check" and not record.exists():
        flag = (" --report-mode " + mode if mode != "comprehensive" else "") + (" --bare" if args.bare else "")
        print(f"there is no record yet at {record.name}: seed it with `python -m tools.dev.golden record{flag}` after a reviewed run.")
        return 2
    files = fresh_run() if mode == "comprehensive" else fresh_run(mode)
    sums = checksums(files)
    if args.cmd == "record":
        record.parent.mkdir(parents=True, exist_ok=True)
        body = "".join(f"{d}  {name}\n" for name, d in sorted(sums.items()))
        what = ("in " + mode + " mode " if mode != "comprehensive" else "") + ("with no reference data installed " if args.bare else "")
        flag = (" --report-mode " + mode if mode != "comprehensive" else "") + (" --bare" if args.bare else "")
        record.write_text(f"# Normalized checksums of the synthetic no-AI run {what}"
                          f"(python -m tools.dev.golden record{flag})\n" + body)
        print(f"recorded {len(sums)} files in {record.relative_to(ROOT)}")
        return 0
    if args.keep:
        keep(files, args.keep)
    want = read_record(record)
    changed = sorted(n for n in set(want) | set(sums) if want.get(n) != sums.get(n))
    if changed:
        print("CHANGED: " + ", ".join(changed))
        return 1
    print(f"identical: {len(sums)} files match {record.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
