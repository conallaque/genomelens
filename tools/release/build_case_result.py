# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build case results (HTML, JSON and optionally PDF) from structured records.

    python3 -m tools.build_case_result --records records.json --out DIR \\
        [--provider NAME] [--prepared YYYY-MM-DD] [--notice-file FILE] \\
        [--footer-file FILE] [--pdf]

`records.json` is one record or a list; see `econ.case_result.CaseRecord` and
`examples/case_result/synthetic_records.json`.

The records are a partner's patient-level facts and the results are
partner-confidential, so this tool:

  * requires `--out` and refuses a directory inside the repository, where a
    confidential result could be committed by accident;
  * declares `--out` a private root and writes only through the artifact
    emission boundary (the same boundary every production writer uses);
  * validates every record before writing any file, so a bad record cannot
    leave a half-built set behind.

`--provider` names who supplied the patient facts and is printed on the
category labels ("<NAME>-PROVIDED FACT"); the code carries no partner name.
`--notice-file` is plain text printed at the top and `--footer-file` plain text
printed on every page: the legal wording is the project's, printed verbatim and
never generated here. Paragraphs are separated by a blank line.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_case_result` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_case_result"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_case_result", _sys.modules[__name__])

import argparse
import datetime
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _slug(label: str, index: int, used: set) -> str:
    s = re.sub(r"[^A-Za-z0-9._-]+", "-", label).strip("-.")[:60] or f"case{index}"
    base, n = s, 2
    while s in used:                     # two records may share a label
        s, n = f"{base}-{n}", n + 1
    used.add(s)
    return s


def _inside_repo(out: Path) -> bool:
    return out == ROOT or ROOT in out.parents


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--records", required=True, help="JSON file: one record or a list")
    ap.add_argument("--out", required=True,
                    help="directory to write into; must be outside the repository")
    ap.add_argument("--provider", default="Partner",
                    help="who supplied the patient facts (printed on the labels)")
    ap.add_argument("--prepared", default="",
                    help="date printed on the document (default: today)")
    ap.add_argument("--notice-file", default="",
                    help="plain-text notice printed at the top (the owner's wording)")
    ap.add_argument("--footer-file", default="",
                    help="plain-text footer printed on every page (the owner's wording)")
    ap.add_argument("--pdf", action="store_true",
                    help="also write a PDF through headless Chrome, if installed")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    from core import artifact_emission as ae
    from econ.research.case_result import CaseRecord, RecordError, run_case
    from report.case_result_html import render_case_html

    out = Path(args.out).expanduser().resolve()
    if _inside_repo(out):
        print(f"refusing to write inside the repository ({out}): a partner-"
              f"confidential result could be committed. Choose a directory "
              f"outside {ROOT}.", file=sys.stderr)
        return 2

    try:
        raw = json.loads(Path(args.records).expanduser().read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        print(f"cannot read records: {exc}", file=sys.stderr)
        return 2
    items = raw if isinstance(raw, list) else [raw]
    records, errors = [], []
    for i, d in enumerate(items, 1):
        try:
            records.append(CaseRecord.from_dict(d))
        except RecordError as exc:
            errors.append(f"record {i}: {exc}")
    if errors or not records:
        for e in errors or ["no records"]:
            print(e, file=sys.stderr)
        return 2

    notice = ""
    if args.notice_file:
        try:
            notice = Path(args.notice_file).expanduser().read_text(encoding="utf-8")
        except OSError as exc:
            print(f"cannot read the notice file: {exc}", file=sys.stderr)
            return 2
    footer = ""
    if args.footer_file:
        try:
            footer = Path(args.footer_file).expanduser().read_text(encoding="utf-8")
        except OSError as exc:
            print(f"cannot read the footer file: {exc}", file=sys.stderr)
            return 2
    prepared = args.prepared or datetime.date.today().isoformat()

    ae.establish(established_by="tools.build_case_result", private_roots=(out,),
                 classification=ae.DataClassification.PRIVATE_PERSONAL)
    if ae.is_cloud_synced(out) and not args.quiet:
        print(f"warning: {out} is inside a cloud-synced folder; a confidential "
              f"result written here is copied off this machine.", file=sys.stderr)

    used: set = set()
    for i, rec in enumerate(records, 1):
        result = run_case(rec)
        stem = f"case-result_{_slug(rec.label, i, used)}"
        html_path = out / f"{stem}.html"
        ae.emit_text(html_path,
                     render_case_html(result, provider=args.provider,
                                      prepared=prepared, notice=notice,
                                      footer=footer),
                     writer_id="tools.build_case_result.html",
                     artifact_kind=ae.ArtifactKind.HTML_REPORT)
        ae.emit_json(out / f"{stem}.json", result,
                     writer_id="tools.build_case_result.json",
                     artifact_kind=ae.ArtifactKind.JSON_PAYLOAD)
        msg = ""
        if args.pdf:
            from core.pdf_export import html_to_pdf_chrome
            msg = " | " + html_to_pdf_chrome(html_path, out / f"{stem}.pdf").strip()
        if not args.quiet:
            h = result.get("headline") or {}
            icer = (h.get("icer") or {}).get("icer")
            nmb = h.get("nmb")
            print(f"{rec.label}: {result['status']}"
                  + (f", NMB ${nmb:,.0f}" if nmb is not None else "")
                  + (f", ICER ${icer:,.0f}/QALY" if icer is not None else "")
                  + f" -> {html_path.name}{msg}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
