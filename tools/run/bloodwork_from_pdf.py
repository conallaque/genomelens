# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Serialize a lab PDF to GenomeLens bloodwork JSON — locally, via the one
canonical ingest boundary.

WHY THIS EXISTS RATHER THAN A TRANSCRIPTION. Everything GenomeLens does in
PERSONAL_LOCAL is built so personal health data never reaches a cloud model.
Asking an assistant to read a lab PDF and type the values back is exactly
that transmission, done by hand. This script does the extraction on the
operator's own machine instead: the PDF is opened here, the JSON is written
here, and nothing leaves.

WHAT CHANGED, AND WHY IT MATTERS MORE THAN IT LOOKS
---------------------------------------------------
This file used to be a SECOND PDF PARSER. It carried its own alias table,
its own unit rules, its own regexes and its own value-attribution logic,
none of which `core.bloodwork_ingest` knew about. Two parsers meant two
answers, and on 2026-09-23 they gave two answers to the same document:

    "Lymphocytes 32.0 %"
        core.bloodwork_ingest  ->  lymphocyte_pct = 32.0        (correct)
        this tool              ->  lymphocytes    = 32.0        (wrong)

The second mapping put a PERCENTAGE into the ABSOLUTE-COUNT field. The
PhenoAge resolver then derived 100 x 32.0 / 5.3 = 603.8%, which failed its
plausibility range, and the report refused with an empty missing-list --
the value was present, impossible, and unexplained.

The same divergence silently dropped the document's own
`SYNTHETIC_TEST_INPUT` declarations, so a CRP the PDF explicitly labels a
placeholder was serialized as a measured lab.

Neither was fixable by patching the mapping. A tool that re-interprets PDF
semantics will drift from the boundary again the moment either changes. So
this is now an ADAPTER: it parses nothing. `core.bloodwork_ingest` reads the
document, and this file's only job is to write what that produced to disk
without losing anything.

    PDF -> core.bloodwork_ingest -> canonical object -> JSON

WHAT THE JSON PRESERVES. Values alone are not enough: a serialization that
keeps the number and drops the origin turns a declared placeholder into a
measurement at the moment it is written. The output therefore carries the
canonical field name, the value, the unit, the provenance and the synthetic
declaration, and re-ingesting it reproduces the same semantic state --
pinned by `tests/unit/test_bloodwork_pdf_adapter.py`.

    python3 -m tools.bloodwork_from_pdf --pdf ~/Desktop/Bloodwork.pdf \\
        --out ~/genomelens-inputs/labs.json
"""
from __future__ import annotations
# Restructure Phase 6: `tools.bloodwork_from_pdf` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.bloodwork_from_pdf"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "bloodwork_from_pdf", _sys.modules[__name__])

import argparse
import json
import sys
from pathlib import Path

from core.bloodwork_ingest import ingest_bloodwork

#: Keys the JSON carries alongside the flat values. Underscore-prefixed so
#: the flat-value consumers ignore them and the provenance survives anyway.
SYNTHETIC_KEY = "_synthetic_test_inputs"
USER_SUPPLIED_KEY = "_user_supplied_inputs"
UNITS_KEY = "_units"
REPORTED_UNITS_KEY = "_reported_units"
PROVENANCE_KEY = "_provenance"


def to_json_payload(ingest, *, age=None, sex=None, source: str = "") -> dict:
    """Canonical bloodwork object -> a JSON payload that round-trips.

    The flat `{canonical_id: value}` shape is what every existing consumer
    reads, so it stays. Provenance rides alongside in underscore keys rather
    than restructuring the file, which would break those consumers to solve
    a problem they do not have.
    """
    clinical = ingest.labs()
    synthetic = ingest.synthetic_labs()

    payload: dict = {}
    payload.update(clinical)
    payload.update(synthetic)          # values present; origin recorded below

    if synthetic:
        payload[SYNTHETIC_KEY] = sorted(synthetic)
    prov = {cid: ingest.provenance_of(cid).value for cid in payload
            if not cid.startswith("_")}
    payload[PROVENANCE_KEY] = prov
    # THE UNIT THE VALUE IS IN, not the one the document printed. `labs()` hands the supplement-rule markers on in the
    # catalog's unit (`wellness.lab_units`), so for those the printed value and unit go under REPORTED_UNITS_KEY; a
    # value refused for its unit is not in the payload, and neither is its unit.
    converted = {c["id"]: c for c in ingest.unit_report()["conversions"]}
    units = {cid: (converted[cid]["unit"] if cid in converted else m.unit)
             for cid, m in ingest.markers.items() if m.unit and cid in payload}
    if units:
        payload[UNITS_KEY] = units
    if converted:
        payload[REPORTED_UNITS_KEY] = {cid: {"value": c["from_value"], "unit": c["from_unit"]}
                                       for cid, c in converted.items() if cid in payload}

    # Age and sex come from the operator, not the panel. Declared as such,
    # or re-ingesting this file would read them as measured labs.
    operator_supplied = []
    if age is not None:
        payload["age"] = float(age)
        operator_supplied.append("age")
        prov["age"] = "user_supplied"
    if sex:
        payload["sex"] = sex
    if operator_supplied:
        payload[USER_SUPPLIED_KEY] = sorted(operator_supplied)
    payload["_source"] = source or Path(ingest.source_path or "").name
    payload["_source_format"] = ingest.source_format
    payload["_ingest_state"] = ingest.state.value
    payload["_note"] = (
        "Written by tools/bloodwork_from_pdf.py, which parses nothing: "
        "core.bloodwork_ingest read the document and this is its output. "
        "Any entry listed under _synthetic_test_inputs is a declared test "
        "placeholder, not a measurement, and any PhenoAge computed from it "
        "is a conditional test result.")
    return payload


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="python3 -m tools.bloodwork_from_pdf",
        description="Serialize a lab PDF to GenomeLens bloodwork JSON via "
                    "the canonical ingest boundary, entirely on this "
                    "machine.")
    ap.add_argument("--pdf", required=True, help="path to the lab PDF")
    ap.add_argument("--out", required=True,
                    help="where to write the JSON. Keep it OUTSIDE the "
                         "repository.")
    ap.add_argument("--age", type=float, default=None,
                    help="age in years; several models need it and it is "
                         "usually not in the panel. Recorded as "
                         "user-supplied, never as a measured lab.")
    ap.add_argument("--sex", default=None, choices=["F", "M"],
                    help="needed by the PREVENT risk equation")
    ap.add_argument("--force", action="store_true",
                    help="write even if the ingest reported a partial parse")
    ns = ap.parse_args(argv)

    pdf = Path(ns.pdf).expanduser()
    if not pdf.is_file():
        sys.exit(f"not a file: {pdf}")
    out = Path(ns.out).expanduser()

    repo = Path(__file__).resolve().parents[2]
    try:
        out.resolve().relative_to(repo)
    except ValueError:
        pass
    else:
        sys.exit(f"refusing to write personal health data inside the "
                 f"repository: {out}")

    ing = ingest_bloodwork(str(pdf))
    clinical, synthetic = ing.labs(), ing.synthetic_labs()

    print(f"ingest state : {ing.state.value}")
    print(f"markers      : {len(ing.markers)} "
          f"({ing.n_measured} measured, {ing.n_synthetic} synthetic)")
    for cid in sorted(clinical):
        print(f"  measured   {cid:22s} {clinical[cid]}")
    for cid in sorted(synthetic):
        print(f"  SYNTHETIC  {cid:22s} {synthetic[cid]}  "
              f"<- declared a test placeholder by the document")

    if not ing.state.usable and not ns.force:
        sys.exit(f"{ing.state.value}: {ing.diagnostics}. "
                 f"Pass --force to write anyway.")
    if not clinical and not synthetic:
        sys.exit("no markers were recognized; refusing to write an empty "
                 "panel, which downstream would read as 'not measured'")

    payload = to_json_payload(ing, age=ns.age, sex=ns.sex, source=pdf.name)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2, sort_keys=True))
    n = len([k for k in payload if not k.startswith("_")])
    print(f"\nwrote {n} values to {out}")
    if synthetic:
        print(f"  {len(synthetic)} synthetic input(s) preserved as such: "
              f"{', '.join(sorted(synthetic))}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
