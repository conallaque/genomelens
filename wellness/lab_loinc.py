"""LOINC codes for the engine's lab markers (D14, 2026-11-23).

Layer: wellness (lab data). Read by `wellness.bloodwork_ingest`, which keeps a FHIR result's LOINC code as provenance and
now also uses it to name the marker when the result's label does not. The table is `data/lab_loinc_map.tsv`, built by
`tools.research.build_lab_loinc_map` from LOINC's own names.

THE LICENSE. LOINC is free for commercial and non-commercial use. A product that carries a subset of its codes must carry the
notice below (`NOTICE`, also in `data/LOINC_short_license.txt`), leave LOINC's fields unchanged, and show an official name
with any code it extracts (https://loinc.org/kb/license, read 2026-11-23). Hence `LoincEntry.long_common_name`: the engine
never shows or exports a code of this table without it. The registry entry is `lab_loinc_map` in `core/data_licence.py`.

WHAT A CODE IS FOR HERE. A lab's own code says which test it ran; its printed label is free text. The code is used only to
name a marker the label could not (a `not read` row becomes a read one), never to override a label that already names a
marker. When the two name different markers, the row keeps the label's marker and the disagreement is counted and shown,
because which of the two is wrong cannot be settled from the file. A code this table does not hold is left alone, as before.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

#: the notice the LOINC license requires of a product that includes LOINC content, verbatim
NOTICE = ("This material contains content from LOINC (http://loinc.org). LOINC is copyright © Regenstrief Institute, Inc. and the "
          "Logical Observation Identifiers Names and Codes (LOINC) Committee and is available at no cost under the license at "
          "http://loinc.org/license. LOINC® is a registered United States trademark of Regenstrief Institute, Inc.")

MAP_PATH = Path(__file__).resolve().parents[1] / "data" / "lab_loinc_map.tsv"
NOTICE_PATH = Path(__file__).resolve().parents[1] / "data" / "LOINC_short_license.txt"


@dataclass(frozen=True)
class LoincEntry:
    """One row of the table. `long_common_name` and `shortname` are LOINC's, unchanged; `marker_id` and `qualifier` are ours."""
    loinc_num: str
    marker_id: str
    long_common_name: str
    shortname: str
    loinc_version: str
    qualifier: str

    def label(self) -> str:
        """The code with its official name: how it is shown anywhere."""
        return f"LOINC {self.loinc_num}, {self.long_common_name}"


@lru_cache(maxsize=1)
def table() -> dict[str, LoincEntry]:
    """LOINC code -> entry, from `data/lab_loinc_map.tsv`. Empty when the file does not exist (a build without it reads by label)."""
    if not MAP_PATH.exists():
        return {}
    with MAP_PATH.open(newline="", encoding="utf-8") as fh:
        return {r["loinc_num"]: LoincEntry(**{k: (r.get(k) or "") for k in LoincEntry.__dataclass_fields__})
                for r in csv.DictReader(fh, delimiter="\t")}


def entry(code: str) -> LoincEntry | None:
    return table().get(str(code or "").strip())


def marker_for(code: str) -> str | None:
    """The engine's marker id for a LOINC code, or None for a code the table does not hold."""
    e = entry(code)
    return e.marker_id if e else None


def codes_for(marker_id: str) -> list[LoincEntry]:
    return [e for e in table().values() if e.marker_id == marker_id]
