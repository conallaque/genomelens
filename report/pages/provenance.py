# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What this report read: the program, the input and every reference snapshot, on one table near the front (B8, Lane E's handover to
Lane F; decided on the project's delegation, 2026-11-28).

Layer: L3 presentation. The reference versions are `econ.parameters.reference_versions.snapshot()`, read from each snapshot's own metadata
at run time, never a constant; the economics payload records the same snapshot (`payload["modeled_total"]["reference_versions"]`). A
snapshot that is absent is printed "not recorded", never guessed. `FIELDS` names every key `snapshot()` returns, and a test fails when a
key is added there and not here, so a new reference source cannot be read without appearing on the page.

The ClinVar release date, the date it was distilled and its row count change every week the ClinVar refresh runs (it says nothing about the
code), so they sit in `<span class="prov-clinvar">`, which the golden check blanks (`tools/dev/golden.py`)."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
from html import escape as _esc

#: Every key of `snapshot()`, in print order: (key, what it is, its fields as (field, label)); a field list of None means the value is a
#: sentence of its own. A ClinVar entry is one per genome build.
FIELDS: tuple[tuple[str, str, tuple[tuple[str, str], ...] | None], ...] = (
    ("clinvar", "ClinVar pathogenic and likely pathogenic table",
     (("source_last_modified", "release"), ("distilled", "distilled"), ("rows", "rows"))),
    ("clinpgx_cpic", "ClinPGx and CPIC drug-gene snapshot",
     (("snapshot_date", "snapshot"), ("oldest_component", "oldest component"), ("last_refreshed", "last refreshed"),
      ("n_drugs", "drugs"))),
    ("cpic_cc0", "CPIC drug table (public domain copy)",
     (("date_accessed", "accessed"), ("n_drugs", "drugs"), ("licence", "license"))),
    ("carrier_frequencies", "Carrier frequencies", (("source", "source"), ("retrieved", "retrieved"))),
    ("us_life_table", "U.S. life table", (("artifact", "file"), ("data_year", "data year"), ("sha256", "SHA-256"))),
    ("ssa_life_table", "Social Security period life table",
     (("dataset_id", "dataset"), ("data_year", "data year"), ("vintage", "vintage"), ("sha256", "SHA-256"),
      ("source_url", "source"), ("present", "present"))),
    ("cpi_medical_care", "Price index for medical care", None),
)

#: the ClinVar fields the weekly refresh moves
_WEEKLY = frozenset({"source_last_modified", "distilled", "rows"})
NOT_RECORDED = "not recorded"
#: the intake stage's build tokens, written as the assemblies are named
_BUILD_NAMES = {"grch37": "GRCh37", "grch38": "GRCh38", "hg19": "GRCh37 (hg19)", "hg38": "GRCh38 (hg38)"}


def _value(v) -> str:
    if v is None or v == "" or v == []:
        return NOT_RECORDED
    if isinstance(v, list | tuple):
        return ", ".join(_esc(str(x)) for x in v)
    if isinstance(v, bool):
        return "yes" if v else "no"
    if isinstance(v, int):
        return f"{v:,}"
    return _esc(str(v))


def _fields(entry: Mapping | None, fields: tuple[tuple[str, str], ...], *, weekly: bool = False) -> str:
    if not entry:
        return NOT_RECORDED
    bits = []
    for key, label in fields:
        if key not in entry:
            continue
        val = _value(entry.get(key))
        if weekly and key in _WEEKLY:
            val = f'<span class="prov-clinvar">{val}</span>'
        bits.append(f"{label} {val}")
    return "; ".join(bits) if bits else NOT_RECORDED


def bloodwork_provenance_notes(bloodwork_result: Mapping | None) -> tuple[str, ...]:
    """What the labs file said about itself that the reader should see (E-951): that the whole file was declared synthetic, and which top-level keys changed nothing. Empty for a labs file
    that has neither (and for a run with no labs file), so such a report prints the table it printed before."""
    bw = bloodwork_result or {}
    notes = []
    if bw.get("declared_synthetic"):
        notes.append(f"declared synthetic as a whole ({bw['declared_synthetic']}): none of its values is read as measured")
    if bw.get("unread_keys"):
        notes.append("keys the program does not read, which changed nothing: " + ", ".join(str(k) for k in bw["unread_keys"]))
    return tuple(notes)


def build_provenance_html(snapshot: Mapping, *, version_label: str, dna_filename: str,
                          genome_build: str = "", bloodwork_notes: Sequence[str] = ()) -> str:
    """The section: one table of what this report read. `bloodwork_notes` (`bloodwork_provenance_notes`) adds one row, "The bloodwork file", only when the labs file declared itself synthetic as a whole or carried a key
    nothing reads; with none, the table is what it was."""
    # The mode is not printed here: a section a shorter mode keeps reads exactly as in the comprehensive report (`docs/REPORT_MODES.md`),
    # and the top of a summary or professional report already says which it is (`report/assemble.py::_mode_line`).
    rows = [("This report", f"{_esc(version_label)}; the build stamp at the top of the report names the commit it was made from, and "
                            "a summary or professional report says so there"),
            ("The input", f"{_esc(dna_filename)}; genome build {_value(_BUILD_NAMES.get(str(genome_build).lower(), genome_build) if genome_build and genome_build != 'unknown' else None)}")]
    if bloodwork_notes:
        rows.append(("The bloodwork file", "; ".join(_esc(str(n)) for n in bloodwork_notes)))
    for key, what, fields in FIELDS:
        entry = snapshot.get(key)
        if key == "clinvar":
            for build in ("grch37", "grch38"):
                label = f"{what}, {'GRCh37' if build == 'grch37' else 'GRCh38'}"
                rows.append((label, _fields((entry or {}).get(build), fields, weekly=True)))
        elif fields is None:
            rows.append((what, _value(entry)))
        else:
            rows.append((what, _fields(entry, fields)))
    body = "".join(f"<tr><th scope='row'>{a}</th><td>{b}</td></tr>" for a, b in rows)
    return ('<section class="prov-section" id="report-provenance"><h2>What this report read</h2>'
            '<p>The program, the input and the reference data this report was made from, each read from its own record when the report '
            f'was made. A source with no record on this machine says "{NOT_RECORDED}".</p>'
            '<div class="tbl-wrap"><table class="prov-tbl"><thead><tr><th>Source</th><th>Version</th></tr></thead>'
            f"<tbody>{body}</tbody></table></div></section>\n")
