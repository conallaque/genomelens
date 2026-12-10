# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What this report read (B8): the program, the input and every reference snapshot, printed once near the front of every report mode.

The reference versions are `econ.parameters.reference_versions.snapshot()`, read at run time; an absent snapshot prints "not recorded". Every
key `snapshot()` returns must have a row, so a new reference source cannot be read without appearing on the page."""
from __future__ import annotations

import contextlib
import io
import re

from report.pages import provenance as P

FULL = {
    "clinvar": {"grch37": {"source_last_modified": "Mon, 23 Nov 2026 10:00:00 GMT", "distilled": "2026-11-24", "rows": 123456},
                "grch38": None},
    "clinpgx_cpic": {"snapshot_date": "2026-09-05", "oldest_component": "2026-09-05", "last_refreshed": "2026-09-26", "n_drugs": 222},
    "cpic_cc0": {"date_accessed": "2026-10-12", "n_drugs": 85, "licence": "CC0 1.0 Universal"},
    "carrier_frequencies": {"source": "Gruzin M et al. 2025", "retrieved": "2026-09-26"},
    "us_life_table": {"artifact": "data/LifeTable_USA_Mx_2015.csv", "sha256": "b" * 64, "data_year": ["2015"]},
    "ssa_life_table": {"dataset_id": "ssa_period_life_table_2023_TR2026", "data_year": "2023", "sha256": "d" * 64,
                       "source_url": "https://www.ssa.gov/oact/STATS/table4c6.html"},
    "cpi_medical_care": "BLS CPI-U medical care, CUUR0000SAM, annual averages",
}


def _html(snap, build="GRCh37"):
    return P.build_provenance_html(snap, version_label="GenomeLens v2.0", dna_filename="test_genome.txt",
                                   genome_build=build)


def _text(h):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h))


def test_every_key_the_snapshot_returns_has_a_row_and_every_field_a_label():
    from econ.parameters.reference_versions import snapshot
    real = snapshot()
    named = {k: f for k, _w, f in P.FIELDS}
    assert set(real) == set(named), "a reference source snapshot() reads is missing from the page (or the page names one it no longer reads)"
    labels = {k: {fk for fk, _l in (f or ())} for k, f in named.items()}
    for key, entry in {**FULL, **{k: v for k, v in real.items() if v}}.items():
        entries = entry.values() if key == "clinvar" else [entry]
        for e in entries:
            if isinstance(e, dict):
                assert set(e) <= labels[key], f"{key}: fields {set(e) - labels[key]} would not be printed"


def test_the_build_token_is_printed_as_the_assembly_is_named():
    assert "genome build GRCh37" in _text(_html(FULL, build="grch37")) and "genome build GRCh38" in _text(_html(FULL, build="grch38"))


def test_each_value_is_printed_and_an_absent_one_says_not_recorded():
    t = _text(_html(FULL))
    for v in ("2026-09-05", "222", "CC0 1.0 Universal", "Gruzin M et al. 2025", "b" * 64, "ssa_period_life_table_2023_TR2026", "2015",
              "BLS CPI-U medical care", "123,456", "test_genome.txt", "genome build GRCh37", "a summary or professional report says so there"):
        assert v in t, v
    assert "GRCh38 not recorded" in t                                    # the GRCh38 ClinVar table is absent in FULL
    empty = _text(_html({k: None for k in FULL}, build="unknown"))
    assert empty.count(P.NOT_RECORDED) == len(P.FIELDS) + 1 + 1 + 1      # every source (ClinVar twice), the unknown build, the intro sentence


def test_the_weekly_clinvar_values_are_marked_and_the_golden_check_blanks_them():
    from tools.dev.golden import VOLATILE
    h = _html(FULL)
    marked = re.findall(r'<span class="prov-clinvar">([^<]*)</span>', h)
    assert marked == ["Mon, 23 Nov 2026 10:00:00 GMT", "2026-11-24", "123,456"]
    norm = h
    for rx, rep in VOLATILE:
        norm = rx.sub(rep, norm)
    assert "123,456" not in norm and "2026-11-24" not in norm and norm.count("<clinvar release>") == 3
    assert "2026-09-05" in norm, "the other snapshot dates are content and stay"


def test_every_mode_prints_it_once_in_the_summary_part_and_lists_it():
    from report import assemble
    for mode in ("summary", "professional", "comprehensive"):
        with contextlib.redirect_stdout(io.StringIO()):
            html = assemble.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None,
                                              dna_filepath="/synthetic/t.vcf.gz", no_ai=True, model="none", report_mode=mode,
                                              genome_build="GRCh38")
        assert html.count('id="report-provenance"') == 1, mode
        assert html.index('id="part-summary"') < html.index('id="report-provenance"') < html.index('id="part-quality"'), mode
        assert "<a href='#report-provenance' class='nl'>What this report read</a>" in html, mode
        assert "genome build GRCh38" in html, mode
        assert html.count("GENOMELENS-BUILD:") == 1, "the build stamp stays once, at the top (the PDF finds the body by it)"
