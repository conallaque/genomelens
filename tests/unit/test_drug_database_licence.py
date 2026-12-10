# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ClinPGx-derived drug database is refused in a commercial build."""
from __future__ import annotations

import pandas as pd
import pytest

import pgx.core as pc
from core import data_licence as dl


def test_the_drug_database_has_a_registry_entry_and_is_forbidden():
    a = dl.ASSETS["pgx_drug_database"]
    assert a.commercial_use is dl.CommercialUse.FORBIDDEN
    assert a.runtime_loaded and a.disposition == "DO_NOT_BUNDLE"
    assert not a.usable_in(commercial=True) and a.usable_in(commercial=False)


def test_a_commercial_build_loads_only_cpic_cc0_records(monkeypatch):
    """The ClinPGx list stays refused; the CPIC-only (CC0) list replaces it."""
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)     # default = commercial
    assert pc.drug_database_license_block().startswith("LICENSE_DISABLED")
    recs = pc._load_drug_database()
    assert recs and {r["source"] for r in recs} == {"CPIC (CC0)"}
    assert pc.drug_database_source() == "cpic_cc0"
    df = pd.DataFrame({"genotype": {"rs3892097": "CT"}})
    found = pc.analyze_drug_database(df)
    assert found and {f["source"] for f in found} == {"CPIC (CC0)"}


def test_a_research_build_loads_them(monkeypatch):
    monkeypatch.setenv("GENOMELENS_BUILD", "research")
    assert pc.drug_database_license_block() == ""
    assert len(pc._load_drug_database()) > 100


@pytest.mark.parametrize("build", ["commercial", "", "anything-else"])
def test_unrecognised_build_values_fail_closed(monkeypatch, build):
    monkeypatch.setenv("GENOMELENS_BUILD", build)
    assert pc.drug_database_license_block()


def test_top_drugs_does_not_read_the_file_in_a_commercial_build(monkeypatch):
    from pgx import top_drugs
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
    top_drugs._CACHE.pop("cpic", None)
    assert top_drugs._load_cpic_db() == {}


def test_a_blocked_top_drugs_screen_refuses_instead_of_claiming_no_pgx_data(monkeypatch):
    from pgx import top_drugs
    from report import renderers
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
    r = top_drugs.analyze_top_drugs(pd.DataFrame({"genotype": {"rs3892097": "CT"}}))
    assert r["available"] is False and r["reason_code"] == "LICENSE_DISABLED"
    html = renderers.build_top_drugs_html(r)
    assert "LICENSE_DISABLED" in html and "no pharmacogenomic interaction" in html
    assert "no PGx data" not in html


def test_research_build_still_screens(monkeypatch):
    from pgx import top_drugs
    monkeypatch.setenv("GENOMELENS_BUILD", "research")
    top_drugs._CACHE.pop("cpic", None)
    r = top_drugs.analyze_top_drugs(pd.DataFrame({"genotype": {"rs3892097": "CT"}}))
    assert r["available"] is True


def test_the_licensed_sources_switch_sets_the_build_kind_and_refuses_a_contradiction(monkeypatch):
    """`--licensed-sources on` is the personal, non-commercial build (GENOMELENS_BUILD=personal); `off` is the commercial default; `on` with --commercial-safe is refused."""
    import analyze
    from pgx import core as pc
    from cli import build_parser
    monkeypatch.setattr("pipeline.run_pipeline", lambda args: 0)
    for flag, blocked in (("on", False), ("off", True)):
        monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
        analyze.main(["x.vcf", "--licensed-sources", flag])
        assert bool(pc.drug_database_license_block()) is blocked, flag
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
    with pytest.raises(SystemExit) as e:
        analyze.main(["x.vcf", "--licensed-sources", "on", "--commercial-safe"])
    assert e.value.code == 2
    assert build_parser().parse_args(["x.vcf"]).licensed_sources is None             # the default is the licensed-sources-off behavior
