# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Top-prescribed-drugs pharmacogenomic screen."""

import pandas as pd

from pgx import top_drugs as t


def test_reference_list_present_and_sane():
    ref = t._load_reference()
    assert len(ref) >= 500, "expected the full most-prescribed reference menu"
    for d in ref[:20]:
        assert d["generic"] and d["class"]


def test_pgx_relevance_comes_from_real_data_not_the_menu(monkeypatch):
    # these two read the restricted drug file itself, so they run as the
    # research build (the commercial build refuses it: see
    # tests/unit/test_drug_database_licence.py)
    monkeypatch.setenv("GENOMELENS_BUILD", "research")
    # A CYP2D6 poor-metabolizer must push CYP2D6 drugs (codeine, atomoxetine)
    # into the actionable tier; drugs with no PGx entry land in no_pgx.
    pgx = {"per_gene": {"CYP2D6": {"phenotype": "Poor Metabolizer",
                                   "phenotype_code": "PM"}}}
    df = pd.DataFrame({"genotype": ["AG"]}, index=["rs3892097"])
    res = t.analyze_top_drugs(df, pgx)
    assert res["available"]
    actionable_names = {e["generic"] for e in res["actionable"]}
    assert "codeine" in actionable_names
    # every actionable entry has a non-normal metabolizer phenotype recorded
    for e in res["actionable"]:
        codes = {p["code"] for p in e["gene_phenotypes"]}
        assert codes & {"PM", "IM", "UM", "RM", "POS"}
    # tiers partition the whole list
    assert (res["n_actionable"] + res["n_typed_normal"] + res["n_pgx_relevant"]
            + res["n_no_pgx"]) == res["n_screened"]


def test_no_pgx_drugs_are_labeled_not_fabricated(monkeypatch):
    monkeypatch.setenv("GENOMELENS_BUILD", "research")   # reads the restricted drug file
    res = t.analyze_top_drugs(pd.DataFrame({"genotype": []}), {})
    # drugs absent from CPIC + PharmGKB must be reported as no-PGx, never as
    # a finding with an invented gene link
    for e in res["no_pgx"]:
        assert not e["genes"] and not e["cpic_level"] and not e["clin_level"]


# ── Freshness: the drug database could not report its own age ────────────

def test_the_drug_database_declares_its_provenance():
    """It carried no version, no date and no source for its whole life.

    The ClinVar table has warned at 45 days since it shipped. The drug
    database printed "N drug-database matches" with identical confidence at
    any age, because nothing looked -- there was nothing to look at.
    """
    import json
    import pathlib

    root = pathlib.Path(__file__).resolve().parents[2]
    d = json.loads((root / "data/drug_database.json").read_text())
    prov = d.get("provenance")
    assert prov, "the drug database must say where it came from and when"
    assert prov["n_drugs"] == len(d["drugs"]), "declared count must match"
    # Pinned to the stamp files on disk, so re-exporting CPIC without
    # updating the provenance block fails here instead of passing quietly.
    stamp = root / str(prov["snapshot_source_file"])
    assert stamp.is_file(), f"declared snapshot stamp is missing: {stamp}"
    assert prov["cpic_snapshot_date"] in stamp.name


def test_drug_database_freshness_reports_an_age_not_a_guess(monkeypatch):
    monkeypatch.setenv("GENOMELENS_BUILD", "research")
    from pgx.core import drug_database_freshness
    f = drug_database_freshness()
    assert f["available"] is True
    assert isinstance(f["age_days"], int) and f["age_days"] >= 0
    assert f["stale"] is (f["age_days"] > f["threshold_days"])
    # A stale result must carry a message; a fresh one must not invent one.
    assert bool(f["message"]) is bool(f["stale"])


def test_an_undated_database_is_not_reported_as_fresh():
    """The failure mode worth guarding: unknown age defaulting to OK.

    `stale: False` on a file with no date would be the same silence the
    provenance block was added to end.
    """
    import pgx.core as pc

    saved = (pc._DRUG_DB_CACHE, pc._DRUG_DB_PROVENANCE, pc._CC0_CACHE, pc._CC0_PROVENANCE)
    try:
        # both lists empty and undated: the CPIC CC0 fallback must not
        # supply a date the loaded list does not have
        pc._DRUG_DB_CACHE, pc._DRUG_DB_PROVENANCE = [], None
        pc._CC0_CACHE, pc._CC0_PROVENANCE = [], None
        f = pc.drug_database_freshness()
        assert f["available"] is False
        assert f["stale"] is None, "unknown age must not read as fresh"
        assert f["reason"]
    finally:
        (pc._DRUG_DB_CACHE, pc._DRUG_DB_PROVENANCE,
         pc._CC0_CACHE, pc._CC0_PROVENANCE) = saved


def test_the_refresh_instruction_names_a_command_that_exists():
    """REGRESSION on my own first draft, which said `python setup.py --cpic`.

    That flag does not exist -- setup.py has --clinvar, --beagle, --pgs and
    others, but no CPIC path. Shipping a fix whose instruction is a phantom
    command is the defect this file is documenting, one layer up.
    """
    import json
    import pathlib
    import re

    root = pathlib.Path(__file__).resolve().parents[2]
    prov = json.loads((root / "data/drug_database.json").read_text())["provenance"]
    setup_src = (root / "setup.py").read_text()
    assert prov["refresh_is_automated"] is False
    for flag in re.findall(r"setup\.py\s+(--[a-z-]+)", prov["refresh"]):
        assert f'"{flag}"' in setup_src or f"'{flag}'" in setup_src, \
            f"provenance.refresh cites {flag}, which setup.py does not define"
