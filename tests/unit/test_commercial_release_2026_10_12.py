# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The commercial build ships no ClinPGx data and reads CPIC's own CC0 tables.

2026-10-12. Three things are pinned here:
  * the CPIC CC0 drug list and malignant-hyperthermia table are what a
    commercial build reads, and carry their license and source;
  * no runtime path reads cpic_data/ in a commercial build (econ/modeled_total
    read PA166303941.json at import, ungated, until this date);
  * tools/build_commercial_release.py leaves out every asset a commercial
    build may not ship, and the tree it writes carries no ClinPGx fingerprint.
"""
from __future__ import annotations

import json
import pathlib
import subprocess

import pandas as pd
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
CC0 = ROOT / "data" / "cpic_cc0"
CLINPGX_PHRASE = "The CPIC dosing guideline recommends"


def _in_git_checkout() -> bool:
    r = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--is-inside-work-tree"],
                       capture_output=True, text=True)
    return r.returncode == 0 and (ROOT / "cpic_data").exists()


def test_the_cc0_drug_table_declares_cpic_and_cc0():
    d = json.loads((CC0 / "drug_table.json").read_text())
    prov = d["provenance"]
    assert prov["licence"].startswith("CC0 1.0")
    assert "api.cpicpgx.org" in prov["source"]
    assert prov["date_accessed"] and prov["cpic_snapshot_date"] == prov["date_accessed"]
    assert len(prov["raw_sha256"]) == 4
    assert {r["source"] for r in d["drugs"]} == {"CPIC (CC0)"}
    assert all(r["cpic_level"] in ("A", "A/B", "B") for r in d["drugs"])


def test_the_cc0_table_has_the_shape_the_loader_reads():
    """Same record keys as data/drug_database.json, so pgx.core reads either."""
    rec = json.loads((CC0 / "drug_table.json").read_text())["drugs"][0]
    assert {"drug_name", "genes", "snp_markers", "dosing_recommendation",
            "phenotypes"} <= set(rec)


def test_no_clinpgx_written_text_is_in_the_cc0_tables():
    for f in CC0.glob("*.json"):
        assert CLINPGX_PHRASE not in f.read_text(), f.name


def test_a_commercial_build_screens_drugs_from_the_cc0_list(monkeypatch):
    import pgx.core as pc
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
    found = pc.analyze_drug_database(pd.DataFrame({"genotype": {"rs4244285": "AG"}}))
    clop = [f for f in found if f["drug"] == "clopidogrel"]
    assert clop and clop[0]["source"] == "CPIC (CC0)"
    assert "CPIC level A" in clop[0]["recommendation"]


def test_the_caveat_names_the_cpic_only_list_rather_than_hiding_it():
    from report import renderers
    html = renderers._drug_list_caveat_html({
        "drug_database_license_block": "LICENSE_DISABLED: x",
        "drug_database_source": "cpic_cc0"})
    assert "CPIC guidelines only (CC0)" in html and "not shown" not in html
    html = renderers._drug_list_caveat_html({
        "drug_database_license_block": "LICENSE_DISABLED: x",
        "drug_database_source": ""})
    assert "not shown (LICENSE_DISABLED)" in html
    assert renderers._drug_list_caveat_html({}) == ""


def test_the_mh_variant_list_comes_from_cpic_not_clinpgx():
    from econ import modeled_total as MT
    src = pathlib.Path(MT.__file__).read_text()
    assert '"cpic_data", "PA166303941.json"' not in src
    mh = json.loads((CC0 / "mh_variants.json").read_text())
    assert mh["provenance"]["licence"].startswith("CC0 1.0")
    assert mh["alleles"] and all("Malignant Hyperthermia" in a["clinical_function"]
                                 for a in mh["alleles"])
    assert "c.7300G" in MT.EMHG_POSITIONS


def test_no_runtime_python_reads_cpic_data():
    """Only builders and license notes may name cpic_data/ as a path."""
    allowed = {"scripts/refresh_cpic.py", "pgx/pharmgkb.py", "pgx/top_drugs.py"}
    offenders = []
    for p in ROOT.rglob("*.py"):
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith(("tests/", "tools/", ".")) or rel in allowed:
            continue
        txt = p.read_text(errors="ignore")
        if '"cpic_data"' in txt or "'cpic_data'" in txt:
            offenders.append(rel)
    assert offenders == []


def test_the_cc0_asset_is_registered_and_shippable():
    from core.data_licence import ASSETS
    a = ASSETS["cpic_cc0"]
    assert a.usable_in(commercial=True) and a.bundle_paths == ("data/cpic_cc0/",)
    for key in ("clinpgx", "pgx_drug_database", "y_phylogeny", "top_prescribed_drugs"):
        assert not ASSETS[key].usable_in(commercial=True) and ASSETS[key].bundle_paths


@pytest.mark.skipif(not _in_git_checkout(), reason="needs the full git checkout, not an export")
def test_the_export_leaves_out_every_restricted_asset(tmp_path):
    from tools import build_commercial_release as B
    from core.data_licence import ASSETS
    m = B.build(tmp_path / "rel", "WORKTREE")
    rel = tmp_path / "rel"
    for a in ASSETS.values():
        if a.usable_in(commercial=True):
            continue
        for p in a.bundle_paths:
            assert not (rel / p.rstrip("/")).exists(), p
    assert not (rel / "artifacts").exists()
    assert (rel / "data" / "cpic_cc0" / "drug_table.json").exists()
    assert not [h for h in m["fingerprint_hits"] if h["data_file"]]
    assert "CC0" in (rel / "THIRD_PARTY_NOTICES.md").read_text()
    shipped = {f["path"] for f in m["included"]}
    assert not any(p.startswith("cpic_data/") for p in shipped)
    assert m["git_history"].startswith("none")


def test_setup_reports_the_reference_genome_layout(tmp_path):
    import setup
    fai = tmp_path / "GRCh38.fa.fai"
    fai.write_text("1\t248956422\t56\t60\t61\n2\t242193529\t253105810\t60\t61\n")
    assert setup._genome_layout(fai) == {"n_sequences": 2, "chr1_length": 248956422}
    assert setup.GENOME_EXPECT["n_sequences"] == 194


def test_the_summary_keeps_every_poor_and_intermediate_metabolizer_row():
    """2026-10-12 review: a four-row cap in API order dropped clopidogrel's
    Poor Metabolizer guidance and cut text mid-word. The summary now has one
    whole line per phenotype, poor and intermediate first.

    Narrowed 2026-12-01 (E-280) to rows that carry GUIDANCE. The table now
    keeps the rows in which CPIC declined to recommend ("No Recommendation"),
    because dropping them let the page say the guideline had no entry where it
    had one. Such a row has nothing to dose, so the summary -- a six-line
    digest of what changes prescribing -- leaves it out; `recommendations`
    keeps it and the page shows it in CPIC's words."""
    import re
    drugs = json.loads((CC0 / "drug_table.json").read_text())["drugs"]

    def declined(r):
        text = re.sub(r"^(\[[^\]]*\] )+", "", r["text"])
        return r["classification"].lower() == "no recommendation" or text.lower().startswith("no recommendation")

    for d in drugs:
        assert "…" not in d["dosing_recommendation"], d["drug_name"]
        for tier in ("Poor Metabolizer", "Intermediate Metabolizer"):
            has = any(tier in " ".join(r["phenotypes"]) for r in d["recommendations"] if not declined(r))
            if has:
                assert tier in d["dosing_recommendation"], (d["drug_name"], tier)
    clop = next(d for d in drugs if d["drug_name"] == "clopidogrel")
    rec = clop["dosing_recommendation"]
    assert rec.index("Poor Metabolizer") < rec.index("Intermediate Metabolizer")
    assert "[CVI ACS PCI]" in rec and "[NVI]" in rec          # indication labeled
    assert not re.search(r"No recommendation", rec)
