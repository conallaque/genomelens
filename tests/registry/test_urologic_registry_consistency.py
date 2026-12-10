# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Cross-module consistency for urologic.py vs snp_registry."""

from __future__ import annotations

import pandas as pd

from wellness import urologic


def test_audit_returns_well_structured_dict() -> None:
    audit = urologic.audit_against_registry()
    assert set(audit.keys()) == {"registered", "missing"}


def test_every_referenced_rsid_is_registered() -> None:
    """No urologic rsID may be missing from the registry — otherwise a typo
    would silently drop findings from the panel."""
    audit = urologic.audit_against_registry()
    assert audit["missing"] == [], (
        f"Unregistered rsIDs in urologic.py: {audit['missing']}. "
        "Add them to snp_registry._RECORDS."
    )


def test_panel_covers_expected_genes() -> None:
    """Lock the SNP set the panel covers: OAB (ADRB3), BPH / 5α-reductase
    (SRD5A2), prostate cancer markers (8q24, MSMB), kidney stones (CLDN14,
    SLC34A1, CASR), testicular (KITLG, SPRY4), SHBG.

    Three entries of the original panel are deliberately gone (urologic evidence
    review, docs/research/urologic/dossiers/g9_common_variants/notes.md):
      * CHRM3 rs2229870: dbSNP withdrew the rsID in 2016 and no study of it exists;
      * HOXB13 G84E rs138213197: read, with its sources, by the gene-level
        "Urinary Tract Genetics" section (data/urologic/readings/uro_hoxb13.json);
      * PKD1 rs2072499: the registry places the variant in SLC25A44 on chromosome 1,
        not in PKD1 (chromosome 16); PKD1 and PKD2 are read by the ADPKD condition.
    """
    expected = {
        "rs4994",                                                # OAB
        "rs523349", "rs9282858",                                 # SRD5A2
        "rs1447295", "rs6983267", "rs10993994",                  # prostate cancer markers
        "rs219780", "rs4074995", "rs1042636",                    # kidney stones
        "rs995030", "rs4324715",                                 # testicular
        "rs1799941",                                             # SHBG
    }
    registered = set(urologic.audit_against_registry()["registered"])
    assert expected.issubset(registered)
    assert not {"rs2229870", "rs138213197", "rs2072499"} & registered, "a removed marker came back into the panel"


def test_full_panel_runs_and_categorises() -> None:
    df = pd.DataFrame({"genotype": {
        # OAB / bladder
        "rs4994": "AG", "rs2229870": "CT",
        # NAT2 slow (cross-referenced from detox)
        "rs1801280": "CC", "rs1799930": "AA", "rs1799931": "GG",
        # Prostate (HOXB13 G84E is read by the gene-level section, not here)
        "rs138213197": "CT",
        "rs523349": "CG", "rs9282858": "GG",
        "rs1447295": "AC", "rs6983267": "GG", "rs10993994": "TT",
        # Kidney stones
        "rs219780": "CC", "rs4074995": "AG", "rs1042636": "AG", "rs2072499": "AA",
        # Testicular
        "rs995030": "AG", "rs4324715": "TC",
        # Hormones
        "rs1799941": "AG",
    }})
    res = urologic.analyze_urologic(df)
    assert res["available"] and res["n_findings"] == 12
    # All five sub-panels should be represented in the full-genotype scenario.
    cats = set(res["categories"])
    assert urologic.CAT_BLADDER in cats
    assert urologic.CAT_PROSTATE in cats
    assert urologic.CAT_STONES in cats
    assert urologic.CAT_TESTIS in cats
    assert urologic.CAT_HORMONES in cats
    # The removed markers produce nothing, whatever the genotype.
    assert not {f["rsid"] for f in res["findings"]} & {"rs2229870", "rs138213197", "rs2072499"}


def test_no_marker_states_a_number_a_drug_response_or_an_action() -> None:
    """The pre-registered category-E rules: a common-variant marker is never a diagnosis, a probability, a treatment recommendation or a grade. Every carried
    genotype below is run through the panel and every sentence it prints is checked (g9 notes, section 2)."""
    import re
    df = pd.DataFrame({"genotype": {
        "rs4994": "GG", "rs1801280": "CC", "rs1799930": "AA", "rs1799931": "GG", "rs523349": "GG", "rs9282858": "AA",
        "rs1447295": "AA", "rs6983267": "GG", "rs10993994": "TT", "rs219780": "CC", "rs4074995": "GG", "rs1042636": "GG",
        "rs995030": "GG", "rs4324715": "CC", "rs1799941": "AA",
    }})
    res = urologic.analyze_urologic(df)
    assert res["n_findings"] == 12 and res["n_flagged"] == 0
    banned = re.compile(r"\d+\s*[x×%]|\bfold\b|\bodds\b|(?-i:\bOR\b)|\bprotective\b|reassuring|\byou (have|will)\b|\bshould\b|\bmirabegron\b|finasteride|dutasteride|"
                        r"antimuscarinic|\bPSA\b|self-exam|hydration|\bsodium\b|\bconsider\b|\bworth\b|higher risk|risk allele|\bcauses?\b", re.I)
    for f in res["findings"]:
        text = " ".join(str(f[k]) for k in ("trait", "result", "action"))
        assert not banned.search(text), (f["rsid"], banned.search(text).group(0), text)
        assert f["impact"] in ("intermediate", "typical") and f["confidence"] == "low", f


def test_no_panel_finding_reaches_the_urologic_economics_rows() -> None:
    """The rows of econ.health_economics.UROLOGIC_ECONOMICS price a common-variant finding with figures no study supplies (urologic evidence review, PREREGISTRATION
    section 8). They are unreachable because their keys never match the panel's category names; this pins it. Every category the panel can emit, carried with the most
    alarming impact word, produces no economics record, so aligning a key would fail here and force the decision to price a susceptibility marker to be made."""
    from econ.health_economics import UROLOGIC_ECONOMICS, _urologic_findings
    names = {urologic.CAT_BLADDER, urologic.CAT_PROSTATE, urologic.CAT_STONES, urologic.CAT_TESTIS, urologic.CAT_HORMONES}
    assert not names & set(UROLOGIC_ECONOMICS), "a panel category now matches an economics key"
    fake = {"available": True, "findings": [{"category": c, "impact": "higher-load", "gene": "G", "confidence": "high", "trait": "t", "result": "r"} for c in sorted(names)]}
    assert _urologic_findings(fake) == []


def test_empty_genotypes_produce_no_findings() -> None:
    res = urologic.analyze_urologic(pd.DataFrame({"genotype": {}}))
    assert res["available"] is False and res["n_findings"] == 0
