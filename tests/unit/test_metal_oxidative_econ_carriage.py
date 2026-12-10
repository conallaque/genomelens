# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A non-carrier must never be priced.

``wellness/metal_oxidative.py`` emits its predictions for every genotype and
states the rule it expects consumers to honor: the ``clinical_variant``
block is "only attached when the risk allele is actually present, so negative
calls and wellness-tier findings are never exported".

``econ.health_economics._metal_oxidative_findings`` used to ignore that. When
``clinical_variant`` was absent it recovered the gene by substring-matching
the priced-gene names against the trait DISPLAY STRING -- and the trait
string is emitted for dose 0 too. So a genome with no risk allele was handed
an economic row headed "LRRK2 G2019S carrier -- Parkinson's early
intervention", and for G6PD a live $20,000 benefit with no refusal in front
of it. That shipped: all three published public-benchmark reports carry the
LRRK2 carrier row alongside their own evidence line reading "No LRRK2 G2019S
risk allele detected at this position."

These tests pin the gate. They run the real analyzer and the real econ
extractor -- no private helpers, no fixtures that could drift from behavior.
"""
from __future__ import annotations

import pandas as pd
import pytest

from econ.health_economics import METAL_OXIDATIVE_ECONOMICS, _metal_oxidative_findings
from wellness.metal_oxidative import analyze_metal_oxidative


def _rows(rsid: str, genotype: str) -> list[dict]:
    frame = pd.DataFrame({"genotype": [genotype]},
                         index=pd.Index([rsid], name="rsid"))
    return _metal_oxidative_findings(analyze_metal_oxidative(frame))


#: (gene, rsid, non-carrier genotype, heterozygous, homozygous risk)
PRICED_LOCI = [
    ("LRRK2", "rs34637584", "GG", "AG", "AA"),
    ("G6PD", "rs1050828", "CC", "CT", "TT"),
]


@pytest.mark.parametrize("gene,rsid,absent,het,hom", PRICED_LOCI)
def test_non_carrier_is_not_priced(gene, rsid, absent, het, hom) -> None:
    """Dose 0 produces no economic row at all -- not a zeroed one."""
    priced = [r for r in _rows(rsid, absent) if gene in str(r.get("finding", ""))]
    assert priced == [], (
        f"{gene}: a genome with no risk allele at {rsid} ({absent}) was given "
        f"an economic row: {[r.get('finding') for r in priced]}"
    )


@pytest.mark.parametrize("gene,rsid,absent,het,hom", PRICED_LOCI)
def test_carrier_is_still_priced(gene, rsid, absent, het, hom) -> None:
    """The gate must not silence real carriers."""
    for genotype in (het, hom):
        priced = [r for r in _rows(rsid, genotype) if gene in str(r.get("finding", ""))]
        assert priced, f"{gene}: carrier genotype {genotype} lost its economic row"


@pytest.mark.parametrize("gene,rsid,absent,het,hom", PRICED_LOCI)
def test_no_carrier_language_for_a_non_carrier(gene, rsid, absent, het, hom) -> None:
    """The specific published defect: the word "carrier" over a dose-0 call."""
    for row in _rows(rsid, absent):
        text = " ".join(str(row.get(k, "")) for k in
                        ("finding", "clinical_benefit", "condition"))
        assert "carrier" not in text.lower(), (
            f"{gene}: non-carrier genotype {absent} produced carrier language: {text!r}"
        )


def test_gene_identity_never_comes_from_display_prose() -> None:
    """The structural rule, not the two instances of it.

    A prediction whose trait string names a priced gene, but which carries no
    carriage evidence, must not be priced. This is what guards the next gene
    added to the panel.
    """
    for gene in METAL_OXIDATIVE_ECONOMICS:
        fabricated = {"predictions": [{
            "category": "Oxidative Defense",
            "trait": f"{gene} something that merely mentions the gene",
            "result": "...", "action": "...", "confidence": "low",
        }]}
        assert _metal_oxidative_findings(fabricated) == [], (
            f"{gene} was priced off its trait string alone, with no dose and "
            f"no clinical_variant"
        )


# ─── the global invariant, stated once and tested per genotype state ─────
#
#   NO ACTIONABLE GENOTYPE -> NO CARRIER LABEL -> NO CARRIER ECONOMICS
#
# A no-call stays UNKNOWN. It must not become reference, because reference
# is the reassuring answer and a no-call is not evidence for it.

#: (state, genotype, may_be_labelled_carrier, may_be_priced, must_make_a_claim)
GENOTYPE_STATES = [
    ("reference/reference", "GG", False, False, True),
    ("heterozygous",        "AG", True,  True,  True),
    ("alternate/alternate", "AA", True,  True,  True),
    ("no-call dash",        "--", False, False, False),
    ("no-call dot",         "..", False, False, False),
    ("no-call N",           "NN", False, False, False),
    ("orientation failure", "CT", False, False, False),
]


def _lrrk2(genotype: str):
    frame = pd.DataFrame({"genotype": [genotype]},
                         index=pd.Index(["rs34637584"], name="rsid"))
    preds = [p for p in analyze_metal_oxidative(frame)["predictions"]
             if "LRRK2" in p.get("trait", "")]
    econ = [r for r in _metal_oxidative_findings(analyze_metal_oxidative(frame))
            if "LRRK2" in str(r.get("finding", ""))]
    return preds, econ


@pytest.mark.parametrize("state,gt,carrier_ok,priced_ok,claims", GENOTYPE_STATES)
def test_economic_activation_follows_genotype(state, gt, carrier_ok, priced_ok,
                                              claims) -> None:
    _preds, econ = _lrrk2(gt)
    if priced_ok:
        assert econ, f"{state} ({gt}) should be economically active"
    else:
        assert econ == [], (
            f"{state} ({gt}) was economically activated: "
            f"{[r.get('finding') for r in econ]}"
        )


@pytest.mark.parametrize("state,gt,carrier_ok,priced_ok,claims", GENOTYPE_STATES)
def test_carrier_label_follows_genotype(state, gt, carrier_ok, priced_ok,
                                        claims) -> None:
    preds, _econ = _lrrk2(gt)
    for pred in preds:
        said_carrier = "carries" in pred.get("result", "").lower()
        assert said_carrier == carrier_ok, (
            f"{state} ({gt}) carrier label = {said_carrier}, expected {carrier_ok}: "
            f"{pred.get('result', '')[:90]!r}"
        )


@pytest.mark.parametrize("state,gt,carrier_ok,priced_ok,claims", GENOTYPE_STATES)
def test_a_no_call_never_becomes_reference(state, gt, carrier_ok, priced_ok,
                                           claims) -> None:
    """The asymmetry. An uninterpretable locus must make NO claim at all --
    not the reassuring one."""
    preds, _econ = _lrrk2(gt)
    if claims:
        assert preds, f"{state} ({gt}) is interpretable and should be reported"
    else:
        assert preds == [], (
            f"{state} ({gt}) is not interpretable but produced a claim: "
            f"{[p.get('result', '')[:80] for p in preds]}"
        )


def test_missing_locus_produces_no_claim() -> None:
    frame = pd.DataFrame({"genotype": ["GG"]},
                         index=pd.Index(["rs9999999"], name="rsid"))
    preds = [p for p in analyze_metal_oxidative(frame)["predictions"]
             if "LRRK2" in p.get("trait", "")]
    assert preds == [], "a locus absent from the genome was still reported"


# ── the sentinel guard, on loci that have nothing else ──────────────────
#
# A MUTATION SURVIVED HERE. Disabling the non-ACGT check in `_dose` left
# this file green, because both PRICED loci declare an allele `pair=` and
# that second check caught the no-call anyway. The other twelve loci in
# the panel declare no pair, so the sentinel check is their only guard --
# and nothing exercised them.

#: Panel loci with no declared allele pair. For these, the non-ACGT
#: sentinel check is the whole defense against a no-call reading as
#: homozygous reference.
UNPAIRED_LOCI = [
    ("rs76763715", "GBA", "CC"),
    ("rs1061472", "ATP7B", "TT"),   # plus-strand K832/K832 (REF hom)
    ("rs1800562", "HFE", "GG"),
    ("rs1001179", "CAT", "CC"),
]


@pytest.mark.parametrize("rsid,gene,real_genotype", UNPAIRED_LOCI,
                         ids=[g for _r, g, _x in UNPAIRED_LOCI])
def test_a_real_genotype_at_an_unpaired_locus_is_reported(
        rsid, gene, real_genotype) -> None:
    """Guards the test below: if the locus never reported at all, the
    no-call assertions would pass for the wrong reason."""
    frame = pd.DataFrame({"genotype": [real_genotype]},
                         index=pd.Index([rsid], name="rsid"))
    preds = [p for p in analyze_metal_oxidative(frame)["predictions"]
             if gene in p.get("trait", "")]
    assert preds, f"{gene} did not report for a real genotype"


@pytest.mark.parametrize("rsid,gene,_real", UNPAIRED_LOCI,
                         ids=[g for _r, g, _x in UNPAIRED_LOCI])
@pytest.mark.parametrize("nocall", ["..", "NN", "00", "--", "??"])
def test_a_no_call_at_an_unpaired_locus_makes_no_claim(
        rsid, gene, _real, nocall) -> None:
    """These loci have no `pair=` to fall back on. If the sentinel check
    is removed, `"..".count("C")` is 0 and the locus reports as reference."""
    frame = pd.DataFrame({"genotype": [nocall]},
                         index=pd.Index([rsid], name="rsid"))
    preds = [p for p in analyze_metal_oxidative(frame)["predictions"]
             if gene in p.get("trait", "")]
    assert preds == [], (
        f"{gene} made a claim from the no-call {nocall!r}: "
        f"{[p.get('result', '')[:70] for p in preds]}")
