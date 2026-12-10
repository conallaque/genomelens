# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The dedup that actually runs is the weakest of the six.

MEASURED REACHABILITY. This repository has six deduplication sites. The four
typed ones — `cross_modal.BenefitClaim.dedup_key`, `ValueLedger.add`,
`value_mechanism.resolve_overlaps`, `gateway.resolve_economic_pathway` — are
all UNREACHABLE from `pipeline.py`, the only path that writes report.html.
`BenefitClaim` is never constructed outside tests; `ValueLedger.add` is
reached only from the frontier tools.

The one that runs in a report build is `econ/health_economics.py`'s
`seen_conditions` loop, and it keys on the benefit id ALONE — no arm, no
beneficiary, no mechanism — with a DISPLAY STRING fallback when no canonical
id was declared. That fallback is the mechanism `econ/cross_modal.py` records
costing $1,560: one HFE homozygote booked twice because two tables spelled
the genotype differently.

Removing the fallback would be worse — an undeclared record would never
dedup at all. So it stays, counted and reported.
"""
from __future__ import annotations

from econ import health_economics as he


def _run(findings):
    return he.analyze_economics({"findings": findings}) \
        if hasattr(he, "analyze_economics") else None


def test_the_dedup_note_travels_with_the_result() -> None:
    """A display key is not an identity, and the output says so."""
    import inspect
    src = inspect.getsource(he)
    assert "dedup_keyed_on_display_string" in src
    assert "n_dedup_display_fallbacks" in src


def test_the_fallback_is_counted_not_silent(monkeypatch) -> None:
    """Every row that dedups on a display string is listed by name.

    REWRITTEN TWICE. First it asserted on source-text proximity — that
    `fallback_keys.append` appeared within 700 characters of the key
    assignment — and broke the moment identity stamping was inserted
    between them. A test that fails when correct code moves is measuring
    the wrong thing.

    The output-based rewrite then broke for a better reason: SLCO1B1
    acquired a declared id, so no live PGx row reaches the fallback any
    more. The branch is now forced, because what is being tested is the
    counting, not whether today's fixture happens to be undeclared.
    """
    monkeypatch.setattr(he, "_canonical_pgx_benefit_id",
                        lambda gene, drug: "")
    res = he.analyze_health_economics(
        findings={"pgx_summary": {"SLCO1B1": {"phenotype":
                                              "Poor Metabolizer"}}},
        snps_df=None)
    listed = res["dedup_keyed_on_display_string"]
    assert res["n_dedup_display_fallbacks"] == len(listed) >= 1
    entry = listed[0]
    assert entry["finding"] and entry["display_key"].startswith("display:")
    assert "two spellings" in entry["risk"]


def test_a_canonical_row_is_not_listed_as_a_fallback() -> None:
    res = he.analyze_health_economics(
        findings={"pgx_summary": {"CYP2C19": {"phenotype":
                                              "Poor Metabolizer"}}},
        snps_df=None)
    assert res["n_dedup_display_fallbacks"] == 0
    assert res["n_canonical_identity"] == 1


def test_the_note_explains_why_a_display_key_is_not_an_identity() -> None:
    import inspect
    src = inspect.getsource(he)
    assert "not an identity" in src
    assert "both survive" in src


def test_the_canonical_id_still_wins_when_declared() -> None:
    """Instrumentation must not change which key is used."""
    import inspect
    src = inspect.getsource(he)
    assert 'key = bid or ("display:' in src, "canonical id takes precedence"


# ── the typed sites remain guarded even though production skips them ────

def test_the_typed_sites_still_refuse_a_contradiction() -> None:
    """They are unreachable from pipeline.py today, but they are the shape
    the second-generation engine is meant to promote to — so their guard
    matters for readiness, not for the current report."""
    import pytest

    from econ.benefit_identity import BenefitIdentityError
    from econ.value_ledger import LedgerRow
    from econ.value_mechanism import ValueMechanism, ValueRealizationState
    with pytest.raises(BenefitIdentityError):
        LedgerRow("benefit:t:live", (), "p", ValueMechanism.REPRODUCTIVE,
                  "prospective_offspring_and_couple",
                  ValueRealizationState.CURRENTLY_ACTIONABLE)


def test_the_live_path_is_documented_as_the_weak_one() -> None:
    """So nobody concludes from the typed guards that production is safe."""
    import inspect
    src = inspect.getsource(he)
    assert "ONLY DEDUP THAT RUNS IN A REPORT BUILD" in src
    assert "unreachable from pipeline.py" in src


# ── ids must be stable strings, not reworded captions ───────────────────

def test_an_hla_benefit_id_contains_no_delimiters_or_spaces() -> None:
    """`cap.drug` is a free-text caption and was interpolated raw, so a
    two-drug entry produced `benefit:hla:HLA-B*15:02:carbamazepine,
    oxcarbazepine` — an identifier with a comma and a space in it."""
    from core.hla_state import canonical_hla_benefit_id as cid
    got = cid("HLA-B*15:02", "carbamazepine, oxcarbazepine")
    assert "," not in got and " " not in got
    assert got == "benefit:hla:HLA-B*15:02:carbamazepine_oxcarbazepine"


def test_the_allele_is_not_slugified() -> None:
    """`HLA-B*57:01` is canonical nomenclature, not free text. Normalizing
    it would break the id the transport and batching layers already use."""
    from core.hla_state import canonical_hla_benefit_id as cid
    assert cid("HLA-B*57:01", "abacavir") == \
        "benefit:hla:HLA-B*57:01:abacavir"


def test_rewording_a_drug_caption_does_not_mint_a_second_id() -> None:
    from core.hla_state import canonical_hla_benefit_id as cid
    assert cid("HLA-B*15:02", "Carbamazepine,  Oxcarbazepine") == \
        cid("HLA-B*15:02", "carbamazepine, oxcarbazepine")


def test_a_compound_benefit_id_is_order_independent() -> None:
    """The id is a dedup key. Two alleles supplied in the other order would
    have minted a second id for one compound heterozygote."""
    ids = ("HFE:p.H63D", "HFE:p.C282Y")
    assert "+".join(sorted(ids)) == "+".join(sorted(reversed(ids)))
    import pathlib
    src = pathlib.Path("risk/carrier.py").read_text()
    assert '"+".join(sorted(c.canonical_ids))' in src
