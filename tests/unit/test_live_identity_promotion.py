# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every live economic row declares its identity state, or is downgraded.

The production dedup keys on `canonical_benefit_id` where one is declared
and on a RENDERED LABEL otherwise. A display string is not an identity: two
spellings of one clinical action do not collide, so both survive — the
failure `econ/cross_modal.py` records costing $1,560.

The fallback cannot simply be deleted; an undeclared row would then never
dedup at all. So it stays and **downgrades**: the row is stamped
LEGACY_UNQUALIFIED and is not bookable as a distinct benefit, however
well-sourced its arithmetic.
"""
from __future__ import annotations

import pytest

from econ import health_economics as he
from econ.result_qualification import (IDENTITY_CEILING, QualifiedInput,
                                       ResultQualification, identity_input,
                                       qualify)


def _run(pgx: dict, **kw):
    return he.analyze_health_economics(
        findings={"pgx_summary": pgx}, snps_df=None, **kw)


def _rows(res):
    return res.get("findings_with_economics", [])


# ── every live row is stamped ────────────────────────────────────────────

def test_every_live_row_carries_an_identity_state() -> None:
    res = _run({"CYP2C19": {"phenotype": "Poor Metabolizer"},
                "SLCO1B1": {"phenotype": "Poor Metabolizer"}})
    rows = _rows(res)
    assert rows, "the fixture must actually produce rows"
    for f in rows:
        assert f.get("identity_state") in ("canonical",
                                           "legacy_display_string")
        assert f.get("identity_qualification")


def test_a_declared_id_is_stamped_canonical() -> None:
    f = next(r for r in _rows(_run({"CYP2C19": {"phenotype":
                                                "Poor Metabolizer"}})))
    assert f["identity_state"] == "canonical"
    assert f["canonical_benefit_id"] == "benefit:pgx:clopidogrel"
    assert f["identity_qualification"] == "evidence_qualified"


@pytest.fixture
def undeclared(monkeypatch):
    """Force the fallback.

    These tests used to reach it with SLCO1B1, which had no declared
    pathway. Every `PGX_ECONOMICS` gene now has a declared id, so the
    fallback is no longer reachable from the PGx producer at all — see
    `test_no_live_pgx_producer_reaches_the_fallback`. The branch still has
    to work, because it is the guard for the NEXT undeclared producer, so
    it is exercised deliberately instead of by accident.
    """
    monkeypatch.setattr(he, "_canonical_pgx_benefit_id",
                        lambda gene, drug: "")
    return None


def test_an_undeclared_row_is_downgraded_not_silently_accepted(undeclared
                                                                ) -> None:
    """Honest legacy beats a fabricated id, which would be worse than the
    display string it replaced."""
    f = next(r for r in _rows(_run({"SLCO1B1": {"phenotype":
                                                "Poor Metabolizer"}})))
    assert f["identity_state"] == "legacy_display_string"
    assert f["identity_qualification"] == "legacy_unqualified"
    assert "RENDERED LABEL" in f["identity_downgrade_reason"]


def test_the_downgrade_says_the_arithmetic_may_be_fine(undeclared) -> None:
    """The unsupported claim is 'this is one benefit', not 'the numbers are
    wrong'. Conflating those would overstate the defect."""
    f = next(r for r in _rows(_run({"SLCO1B1": {"phenotype":
                                                "Poor Metabolizer"}})))
    assert "arithmetic may be sound" in f["identity_downgrade_reason"]


def test_the_payload_counts_both_populations(monkeypatch) -> None:
    """One declared, one forced undeclared, counted separately."""
    real = he._canonical_pgx_benefit_id
    monkeypatch.setattr(
        he, "_canonical_pgx_benefit_id",
        lambda gene, drug: "" if gene.upper() == "SLCO1B1"
        else real(gene, drug))
    res = _run({"CYP2C19": {"phenotype": "Poor Metabolizer"},
                "SLCO1B1": {"phenotype": "Poor Metabolizer"}})
    assert res["n_canonical_identity"] == 1
    assert res["n_dedup_display_fallbacks"] == 1
    assert "LEGACY_UNQUALIFIED" in res["identity_contract_note"]


def test_no_live_pgx_producer_reaches_the_fallback() -> None:
    """The promotion is complete on this surface, measured rather than
    assumed: every gene `PGX_ECONOMICS` prices resolves to a declared id,
    so no live PGx row keys on a rendered label."""
    # Each row resolves by its own drug: a gene that informs two declared decisions (CYP2D6, lane B, B17) cannot resolve from the gene alone.
    rows = ([(g, e) for g, e in he.PGX_ECONOMICS.items()]
            + [(g, e) for g, extra in he.PGX_EXTRA_DECISION_ROWS.items() for e in extra])
    unresolved = [f"{g} ({e['drug']})" for g, e in rows
                  if not he._canonical_pgx_benefit_id(g, e["drug"])]
    assert unresolved == [], unresolved
    res = _run({g: {"phenotype": "Poor Metabolizer"}
                for g in he.PGX_ECONOMICS})
    assert res["n_dedup_display_fallbacks"] == 0
    assert res["n_canonical_identity"] == len(_rows(res))
    assert all(f["identity_state"] == "canonical" for f in _rows(res))


def test_the_warfarin_genes_collapse_to_one_booking() -> None:
    """CYP2C9 and VKORC1 are one warfarin dosing decision.

    Before the secondary ids were declared, each keyed on its own rendered
    label — "CYP2C9 Poor Metabolizer (warfarin)" and "VKORC1 Poor
    Metabolizer (warfarin)" — and both survived the dedup as separate
    benefits. Two rows for one decision is the double-book the identity
    contract exists to stop.
    """
    pm = {"phenotype": "Poor Metabolizer"}
    both = _rows(_run({"CYP2C9": pm, "VKORC1": pm}))
    assert len(both) == 1, [f["finding"] for f in both]
    assert both[0]["canonical_benefit_id"] == "benefit:pgx:warfarin_dosing"
    # and each alone still produces its one row
    for gene in ("CYP2C9", "VKORC1"):
        solo = _rows(_run({gene: pm}))
        assert len(solo) == 1
        assert solo[0]["canonical_benefit_id"] == "benefit:pgx:warfarin_dosing"


# ── promotion: PGx rows now carry the declared id ────────────────────────

def test_pgx_rows_are_promoted_to_the_declared_benefit_id() -> None:
    """Before promotion every PGx row reached the dedup with no id."""
    f = next(r for r in _rows(_run({"TPMT": {"phenotype":
                                             "Poor Metabolizer"}})))
    assert f["canonical_benefit_id"] == \
        "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine"


def test_the_lookup_reads_decision_words_because_the_drug_labels_disagree(
        ) -> None:
    """`pgx_pathways` says "6-mercaptopurine"; `PGX_ECONOMICS` says "6-MP".
    Neither contains the other, so a substring match on the caption
    silently failed and every thiopurine row stayed legacy.

    The lookup then keyed on the gene alone, which booked ANY drug for the
    gene under its first decision -- this test pinned that, with "anything at
    all". Keyed on the decision (B2, 2026-11-22), both captions resolve
    through the decision's declared drug words, and an unrelated drug does
    not (tests/unit/test_pgx_decision_ids.py)."""
    from econ.pgx_pathways import DRUG_GENE_PATHWAYS
    pw = next(p for p in DRUG_GENE_PATHWAYS if p.gene.upper() == "TPMT")
    assert pw.drug != he.PGX_ECONOMICS["TPMT"]["drug"], "labels still differ"
    for caption in (pw.drug, he.PGX_ECONOMICS["TPMT"]["drug"]):
        assert he._canonical_pgx_benefit_id("TPMT", caption) == \
            pw.economic_benefit_id
    assert he._canonical_pgx_benefit_id("TPMT", "anything at all") == ""


def test_two_genes_may_share_one_id_when_they_are_one_decision() -> None:
    """TPMT and NUDT15 are one thiopurine decision. Keying the id on the
    gene would double-count someone carrying both."""
    assert he._canonical_pgx_benefit_id("TPMT", "") == \
        he._canonical_pgx_benefit_id("NUDT15", "")


def test_one_decision_produces_one_live_row() -> None:
    """The shared id collapses at the live dedup — the invariant working
    end to end rather than in a unit test."""
    rows = _rows(_run({"TPMT": {"phenotype": "Poor Metabolizer"},
                       "NUDT15": {"phenotype": "Poor Metabolizer"}}))
    ids = [r.get("canonical_benefit_id") for r in rows]
    assert ids.count(
        "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine") == 1


def test_an_undeclared_gene_gets_no_invented_id() -> None:
    """The resolver must return "" rather than mint something plausible.

    SLCO1B1 was the example here and is now declared, so the test moved to
    a gene that genuinely is not — the assertion is about the resolver's
    refusal to invent, not about any particular gene's status.
    """
    assert he._canonical_pgx_benefit_id("NOT_A_GENE", "some drug") == ""
    assert he._canonical_pgx_benefit_id("", "") == ""
    assert he._canonical_pgx_benefit_id("NAT2", "isoniazid") == "", (
        "NAT2 is priced nowhere and declared nowhere; an id here would be "
        "fabricated")


# ── identity is an input to qualification ────────────────────────────────

def test_a_display_identity_caps_an_otherwise_perfect_result() -> None:
    """Identity was orthogonal to evidence: a row could be impeccably
    sourced and still be a duplicate of another row spelled differently."""
    good = QualifiedInput("coi_mace", "published", "Kazi 2014",
                          transportable=True)
    r = qualify("NMB", 6250.0, (good, identity_input("legacy_display_string")))
    assert r.qualification is ResultQualification.LEGACY_UNQUALIFIED
    assert not r.bookable
    assert r.binding_input.name == "benefit_identity"


def test_a_canonical_identity_does_not_cap_anything() -> None:
    good = QualifiedInput("coi_mace", "published", "Kazi 2014",
                          transportable=True)
    r = qualify("NMB", 6250.0, (good, identity_input("canonical")))
    assert r.qualification is ResultQualification.EVIDENCE_QUALIFIED


def test_legacy_unqualified_is_never_bookable() -> None:
    assert not ResultQualification.LEGACY_UNQUALIFIED.is_bookable


def test_legacy_unqualified_ranks_above_unresolved_below_assumption(
) -> None:
    """It is worse than a stated guess about the world and better than
    knowing nothing: the numbers exist, the identity does not."""
    assert ResultQualification.UNRESOLVED.rank < \
        ResultQualification.LEGACY_UNQUALIFIED.rank < \
        ResultQualification.ASSUMPTION_DRIVEN.rank


def test_every_identity_state_has_a_declared_ceiling() -> None:
    for state in ("canonical", "legacy_display_string", "unknown"):
        assert state in IDENTITY_CEILING


# ── the free-string fallback cannot qualify silently ─────────────────────

def test_a_fallback_row_cannot_be_presented_as_evidence_qualified() -> None:
    res = _run({"SLCO1B1": {"phenotype": "Poor Metabolizer"}})
    for f in _rows(res):
        if f["identity_state"] == "legacy_display_string":
            assert f["identity_qualification"] != "evidence_qualified"


def test_the_new_ids_are_not_emitted_by_a_second_surface() -> None:
    """A shared id removes a double-book only if no other surface names the
    same decision differently.

    The earlier cross-surface measurement (ledger ids ∩ health_economics ids
    = empty) predated these five declarations, so it is re-run here against
    them rather than inherited.
    """
    from econ.pgx_pathways import (DRUG_GENE_PATHWAYS,
                                   SECONDARY_BENEFIT_IDS)
    import econ.report_payload as rp
    import econ.value_mechanism as vm

    mine = ({p.economic_benefit_id for p in DRUG_GENE_PATHWAYS}
            | set(SECONDARY_BENEFIT_IDS.values()))
    elsewhere: dict[str, str] = {}
    for mod in (vm, rp):
        for name, obj in vars(mod).items():
            for attr in ("economic_benefit_id", "benefit_id"):
                v = getattr(obj, attr, None)
                if isinstance(v, str) and v.startswith("benefit:"):
                    elsewhere[v] = f"{mod.__name__}.{name}"
    collisions = sorted(mine & set(elsewhere))
    assert collisions == [], (
        f"the same id is produced by two surfaces: "
        f"{[(c, elsewhere[c]) for c in collisions]}")


def test_the_warfarin_decision_has_exactly_one_id() -> None:
    """Two genes sharing one id is the fix. Two ids for one decision —
    anywhere in the tree — would mean the double-book was moved, not
    removed."""
    from econ.pgx_pathways import (DRUG_GENE_PATHWAYS,
                                   SECONDARY_BENEFIT_IDS)
    all_ids = ({p.economic_benefit_id for p in DRUG_GENE_PATHWAYS}
               | set(SECONDARY_BENEFIT_IDS.values()))
    warfarin = {b for b in all_ids if "warfarin" in b.lower()}
    assert warfarin == {"benefit:pgx:warfarin_dosing"}, warfarin
    assert {g for g, b in SECONDARY_BENEFIT_IDS.items()
            if b == "benefit:pgx:warfarin_dosing"} == {"CYP2C9", "VKORC1"}
