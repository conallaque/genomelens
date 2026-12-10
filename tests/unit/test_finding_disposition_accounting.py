# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every emitted finding has an economic disposition. Exhaustive, by design.

THE TARGET IS CLASSIFICATION, NOT MONETIZATION. 36 of 36 classified with
zero unclassified is the bar. "36 of 36 valued" would be a worse result
reached by inventing numbers, so DEFENSIBLY_MONETIZED is reported
separately and is deliberately small.

EXHAUSTIVENESS IS A CONTRACT, NOT AN OBSERVATION. An unmapped blocker
falls to REFUSED_OR_ERROR rather than to an UNCLASSIFIED bucket, because a
result nobody can classify IS an error in this engine and saying so is
more useful than leaving a hole. That makes "0 unclassified" cheap, so
these tests also check the catch-all stays SMALL and contains only
genuine refusals -- otherwise exhaustiveness would be satisfied by
sweeping everything into it.
"""

import pytest

from econ import health_economics as he
from econ.finding_disposition import (FindingDisposition, accounting,
                                      disposition_for)
from econ.health_economics import PGX_ECONOMICS
from tools.disposition_fixture import reference_surface as _surface


_RESULTS = _surface().results
_ACC = accounting(_RESULTS)


def test_the_reference_configuration_emits_thirty_six_findings():
    assert _ACC["total_findings"] == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row


def test_every_finding_is_classified():
    assert _ACC["unclassified"] == 0
    assert _ACC["economically_classified"] == _ACC["total_findings"]


def test_the_dispositions_sum_to_the_total():
    assert sum(_ACC["by_disposition"].values()) == _ACC["total_findings"]


def test_the_catch_all_stays_small_and_holds_only_real_refusals():
    """WITHOUT THIS, EXHAUSTIVENESS IS FREE. Everything could be swept
    into REFUSED_OR_ERROR and the count would still read 36/36. Ten rows
    sat there on a false clinical_state blocker until that probe was
    fixed; what remains must be genuinely refused."""
    refused = [r for r in _RESULTS
               if disposition_for(r) is FindingDisposition.REFUSED_OR_ERROR]
    assert len(refused) <= 5, f"catch-all has grown to {len(refused)}"
    for r in refused:
        assert "identity:" in (r.reason or ""), (
            f"a non-refusal landed in the catch-all: {r.reason!r}")


def test_monetization_is_reported_separately_from_classification():
    """Conflating them is how a classification target turns into pressure
    to invent values."""
    assert "defensibly_monetized" in _ACC
    assert _ACC["defensibly_monetized"] <= _ACC["economically_classified"]


def test_the_dispositions_discriminate():
    """Anti-vacuity: one bucket renamed is not an accounting."""
    used = {k for k, v in _ACC["by_disposition"].items() if v}
    assert len(used) >= 5


def test_closable_and_terminal_partition_the_findings():
    assert _ACC["closable"] + _ACC["terminal"] == _ACC["total_findings"]
    assert _ACC["closable"] > 0 and _ACC["terminal"] > 0


def test_a_bookable_result_is_valued():
    class _R:
        bookable = True
        value = 1.0
        payoff_if_triggered = None
        blocker = None
    assert disposition_for(_R()) is FindingDisposition.VALUED


def test_only_valued_counts_as_monetized():
    monetized = [d for d in FindingDisposition if d.is_monetized]
    assert monetized == [FindingDisposition.VALUED]


def test_terminal_dispositions_are_not_carried_as_a_backlog():
    """A principled refusal reported as closable becomes a ticket that
    never clears."""
    for d in (FindingDisposition.REPRODUCTIVE_ONLY,
              FindingDisposition.NO_ACTION_INDICATED,
              FindingDisposition.DELIBERATELY_NOT_MONETIZED,
              FindingDisposition.NOT_ECONOMICALLY_APPLICABLE,
              FindingDisposition.DUPLICATE_PATHWAY,
              FindingDisposition.SUPERSEDED):
        assert d.is_closable is False


def test_the_monogenic_clinical_state_probe_no_longer_misfires():
    """A PGx-shaped test asked for a gene plus a phenotype or drug, which
    a monogenic ClinVar row never has -- reporting MISSING on the rows
    whose clinical state is the best-established thing about them."""
    rows = he._clinical_variant_findings(
        {"available": True, "findings": [
            {"gene": "BRCA1", "significance": "Pathogenic",
             "zygosity": "heterozygous"}]},
        # observed, so the row is priced rather than refused (round 8)
        observed_age=45, sex="female")
    assert rows[0]["clinvar_significance"] == "Pathogenic"
    assert rows[0]["zygosity"]


def test_the_gene_anchor_citation_is_threaded():
    """It existed on the anchor and was dropped, so provenance tiered
    'unresolved' -- a string absent from TIER_CEILING, which then dragged
    health_effect down despite it being established."""
    rows = he._clinical_variant_findings(
        {"available": True, "findings": [
            {"gene": "BRCA1", "significance": "Pathogenic",
             "zygosity": "heterozygous"}]},
        # observed, so the row is priced rather than refused (round 8)
        observed_age=45, sex="female")
    # `_econ_record` maps its `source=` argument onto `category`, which is
    # what `finding_provenance.resolve_tier` reads. The effect is what
    # matters and it is measurable: the tier moves from the literal string
    # "unresolved" -- absent from TIER_CEILING, so it fell through and
    # dragged health_effect down with it -- to "published".
    assert "Manchanda" in (rows[0].get("category") or "")
    assert rows[0].get("provenance_tier") == "published"


# ── deduplication and mapping integrity ───────────────────────────────────

def test_display_rows_and_unique_pathways_are_reported_separately():
    """36 display rows are 13 economic pathways. Counting rows as
    independent models would make the economics look twice its size."""
    from econ.finding_disposition import unique_pathways
    u = unique_pathways(_RESULTS)
    assert u["display_rows"] == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row
    assert u["unique_pathways"] < u["display_rows"]
    assert u["duplicated"], "no pathway appears twice, which contradicts "\
                            "NMB and dCost being emitted per pathway"


def test_no_blocker_maps_to_two_dispositions():
    """A duplicate key in the mapping silently reverses it -- the last
    occurrence wins in a dict literal, so an inserted correction placed
    above the original does nothing. That happened, and MODEL_GAP stayed
    at 1 while appearing to have been fixed."""
    import ast
    import pathlib
    src = (pathlib.Path(__file__).resolve().parents[2]
           / "econ/audit/finding_disposition.py").read_text()
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Assign)
                and any(getattr(t, "id", "") == "_FROM_BLOCKER"
                        for t in node.targets)):
            continue
        keys = [k.value for k in node.value.keys
                if isinstance(k, ast.Constant)]
        dupes = {k for k in keys if keys.count(k) > 1}
        assert not dupes, f"duplicate blocker keys silently override: {dupes}"
        return
    raise AssertionError("_FROM_BLOCKER not found")


def test_the_pgx_rows_are_conditional_not_unmodellable():
    """A PGx pathway is contingent on exposure, not unmodellable.

    Twelve rows. Eight gene-drug pathways emit sixteen rows, but four of
    them -- SLCO1B1 and CYP3A5, two rows each -- are not conditional:
    their intervention effect was looked for and not found, so they wait
    on evidence rather than on a prescription and route to EVIDENCE_GAP.
    Zero conditional rows was the original signal that the framing was
    wrong; sixteen was the signal that it had become too generous.
    """
    # FOUR, not twelve. The effect gate now fails closed, so a pathway
    # publishes only where a primary source supports the outcome the
    # model prices. Two pathways clear that -- screening before
    # abacavir, and thiopurine dosing -- and the rest became evidence
    # gaps, which is what they were.
    assert _ACC["by_disposition"]["conditional"] == 8  # 6 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; DPYD production row 2026-10-15: was 4 (a third pathway, fluoropyrimidine dosing, clears the effect gate: Brooks 2022)
    assert all(getattr(r, "mechanism", "") == "pharmacogenomic"
               for r in _RESULTS
               if disposition_for(r) is FindingDisposition.CONDITIONAL)


def test_model_gap_holds_exactly_the_monogenic_rows():
    """MODEL_GAP IS TEN, AND THE ZERO IT REPLACED WAS NOT REAL.

    This previously asserted model_gap == 0, and it passed, because
    `qualified_surface.from_pgx_rows` stamped mechanism
    "pharmacogenomic" onto every row in the mixed
    `findings_with_economics` list. That swept five monogenic findings --
    BRCA1, BRCA2, LDLR, APOB, PCSK9, ten rows across two quantities --
    into `_is_conditional_pgx`, whose fallback returns True, so they were
    booked CONDITIONAL: "value contingent on a drug not taken". Nothing
    about a pathogenic BRCA1 variant is contingent on a prescription.

    The honest count is ten. Each of those rows is blocked on
    `no_usual_care_comparator`: the curated entry prices an averted event
    rather than the counterfactual, and until a surveillance-versus-usual
    -screening arm is built there is no incremental quantity. That is a
    modeling gap, and calling it one is the point of the category.

    Do not restore the zero by widening the conditional predicate.
    """
    # ROUND 8 (2026-09-26): ZERO AGAIN, AND THIS TIME IT IS REAL. The
    # reference configuration has no observed age or sex, and the pool rule
    # now refuses a gene's lifetime penetrance it cannot place in the
    # horizon, so the ten monogenic rows are EVIDENCE gaps with typed
    # blockers: a fact about the person (BRCA1/2: age, sex) or a missing
    # source (FH genes: no verified age window). They must still never be
    # CONDITIONAL -- the widening this docstring warns against.
    assert _ACC["by_disposition"]["model_gap"] == 0
    mono = [r for r in _RESULTS if getattr(r, "mechanism", "") == "monogenic"]
    assert len(mono) == 10
    assert all(disposition_for(r) is FindingDisposition.EVIDENCE_GAP
               for r in mono)
    assert {getattr(r, "blocker").value for r in mono} == {
        "not_person_specifiable", "parameter_unsourced"}


def test_monogenic_rows_are_not_labelled_pharmacogenomic():
    """MUTATION GUARD for the defect above.

    `findings_with_economics` is a mixed list and the producer labels each
    row `kind`. Reintroducing a hardcoded mechanism in the converter
    fails here rather than silently moving ten findings into the wrong
    economic category.
    """
    by_mech = {}
    for r in _RESULTS:
        by_mech.setdefault(getattr(r, "mechanism", ""), 0)
        by_mech[getattr(r, "mechanism", "")] += 1
    assert by_mech.get("monogenic") == 10
    assert by_mech.get("pharmacogenomic") == 20  # 18 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; DPYD production row 2026-10-15: was 16


def test_unique_pathways_does_not_collapse_unnamed_rows():
    """A MISSING BENEFIT ID MUST NOT MERGE DISTINCT PATHWAYS.

    `unique_pathways` groups on benefit_id. Ten rows carried none, so all
    ten fell into one fallback bucket and the count came out at 13 --
    which happened to equal the number everyone expected, which is why it
    went unnoticed.

    It is now 21. The monogenic rows carry gene-keyed ids, and the
    pooled and value-of-information rows carry canonical ids too: they
    had been grouped together purely because their metadata was missing,
    which is the same collapse in a different place. Every row entering
    aggregation now has an identity, so nothing groups by accident.
    """
    from econ.finding_disposition import unique_pathways
    u = unique_pathways(_RESULTS)
    assert u["display_rows"] == 40  # 38 before lane B, B17: the CYP2D6 decision was split in two, and the tricyclic decision adds two rows; 36 before the DPYD production row
    assert u["unique_pathways"] == 23  # 22 before the CYP2D6 decision was split in two (lane B, B17: the tricyclic decision is a pathway of its own); DPYD production row 2026-10-15: was 21
    # And no row reaches aggregation without one.
    assert all(str(getattr(r, "benefit_id", "") or "") for r in _RESULTS)
    pgx = [k for k in u["rows_per_pathway"] if k.startswith("benefit:pgx:")]
    mono = [k for k in u["rows_per_pathway"]
            if k.startswith("benefit:monogenic:")]
    assert len(pgx) == 10 and len(mono) == 5   # 9 pgx pathways before the CYP2D6 decision was split in two (lane B, B17); 8 before the DPYD production row
    assert all(u["rows_per_pathway"][k] == 2 for k in pgx + mono)


def test_a_refuted_effect_is_an_evidence_gap_not_a_conditional_payoff():
    """CONDITIONAL PROMISES A PAYOFF. It says real value awaits a
    trigger, which is a claim about the evidence and not merely about
    the drug being untaken. SLCO1B1 myopathy events and CYP3A5 rejection
    were both looked for in randomized trials and not found, so filing
    them as CONDITIONAL would promise what those trials refuted.
    """
    # 13 pharmacogenomic/other + 10 monogenic (round 8; see the model-gap
    # test above)
    assert _ACC["by_disposition"]["evidence_gap"] == 23
    gaps = [r for r in _RESULTS
            if disposition_for(r) is FindingDisposition.EVIDENCE_GAP]
    pgx = [r for r in gaps
           if getattr(r, "mechanism", "") == "pharmacogenomic"]
    assert len(pgx) == 12
    # Every one names a gate reason rather than failing silently.
    from econ.intervention_effect import gate_for, EffectGate
    from econ.conditional_pgx_model import _PATHWAY_FOR_GENE
    reasons = {gate_for(p) for p in set(_PATHWAY_FOR_GENE.values())}
    assert EffectGate.SUPPORTED in reasons
    assert len(reasons) > 1


def test_the_withheld_models_still_execute():
    """36/36 EXECUTED is unaffected. The arithmetic runs; the number is
    withheld. A function that refuses to publish is not a function that
    failed, and conflating them would make honesty look like breakage."""
    from econ.conditional_pgx_model import build
    for gene in ("SLCO1B1", "CYP3A5"):
        spec = PGX_ECONOMICS[gene]
        m = build(gene=gene, drug=spec["drug"], spec=spec)
        assert m.executed
        assert not m.effect_supported
        assert m.reportable_nmb is None
        assert m.as_dict()["value_if_exposed"] is None
        assert m.evidence_grade == "EXPLORATORY"
