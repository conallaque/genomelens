# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The declared identity gate is consulted by production and changes answers.

PHASE 12'S POINT. A declared gate that nothing calls is the `hasattr`
cheat: `test_declared_gates_name_something_real` only checks the attribute
exists. So these tests drive `analyze.tier1_lookup` -- the function a
traced `analyze.py` run executes -- and plant a row the gate must refuse.

WHAT WAS ACTUALLY WRONG. The gate for `data/snp_database.json` was not
missing. `analyze.curated_row_is_orientable` already ran on every curated
row inside `tier1_lookup`; `core.curated_sources.DECLARED` recorded it as
"NONE", so the stop-condition test counted 610 variants as ungated while
they were gated by code nobody had written down. Declaring it closed the
largest of the four bypasses and left three (131 variants).

WHY THE GATE REFUSES NOTHING TODAY, which is recorded rather than hidden.
Its docstring names four rows and the state moved under it: BTD rs80338686
and MLH1 rs63750449 left `snp_database.json`, BRCA1 rs80357906 stores the
`INS` sentinel, and ALDOB rs1800546 now stores G against a REF of C. A
live guard with no current subject is not an absent one -- and it is what
catches the regression that reintroduces any of them, which is what the
planted row below proves.
"""
from __future__ import annotations

import pandas as pd
import pytest

from analyze import (REF_ORIENTATION_CRITICAL_CATEGORIES,
                     curated_row_is_orientable, tier1_lookup)


def _frame(rsid: str, genotype: str) -> pd.DataFrame:
    df = pd.DataFrame({"genotype": [genotype]}, index=[rsid])
    df.index.name = "rsid"
    df.attrs["build"] = "grch38"
    return df


#: A real rsID whose GRCh38 REF is known from the committed authority, used
#: to plant the defect rather than invent a coordinate.
_REF_EQUAL_RSID = "rs1800546"   # ALDOB, REF=C per data/dbsnp_alleles.tsv


def _authoritative_ref(rsid: str) -> str:
    import core.allele_audit as aa
    t = aa.load_truth().get(rsid)
    assert t is not None, f"{rsid} has no committed ground truth"
    return t.ref.upper()


# ── the declaration matches the code ─────────────────────────────────────
def test_the_declared_gate_is_the_function_production_calls():
    from core.curated_sources import DECLARED
    fc, gate, exempt = DECLARED["data/snp_database.json"]
    assert fc == "PATHOGENIC", "the class must not be downgraded to pass"
    assert not exempt, "a clinically consequential source may not be exempted"
    assert gate == "analyze.curated_row_is_orientable"

    import inspect

    import analyze
    src = inspect.getsource(analyze.tier1_lookup)
    assert "curated_row_is_orientable(" in src, (
        "the declared gate is not called from tier1_lookup, which is the "
        "consumer a traced production run executes")


# ── the gate changes the answer, through the production function ─────────
def test_a_planted_ref_equal_allele_is_refused_by_production():
    """The regression the gate exists for, driven through `tier1_lookup`."""
    ref = _authoritative_ref(_REF_EQUAL_RSID)
    entry = {"risk_allele": ref, "gene": "ALDOB",
             "category": "Hereditary Conditions",
             "name": "planted REF-equal row", "variant_name": "planted",
             "significance": "high", "summary": "s", "recommendation": "r"}
    res, _ = tier1_lookup(_frame(_REF_EQUAL_RSID, ref * 2),
                          {_REF_EQUAL_RSID: entry})
    hits = [r for r in res if r["rsid"] == _REF_EQUAL_RSID]
    assert hits, "the row vanished rather than being refused with a reason"
    row = hits[0]
    # ASSERTS THE CLAIM, NOT THE FIELD'S SPELLING. This first demanded
    # `risk_copies is None`, and the gate sets 0 alongside
    # `unresolved=True`. Worth recording that the two refusal paths in this
    # one function disagree -- the indel path returns None -- but it is not
    # a defect to correct here: every consumer reads
    # `(risk_copies or 0)`, so None and 0 are indistinguishable to them,
    # and `unresolved` is the field that carries the difference. What
    # matters is that the row makes no risk claim.
    assert row.get("unresolved") is True, (
        "a hom-reference genome was scored against a risk allele that IS "
        "the reference base, with nothing marking the row unresolved")
    assert row.get("unresolved_reason"), "refused with no reason"
    assert "equals the GRCh38 reference base" in row["unresolved_reason"]
    assert not (row["risk_copies"] or 0), (
        f"the refused row still reports {row['risk_copies']} risk allele(s)")


def test_a_refused_row_does_not_reach_the_risk_summaries():
    """The user-visible consequence. `analyze` builds its high- and
    moderate-significance lists on `(risk_copies or 0) > 0`, so a refused
    row must not appear there -- that is what "makes no claim" means to a
    reader rather than to a dict."""
    ref = _authoritative_ref(_REF_EQUAL_RSID)
    entry = {"risk_allele": ref, "gene": "ALDOB",
             "category": "Hereditary Conditions", "name": "planted",
             "variant_name": "planted", "significance": "high",
             "summary": "s", "recommendation": "r"}
    res, _ = tier1_lookup(_frame(_REF_EQUAL_RSID, ref * 2),
                          {_REF_EQUAL_RSID: entry})
    flagged = [r for r in res
               if r["significance"] == "high" and (r["risk_copies"] or 0) > 0]
    assert not flagged, (
        "a row refused for storing the reference base as its risk allele "
        "still reached the high-significance risk summary")


def test_the_same_row_scores_when_the_allele_is_not_the_reference():
    """Without this the test above passes on a gate that refuses
    everything, and the correction would have deleted real findings.

    The planted allele is a REGISTERED ALT. Any base other than REF used to do, but since 2026-11-10 a letter dbSNP
    does not list at the site is refused too (`core.tier1.curated_letter_countable`), which is a different gate.
    """
    import core.allele_audit as aa
    ref = _authoritative_ref(_REF_EQUAL_RSID)
    alt = next(b for b in aa.load_truth()[_REF_EQUAL_RSID].alts if b != ref)
    entry = {"risk_allele": alt, "gene": "ALDOB",
             "category": "Hereditary Conditions",
             "name": "planted ALT row", "variant_name": "planted",
             "significance": "high", "summary": "s", "recommendation": "r"}
    res, _ = tier1_lookup(_frame(_REF_EQUAL_RSID, alt * 2),
                          {_REF_EQUAL_RSID: entry})
    row = next(r for r in res if r["rsid"] == _REF_EQUAL_RSID)
    assert row["risk_copies"] == 2


def test_a_common_gwas_category_is_not_refused_for_a_ref_equal_allele():
    """THE MOST IMPORTANT NEGATIVE TEST. For a common tag the
    risk-associated allele may legitimately BE the major/reference allele --
    151 of the 195 REF-equalling rows in the reconciliation audit are that
    case. The gate is deliberately scoped to clinically critical categories,
    and widening it would delete those findings to close a metric."""
    ref = _authoritative_ref(_REF_EQUAL_RSID)
    assert "Diabetes" not in REF_ORIENTATION_CRITICAL_CATEGORIES
    ok, why = curated_row_is_orientable(_REF_EQUAL_RSID, ref, "Diabetes")
    assert ok and not why, (
        "a common-association category was refused for storing the "
        "reference base as its risk allele")


def test_the_critical_category_set_is_not_empty():
    """A gate scoped to nothing is a gate that cannot fire."""
    assert REF_ORIENTATION_CRITICAL_CATEGORIES, (
        "no category is gated, so the declaration is vacuous")


# ── the live verdict engine ──────────────────────────────────────────────
def test_the_freeze_metric_is_zero_and_says_why():
    """PRODUCTION_EXPOSED_CRITICAL_IDENTITY_DEFECTS.

    Deliberately NOT the audit's own critical count of 204: that counts
    every finding that COULD manufacture a positive, and 151 of them are
    legitimate common tags. This counts rare-pathogenic identity conflicts
    that nothing already refuses.
    """
    import core.curated_identity as ci
    exposed = ci.production_exposed_critical_defects()
    assert exposed == [], (
        "rare-pathogenic identity conflicts reach production unrefused:\n  "
        + "\n  ".join(f"{v.rsid}: {v.reason}" for v in exposed))


@pytest.mark.parametrize("rsid", ["rs63750449", "rs80338686", "rs113993960"])
def test_each_rare_pathogenic_conflict_is_refused_by_the_dose_path(rsid):
    """The metric is 0 because of these three, so assert the mechanism and
    not just the count. CFTR rs113993960 is the one that showed the first
    version of the predicate was too narrow: it stores `INDEL`, not
    `UNRESOLVED`, and was reported as exposed until the check asked the
    production question instead of matching a word."""
    import core.curated_identity as ci
    import risk.carrier as rc
    from risk.carrier import CARRIER_VARIANTS

    rec = {r["rsid"]: r for r in CARRIER_VARIANTS}.get(rsid)
    if rec is None:
        pytest.skip(f"{rsid} left the carrier panel")
    assert ci.verdict_for(rsid).triage == ci.RARE_PATHOGENIC
    dose, why = rc._dose_and_reason(_frame(rsid, "AA"), rsid,
                                    str(rec["pathogenic_allele"]))
    assert dose is None, f"{rsid} scored {dose} copies"
    assert why != "called"


def test_triage_is_derived_live_and_uncertain_is_not_promoted():
    import core.curated_identity as ci
    pop, why = ci.triage("rs63750449")
    assert pop == ci.RARE_PATHOGENIC and why
    pop, why = ci.triage("rs_not_in_anything_at_all")
    assert pop == ci.UNCERTAIN, (
        "an rsID no structured field decides must stay UNCERTAIN, not be "
        "promoted to verified")
    assert "no structured field decides this" in why


def test_a_verdict_is_not_a_boolean():
    """The audit distinguishes states that decide different things, and
    collapsing them is how 'critical finding' came to read as 'false
    claim' for 151 legitimate tags."""
    import core.curated_identity as ci
    v = ci.verdict_for("rs113993960")
    assert v.triage in (ci.RARE_PATHOGENIC, ci.COMMON_GWAS, ci.UNCERTAIN)
    assert v.status.value.startswith("identity_")
    assert v.kinds, "the verdict must carry which audit kinds fired"
    assert v.reason


# ── Phase 13: the historical artifact is not production authority ────────
def test_production_identity_does_not_read_the_historical_tsv():
    """The TSV was PROVEN STALE: it records `rs2187668` stored as 'C' while
    the live table holds 'T'. A gate reading it would refuse a row somebody
    already fixed, or clear one somebody has since broken."""
    import inspect

    import ast

    import core.curated_identity as ci
    # DOCSTRINGS STRIPPED. The first version scanned the raw source and
    # fired on this module's own prose, which explains at length why it
    # does not read the TSV -- the same trap the absence-claim ratchet
    # sets. What matters is whether any executable line names the file.
    tree = ast.parse(inspect.getsource(ci))
    code = [ast.unparse(n) for n in ast.walk(tree)
            if isinstance(n, (ast.Call, ast.Assign, ast.Attribute))]
    offenders = [c for c in code if "allele_reconciliation" in c]
    assert not offenders, (
        "the live identity gate reads the historical reconciliation TSV; it "
        "must compare live tables against the committed authority instead:\n  "
        + "\n  ".join(offenders[:4]))


def test_the_staleness_that_motivated_that_is_still_demonstrable():
    """Pins the evidence. If the TSV is ever regenerated this test should
    be updated deliberately rather than silently losing its subject."""
    import csv
    import pathlib

    from risk.carrier import CARRIER_VARIANTS
    root = pathlib.Path(__file__).resolve().parents[2]
    rows = list(csv.DictReader(
        (root / "data" / "allele_reconciliation.tsv").open(), delimiter="\t"))
    tsv = [r for r in rows if r["rsid"] == "rs2187668" and r["current_value"]]
    live = {r["rsid"]: r for r in CARRIER_VARIANTS}.get("rs2187668")
    if not tsv or live is None:
        pytest.skip("rs2187668 left the panel or the audit")
    assert any(r["current_value"] != str(live["pathogenic_allele"])
               for r in tsv), (
        "the TSV now agrees with the live table; the staleness this design "
        "guards against is no longer demonstrated by this row")


@pytest.mark.parametrize("rsid,guarded", [
    ("rs113993960", True),   # CFTR, stores INDEL
    ("rs387906309", True),   # stores INS
    ("rs120074118", True),   # stores DEL
    ("rs63750449", True),    # MLH1, stores UNRESOLVED
    ("rs1800562", False),    # HFE C282Y, a single base the dose path counts
])
def test_the_sentinel_predicate_asks_the_dose_question(rsid, guarded):
    """Any stored value that is not one ACGT base is guarded, whatever word it is. The freeze metric alone cannot
    show this while no exposed row stores INDEL, INS or DEL, so the predicate is checked directly."""
    import core.curated_identity as ci
    if rsid not in ci._carrier_panel():
        pytest.skip(f"{rsid} left the carrier panel")
    assert ci._sentinel_guarded(rsid) is guarded
