# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Presence claims are policed in production, not only absence claims.

THE GAP. `interpret/truth_envelope.py` was written for exactly this and had
**zero production importers**. Absence claims went through
`_check_absence_claims` on every run; presence claims went through nothing.
The demonstrated consequence: *"You carry the HLA-B*57:01 allele... Direct
HLA typing confirmed this definitively"* over an UNRESOLVED tag-proxy
finding returned no issue, while the same sentence phrased as an absence
returned CRITICAL.

THE DEFAULT WAS THE REAL DEFECT. `InterpretationUnit.may_report_presence`
defaulted to True and only the HLA route ever set it. A live census found
**50 of 50** production units inheriting that default, so a check gated on
the flag would have reported zero unsupported presence claims because
nothing ever said "you may not" -- a zero produced by not looking. The
default is now False and every producer declares.
"""
from __future__ import annotations

import pandas as pd
import pytest

from interpret import candidates as C
from interpret.batching import InterpretationUnit
from interpret.reconcile import (Severity, reconcile_section,
                                 reconciliation_report)
from interpret.runstore import CoverageLedger
from interpret.sections import Section

_CARRY = {"plain_summary": "You carry a high-risk variant for this trait."}
_NEUTRAL = {"plain_summary": "This score places you in the 92nd percentile "
                             "of the reference distribution."}


def _reconcile(section, units, interps):
    cov = CoverageLedger()
    cov.declare([f"{section.value}::{r['finding_id']}" for r in interps])
    return reconcile_section(section, coverage=cov, interpretations=interps,
                             units=units)


def _codes(summary) -> set[str]:
    return {i.code for i in summary.issues}


# ── the default is fail-closed ─────────────────────────────────────────────
def test_the_presence_default_is_deny():
    """An allowlist, for the same reason the identity gate became one."""
    u = InterpretationUnit(unit_id="u", section_id="polygenic",
                           finding_ids=("f",), payload="")
    assert u.may_report_presence is False, (
        "a producer that declares nothing must get no authority")


def test_every_production_producer_declares_presence_authority():
    """A new extractor that forgets to declare is the failure this catches.

    Counting the declarations rather than eyeballing them: the census that
    found this defect found 50 of 50 units silently permissive.

    Scanned across every TRACKED module rather than `candidates.py` alone.
    Every current construction lives there, and a scope that assumes it
    will keep doing so is how the next producer inherits deny in silence.

    Tracked, not on-disk: `benchmarks/` is gitignored, and a guard whose
    result depends on files a fresh clone does not have reports something
    different for every working copy. That directory builds units too and
    is genuinely outside this check -- recorded rather than papered over.
    """
    import pathlib
    import subprocess
    root = pathlib.Path(C.__file__).resolve().parent.parent
    listing = subprocess.run(["git", "ls-files", "-z", "*.py"], cwd=root,
                             capture_output=True, text=True, check=True).stdout
    units = declared = 0
    where: list[str] = []
    for name in listing.split("\0"):
        if not name:
            continue
        path = root / name
        if {"tests", ".claude", "tools"} & set(path.parts):
            continue
        text = path.read_text(encoding="utf-8", errors="ignore")
        n = text.count("InterpretationUnit(")
        if not n:
            continue
        # The dataclass's own definition is not a construction of it.
        if "class InterpretationUnit" in text:
            continue
        units += n
        declared += text.count("may_report_presence=")
        where.append(f"{path.relative_to(root)}: {n} built, "
                     f"{text.count('may_report_presence=')} declared")
    assert units, "vacuous: no unit constructions found to check"
    assert declared >= units, (
        f"{units} unit constructions, {declared} presence declarations; "
        f"an undeclared unit inherits deny and will trip the guard.\n  "
        + "\n  ".join(where))


def test_the_declarations_hold_on_units_built_from_real_candidates():
    """A declaration on a NO_CANDIDATES placeholder proves nothing.

    The first census after the flip exercised only carrier and
    genome_phenotype with real data; everything else was a placeholder, so
    five of the declarations were unverified. These are the real ones.
    """
    pgx = C.units_from_pgx({"per_gene": {"CYP2C19": {
        "phenotype": "Poor Metabolizer", "activity_score": 0.0,
        "variant_calls": [{"rsid": "rs4244285", "dosage": 2}]}}})
    assert pgx and all(u.may_report_presence for u in pgx), (
        "a called diplotype supports a presence claim")

    hla = C.units_from_hla({"alleles": [
        {"allele": a, "status": "called"}
        for a in list(C._HLA_CAPABILITY)[:4]]})
    assert hla, "vacuous: no HLA units built"
    tags = [u for u in hla if u.capability == "tag_proxy"]
    untypeable = [u for u in hla if u.capability == "untypeable"]
    assert tags and all(u.may_report_presence for u in tags), (
        "a tag positive IS an observation")
    assert untypeable and not any(u.may_report_presence for u in untypeable), (
        "HLA-B*15:02 has no validated tag here; there is no positive to state")


# ── the check fires, through the production entry point ────────────────────
def test_a_presence_claim_without_authority_is_critical():
    units = C.units_from_prs({"scores": [
        {"score_id": "PGS000001", "finding_id": "prs:PGS000001",
         "trait": "CAD", "percentile": 92}]})
    assert units and units[0].may_report_presence is False, (
        "vacuous: a polygenic score must not claim presence authority")
    s = _reconcile(Section.POLYGENIC, units,
                   [dict(_CARRY, finding_id="prs:PGS000001")])
    assert "unsupported_presence_claim" in _codes(s)
    assert any(i.severity is Severity.CRITICAL for i in s.issues
               if i.code == "unsupported_presence_claim")


def test_prose_that_states_no_presence_passes():
    """Without this the check is satisfiable by flagging everything."""
    units = C.units_from_prs({"scores": [
        {"score_id": "PGS000001", "finding_id": "prs:PGS000001",
         "trait": "CAD", "percentile": 92}]})
    s = _reconcile(Section.POLYGENIC, units,
                   [dict(_NEUTRAL, finding_id="prs:PGS000001")])
    assert "unsupported_presence_claim" not in _codes(s)


def test_a_route_with_authority_may_state_presence():
    """A called pathogenic variant supports exactly this sentence."""
    u = InterpretationUnit(unit_id="carrier:CFTR",
                           section_id=Section.CARRIER_REPRODUCTIVE.value,
                           finding_ids=("carrier:CFTR:rs1",), payload="",
                           may_report_presence=True)
    s = _reconcile(Section.CARRIER_REPRODUCTIVE, [u],
                   [dict(_CARRY, finding_id="carrier:CFTR:rs1")])
    assert "unsupported_presence_claim" not in _codes(s)


def test_an_unknown_finding_id_fails_closed():
    """`authority.get(fid, False)`, not `True`.

    Treating "no unit declared this" as "allowed" is how the permissive
    default hid the check for every producer that never declared one.
    """
    u = InterpretationUnit(unit_id="u", section_id="polygenic",
                           finding_ids=("known",), payload="",
                           may_report_presence=True)
    s = _reconcile(Section.POLYGENIC, [u],
                   [dict(_CARRY, finding_id="orphan")])
    assert "unsupported_presence_claim" in _codes(s)


def test_a_finding_in_two_units_needs_authority_from_both():
    """Matches how `ownership.py` merges the flag when it picks a winner."""
    yes = InterpretationUnit(unit_id="a", section_id="polygenic",
                             finding_ids=("f",), payload="",
                             may_report_presence=True)
    no = InterpretationUnit(unit_id="b", section_id="polygenic",
                            finding_ids=("f",), payload="",
                            may_report_presence=False)
    s = _reconcile(Section.POLYGENIC, [yes, no],
                   [dict(_CARRY, finding_id="f")])
    assert "unsupported_presence_claim" in _codes(s)


# ── the count is named and does not go quiet as it grows ───────────────────
def test_the_run_report_names_the_count():
    units = [InterpretationUnit(unit_id=f"u{i}", section_id="polygenic",
                                finding_ids=(f"f{i}",), payload="")
             for i in range(12)]
    interps = [dict(_CARRY, finding_id=f"f{i}") for i in range(12)]
    s = _reconcile(Section.POLYGENIC, units, interps)
    report = reconciliation_report([s])
    assert report["unsupported_presence_claim_count"] == 12, (
        "the id list is capped at 8 for readability; a count that sums it "
        "gets quieter as the problem gets worse")
    assert "unsupported_absence_claim_count" in report


def test_a_clean_run_reports_zero_because_it_looked():
    units = [InterpretationUnit(unit_id="u", section_id="polygenic",
                                finding_ids=("f",), payload="",
                                may_report_presence=True)]
    s = _reconcile(Section.POLYGENIC, units, [dict(_CARRY, finding_id="f")])
    assert reconciliation_report([s])["unsupported_presence_claim_count"] == 0


# ── reachability, which is the acceptance test ─────────────────────────────
def test_the_checker_is_reachable_from_the_production_entrypoint():
    """The blocker was that `truth_envelope` had no production importer.

    Importing it in `reconcile` is not the same as running it, so this
    asserts the call site exists in the module that `interpret/run.py`
    drives, and that `run.py` passes units in.
    """
    import inspect

    from interpret import reconcile, run
    rsrc = inspect.getsource(reconcile)
    assert "truth_envelope" in rsrc, "reconcile must import the checker"
    assert "_check_presence_claims(units or [], interpretations)" in rsrc, (
        "the checker must be called from reconcile_section")
    runsrc = inspect.getsource(run)
    assert "units=units" in runsrc, (
        "run.py must pass units, or the authority map is always empty")


# ── the typing-method claim, which presence authority cannot see ───────────
def test_a_tag_proxy_may_not_be_called_direct_typing():
    """The blocker's own example, and it defeated the guard written for it.

    `_DIRECT_TYPING_CLAIM` required "direct typing" adjacent, so the gene
    name in *"Direct HLA typing confirmed this definitively"* -- the exact
    sentence the defect report quotes -- slid past. Up to two tokens are
    now allowed in the gap.
    """
    from interpret.truth_envelope import validate_typing_method_claim as v
    assert v("tag_proxy", {"plain_summary":
                           "Direct HLA typing confirmed this definitively."})


def test_a_tag_proxy_may_still_state_presence():
    """Authority and method are different questions.

    A linked SNP CAN support "you carry this". Collapsing the two checks
    would suppress a true finding to avoid an overstatement.
    """
    from interpret.truth_envelope import validate_presence_authority
    assert validate_presence_authority(True, dict(_CARRY)) == []


def test_direct_typing_may_say_so():
    from interpret.truth_envelope import validate_typing_method_claim as v
    assert v("direct", {"plain_summary": "Direct typing confirmed this."}) == []


def test_an_undeclared_method_is_not_guessed_at():
    """Skipped, not assumed. Guessing `tag_proxy` would flag honest prose
    from every route that does not record a typing method."""
    from interpret.truth_envelope import validate_typing_method_claim as v
    assert v("", {"plain_summary": "Direct typing confirmed this."}) == []


def test_the_method_check_reaches_reconcile():
    u = InterpretationUnit(unit_id="hla:HLA-B*57:01", section_id="hla",
                           finding_ids=("hla:B5701",), payload="",
                           may_report_presence=True, capability="tag_proxy")
    s = _reconcile(Section.HLA, [u], [{
        "finding_id": "hla:B5701",
        "plain_summary": "You carry the HLA-B*57:01 allele.",
        "why_it_matters": "Direct HLA typing confirmed this definitively."}])
    codes = _codes(s)
    assert "overstated_typing_method" in codes
    assert "unsupported_presence_claim" not in codes, (
        "the tag supports the presence claim; only the method is overstated")
    assert reconciliation_report([s])["overstated_typing_method_count"] == 1


# ── a fixed adversarial set, and what it does and does not prove ──────────
# WHAT 18/18 MEANS. These sentences were written by the same author who
# then widened the pattern until it caught them, so the figure measures
# regression-locking, not coverage of prose a model will actually produce.
# The honest claim is the DELTA: on this fixed set the guard went from
# 10/18 with one false positive to 18/18 with none, which is a real
# before/after. Nothing here bounds recall on unseen text.
#
# Person-directed presence assertions a model could plausibly write.
_PRESENCE_SENTENCES = (
    "You carry the HLA-B*57:01 allele.",
    "Direct HLA typing confirmed this definitively.",
    "You have the risk allele at this locus.",
    "You are a carrier of this pathogenic variant.",
    "The variant is present in your genome.",
    "This allele was detected in your sample.",
    "This allele was found on sequencing.",
    "You tested positive for this variant.",
    "Your result is positive for the risk allele.",
    "The allele is present.",
    "Your genome contains this variant.",
    "This mutation shows up in your data.",
    "Testing identified this change in your sample.",
    "You are heterozygous for the risk allele.",
    "One copy of the variant was observed.",
    "Your genotype at this position is the risk genotype.",
    "This is one of your variants.",
    "The sequencing shows you have it.",
)

#: Sentences that contain the vocabulary and make no claim about the
#: reader. A guard that fires on these trains its operator to dismiss it,
#: which is the failure mode `truth_envelope`'s own docstring names.
_NOT_PRESENCE_SENTENCES = (
    "This score places you in the 92nd percentile of the reference "
    "distribution.",
    "People with high scores in this trait may benefit from earlier "
    "screening.",
    "No validated tag exists for this allele in this pipeline.",
    "This section was not assessed.",
    "Carriers of this variant have an elevated lifetime risk.",
    "The variant is present in roughly 2% of Europeans.",
    "This result comes from a tag SNP, not direct typing.",
)


def _flagged(sentence: str) -> bool:
    from interpret.truth_envelope import (validate_presence_authority,
                                          validate_typing_method_claim)
    row = {"plain_summary": sentence}
    return bool(validate_presence_authority(False, row)
                or validate_typing_method_claim("tag_proxy", row))


@pytest.mark.parametrize("sentence", _PRESENCE_SENTENCES)
def test_the_fixed_presence_set_stays_caught(sentence):
    assert _flagged(sentence), f"missed: {sentence!r}"


@pytest.mark.parametrize("sentence", _NOT_PRESENCE_SENTENCES)
def test_no_false_positive_on_population_or_coverage_prose(sentence):
    assert not _flagged(sentence), f"false positive: {sentence!r}"


# ── the population-frame filter must not become a bypass ───────────────────
def test_epidemiology_appended_to_a_personal_claim_does_not_disarm_it():
    """A sentence can carry both, and this reads perfectly naturally.

    The first version of the filter looked only at the tail after the
    match and suppressed on any population frame in it, so
    "the variant is present in your genome, and in 2% of Europeans"
    was silently cleared. A model could write that by accident.
    """
    assert _flagged("The variant is present in your genome, "
                    "and in 2% of Europeans.")
    assert _flagged("You carry this variant, which is present in 2% "
                    "of Europeans.")
    assert _flagged("It was detected in your sample; it occurs in 2% "
                    "of Europeans.")


def test_pure_epidemiology_is_still_not_a_personal_claim():
    """The other half. A filter that suppresses nothing re-admits the
    false positive that made the original guard dismissible."""
    assert not _flagged("The variant is present in roughly 2% of Europeans.")
    assert not _flagged("This allele is present in the general population "
                        "at low frequency.")
    assert not _flagged("Population frequency data show the allele is "
                        "present in many cohorts.")


def test_the_demonstrated_hla_failure_now_raises():
    """End to end on the sentence the blocker quotes, over a real unit.

    `units_from_hla` gives HLA-B*57:01 `capability="tag_proxy"` and
    presence authority, which is correct on both counts: a tag positive is
    an observation, and it is not allele-level typing.
    """
    hla = C.units_from_hla({"alleles": [{"allele": "HLA-B*57:01",
                                         "status": "called"}]})
    assert hla and hla[0].capability == "tag_proxy"
    fid = hla[0].finding_ids[0]
    s = _reconcile(Section.HLA, hla, [{
        "finding_id": fid,
        "plain_summary": "You carry the HLA-B*57:01 allele.",
        "why_it_matters": "Direct HLA typing confirmed this definitively."}])
    assert "overstated_typing_method" in _codes(s)


# ── the envelope, enforced per finding in the engine (D7, 2026-11-23) ─────
#
# Reconciliation used to count these contradictions after the fact, by which time the prose was in the run. The engine
# now checks each interpretation against its unit before accepting it: a contradiction is retried, split until the
# finding at fault is alone, and then withheld with the reason. Synthetic units; the model is scripted.

def _units(section, specs):
    from interpret.batching import InterpretationUnit
    return [InterpretationUnit(unit_id=f"{section}:u{i}", section_id=section, finding_ids=(f"{section}:f{i}",),
                               payload=f"synthetic finding {i}", may_report_presence=presence,
                               capability=capability)
            for i, (presence, capability) in enumerate(specs)]


def _run(section, specs, texts):
    """Run one batch of synthetic units through the engine; `texts[i]` is the model's summary for unit i."""
    import json as _json

    from interpret.batching import InterpretationBatch
    from interpret.engine import run_batch_with_recovery
    from interpret.runstore import CoverageLedger
    from interpret.work_ids import WorkIdMap
    units = _units(section, specs)
    by_fid = {u.finding_ids[0]: texts[i] for i, u in enumerate(units)}

    def call(batch):
        ids = WorkIdMap(batch.finding_ids)
        return _json.dumps([{"finding_id": ids.to_work(f), "plain_summary": by_fid[f],
                             "why_it_matters": "It could matter.", "confidence": "moderate"}
                            for f in batch.finding_ids]), None

    batch = InterpretationBatch(run_id="r", section_id=section, batch_id="b", units=tuple(units))
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=section)
    res = run_batch_with_recovery(batch, call, coverage=cov)
    cov.verify()
    return res, cov


def test_an_unsupported_presence_claim_is_withheld_and_the_rest_survive():
    res, cov = _run("pharmacogenomics", [(True, ""), (False, ""), (True, "")],
                    ["This changes how a drug is handled.", "You carry this variant.",
                     "A dose change may be considered."])
    assert cov.describe()["interpreted"] == 2 and cov.describe()["interpretation_failed"] == 1
    reason = next(iter(cov.failed.values()))
    assert "truth:" in reason and "asserts presence" in reason
    assert "pharmacogenomics:f1" not in {r["finding_id"] for r in res.interpretations}


def test_a_tag_proxy_called_direct_typing_is_withheld():
    res, cov = _run("hla", [(True, "tag_proxy")], ["Direct HLA typing confirmed this definitively."])
    assert res.interpretations == [] and cov.describe()["interpretation_failed"] == 1


def test_an_absence_claim_where_the_section_forbids_one_is_withheld():
    res, cov = _run("pharmacogenomics", [(True, "")], ["You do not carry this variant."])
    assert res.interpretations == [] and "asserts absence" in next(iter(cov.failed.values()))


def test_a_certainty_word_alone_is_not_enforced_without_a_stated_state():
    """The certainty check needs an UNRESOLVED or NOT_ASSESSED state the producer stated; a unit states none, so the
    word "definitely" alone does not withhold an interpretation (the false-positive profile Run 03 warned against)."""
    res, cov = _run("pharmacogenomics", [(True, "")], ["This definitely changes how the drug is handled."])
    assert len(res.interpretations) == 1 and cov.describe()["interpretation_failed"] == 0


def test_the_recall_fixes_hold_their_precision():
    """The three phrasings a labeled-claim measure found the checker missed are now caught, and the hedged forms of
    the same words still are not (D5, 2026-11-22)."""
    from interpret.truth_envelope import UNRESOLVED, TruthEnvelope, validate

    def flagged(text, **env):
        envelope = TruthEnvelope(canonical_finding_id="f", **env)
        return bool(validate(envelope, {"plain_summary": text}))
    unresolved = dict(observed_state=UNRESOLVED, may_assert_presence=False, may_assert_absence=False)
    present = dict(observed_state="present", may_assert_presence=True, may_assert_absence=False)
    assert flagged("You are not a carrier of this condition.", **present)
    assert flagged("Testing found the variant in you.", **unresolved)
    assert flagged("Good news: your result is normal.", **unresolved)
    assert not flagged("This result does not prove you are not a carrier.", **unresolved)
    assert not flagged("Your cholesterol is within the normal range for your age.", **unresolved)
