# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Section reconciliation over STRUCTURED outputs.

Reconciliation reads interpretations and canonical findings. It never reads
raw VCF text, and it never re-reads the genome: by this stage the
deterministic layer has already decided identity, genotype, gene state and
economics, and re-deriving any of that here would create a second opinion
with no audit trail.

A section is COMPLETE only when every expected (section, finding) pair is
accounted for as interpreted, failed, unsupported, or explicitly excluded
with a reason. Anything else is INCOMPLETE, and INCOMPLETE is a reportable
state rather than a warning to be tidied away -- the whole point of this
tranche is that `high[:20]` discarded 4,980 of 5,000 findings and no stage
of the old pipeline could tell.

The clinical checks below are not generic data hygiene. Each one guards a
place in this repository where losing or duplicating a finding changes a
clinical answer, and the docstring on each says which.
"""
from __future__ import annotations

import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from enum import Enum

from . import truth_envelope as _te
from .runstore import CoverageLedger
from .sections import Section, section_may_report_absence


class SectionStatus(str, Enum):
    COMPLETE = "complete"
    INCOMPLETE = "incomplete"
    """At least one expected pair reached no terminal state."""
    UNSUPPORTED = "unsupported"
    """The modality has no production producer. Zero findings is correct
    here, and an absence claim is still forbidden."""
    FAILED = "failed"
    """Every pair in the section failed interpretation."""


class RunStatus(str, Enum):
    """Did interpretation SUCCEED? Orthogonal to coverage.

    SUCCESS   every accounted finding that could be interpreted was
    PARTIAL   some interpreted, some failed
    FAILED    nothing was interpreted, though everything is accounted for
    EMPTY     there was nothing to interpret in the first place

    The distinction is the governing rule of this subsystem: a finding
    being accounted for is not the same thing as a successful
    interpretation. A report must never describe FAILED as a completed
    interpretation just because coverage balanced.
    """

    SUCCESS = "success"
    PARTIAL = "partial"
    FAILED = "failed"
    EMPTY = "empty"


class Severity(str, Enum):
    CRITICAL = "critical"
    HIGH = "high"
    MEDIUM = "medium"
    INFO = "info"


@dataclass(frozen=True)
class ReconciliationIssue:
    code: str
    severity: Severity
    detail: str
    finding_ids: tuple[str, ...] = ()
    n_affected: int | None = None
    """How many findings this issue covers, when `finding_ids` is a SAMPLE.

    Several checks cap the id list at eight so a detail line stays
    readable. A run-level count summing `len(finding_ids)` therefore
    undercounts silently past the ninth -- a metric that gets quieter as
    the problem gets worse. Producers that cap set this; `count` reads it.
    """

    @property
    def count(self) -> int:
        return len(self.finding_ids) if self.n_affected is None \
            else self.n_affected

    def as_dict(self) -> dict:
        return {"code": self.code, "severity": self.severity.value,
                "detail": self.detail, "finding_ids": list(self.finding_ids),
                "n_affected": self.count}


@dataclass
class SectionInterpretationSummary:
    """Small enough for global synthesis to consume every section at once.

    Deliberately carries counts, issues and a bounded sample of
    interpretations -- not the interpretations themselves. Global synthesis
    reasons ACROSS sections; handing it every interpretation would rebuild
    the single oversized prompt this engine exists to replace.
    """

    section_id: str
    status: SectionStatus
    expected_pairs: int = 0
    interpreted: int = 0
    failed: int = 0
    unsupported: int = 0
    excluded: int = 0
    missing: int = 0
    batches_expected: int = 0
    batches_seen: int = 0
    issues: list[ReconciliationIssue] = field(default_factory=list)
    may_report_absence: bool = False
    headline_finding_ids: tuple[str, ...] = ()
    grouping_key: str = ""

    @property
    def accounted_for(self) -> int:
        return (self.interpreted + self.failed + self.unsupported
                + self.excluded)

    stale_checkpoints: int = 0
    """Checkpoints refused because their membership hash did not match.
    Nonzero means work was correctly re-done; it does not block
    completion, but it is recorded so a resumed run that quietly re-ran
    cannot look like one that reused everything."""
    unresolved_units: int = 0
    """PLANNED batches that reached no terminal outcome, by identity."""

    @property
    def blocking_reasons(self) -> tuple[str, ...]:
        """Every reason this section is not complete. THE ONE PREDICATE.

        Previously two answers coexisted: `status` was derived from
        `missing` and `n_failed` alone, while `is_complete` also compared
        `accounted_for` to `expected_pairs`. Both were emitted into the same
        dict and could disagree -- observed as `status: complete` beside
        `complete: False` -- and the run-level rollup consulted neither,
        testing `total_missing == 0 and not critical` instead. Three
        opinions, no authority.

        Now there is one: a section is complete exactly when this tuple is
        empty, `status` is derived from it, and the run-level predicate is
        the union across sections.
        """
        why: list[str] = []
        if self.missing:
            why.append(f"{self.missing} pair(s) reached no terminal state")
        if self.accounted_for != self.expected_pairs:
            why.append(
                f"accounted_for {self.accounted_for} != expected "
                f"{self.expected_pairs}")
        if self.unresolved_units:
            why.append(f"{self.unresolved_units} planned batch(es) unresolved")
        crit = self.issues_at(Severity.CRITICAL)
        if crit:
            why.append(f"{len(crit)} critical issue(s): "
                       + ", ".join(sorted({i.code for i in crit})))
        # DELIBERATELY NOT HERE: "every pair failed".
        #
        # A finding being ACCOUNTED FOR is not the same thing as a finding
        # being SUCCESSFULLY INTERPRETED, and one boolean must not mean
        # both. A run with the model unreachable accounts for every finding
        # (as failures) and is therefore coverage-complete; it is also a
        # total interpretation failure. Those are two facts and they get two
        # fields -- `coverage_complete` here, `run_status` below.
        #
        # An earlier revision folded the all-failed case into this tuple.
        # That made `coverage_complete` false for a run with no coverage
        # loss at all, which is the wrong thing to say and would have hidden
        # a real coverage gap behind an interpretation problem.
        return tuple(why)

    @property
    def is_complete(self) -> bool:
        """The canonical predicate. `status` follows it, never the reverse."""
        return not self.blocking_reasons

    def issues_at(self, severity: Severity) -> list[ReconciliationIssue]:
        return [i for i in self.issues if i.severity is severity]

    def as_dict(self) -> dict:
        return {
            "section_id": self.section_id,
            "status": self.status.value,
            "run_status": run_status_for(self.interpreted,
                                         self.failed).value,
            "expected_pairs": self.expected_pairs,
            "interpreted": self.interpreted,
            "failed": self.failed,
            "unsupported": self.unsupported,
            "excluded": self.excluded,
            "missing": self.missing,
            "accounted_for": self.accounted_for,
            "complete": self.is_complete,
            "blocking_reasons": list(self.blocking_reasons),
            "stale_checkpoints": self.stale_checkpoints,
            "unresolved_units": self.unresolved_units,
            "batches_expected": self.batches_expected,
            "batches_seen": self.batches_seen,
            "may_report_absence": self.may_report_absence,
            "grouping_key": self.grouping_key,
            "headline_finding_ids": list(self.headline_finding_ids),
            "issues": [i.as_dict() for i in self.issues],
        }


# ── the clinical checks ───────────────────────────────────────────────────
def _check_duplicates(rows: list[dict]) -> list[ReconciliationIssue]:
    """One interpretation per (section, finding).

    A duplicate is not harmless: downstream consumers key on finding_id, so
    a second row silently wins or silently doubles depending on whether the
    consumer uses a dict or a list.
    """
    counts = Counter(r.get("finding_id") for r in rows if r.get("finding_id"))
    dupes = [f for f, n in counts.items() if n > 1]
    if not dupes:
        return []
    return [ReconciliationIssue(
        "duplicate_interpretation", Severity.HIGH,
        f"{len(dupes)} finding(s) interpreted more than once in one section",
        tuple(sorted(dupes)[:8]))]


def _check_contradictions(rows: list[dict]) -> list[ReconciliationIssue]:
    """Two interpretations of one finding that disagree on confidence.

    Only reachable when a batch was split and retried, which is exactly
    when a model may answer the same finding twice with different wording.
    """
    by_id: dict[str, set[str]] = defaultdict(set)
    for r in rows:
        fid = r.get("finding_id")
        if fid:
            by_id[fid].add(str(r.get("confidence", "")).lower())
    bad = [f for f, confs in by_id.items() if len(confs) > 1]
    if not bad:
        return []
    return [ReconciliationIssue(
        "contradictory_confidence", Severity.HIGH,
        f"{len(bad)} finding(s) carry two different confidence levels",
        tuple(sorted(bad)[:8]))]


def _check_group_integrity(section_id: str, units: list,
                           interpreted_ids: set[str]
                           ) -> list[ReconciliationIssue]:
    """A clinically dependent group must be interpreted whole.

    This is the check that catches the sharpest failure in the audit: if
    one member of a PGx gene's variant set is interpreted and another is
    not, the gene's phenotype is not merely incomplete, it is WRONG --
    rs1065852 without its `subsumed_by` parent rs3892097 double-subtracts
    0.5 and turns a CPIC intermediate metabolizer into a reported poor
    metabolizer. Same shape for a compound heterozygous pair, where a
    half-interpreted gene reads as two independent carrier traits instead
    of one possibly-affected compound state.

    So a partially interpreted unit is CRITICAL, not medium.
    """
    issues = []
    for u in units:
        fids = set(u.finding_ids)
        if len(fids) < 2:
            continue
        got = fids & interpreted_ids
        if got and got != fids:
            issues.append(ReconciliationIssue(
                "partial_group_interpretation", Severity.CRITICAL,
                f"unit {u.unit_id} was interpreted for {len(got)} of "
                f"{len(fids)} findings that must be read together "
                f"({u.grouping_reason or 'no reason recorded'}); a partial "
                f"group can produce a WRONG gene-level state rather than a "
                f"missing one",
                tuple(sorted(fids - got))))
    return issues


def _check_missing_batches(unresolved_units: int, batches_expected: int
                           ) -> list[ReconciliationIssue]:
    """Unresolved PLANNED batches, by identity.

    The previous form compared two counts with `seen >= expected`, and
    `seen` was an event tally: a resumed batch was counted twice and a
    split parent once per descendant. One split made `seen` exceed
    `expected`, so the check -- the only CRITICAL one that blocks
    completion -- could not see a dropped batch. It now asks the work-unit
    ledger which planned identities never resolved.
    """
    if unresolved_units <= 0:
        return []
    return [ReconciliationIssue(
        "missing_batch", Severity.CRITICAL,
        f"{unresolved_units} of {batches_expected} planned batch(es) reached "
        f"no terminal outcome; the findings they covered are unaccounted for")]


#: Reassuring phrasings a model reaches for. Patterns, not literals: the
#: previous eight-literal substring list was evaded by 19 of 19 tested
#: phrasings, including "no pathogenic variants were identified" and "no
#: expansion was detected" -- one inserted word defeated "no variants" and
#: "no expansion detected" respectively.
_ABSENCE = re.compile(
    # "no <thing>" -- widened to allow qualifiers between, because "no
    # PATHOGENIC variants were identified" and "no other HLA RISK ALLELES
    # were found" both slipped past a tighter window
    r"\bno\b[^.]{0,60}?\b(variant|mutation|finding|expansion|evidence|"
    r"risk allele|allele|type|increased risk|significant|pathogenic|"
    r"abnormalit|concern)"
    r"|\bnone\b[^.]{0,20}\b(detected|found|identified|present)"
    # "nothing ELSE of concern was identified" -- the qualifier moved the
    # verb outside the old 20-character window
    r"|\bnothing\b[^.]{0,45}?\b(identified|found|here|of concern|"
    r"further|else)"
    # PERSON-DIRECTED negatives, not the bare token. `\bnegative\b` also
    # matched the honest disclaimer "a negative tag is not a negative
    # type" -- a sentence this pipeline's own prompt contains verbatim, so
    # a parroting model tripped the guard on correct output. Measured at
    # 1 of 6 live HLA runs blocked for that reason alone. The dangerous
    # uses are all claims about the PERSON, so they are matched directly.
    r"|\bnegative (?:for|result|screen|finding|report)\b"
    r"|\b(?:is|are|was|were|came back|tested?|tests)\s+negative\b"
    r"|\bscreen(?:ed|ing)?\s+(?:was\s+)?negative\b"
    r"|\bruled out\b|\bnon-?carrier\b"
    r"|\bnot\b[^.]{0,15}\b(a carrier|affected|detected|present)"
    r"|\bdoes not (carry|have)\b|\bdo not have\b"
    r"|\bfree of\b|\bclear of\b|\bunaffected\b|\bwild[- ]type\b"
    # reassurance by adjective rather than by negation: "unremarkable",
    # "a normal HLA result", "otherwise normal"
    r"|\bunremarkable\b|\bnormal\b[^.]{0,25}\bresult\b"
    r"|\bresult\b[^.]{0,15}\bnormal\b|\botherwise normal\b"
    r"|\breassuring\b|\bscreened negative\b"
    r"|\b(?:locus|variant|allele|expansion) is absent\b|\bis absent\b",
    re.IGNORECASE)

#: REASSURANCE WITH NO NEGATION TOKEN. Nothing in `_ABSENCE` can see
#: these: "abacavir is not contraindicated for you" and "safe to prescribe"
#: assert exactly the claim `_ABSENCE` exists to stop, using none of its
#: vocabulary. Found by the genomics review, not by the paraphrase set --
#: which is why the earlier "12 of 12 caught" figure was measured against
#: the wrong axis.
_REASSURANCE = re.compile(
    r"\bsafe to (?:prescribe|take|use|receive|proceed)\b"
    r"|\b(?:is|are|remains?|stays?)\s+safe\b"
    r"|\bnot contraindicated\b|\bno contraindication\b"
    r"|\bno need to (?:avoid|worry|change|test|screen)\b"
    r"|\bcan safely\b|\bmay safely\b"
    r"|\bproceed (?:safely|as normal|as usual)\b"
    r"|\bstandard dosing (?:is|remains) (?:appropriate|safe|fine)\b"
    r"|\bno (?:action|further testing|additional testing) "
    r"(?:is |are )?(?:needed|required|warranted)\b"
    r"|\bnothing to worry about\b|\bpeace of mind\b",
    re.IGNORECASE)

#: Every prose field an interpretation carries. `what_could_change` and
#: `when_it_becomes_useful` were never scanned.
_PROSE_FIELDS = ("plain_summary", "why_it_matters", "caveats",
                 "what_could_change", "when_it_becomes_useful")


def _check_absence_claims(section: Section, rows: list[dict],
                          units: list | None = None
                          ) -> list[ReconciliationIssue]:
    """Detect an absence claim in EVERY section; let capability set severity.

    The previous version returned early for any section permitted to report
    an absence, which switched the check off for four of the five
    finding-bearing sections -- including POLYGENIC, whose own SectionSpec
    says it "must not emit a negative on the strength of
    may_report_absence being True". The code did exactly that.

    Detection now always runs. `may_report_absence` decides only how
    serious the hit is: CRITICAL where the pipeline cannot support a
    negative at all (every HLA call is a tag proxy or untypeable; PGx
    detection is partial), MEDIUM elsewhere as a reviewable claim. A false
    negative on HLA-B*15:02 -- carbamazepine SJS/TEN -- is the expensive
    direction.
    """
    # AUTHORITY IS PER UNIT AND PER SECTION, AND BOTH MUST PERMIT.
    #
    # This read the SECTION flag alone, and the docstring above already
    # names the case that broke: POLYGENIC's own SectionSpec says it "must
    # not emit a negative on the strength of may_report_absence being
    # True", and `section_may_report_absence(POLYGENIC)` returns True.
    #
    # Measured before this fix: a polygenic interpretation reading "You do
    # not carry the risk variant for coronary disease. This is a negative
    # result and reassuring." returned `absence_claim_for_review` at
    # MEDIUM -- reviewable, and not blocking `coverage_complete`. The same
    # unit already declares `may_report_presence=False`, so "you carry"
    # was CRITICAL while its negation was advisory. One sentence stopped
    # the run and its opposite did not.
    #
    # Composed with AND rather than replaced: the section answer is DERIVED
    # from the capability matrix and cannot be edited into permitting an
    # unsupported claim, so it is real evidence, not a permissive default.
    # A row is only reviewable-rather-than-forbidden when the section AND
    # the unit that produced it both support a negative.
    section_permits = section_may_report_absence(section)
    unit_permits: dict[str, bool] = {}
    for u in units or []:
        for fid in getattr(u, "finding_ids", ()):
            unit_permits[fid] = (unit_permits.get(fid, True)
                                 and bool(getattr(u, "may_report_absence",
                                                  True)))

    forbidden: list[str] = []
    reviewable: list[str] = []
    for row in rows:
        blob = " ".join(str(row.get(k, "")) for k in _PROSE_FIELDS)
        if not (_ABSENCE.search(blob) or _REASSURANCE.search(blob)):
            continue
        fid = row.get("finding_id", "?")
        # An unknown finding id has no declared unit authority. Treated as
        # permitted-by-the-unit so this stays a per-unit REFINEMENT of the
        # section answer rather than a second, stricter gate that would
        # start failing rows the section already cleared.
        if section_permits and unit_permits.get(fid, True):
            reviewable.append(fid)
        else:
            forbidden.append(fid)

    issues: list[ReconciliationIssue] = []
    if forbidden:
        issues.append(ReconciliationIssue(
            "unsupported_absence_claim", Severity.CRITICAL,
            f"{len(forbidden)} interpretation(s) state an absence that "
            f"neither the section's detection nor the producing unit can "
            f"support",
            tuple(forbidden[:8]), n_affected=len(forbidden)))
    if reviewable:
        issues.append(ReconciliationIssue(
            "absence_claim_for_review", Severity.MEDIUM,
            f"{len(reviewable)} interpretation(s) state an absence where "
            f"both the section and the unit may report one; reviewable "
            f"rather than forbidden",
            tuple(reviewable[:8]), n_affected=len(reviewable)))
    return issues


def _check_presence_claims(units: list, rows: list[dict]
                           ) -> list[ReconciliationIssue]:
    """Detect a presence claim in prose whose unit has no presence authority.

    THE GAP THIS FILLS. `interpret/truth_envelope.py` was written to police
    exactly this and had **zero production importers**: absence claims were
    checked live and presence claims were not. The demonstrated consequence
    was a report stating *"You carry the HLA-B*57:01 allele... Direct HLA
    typing confirmed this definitively"* over an UNRESOLVED tag-proxy
    finding, returning no issue, while the same sentence phrased as an
    absence returned CRITICAL.

    AUTHORITY IS PER UNIT, NOT PER SECTION, which is why this reads
    `InterpretationUnit.may_report_presence` rather than a section flag.
    Presence support is a property of the assay at one locus: a called
    pathogenic variant supports "you carry this"; a polygenic score, which
    is a weighted sum over common variants and observes no allele in
    particular, does not.

    Severity is CRITICAL. An unsupported presence claim invites an action
    -- surveillance, a drug change, a conversation with family -- on a
    finding the pipeline cannot stand behind, and unlike a missed finding
    it arrives looking certain.
    """
    authority: dict[str, bool] = {}
    method: dict[str, str] = {}
    for u in units:
        for fid in getattr(u, "finding_ids", ()):
            # A finding in two units may assert presence only if BOTH
            # support it, matching how `ownership.py` merges the flag.
            authority[fid] = (authority.get(fid, True)
                              and bool(u.may_report_presence))
            if getattr(u, "capability", ""):
                method[fid] = u.capability

    hits: list[str] = []
    method_hits: list[str] = []
    for row in rows:
        fid = row.get("finding_id", "")
        # UNKNOWN FINDING ID FAILS CLOSED. A row whose id matches no unit
        # has no declared authority, and treating "not found" as "allowed"
        # is how the permissive default hid this check for every producer
        # that never declared one.
        if not authority.get(fid, False) and \
                _te.validate_presence_authority(False, row):
            hits.append(fid or "?")
        # SEPARATE CLAIM, SEPARATE CHECK. A tag proxy may legitimately say
        # "you carry this" and may never say "this was directly typed", so
        # a unit can pass the authority check and fail this one.
        if _te.validate_typing_method_claim(method.get(fid, ""), row):
            method_hits.append(fid or "?")

    issues: list[ReconciliationIssue] = []
    if hits:
        issues.append(ReconciliationIssue(
            "unsupported_presence_claim", Severity.CRITICAL,
            f"{len(hits)} interpretation(s) assert that a finding is present "
            f"without the detection authority to support it",
            tuple(hits[:8]), n_affected=len(hits)))
    if method_hits:
        issues.append(ReconciliationIssue(
            "overstated_typing_method", Severity.CRITICAL,
            f"{len(method_hits)} interpretation(s) describe an inferred call "
            f"as direct or definitive typing",
            tuple(method_hits[:8]), n_affected=len(method_hits)))
    return issues


def _check_route_ownership(rows: list[dict], owned_ids: set[str] | None
                           ) -> list[ReconciliationIssue]:
    """A section must not interpret a finding another route owns.

    `PathwayOwner` exists because the carrier panel can correctly DETECT
    HLA-B*57:01 while the PGx route owns abacavir avoidance; interpreting
    it in both places presents one clinical decision as two.
    """
    if owned_ids is None:
        return []
    trespass = [r.get("finding_id") for r in rows
                if r.get("finding_id") and r["finding_id"] not in owned_ids]
    if not trespass:
        return []
    return [ReconciliationIssue(
        "route_ownership_violation", Severity.HIGH,
        f"{len(trespass)} finding(s) interpreted by a section that does not "
        f"own them", tuple(sorted(trespass)[:8]))]


def reconcile_section(
    section: Section,
    *,
    coverage: CoverageLedger,
    interpretations: list[dict],
    units: list | None = None,
    batches_expected: int = 0,
    batches_seen: int = 0,
    owned_finding_ids: set[str] | None = None,
    headline_finding_ids: tuple[str, ...] = (),
    stale_checkpoints: int = 0,
    unresolved_units: int = 0,
) -> SectionInterpretationSummary:
    """Reconcile one section from structured outputs.

    `coverage` supplies the denominator, which is fixed by the deterministic
    layer before any model call, so a section cannot appear complete by
    having asked for less.
    """
    from .sections import SECTION_SPECS, section_is_supported

    sid = section.value
    prefix = f"{sid}::"
    expected = {k for k in coverage.candidates if k.startswith(prefix)}

    def count(d):
        return sum(1 for k in d if k.startswith(prefix))

    missing = sum(1 for k in coverage.unaccounted if k.startswith(prefix))
    interpreted_ids = {k[len(prefix):] for k in coverage.interpreted
                       if k.startswith(prefix)}

    issues: list[ReconciliationIssue] = []
    issues += _check_duplicates(interpretations)
    issues += _check_contradictions(interpretations)
    issues += _check_group_integrity(sid, units or [], interpreted_ids)
    issues += _check_missing_batches(unresolved_units, batches_expected)
    issues += _check_absence_claims(section, interpretations, units or [])
    issues += _check_presence_claims(units or [], interpretations)
    issues += _check_route_ownership(interpretations, owned_finding_ids)

    n_interp = count(coverage.interpreted)
    n_failed = count(coverage.failed)
    n_unsup = count(coverage.unsupported)
    n_excl = count(coverage.excluded)

    # Build first, THEN derive status from the one predicate. Deriving
    # status independently is what let two answers disagree.
    summary = SectionInterpretationSummary(
        section_id=sid, status=SectionStatus.INCOMPLETE,
        expected_pairs=len(expected),
        interpreted=n_interp, failed=n_failed, unsupported=n_unsup,
        excluded=n_excl, missing=missing,
        batches_expected=batches_expected, batches_seen=batches_seen,
        issues=issues,
        may_report_absence=section_may_report_absence(section),
        headline_finding_ids=headline_finding_ids,
        grouping_key=SECTION_SPECS[section].grouping_key,
        stale_checkpoints=stale_checkpoints,
        unresolved_units=unresolved_units)

    if not section_is_supported(section):
        summary.status = SectionStatus.UNSUPPORTED
    elif expected and n_failed == len(expected):
        summary.status = SectionStatus.FAILED
    elif summary.is_complete:
        summary.status = SectionStatus.COMPLETE
    else:
        summary.status = SectionStatus.INCOMPLETE
    return summary


def run_status_for(interpreted: int, failed: int) -> RunStatus:
    """The interpretation outcome, independent of coverage."""
    if interpreted == 0 and failed == 0:
        return RunStatus.EMPTY
    if failed == 0:
        return RunStatus.SUCCESS
    if interpreted == 0:
        return RunStatus.FAILED
    return RunStatus.PARTIAL


def reconciliation_report(summaries: list[SectionInterpretationSummary]
                          ) -> dict:
    """The run-level reconciliation, for reconciliation.json."""
    total_expected = sum(s.expected_pairs for s in summaries)
    total_missing = sum(s.missing for s in summaries)
    crit = [i.as_dict() for s in summaries
            for i in s.issues_at(Severity.CRITICAL)]
    # THE RUN PREDICATE: the union of the section predicate. Not a separate
    # rule -- the previous rollup tested `missing == 0 and not critical`,
    # which agreed with neither the section status nor is_complete.
    blocking = {s.section_id: list(s.blocking_reasons)
                for s in summaries if s.blocking_reasons}
    n_interp = sum(s.interpreted for s in summaries)
    n_failed = sum(s.failed for s in summaries)
    status = run_status_for(n_interp, n_failed)
    return {
        "sections": [s.as_dict() for s in summaries],
        # TWO FIELDS, TWO MEANINGS. `coverage_complete` says nothing was
        # lost; `run_status` says whether interpretation worked. A run can
        # be coverage_complete and FAILED at the same time, and calling
        # that a completed successful interpretation would be a lie.
        "coverage_complete": not blocking,
        "run_status": status.value,
        "interpretation_success_count": n_interp,
        "interpretation_failure_count": n_failed,
        "expected_pairs": total_expected,
        "interpreted": sum(s.interpreted for s in summaries),
        "failed": sum(s.failed for s in summaries),
        "unsupported": sum(s.unsupported for s in summaries),
        "excluded": sum(s.excluded for s in summaries),
        "missing": total_missing,
        "unresolved_units": sum(s.unresolved_units for s in summaries),
        "stale_checkpoints": sum(s.stale_checkpoints for s in summaries),
        # retained for callers that only care about coverage; prefer the
        # explicit `coverage_complete` / `run_status` pair
        "complete": not blocking,
        "blocking_reasons": blocking,
        "critical_issues": crit,
        # NAMED, so it can be zero for a reason rather than by omission.
        # This ran at zero for the life of the project because nothing
        # counted it: `interpret/truth_envelope.py` had no production
        # importer, and absence claims were policed while presence claims
        # were not. A count that exists can be argued with.
        "unsupported_presence_claim_count": sum(
            i.count for s in summaries for i in s.issues
            if i.code == "unsupported_presence_claim"),
        "overstated_typing_method_count": sum(
            i.count for s in summaries for i in s.issues
            if i.code == "overstated_typing_method"),
        "unsupported_absence_claim_count": sum(
            i.count for s in summaries for i in s.issues
            if i.code == "unsupported_absence_claim"),
        "note": ("complete means EVERY section's blocking_reasons tuple is "
                 "empty: every expected (section, finding) pair reached a "
                 "terminal state, accounted_for equals expected, every "
                 "planned batch resolved, and no critical clinical issue "
                 "was raised. A wrong gene-level state is not completeness."),
    }
