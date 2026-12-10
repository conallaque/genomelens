# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`genomelens_partner_v1` — the versioned machine-readable partner contract.

WHY A NEW EXPORT RATHER THAN THE EXISTING ONE. `report/payload.py` already
serializes `economics-payload.json`, and that file is the right artifact for an
internal reviewer: it carries the full ledger, the parameter provenance and the
reconciliation. It is the wrong artifact to hand a partner, because it is an
internal structure with no version, no stability promise, and fields whose
meaning is the implementation. This module defines a small, stable, versioned
surface instead, and says what each field means.

WHAT IT DELIBERATELY OMITS. No genotypes, no variant rows, no rsIDs, no sample
filenames, no local paths, no parameter tables, no routing internals, no
thresholds. A partner integrating against this contract learns what decisions a
genome can change and how well-evidenced each one is. They do not learn how the
resolver reaches a locus or how a pathway is priced.

ONE NAME, ONE VERSION. The contract is `genomelens_partner_v1` (major version
1), and each record names its exact version in `schema_version`: the name and
a minor version. Version 1.1 (`genomelens_partner_v1.1`) makes `price_basis`,
the currency and price year of every dollar figure, a required part of every
record (project, 2026-11-22: "Keep price_basis"). Version 1.0 is the contract as
it stood before, when the block was written but not promised; records written
then spell it `partner-1.0`. Both are still read, each by its own JSON Schema.

VERSION 2.0 (`genomelens_partner_v2.0`, milestone C15, 2026-11-23) holds everything 1.1 holds and adds what the pharmacogenomic
pathway model never listed: `clinical_decisions` (the other decisions of the run's modeled total, the pharmacogenomic ones staying
in `pathways` so that no decision is in two lists), `carrier_decisions` (the reproductive decision each gene with a pathogenic copy
puts in play) and `carrier_screen` (how much of the carrier panel was read, because an empty list is not an all-clear). Neither
list carries a dollar figure the engine does not book: a figure only for a decision whose state is `evidence_qualified`. A run
writes it beside the 1.1 record (`partner_export_v2.json`); 1.1 is not changed.

FAIL CLOSED, AND CLOSED. `validate` rejects a record with a missing field, a
field its version does not list, an unknown economic state, beneficiary,
mechanism, identity status or schema version, a figure that is not a finite
number, or a conditional payoff presented under an expected-value label. A
malformed export raises rather than shipping a plausible-looking document.
Because every field is listed, the promise above (no genotype, no path) is
checked, not only intended. The same contract is published as a JSON Schema
(`SCHEMA_PATH`, Draft 2020-12), and the tests hold the two to the same answers.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.partner_export` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.partner_export"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "partner_export", _sys.modules[__name__])

import json
import math
from pathlib import Path
from typing import Any

#: The contract's name: the GenomeLens partner contract, major version 1. The docs and the JSON Schema call it this.
CONTRACT_NAME = "genomelens_partner_v1"
#: The version this build writes: the contract's name and a minor version. 1.1 requires `price_basis`.
SCHEMA_VERSION = f"{CONTRACT_NAME}.1"
#: The version before it, still read: the same contract with `price_basis` optional.
PREVIOUS_VERSION = f"{CONTRACT_NAME}.0"

#: Earlier spellings of a version this build reads and never writes. `partner-1.0` is the same contract as
#: `genomelens_partner_v1.0`, as records spelled it before the name and the version were made one (2026-11-22).
LEGACY_VERSIONS = {"partner-1.0": PREVIOUS_VERSION}

#: Major version 2 (milestone C15): the same contract plus the clinical and carrier decisions. A run writes both records.
CONTRACT_NAME_V2 = "genomelens_partner_v2"
V2_VERSION = f"{CONTRACT_NAME_V2}.0"

#: Versions this build can read. The contract is closed (a field a version does not list is refused), so ANY new
#: field, optional or not, needs a new minor version here AND in SCHEMA_VERSION, with its own JSON Schema.
SUPPORTED_VERSIONS = frozenset({SCHEMA_VERSION, PREVIOUS_VERSION, V2_VERSION, *LEGACY_VERSIONS})

#: This version's JSON Schema (Draft 2020-12), shipped beside this module for partners. `validate` is the same contract
#: in code, with no dependency. Each version this build reads has its own file (`schema_path`).
SCHEMA_PATH = Path(__file__).with_name(f"{SCHEMA_VERSION}.schema.json")

#: The partner-facing economic states. Deliberately coarser than the engine's
#: internal status vocabulary: a partner needs to know whether a number is
#: bookable, expected, conditional, or absent -- not which of seven internal
#: refusal branches produced it.
STATE_EVIDENCE_QUALIFIED = "evidence_qualified"
STATE_EXPECTED_FUTURE = "expected_future"
STATE_CONDITIONAL = "conditional"
STATE_SCENARIO = "scenario_only"
STATE_UNPRICED = "unpriced"

ECONOMIC_STATES = frozenset({
    STATE_EVIDENCE_QUALIFIED, STATE_EXPECTED_FUTURE, STATE_CONDITIONAL,
    STATE_SCENARIO, STATE_UNPRICED})

#: States for which a monetary figure is an EXPECTED present value, and may
#: therefore be added to other expected present values.
_EXPECTED_STATES = frozenset({STATE_EVIDENCE_QUALIFIED, STATE_EXPECTED_FUTURE})

BENEFICIARIES = frozenset({
    "individual", "payer", "relative", "prospective_child", "provider"})

ANALYSIS_STATUSES = frozenset({"success", "partial", "failed"})

#: How a decision creates value (`econ.qualification.value_mechanism.ValueMechanism`) and how well a finding's genomic
#: identity is established (`core.variant_identity.IdentityStatus`). Written out because they are part of the contract:
#: a value added upstream is refused here until a new version lists it (a test compares the lists).
MECHANISMS = frozenset({
    "individual_health", "pharmacogenomic", "diagnostic_odyssey",
    "replacement_testing", "reproductive", "family_cascade", "future_option"})
IDENTITY_STATUSES = frozenset({
    "identity_verified", "identity_partial", "identity_unknown",
    "identity_conflict", "identity_retired"})

#: The only currency a figure is stated in.
CURRENCY = "USD"

#: What `price_basis.basis` says: how every dollar figure in a record reached the price year.
PRICE_BASIS_TEXT = ("every dollar figure is in US dollars of this price year: each input was restated once from its "
                    "source's own price year by the CPI-U medical-care index")

#: Every field of each object: the required ones, then the optional ones. A field not listed is refused.
_TOP_REQUIRED = ("schema_version", "analysis", "pathways", "callability")
_TOP_OPTIONAL = ("price_basis",)
#: What a version requires beyond `_TOP_REQUIRED`: since 1.1, the price basis (optional in 1.0).
_V2_REQUIRED = ("clinical_decisions", "carrier_decisions", "carrier_screen")
_REQUIRED_BY_VERSION = {SCHEMA_VERSION: ("price_basis",), V2_VERSION: ("price_basis", *_V2_REQUIRED)}
_ANALYSIS_FIELDS = ("study_id", "status", "source_type", "genome_build",
                    "status_reason")
_PATHWAY_FIELDS = ("decision", "mechanism", "economic_state", "beneficiary",
                   "identity_status", "expected_present_value",
                   "conditional_payoff", "genomic_attribution_resolved",
                   "blocked_by", "unlocked_by")
_CALLABILITY_FIELDS = ("basis", "snp_callability_is_not_diplotype_resolution",
                       "by_module")
_MODULE_REQUIRED = ("snp_callable_fraction", "structurally_resolved")
_MODULE_OPTIONAL = ("structural_basis", "structural_limitation",
                    "untested_alleles")
_PRICE_BASIS_FIELDS = ("currency", "price_year", "basis")
#: Version 2.0's decision records. A clinical decision is any decision of the modeled total that is not pharmacogenomic or
#: reproductive; a carrier decision is the reproductive decision of one gene in which the genome carries a pathogenic copy.
_CLINICAL_FIELDS = ("decision", "mechanism", "economic_state", "beneficiary", "expected_present_value", "blocked_by", "unlocked_by")
_CARRIER_FIELDS = ("decision", "carrier_state", "mechanism", "economic_state", "beneficiary", "blocked_by", "unlocked_by")
_CARRIER_SCREEN_FIELDS = ("basis", "panel_fraction_read", "a_negative_is_not_an_all_clear")
#: One pathogenic copy is a carrier; two (or a compound state) is affected.
CARRIER_STATES = frozenset({"carrier", "affected"})
#: What a clinical decision may be: not the pharmacogenomic ones (they are in `pathways`) and not the reproductive ones (they are
#: in `carrier_decisions`), so each decision is in one list.
CLINICAL_MECHANISMS = MECHANISMS - {"pharmacogenomic", "reproductive"}
#: The states the new lists use: expected_future needs a sourced trigger probability, which only a gateway resolution carries.
_V2_CLINICAL_STATES = frozenset({STATE_EVIDENCE_QUALIFIED, STATE_CONDITIONAL, STATE_SCENARIO, STATE_UNPRICED})


class PartnerExportError(ValueError):
    """A malformed export. Raised rather than shipped."""


def _decision_label(r) -> str:
    """A readable gene / drug pair, never an internal identifier.

    `clinical_pathway_id` and `economic_benefit_id` are INTERNAL keys --
    `pathway:pgx:CYP2C19:clopidogrel`, `benefit:pgx:clopidogrel`. Emitting them
    as the partner-facing `decision` published the shape of the routing
    namespace to every integrator, and tied their code to identifiers this
    project must stay free to renumber.
    """
    raw = r.clinical_pathway_id or r.economic_benefit_id or ""
    body = raw.split(":", 2)[-1] if raw.count(":") >= 2 else raw
    gene, _, drug = body.rpartition(":")
    if gene:
        return f"{gene} / {drug.replace('_', ' ')}"
    return body.replace("_", " ") or "unnamed decision"


def _pathway_record(r, category: str) -> dict[str, Any]:
    from econ.audit.cohort_pilot import (CAT_CONDITIONAL, CAT_EVIDENCE_QUALIFIED,
                                   CAT_EXPECTED_FUTURE, CAT_SCENARIO,
                                   GAP_CLASSES)

    state = {
        CAT_EVIDENCE_QUALIFIED: STATE_EVIDENCE_QUALIFIED,
        CAT_EXPECTED_FUTURE: STATE_EXPECTED_FUTURE,
        CAT_CONDITIONAL: STATE_CONDITIONAL,
        CAT_SCENARIO: STATE_SCENARIO,
    }.get(category, STATE_UNPRICED)

    blocker, unlocks = GAP_CLASSES.get(r.eligibility_status.value, ("", ""))

    # THE TWO FIGURES ARE NEVER MERGED. `expected_present_value` is
    # probability-weighted and discounted; `conditional_payoff` is what the
    # decision is worth IF its trigger occurs. They differ by the reciprocal
    # of the exposure probability, so a single "value" field would let a
    # reader add two numbers that are a hundredfold apart in meaning.
    expected = r.nmb if r.carries_present_value else None
    conditional = (r.conditional.value_if_triggered
                   if r.conditional is not None else None)

    return {
        "decision": _decision_label(r),
        "mechanism": r.value_mechanism.value,
        "economic_state": state,
        "beneficiary": r.beneficiary,
        "identity_status": r.identity_status,
        "expected_present_value": expected,
        "conditional_payoff": (None if state in _EXPECTED_STATES
                               else conditional),
        "genomic_attribution_resolved": r.genomic_incremental_nmb is not None,
        "blocked_by": blocker or None,
        "unlocked_by": unlocks or None,
    }


def genome_export(run) -> dict[str, Any]:
    """One genome, as a partner receives it."""
    from econ.audit.cohort_pilot import FAILED, _category_of

    analysis = {
        "study_id": run.study_id,
        "status": run.status,
        "source_type": run.source_type,
        "genome_build": run.genome_build,
        "status_reason": run.reason or None,
    }
    if run.status == FAILED:
        return {"schema_version": SCHEMA_VERSION, "analysis": analysis,
                "pathways": [], "callability": {},
                "price_basis": price_basis()}

    # One record per clinical decision, not per genomic route.
    by_benefit: dict[str, Any] = {}
    for r in run.resolutions:
        if r.economic_benefit_id:
            by_benefit.setdefault(r.economic_benefit_id, r)

    return {
        "schema_version": SCHEMA_VERSION,
        "analysis": analysis,
        "pathways": [_pathway_record(r, _category_of(r))
                     for r in by_benefit.values()],
        "callability": _callability_record(run),
        "price_basis": price_basis(),
    }


def genome_export_v2(run, clinical: list[dict[str, Any]], carrier: list[dict[str, Any]],
                     carrier_screen: dict[str, Any]) -> dict[str, Any]:
    """One genome as a version 2.0 partner record: the 1.1 record (the pharmacogenomic decisions, the callability and the price
    basis), under its own version, and the clinical decisions, the carrier decisions and the carrier screen the caller built
    from the run (`econ/partner/decisions.py`). A failed analysis lists none of them."""
    from econ.audit.cohort_pilot import FAILED
    record = genome_export(run)
    failed = run.status == FAILED
    record.update(schema_version=V2_VERSION, clinical_decisions=[] if failed else list(clinical),
                  carrier_decisions=[] if failed else list(carrier), carrier_screen={} if failed else dict(carrier_screen))
    return record


def price_basis() -> dict[str, Any]:
    """The price basis every record carries (required since version 1.1): the currency, the engine's price year
    (`econ/parameters/params.py::PRICE_YEAR`, 2026 dollars by decision D-038) and how each figure reached it. Every
    figure in a record comes from the same gateway pricing, so one basis states them all."""
    from econ.parameters.params import PRICE_YEAR
    return {"currency": CURRENCY, "price_year": int(PRICE_YEAR), "basis": PRICE_BASIS_TEXT}


#: The `structural_status` a run's per-gene PGx result carries when the gene's copy number and hybrid structures were read
#: from the alignment (`pgx/cyp2d6_reads.py::apply_read_call`, a usable read-based CYP2D6 call). The whole-path tests in
#: `tests/unit/test_adapters_partner.py` build that result through `analyze_pgx`, so a renamed status fails them.
_RESOLVED_FROM_READS = "RESOLVED_FROM_READS"

#: What a module entry says when the run resolved the gene's structure from the reads: fixed text, never the tool, the
#: diplotype or a path.
STRUCTURE_FROM_READS = "copy number and hybrid structures were read from the alignment"


def _callability_record(run) -> dict[str, Any]:
    """Per-module callability, with structural completeness stated per module.

    A GLOBAL "structural completeness is separate" flag is not enough. A
    partner reading `CYP2D6: 1.0` next to a footnote will read a resolved
    diplotype, because 1.0 in a coverage field means resolved everywhere else
    in the document. CYP2D6's phenotype depends on copy number, which is not
    measured at any depth from these loci, so the gene carries its own
    `structurally_resolved: false` and the reason it is false.

    THE RUN'S OWN RESULT DECIDES. A run with an alignment can read CYP2D6's
    copy number and hybrids from the reads; its per-gene result then says so
    (`structural_status`), and the entry is resolved, with
    `structural_basis` in place of the limitation. Only a result that says
    nothing about its structure falls back to the gene's fixed declaration
    (`pgx/state.py::PGX_CAPABILITY`), which assumes defining SNPs alone.
    """
    from econ.audit.cohort_pilot import _pgx_callability
    from pgx.state import PGX_CAPABILITY

    by_module: dict[str, Any] = {}
    for gene, fraction in _pgx_callability(run.per_gene).items():
        cap = PGX_CAPABILITY.get(gene)
        from_reads = ((run.per_gene.get(gene) or {}).get("structural_status")
                      == _RESOLVED_FROM_READS)
        needs_cnv = bool(cap is not None and cap.requires_copy_number)
        has_cnv = from_reads or bool(cap is not None
                                     and cap.copy_number_available)
        entry: dict[str, Any] = {
            "snp_callable_fraction": fraction,
            "structurally_resolved": (not needs_cnv) or has_cnv,
        }
        if from_reads:
            entry["structural_basis"] = STRUCTURE_FROM_READS
        elif needs_cnv and not has_cnv:
            entry["structural_limitation"] = (
                "phenotype depends on gene copy number, which this analysis "
                "does not measure; a full-locus call is not claimed")
            entry["untested_alleles"] = list(
                getattr(cap, "untested_significant_alleles", ()) or ())
        by_module[gene] = entry
    return {
        "basis": "fraction of each panel's declared loci that produced a call",
        "snp_callability_is_not_diplotype_resolution": True,
        "by_module": by_module,
    }


def _fields(obj: Any, where: str, required: tuple[str, ...],
            optional: tuple[str, ...] = ()) -> None:
    """`obj` is an object holding every required field and no field the version does not list (names only are echoed)."""
    if not isinstance(obj, dict):
        raise PartnerExportError(f"{where} is not an object")
    for field in required:
        if field not in obj:
            raise PartnerExportError(f"{where} missing {field!r}")
    unknown = sorted(str(k) for k in obj if k not in required and k not in optional)
    if unknown:
        raise PartnerExportError(
            f"{where} carries field(s) this version does not list: "
            f"{', '.join(unknown)}")


def _one_of(value: Any, allowed: frozenset[str], what: str) -> None:
    if not isinstance(value, str) or value not in allowed:
        raise PartnerExportError(
            f"unknown {what} {value!r}" if isinstance(value, str)
            else f"{what} is not a string")


def _text(value: Any, where: str, *, nullable: bool = False,
          empty: bool = False) -> None:
    if value is None and nullable:
        return
    if not isinstance(value, str) or (not empty and not value):
        raise PartnerExportError(f"{where} is not a non-empty string"
                                 if not empty else f"{where} is not a string")


def _number(value: Any, where: str, *, nullable: bool = False,
            lo: float | None = None, hi: float | None = None) -> None:
    """A finite JSON number (a boolean is not one). JSON has no NaN or infinity, so neither may reach the text."""
    if value is None and nullable:
        return
    if isinstance(value, bool) or not isinstance(value, int | float):
        raise PartnerExportError(f"{where} is not a number")
    if not math.isfinite(value):
        raise PartnerExportError(f"{where} is not a finite number")
    if (lo is not None and value < lo) or (hi is not None and value > hi):
        raise PartnerExportError(f"{where} is outside [{lo}, {hi}]")


def _pathway(p: Any, i: int) -> None:
    where = f"pathway {i}"
    _fields(p, where, _PATHWAY_FIELDS)
    _text(p["decision"], f"{where} decision")
    _one_of(p["mechanism"], MECHANISMS, f"{where}: mechanism")
    if not isinstance(p["economic_state"], str) \
            or p["economic_state"] not in ECONOMIC_STATES:
        raise PartnerExportError(
            f"pathway {i}: unknown economic_state {p['economic_state']!r}")
    if not isinstance(p["beneficiary"], str) \
            or p["beneficiary"] not in BENEFICIARIES:
        raise PartnerExportError(
            f"pathway {i}: unknown beneficiary {p['beneficiary']!r}")
    _one_of(p["identity_status"], IDENTITY_STATUSES, f"{where}: identity_status")
    _number(p["expected_present_value"], f"{where} expected_present_value",
            nullable=True)
    _number(p["conditional_payoff"], f"{where} conditional_payoff",
            nullable=True)
    if not isinstance(p["genomic_attribution_resolved"], bool):
        raise PartnerExportError(
            f"{where} genomic_attribution_resolved is not a boolean")
    for field in ("blocked_by", "unlocked_by"):
        _text(p[field], f"{where} {field}", nullable=True, empty=True)

    # THE MISLABEL GUARD. A conditional payoff must never arrive under
    # the expected-present-value field.
    if p["economic_state"] not in _EXPECTED_STATES \
            and p["expected_present_value"] is not None:
        raise PartnerExportError(
            f"pathway {i}: state {p['economic_state']!r} carries an "
            f"expected_present_value; a payoff without a sourced trigger "
            f"probability is not an expectation")
    if p["economic_state"] in _EXPECTED_STATES \
            and p["conditional_payoff"] is not None:
        raise PartnerExportError(
            f"pathway {i}: an expected-value state must not also report a "
            f"conditional payoff under the same record")


def _module(m: Any, gene: str) -> None:
    """One gene's callability. An unresolved structure always says why; a resolved one never carries the limitation."""
    where = f"callability of {gene}"
    _fields(m, where, _MODULE_REQUIRED, _MODULE_OPTIONAL)
    _number(m["snp_callable_fraction"], f"{where}: snp_callable_fraction",
            lo=0, hi=1)
    if not isinstance(m["structurally_resolved"], bool):
        raise PartnerExportError(f"{where}: structurally_resolved is not a boolean")
    if m["structurally_resolved"]:
        if "structural_limitation" in m or "untested_alleles" in m:
            raise PartnerExportError(
                f"{where}: a resolved structure carries a structural limitation")
    elif "structural_basis" in m or "structural_limitation" not in m \
            or "untested_alleles" not in m:
        raise PartnerExportError(
            f"{where}: an unresolved structure must state its limitation and "
            f"untested alleles, and no basis for a resolution")
    for field in ("structural_basis", "structural_limitation"):
        if field in m:
            _text(m[field], f"{where}: {field}")
    if "untested_alleles" in m and (
            not isinstance(m["untested_alleles"], list)
            or not all(isinstance(a, str) for a in m["untested_alleles"])):
        raise PartnerExportError(f"{where}: untested_alleles is not a list of strings")


def _callability(c: Any, failed: bool) -> None:
    """Per-module callability; a failed analysis carries an empty object."""
    if failed:
        if not isinstance(c, dict) or c:
            raise PartnerExportError(
                "a failed analysis carries no callability (an empty object)")
        return
    _fields(c, "callability", _CALLABILITY_FIELDS)
    _text(c["basis"], "callability basis")
    if c["snp_callability_is_not_diplotype_resolution"] is not True:
        raise PartnerExportError(
            "callability must state that SNP callability is not diplotype "
            "resolution")
    if not isinstance(c["by_module"], dict):
        raise PartnerExportError("callability by_module is not an object")
    for gene, m in c["by_module"].items():
        _module(m, str(gene))


def _price_basis(pb: Any) -> None:
    _fields(pb, "price_basis", _PRICE_BASIS_FIELDS)
    if pb["currency"] != CURRENCY:
        raise PartnerExportError(f"price_basis currency is not {CURRENCY}")
    year = pb["price_year"]
    if isinstance(year, bool) or not (
            isinstance(year, int)
            or (isinstance(year, float) and year.is_integer())):
        raise PartnerExportError("price_basis price_year is not a whole year")
    _text(pb["basis"], "price_basis basis")


def _decision(d: Any, i: int, kind: str) -> None:
    """One record of `clinical_decisions` or `carrier_decisions` (version 2.0)."""
    where = f"{kind} decision {i}"
    carrier = kind == "carrier"
    _fields(d, where, _CARRIER_FIELDS if carrier else _CLINICAL_FIELDS)
    _text(d["decision"], f"{where} decision")
    if carrier:
        _one_of(d["carrier_state"], CARRIER_STATES, f"{where}: carrier_state")
        if d["mechanism"] != "reproductive" or d["beneficiary"] != "prospective_child" or d["economic_state"] != STATE_UNPRICED:
            raise PartnerExportError(f"{where}: a carrier decision is reproductive, accrues to a prospective child and is unpriced")
    else:
        _one_of(d["mechanism"], CLINICAL_MECHANISMS, f"{where}: mechanism")
        _one_of(d["economic_state"], _V2_CLINICAL_STATES, f"{where}: economic_state")
        _one_of(d["beneficiary"], BENEFICIARIES, f"{where}: beneficiary")
        _number(d["expected_present_value"], f"{where} expected_present_value", nullable=True)
        if (d["economic_state"] == STATE_EVIDENCE_QUALIFIED) != (d["expected_present_value"] is not None):
            raise PartnerExportError(f"{where}: a figure goes with the state {STATE_EVIDENCE_QUALIFIED!r} and with no other")
    _text(d["blocked_by"], f"{where} blocked_by", nullable=not carrier, empty=not carrier)
    _text(d["unlocked_by"], f"{where} unlocked_by", nullable=True, empty=True)
    if (d["economic_state"] == STATE_EVIDENCE_QUALIFIED) != (d["blocked_by"] is None):
        raise PartnerExportError(f"{where}: a decision that is priced names no blocker, and one that is not priced names its blocker")


def _carrier_screen(c: Any, failed: bool) -> None:
    """How much of the carrier panel was read; a failed analysis carries an empty object."""
    if failed:
        if not isinstance(c, dict) or c:
            raise PartnerExportError("a failed analysis carries no carrier_screen (an empty object)")
        return
    _fields(c, "carrier_screen", _CARRIER_SCREEN_FIELDS)
    _text(c["basis"], "carrier_screen basis")
    _number(c["panel_fraction_read"], "carrier_screen panel_fraction_read", nullable=True, lo=0, hi=1)
    if c["a_negative_is_not_an_all_clear"] is not True:
        raise PartnerExportError("carrier_screen must state that a negative is not an all-clear")


def validate(record: dict[str, Any]) -> dict[str, Any]:
    """Fail closed. Returns the record so callers can validate inline.

    The contract each version's JSON Schema describes (`schema_path`), checked
    in code: every object holds its required fields and only the fields its
    version lists, each value has its type, and the two rules the schema states
    as conditions hold (an expected state carries no conditional payoff and the
    reverse; a failed analysis lists no decision and an empty callability). The
    version is read first, because what is required depends on it: 1.1 requires
    `price_basis`, which 1.0 left optional."""
    if not isinstance(record, dict):
        raise PartnerExportError("export is not an object")
    if "schema_version" not in record:
        raise PartnerExportError("export missing 'schema_version'")
    version = record["schema_version"]
    if not isinstance(version, str) or version not in SUPPORTED_VERSIONS:
        raise PartnerExportError(
            f"unknown schema_version {version!r}; this build reads "
            f"{sorted(SUPPORTED_VERSIONS)}")
    required = _TOP_REQUIRED + _REQUIRED_BY_VERSION.get(version, ())
    _fields(record, "export", required,
            tuple(f for f in _TOP_OPTIONAL if f not in required))

    analysis = record["analysis"]
    _fields(analysis, "analysis", _ANALYSIS_FIELDS)
    for field in ("study_id", "source_type", "genome_build"):
        _text(analysis[field], f"analysis {field}")
    if not isinstance(analysis["status"], str) \
            or analysis["status"] not in ANALYSIS_STATUSES:
        raise PartnerExportError(f"unknown status {analysis['status']!r}")
    _text(analysis["status_reason"], "analysis status_reason", nullable=True,
          empty=True)
    failed = analysis["status"] == "failed"

    pathways = record["pathways"]
    if not isinstance(pathways, list):
        raise PartnerExportError("pathways is not a list")
    if failed and pathways:
        raise PartnerExportError("a failed analysis lists no decision")
    for i, p in enumerate(pathways):
        _pathway(p, i)

    _callability(record["callability"], failed)
    if "price_basis" in record:
        _price_basis(record["price_basis"])
    if version == V2_VERSION:
        for kind, key in (("clinical", "clinical_decisions"), ("carrier", "carrier_decisions")):
            decisions = record[key]
            if not isinstance(decisions, list):
                raise PartnerExportError(f"{key} is not a list")
            if failed and decisions:
                raise PartnerExportError("a failed analysis lists no decision")
            for i, d in enumerate(decisions):
                _decision(d, i, kind)
        _carrier_screen(record["carrier_screen"], failed)
    return record


def to_json(record: dict[str, Any], *, indent: int = 2) -> str:
    """The validated record as strict JSON (keys sorted; NaN and infinity refused, as JSON has neither)."""
    return json.dumps(validate(record), indent=indent, sort_keys=True,
                      allow_nan=False)


def schema_path(version: str = SCHEMA_VERSION) -> Path:
    """The JSON Schema file of a version this build reads (an old spelling reads as the version it names)."""
    exact = LEGACY_VERSIONS.get(version, version)
    if exact not in (SCHEMA_VERSION, PREVIOUS_VERSION, V2_VERSION):
        raise PartnerExportError(f"no schema for version {version!r}")
    return Path(__file__).with_name(f"{exact}.schema.json")


def json_schema(version: str = SCHEMA_VERSION) -> dict[str, Any]:
    """A version's JSON Schema (Draft 2020-12), as shipped beside this module: this build's own version by default."""
    return json.loads(schema_path(version).read_text(encoding="utf-8"))


__all__ = ["CONTRACT_NAME", "CONTRACT_NAME_V2", "V2_VERSION", "CARRIER_STATES", "CLINICAL_MECHANISMS", "genome_export_v2",
           "SCHEMA_VERSION", "PREVIOUS_VERSION",
           "LEGACY_VERSIONS", "SUPPORTED_VERSIONS", "SCHEMA_PATH",
           "ECONOMIC_STATES", "BENEFICIARIES", "ANALYSIS_STATUSES", "MECHANISMS",
           "IDENTITY_STATUSES", "CURRENCY", "PRICE_BASIS_TEXT",
           "PartnerExportError", "genome_export", "price_basis", "validate",
           "to_json", "json_schema", "schema_path",
           "STATE_EVIDENCE_QUALIFIED", "STATE_EXPECTED_FUTURE",
           "STATE_CONDITIONAL", "STATE_SCENARIO", "STATE_UNPRICED",
           "STRUCTURE_FROM_READS"]
