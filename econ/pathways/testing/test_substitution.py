# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Replacement-cost valuation: the billable tests a sequenced genome displaces.

Every other number in this engine is a cost-utility estimate — it needs a
penetrance, a relative risk reduction and a QALY decrement, and each of those
is a place where an unsourced parameter can hide. This module answers a
different and much narrower question:

    What would it cost to buy this information one test at a time?

That is a market price, not a model. It carries no epidemiology, so it cannot
be wrong about penetrance, and it is the one figure here that survives a
referee asking "where did this parameter come from?" — the answer is a
published fee schedule.

It is reported ALONGSIDE the cost-utility result, never folded into it. The two
measure different things and adding them would double-count: the utility model
already values acting on a CYP2D6 result, and this values not having to buy the
CYP2D6 assay. A reader needs both and needs them kept apart.

## The condition that makes it real

This is replacement value, not an entitlement. It is only money saved for
someone who would otherwise have had these tests ordered, which for an
unselected healthy adult is nobody. Reported as `conditional_on_indication`
for exactly that reason: the honest framing is "if these assays were clinically
indicated, sequencing supplies them", not "your genome is worth $1,777".

The same discipline applies here as to a polygenic score whose cost-utility
holds only inside a decision band. Stating the condition is what separates a
defensible figure from an inflated one.

## Why several of these need reads, not a chip

`requires_reads` marks the assays a genotyping array structurally cannot
replace. CYP2D6 is the clearest case: its actionable alleles include whole-gene
deletions, duplications and 2D6/2D7 hybrids, and copy number is invisible to a
SNV callset by construction. HLA typing needs exon sequence rather than tag
SNPs — two tags in this repo turned out not to tag their alleles at all. So
that share of the total is the part a BAM adds over a chip, and it is the
honest answer to what read-level data is worth in dollars.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.test_substitution` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.test_substitution"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "test_substitution", _sys.modules[__name__])

from dataclasses import dataclass

# CMS Clinical Laboratory Fee Schedule. UNVERIFIED AGAINST THE CLFS FILE:
# these rates were reported by a review of the schedule effective 2025-04-01
# through 2026-03-31 and have not been re-read from the source file on this
# machine. They are the load-bearing numbers of this module, so verify before
# any figure derived from them is published. `tools/verify_pmids.py` is the
# precedent — a rate transcribed once and never checked is the same failure as
# a PMID transcribed once and never checked.
_CLFS_EFFECTIVE = "2025-04-01/2026-03-31"
_CLFS_TIER = "published_fee_schedule_unverified_transcription"


@dataclass(frozen=True)
class SubstitutedTest:
    cpt: str
    label: str
    rate_usd: float
    requires_reads: bool
    why: str
    #: False when the engine does not perform the assay's analysis by default, so
    #: the assay is claimed only when a run performed it (`performed`): a BAM alone
    #: is not enough, the run must have called the gene from the reads.
    engine_performs: bool = True
    #: Where this row's rate was read, when it was read from the published file itself (the rows above are the older transcription).
    source: str = ""


# Only assays a 30x whole-genome alignment can genuinely stand in for. A test
# is listed here if sequencing answers the same clinical question, not merely
# if it touches the same gene.
SUBSTITUTED_TESTS: tuple[SubstitutedTest, ...] = (
    SubstitutedTest(
        "81226", "CYP2D6 full gene, including duplication/deletion", 450.91,
        True,
        "Its actionable alleles include whole-gene deletion (*5), duplication "
        "(*1xN) and 2D6/2D7 hybrids. Copy number cannot be read from a SNV "
        "callset, so a chip cannot substitute and a BAM can. The most "
        "expensive pharmacogenomic code on the schedule. CLAIMED ONLY WHEN "
        "THIS RUN CALLED CYP2D6 FROM THE READS (core/cyp2d6_cyrius.py, "
        "2026-10-20): from a variant file alone the engine scores CYP2D6 "
        "from SNVs and sees no copy number, so it does not perform this assay.",
        engine_performs=False),
    SubstitutedTest(
        "81379", "HLA class I, complete, high resolution", 335.38, True,
        "Two-field typing needs exon 2/3 sequence. Tag SNPs are not a "
        "substitute -- two tags in this repo proved not to tag their alleles. "
        "CLAIMED ONLY WHEN THIS RUN TYPED HLA-A, -B AND -C FROM THE READS "
        "(core/hla_t1k.py, 2026-10-20); without that, HLA is read from tag "
        "SNPs, which do not replace this assay.",
        engine_performs=False),
    SubstitutedTest(
        "81225", "CYP2C19 common variants", 291.36, False,
        "Callable from a SNV callset, except the *36 hybrid deletion."),
    SubstitutedTest(
        "81227", "CYP2C9 common variants", 174.81, False,
        "Callable from a SNV callset."),
    SubstitutedTest(
        "81231", "CYP3A5 common variants", 174.81, False,
        "Callable from a SNV callset."),
    SubstitutedTest(
        "81247", "G6PD common variants", 174.81, False,
        "Callable from a SNV callset; hemizygous in males, so depth-aware "
        "interpretation helps but is not required."),
    SubstitutedTest(
        "81335", "TPMT common variants", 174.81, False,
        "Callable from a SNV callset."),
)


#: Repeat-expansion loci whose clinical "abnormal alleles" assay has a dedicated CPT code, and the mitochondrial genome sequence (2026-11-07). Claimed ONLY when this run's
#: read-level scan produced the answer the assay gives (`performed`, filled by `performed_from_scans`): a usable repeat call at that locus, a mitochondrial scan deep enough to
#: see heteroplasmy. The characterization codes (exact size, methylation) and the mitochondrial large-deletion code are never claimed: the scans do not perform them. A locus with
#: no dedicated code (C9orf72, NOP56, JPH3, RFC1, ...) claims nothing. Clonal hematopoiesis claims nothing: a clinical myeloid panel runs at several hundred x and this scan sees
#: only large clones. Rates: data/econ/read_assay_rates.json, read from the CMS CLFS file by tools/builders/build_read_assay_rates.py.
REPEAT_DETECT_CPT = {
    "AFF2": "81171", "AR": "81204", "ATN1": "81177", "ATXN1": "81178", "ATXN2": "81179", "ATXN3": "81180", "ATXN7": "81181", "ATXN8OS": "81182",
    "ATXN10": "81183", "CACNA1A": "81184", "CNBP": "81187", "CSTB": "81188", "DMPK": "81234", "FMR1": "81243", "FXN": "81284", "HTT": "81271",
    "PABPN1": "81312", "PPP2R2B": "81343", "TBP": "81344"}
REPEAT_CONFIRM_CPT = {"AFF2": "81172", "DMPK": "81239", "FMR1": "81244", "FXN": "81285", "HTT": "81274"}
MITO_SEQUENCE_CPT = "81460"
#: The clinical assay that confirms each hard-gene reading from the reads (core/gba_reads.py, core/hba_reads.py, core/pms2_reads.py). A screen from short reads does not replace them, so they
#: are confirmation costs only: never in `SUBSTITUTED_TESTS`, never in `performed_from_scans`.
HARD_GENE_CONFIRM_CPT = {"gba": "81251", "hba": "81257", "hba_dup": "81269", "pms2": "81319"}
#: the confirmatory blood karyotype (RC9): the lymphocyte culture and the chromosome analysis of 15 to 20 cells, both billed (CLFS), so the price is their sum
KARYOTYPE_CPT = ("88230", "88262")
MIN_MITO_DEPTH = 100.0                  # mean depth below which the 1% heteroplasmy floor means nothing


def read_assay_rates() -> dict:
    """data/econ/read_assay_rates.json: {code: {label, kind, rate_usd, effective}} plus the source line."""
    import json

    from core.paths import SCRIPT_DIR
    return json.loads((SCRIPT_DIR / "data" / "econ" / "read_assay_rates.json").read_text())


def _read_scan_tests() -> tuple[SubstitutedTest, ...]:
    doc = read_assay_rates()
    out = []
    for code in sorted(set(REPEAT_DETECT_CPT.values()) | {MITO_SEQUENCE_CPT}):
        r = doc["codes"][code]
        why = ("Claimed only when this run's repeat scan sized the locus from the reads (core/repeat_eh.py): a repeat count answers the detect-abnormal-alleles question. "
               "NOT claimed when the call is low confidence or the scan did not run." if code != MITO_SEQUENCE_CPT else
               "Claimed only when this run's mitochondrial scan (core/mito_reads.py) reached at least 100x mean depth, so a heteroplasmy at the 1% floor could be seen. "
               "NOT claimed: large mitochondrial deletions (81465), which the caller does not look for.")
        out.append(SubstitutedTest(code, r["label"], float(r["rate_usd"]), True, why, engine_performs=False, source=doc["source"]))
    return tuple(out)


SUBSTITUTED_TESTS = SUBSTITUTED_TESTS + _read_scan_tests()


def performed_from_scans(repeat_scan=None, mito_scan=None) -> set[str]:
    """The CPT codes whose answer this run's repeat and mitochondrial scans actually produced."""
    from core.repeat_calls import RepeatCallStatus
    out: set[str] = set()
    if repeat_scan is not None and getattr(repeat_scan, "usable", False):
        for c in repeat_scan.calls:
            code = REPEAT_DETECT_CPT.get(c.gene)
            if code and c.status in (RepeatCallStatus.DIRECT_REPEAT_CALL, RepeatCallStatus.OUTSIDE_CALLER_RANGE):
                out.add(code)
    if mito_scan is not None and getattr(mito_scan, "usable", False) and (mito_scan.mean_depth or 0) >= MIN_MITO_DEPTH:
        out.add(MITO_SEQUENCE_CPT)
    return out


def confirmation_cost_for(kind: str, gene: str | None = None) -> dict | None:
    """The CLFS rate of the clinical test that confirms a finding of `kind`: "repeat" (the locus's characterization code), "mito" (the whole mitochondrial genome sequence) or "chip"
    (a hematolymphoid gene panel), or a hard-gene reading from the reads (P1.3, 2026-11-30): "gba" (the GBA common-variant assay), "hba" (the alpha-globin common-deletion assay), "hba_dup" (its
    duplication/deletion assay) or "pms2" (the PMS2 duplication/deletion assay). These confirm a screen; they are never claimed as replaced (`SUBSTITUTED_TESTS` leaves them out). None when there is no such code."""
    doc = read_assay_rates()
    if kind == "karyotype":
        rs = [doc["codes"][c] for c in KARYOTYPE_CPT]
        return {"cpt": " + ".join(KARYOTYPE_CPT), "label": "Blood karyotype: lymphocyte culture plus chromosome analysis of 15 to 20 cells with banding", "rate_usd": round(sum(float(r["rate_usd"]) for r in rs), 2),
                "source": doc["source"]}
    code = {"repeat": REPEAT_CONFIRM_CPT.get(gene or ""), "mito": MITO_SEQUENCE_CPT, "chip": "81450", **HARD_GENE_CONFIRM_CPT}.get(kind)
    if code is None:
        return None
    r = doc["codes"][code]
    return {"cpt": code, "label": r["label"], "rate_usd": float(r["rate_usd"]), "source": doc["source"]}


def confirmation_cost(gene: str) -> dict | None:
    """What the next clinical step costs for a repeat finding at `gene`: the characterization assay's CLFS rate, or None when the gene has no such code."""
    return confirmation_cost_for("repeat", gene)


def substitution_value(*, input_type: str = "wgs",
                       has_reads: bool = False,
                       performed: frozenset[str] | set[str] | tuple = ()) -> dict:
    """Replacement cost of the assays this input can stand in for.

    ``input_type`` gates the whole calculation: a consumer chip cannot
    substitute for a clinical assay at all, because it is neither CLIA-graded
    nor complete over the relevant positions. ``has_reads`` gates the
    copy-number and HLA components, which need an alignment rather than a
    variant callset. ``performed`` names the CPT codes whose analysis THIS
    RUN actually carried out from the reads (HLA typing by T1K, CYP2D6 by
    Cyrius); an assay the engine does not perform by default is claimed
    only then.
    """
    if input_type != "wgs":
        return {
            "total_usd": 0.0,
            "n_tests": 0,
            "read_level_usd": 0.0,
            "callset_usd": 0.0,
            "conditional_on_indication": True,
            "basis": _CLFS_TIER,
            "clfs_effective": _CLFS_EFFECTIVE,
            "excluded_reason": (
                "Replacement value is claimed only for a whole-genome input. "
                "A consumer array is not a clinical assay and does not "
                "substitute for one."),
            "tests": [],
        }

    performed = frozenset(performed or ())
    usable = [t for t in SUBSTITUTED_TESTS
              if (t.engine_performs or t.cpt in performed)
              and (has_reads or not t.requires_reads)]
    read_level = sum(t.rate_usd for t in usable if t.requires_reads)
    callset = sum(t.rate_usd for t in usable if not t.requires_reads)
    return {
        "total_usd": round(read_level + callset, 2),
        "n_tests": len(usable),
        # The part a BAM adds over a variant callset alone. This is the
        # dollar answer to what read-level data is worth.
        "read_level_usd": round(read_level, 2),
        "callset_usd": round(callset, 2),
        "conditional_on_indication": True,
        "basis": _CLFS_TIER,
        "clfs_effective": _CLFS_EFFECTIVE,
        "note": ("Replacement cost, reported separately from the cost-utility "
                 "result and never added to it: the utility model values "
                 "acting on a result, this values not having to buy the "
                 "assay. Real only where the assays would otherwise be "
                 "ordered."),
        "tests": [
            {"cpt": t.cpt, "label": t.label, "rate_usd": t.rate_usd,
             "requires_reads": t.requires_reads, "why": t.why, **({"source": t.source} if t.source else {})}
            for t in usable
        ],
    }
