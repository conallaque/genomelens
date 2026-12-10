# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the repeat scan means: each locus's repeat count against its sourced rule, in plain language. 2026-11-07.

INPUT. A `core.repeat_eh.RepeatScan`. OUTPUT. A plain dict with one row per locus for the report and the economics.

THE RULES ARE PER LOCUS (core/repeat_calls.REPEAT_RULES, each read from a primary source and quoted in data/repeat/repeat_rules.json). A locus with no sourced rule is shown with its count
and the words "no sourced interpretation rule"; nothing here borrows a neighbor's bands. A count never says more than the reads support: an allele no read spans is "at least", a low-confidence
call is a prompt for confirmatory testing, and only a confident call may say "no expansion". A repeat count also does not measure methylation (fragile X) or interruptions (ATXN1, ATXN2, FMR1 AGG);
the rule's own caveat is printed with every non-normal row.

RECESSIVE LOCI (FXN, CSTB, RFC1) are decided by BOTH alleles: one expanded allele is a carrier, two is consistent with the disease. X-LINKED LOCI (FMR1, AR, AFF2) depend on the sex the reads measured.

ADULT-ONSET, UNTREATABLE CONDITIONS (Huntington disease, the spinocerebellar ataxias, DRPLA, C9orf72) are reported because the author chose to report every locus (2026-11-07); a positive row for them carries a
counseling note, because learning such a result is irreversible and a clinical laboratory confirms it before anyone acts.
"""
from __future__ import annotations

from core.repeat_calls import REPEAT_RULES, categorize
from core.repeat_calls import RepeatCallStatus as S
from core.repeat_calls import RepeatCategory as C

#: Loci whose pathogenic expansion causes an adult-onset condition with no treatment that changes its course.
UNTREATABLE_ADULT_ONSET = frozenset({"HTT", "C9orf72", "ATN1", "ATXN1", "ATXN2", "ATXN3", "ATXN7", "ATXN8OS", "ATXN10", "CACNA1A", "TBP", "PPP2R2B", "NOP56", "JPH3"})
COUNSELING_NOTE = ("This condition has no treatment that changes its course, and the result cannot be unlearned. Genetic counseling before and after testing is standard, and a clinical laboratory "
                   "confirms a repeat size before anyone acts on it.")
ATTENTION = (C.PATHOGENIC, C.FULL_MUTATION, C.PREMUTATION, C.REDUCED_PENETRANCE, C.INTERMEDIATE, C.NO_CONSENSUS)
CATEGORY_WORDS = {C.NORMAL: "normal range", C.INTERMEDIATE: "intermediate range", C.REDUCED_PENETRANCE: "reduced-penetrance range", C.PATHOGENIC: "pathogenic range",
                  C.FULL_MUTATION: "full-mutation range", C.PREMUTATION: "premutation range", C.NO_CONSENSUS: "a size where authorities disagree",
                  C.INDETERMINATE: "no sourced category"}


def _size_text(call) -> str:
    a, b = call.allele_1_repeat_count, call.allele_2_repeat_count
    unit = call.repeat_motif or "repeat units"
    if a is None:
        return "no size"
    sizes = f"{a}" if b is None else f"{a} and {b}"
    if call.status is S.OUTSIDE_CALLER_RANGE:
        return f"{sizes} {unit} repeats (the longer allele is an estimate: at least {call.confidence_interval[1][0] if call.confidence_interval and call.confidence_interval[1] else max(a, b or 0)})"
    return f"{sizes} {unit} repeats"


def _row(call, sex) -> dict:
    rule = REPEAT_RULES.get(call.gene)
    flag, text = "normal", ""
    if call.status is S.UNRESOLVED:
        flag, text = "unresolved", "The reads did not give a repeat size at this locus."
    else:
        cats = [categorize(call.gene, n)[0] for n in (call.allele_1_repeat_count, call.allele_2_repeat_count) if n is not None]
        cat = call.pathogenicity_category
        sized = _size_text(call)
        if rule is None:
            flag = "no_rule"
            text = f"{sized}. There is no sourced interpretation rule for this locus yet, so no category is given."
        elif call.status is S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE:
            flag = "low_confidence"
            text = f"{sized}: thin or wide-interval read support, so this is a prompt for confirmatory testing and never a result."
        elif cat in ATTENTION:
            flag = "attention"
            text = f"{sized}: {CATEGORY_WORDS[cat]}."
            if rule.inheritance == "AR":
                n_path = sum(1 for c in cats if c in (C.PATHOGENIC, C.FULL_MUTATION))
                text += (" One expanded allele makes a carrier of a recessive condition." if n_path == 1 else
                         " Both alleles expanded is consistent with the condition." if n_path >= 2 else "")
            if call.status is S.OUTSIDE_CALLER_RANGE:
                text += " No read spans the longer allele, so only a lower bound is known; the exact size needs a clinical test."
        elif cat is C.INDETERMINATE and call.status is S.OUTSIDE_CALLER_RANGE:
            flag = "not_sized"
            text = f"{sized}: too long to size from short reads, and the lower bound does not place it in a category."
        elif cat is C.INDETERMINATE:
            flag = "no_category"
            text = f"{sized}: a size the source gives no category for (it names only the ranges it states), so none is given here."
        else:
            flag = "normal"
            text = f"{sized}: {CATEGORY_WORDS.get(cat, 'normal range')}." if call.may_state_no_expansion else f"{sized}: {CATEGORY_WORDS.get(cat, 'normal range')}, not confident enough to state no expansion."
    row = {
        "gene": call.gene, "diseases": list(rule.diseases) if rule else [], "inheritance": rule.inheritance if rule else None, "flag": flag, "status": call.status.value,
        "alleles": [n for n in (call.allele_1_repeat_count, call.allele_2_repeat_count) if n is not None], "motif": call.repeat_motif,
        "category": call.pathogenicity_category.value if call.pathogenicity_category else None, "text": text, "read_support": call.read_support,
        "caveat": (rule.caveat if rule and flag in ("attention", "not_sized", "low_confidence", "no_category") else ""), "threshold_source": call.threshold_source if rule else "",
        "may_state_no_expansion": call.may_state_no_expansion, "x_linked": bool(rule and rule.inheritance == "XL") or call.gene in ("FMR1", "AFF2"),
        "counseling_note": COUNSELING_NOTE if flag == "attention" and call.gene in UNTREATABLE_ADULT_ONSET else "",
        "verification": rule.verification if rule else "", "provenance": call.provenance,
        "source_label": ("" if rule is None else "category from STRchive, a curated database of repeat disease loci" if rule.tier == "strchive"
                         else "category from GeneReviews or another primary source read directly")}
    return row


def interpret(scan) -> dict:
    """The report-ready reading of a RepeatScan. `available` is False when the scan did not run, with its reason; nothing is asserted about any locus then."""
    if scan is None or not scan.usable:
        return {"available": False, "reason": getattr(scan, "reason", "") or "the repeat scan did not run", "rows": []}
    rows = [_row(c, scan.sex) for c in scan.calls]
    order = {"attention": 0, "low_confidence": 1, "not_sized": 2, "no_category": 3, "no_rule": 4, "unresolved": 5, "normal": 6}
    rows.sort(key=lambda r: (order[r["flag"]], r["gene"]))
    return {"available": True, "sex": scan.sex, "coverage": scan.coverage, "read_length": scan.read_length, "tool": dict(scan.provenance), "rows": rows,
            "n_attention": sum(r["flag"] == "attention" for r in rows), "n_loci": len(rows),
            "n_confident_normal": sum(r["flag"] == "normal" and r["may_state_no_expansion"] for r in rows),
            "notes": ["A repeat count does not measure methylation or interruptions; the per-locus caveats say where that matters.",
                      "Short reads size alleles up to about a read length; a longer allele is reported as a lower bound.",
                      "A clinical laboratory confirms any abnormal repeat before anyone acts on it."]}
