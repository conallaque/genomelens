# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a provider's copy-number and structural-variant calls say about a screened gene.

THE RULE (core/sv_identity.py): overlapping a gene is NOT being a pathogenic variant of it. An intron-only deletion overlaps the gene and does nothing. So an event is
described by what it does to the CODING exons of the transcript the screen uses (the same exon spans the coverage check uses), and the screen reports it as a call that needs
clinical review, never as a classified finding and never in a headline as a condition.

Per gene and per event the result is one of:
  whole_gene     the event spans every coding exon
  coding_exons   the event overlaps k of n coding exons (a loss or gain of those exons)
  breakpoint     an inversion, insertion or breakend lies inside a coding exon
and events that touch only introns or untranslated sequence are counted but not listed as coding. Events the caller marked as failing its filter are listed separately
and never counted. The screen says which caller produced the calls and that a caller sees only events above its own size limit (typically hundreds of bases to a few
kilobases): a clean result is "no deletion of these exons was called", never "no deletion".
"""
from __future__ import annotations

from core.sv_calls import SvCall, SvFile


def _overlap(a_lo: int, a_hi: int, b_lo: int, b_hi: int) -> int:
    return max(0, min(a_hi, b_hi) - max(a_lo, b_lo) + 1)


def gene_events(gene: str, chrom: str, exon_spans: list, sv: SvFile) -> dict:
    """Classify the file's events for one gene. `exon_spans` are the coding exon (lo, hi) pairs on GRCh38."""
    lo_g, hi_g = min(a for a, _ in exon_spans), max(b for _, b in exon_spans)
    coding, filtered, n_noncoding = [], [], 0
    for c in sv.calls:
        if c.chrom != chrom:
            continue
        if c.is_dosage or c.svtype == "OTHER":
            if c.end < lo_g or c.start > hi_g:
                continue
            hit = [i for i, (a, b) in enumerate(exon_spans) if _overlap(c.start, c.end, a, b) > 0]
            if not hit:
                n_noncoding += 1
                continue
            kind = "whole_gene" if c.start <= lo_g and c.end >= hi_g else "coding_exons"
            ev = {"kind": kind, "type": c.svtype, "direction": c.direction, "start": c.start, "end": c.end, "length": c.svlen, "copy_number": c.cn, "genotype": c.gt,
                  "exons_hit": len(hit), "exons_total": len(exon_spans), "imprecise": c.imprecise, "quality": c.qual, "id": c.id, "filter_pass": c.filter_pass}
        else:                                           # INV, INS, BND: a point (or short span) that matters only if it lands in a coding exon
            pts = [c.start] + ([c.mate[1]] if c.mate and c.mate[0] == chrom else [])
            if not any(any(a <= p <= b for a, b in exon_spans) for p in pts):
                continue
            ev = {"kind": "breakpoint", "type": c.svtype, "direction": None, "start": c.start, "end": c.end, "length": c.svlen, "copy_number": c.cn, "genotype": c.gt,
                  "exons_hit": 1, "exons_total": len(exon_spans), "imprecise": c.imprecise, "quality": c.qual, "id": c.id, "filter_pass": c.filter_pass}
        (coding if c.filter_pass else filtered).append(ev)
    coding.sort(key=lambda e: (e["start"], e["end"]))
    return {"gene": gene, "caller": sv.caller, "file": sv.path.rsplit("/", 1)[-1], "events": coding, "filtered_events": len(filtered), "noncoding_overlaps": n_noncoding,
            "has_loss": any(e["direction"] == "loss" for e in coding), "has_gain": any(e["direction"] == "gain" for e in coding),
            "has_breakpoint": any(e["kind"] == "breakpoint" for e in coding)}


def describe_event(e: dict) -> str:
    size = f"{e['length']:,} bases" if e.get("length") else "size not stated"
    if e["kind"] == "breakpoint":
        return f"a {e['type']} breakpoint inside a coding exon (position {e['start']:,}; {'imprecise' if e['imprecise'] else 'precise'})"
    what = {"loss": "deletion", "gain": "duplication", None: "copy-number event"}[e["direction"]]
    span = "all coding exons" if e["kind"] == "whole_gene" else f"{e['exons_hit']} of {e['exons_total']} coding exons"
    cn = f", copy number {e['copy_number']}" if e.get("copy_number") is not None else ""
    return f"a {what} of {span} ({size}{cn}{', imprecise' if e['imprecise'] else ''})"


def condition_structural(genes: list, per_gene_sv: dict) -> dict:
    """The structural block of one condition: whether any file was checked, which caller, and the events of its genes."""
    checked = [g for g in genes if per_gene_sv.get(g)]
    events = [dict(e, gene=g) for g in checked for e in per_gene_sv[g]["events"]]
    return {"checked": bool(checked), "callers": sorted({per_gene_sv[g]["caller"] for g in checked}), "files": sorted({per_gene_sv[g]["file"] for g in checked}),
            "events": events, "filtered_events": sum(per_gene_sv[g]["filtered_events"] for g in checked)}


def combine(files: list) -> SvFile:
    """One view over several files (a provider's CNV file and SV file): their calls together, the callers named."""
    names = []
    for f in files:
        if f.caller not in names:
            names.append(f.caller)
    return SvFile(path=" + ".join(f.path.rsplit("/", 1)[-1] for f in files), caller=" and ".join(names), build_hint=files[0].build_hint,
                  calls=[c for f in files for c in f.calls], n_records=sum(f.n_records for f in files), n_unreadable=sum(f.n_unreadable for f in files))


CALLER_LIMIT = ("A caller sees only events above its own size limit, so an event smaller than that is not excluded.")


def structural_status(short: str, genes: list, status: str, headline: str, struct: dict) -> tuple[str, str, str]:
    """(status, headline, note) after the structural calls are taken into account. Only a result that was a clean negative or a small-variant-only negative changes; a finding,
    a carrier reading or a limited-review result keeps its status and gets a note. Nothing here classifies an event."""
    if not struct["checked"]:
        return status, headline, ""
    ev = struct["events"]
    callers = " and ".join(struct["callers"])
    losses = [e for e in ev if e["direction"] == "loss"]
    if ev and status in ("none_detected", "small_variants_only"):
        first = describe_event(losses[0] if losses else ev[0])
        gene = (losses[0] if losses else ev[0])["gene"]
        return ("structural_call",
                f"No pathogenic {short} small variant was found, but the file's {callers} calls include {first} in {gene}. This is a call to review, not a classified finding.", "")
    if ev:
        note = f"The file's {callers} calls also include " + "; ".join(f"{describe_event(e)} in {e['gene']}" for e in ev[:3]) + "."
        if losses:
            note += " A deletion in a gene read for a recessive condition could be the second change; this screen cannot say whether it is, and does not classify it."
        return status, headline, note
    if status == "small_variants_only":
        return ("no_deletion_called",
                f"No pathogenic {short} small variant was found, and the file's {callers} calls show no deletion or duplication of its coding exons. {CALLER_LIMIT}", "")
    if status == "none_detected":
        # RC7 H-17 / D-A-207: a clean row whose registry entry does not flag deletions still says what the caller showed
        return status, f"{headline} The file's {callers} calls show no deletion or duplication of its coding exons. {CALLER_LIMIT}", ""
    return status, headline, ""


DEPTH_LIMIT = ("This screen counts reads over the whole gene against unique-sequence windows 2 to 8 megabases away: it sees the loss of the whole gene (or more), not an exon deletion or a smaller event, and a read-depth ratio is a screen, not a clinical test.")


def depth_status(short: str, genes: list, status: str, headline: str, gene_depth: dict) -> tuple[str, str, str]:
    """(status, headline, note) after the read-depth screen of whole genes (`core.gene_depth`, G3 W-02 / H-08 / H-15 / L7) is taken into account.

    Only a clean small-variant-only result changes. One screened gene at about half its neighbors' read depth makes it a call to review (never a classified finding); every screened gene consistent with
    two copies says that a whole-gene deletion is not suggested, with the limit stated. Any other state (inconclusive, three copies, not assessable) leaves the result exactly as it was."""
    seen = {g: gene_depth[g] for g in genes if g in gene_depth}
    if not seen or status not in ("none_detected", "small_variants_only"):
        return status, headline, ""
    loss = [d for d in seen.values() if d.get("state") == "one_copy_consistent"]
    if loss:
        d = loss[0]
        return ("structural_call",
                f"No pathogenic {short} small variant was found, but the read depth over {d['gene']} is {d['ratio']:.2f} of its unique-sequence neighbors', consistent with one copy: "
                f"a possible deletion of the whole gene. This is a call to review and to confirm with a clinical deletion/duplication test, not a classified finding. {DEPTH_LIMIT}", "")
    if all(d.get("state") == "two_copies_consistent" for d in seen.values()) and status == "small_variants_only":
        r = ", ".join(f"{d['gene']} {d['ratio']:.2f}" for d in seen.values())
        return ("no_deletion_called",
                f"No pathogenic {short} small variant was found, and the read depth over the whole gene is consistent with two copies ({r}): a whole-gene deletion is not suggested. {DEPTH_LIMIT}", "")
    return status, headline, ""
