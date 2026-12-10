# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Candidate extraction: bounded modality results -> interpretation units.

THE DETERMINISTIC/INTERPRETATION BOUNDARY IS ALREADY BEHIND US HERE. Every
input to this module is a per-modality result dict that the analysis stage
has already produced; `snps_df` -- the only genome-scale object in the
pipeline -- is never passed in, and no VCF, BAM or FASTQ is read. Confirmed
by audit: no code path in this repository sends raw sequence content to a
model, and this module does not become the first.

Grouping is the whole job, and it is not a packing optimization. Each key
below is forced by a place where separating findings changes the clinical
answer:

    clinical variants   by GENE -- compound heterozygosity is a gene-level
                        question; a split gene turns one
                        COMPOUND_HET_CANDIDATE into two independent carrier
                        findings
    pharmacogenomics    by GENE -- a star allele is a haplotype; rs1065852
                        (*10) is subsumed_by rs3892097 (*4), and separating
                        them double-subtracts 0.5 and reports a CPIC
                        intermediate metabolizer as a POOR metabolizer
    carrier             by GENE -- six named compound genotypes (HbS+HbC is
                        HbSC disease, not two carrier findings)
    HLA                 by (ALLELE, DRUG) -- a tag result and a direct type
                        mean one clinical decision and one benefit id
    polygenic           by SCORE_ID
"""
from __future__ import annotations

import hashlib as _hashlib
import re as _re

from collections import defaultdict

from .batching import InterpretationUnit
from .ownership import decision_for_row, resolve_cross_route_duplicates
from .sections import (NO_PRODUCER_SECTIONS, Section,
                       unsupported_records)

#: rsIDs that must never be presented to a model as a tag for their allele.
#: rs763035 sits ~1 Mb from HLA-B in the class II region and dbSNP records no
#: risk annotation for it; it is not a tag for HLA-B*57:01 at all. It remains
#: in `core/hla_state.py`'s `tag_rsids`, and passing it through would offer a
#: model an invalidated marker for a fatal drug contraindication.
INVALID_TAG_RSIDS = frozenset({"rs763035"})


def _load_hla_capability() -> dict:
    """Typing method, LD quality and ancestry caveat, per allele.

    Joined from `core/hla_state.py` because `analyze_hla`'s rows do not
    carry them, and without them a tag-proxy call is presented to a model
    with no indication that it is a proxy.
    """
    try:
        from core.hla_state import HLA_CAPABILITY
    except ImportError:
        return {}
    out = {}
    for allele, cap in HLA_CAPABILITY.items():
        method = getattr(cap, "typing_method", None)
        out[str(allele)] = {
            "drug": getattr(cap, "drug", "") or "",
            "typing_method": getattr(method, "value", None) or str(
                method or ""),
            "ld_quality": getattr(cap, "ld_quality", "") or "",
            "ancestry_caveat": getattr(cap, "ancestry_caveat", "") or "",
        }
    return out


_HLA_CAPABILITY = _load_hla_capability()


def _canonical_id(row: dict, gene: str) -> str:
    """A finding id that distinguishes two variants sharing one rsID.

    AN rsID IS NOT AN IDENTITY, and this is not theoretical here:
    `risk/carrier.py` lists `rs80357906` TWICE, for two different BRCA1
    founder mutations -- 185delAG (Ashkenazi) and 5382insC (Slavic). Keying
    on the rsID gave both the same finding id, and because the coverage
    ledger stores candidates in a SET the denominator silently lost one.
    That is precisely the class of loss the ledger exists to expose, arriving
    through the ledger's own front door.

    The clinical layer spells its canonical key three different ways
    (`canonical_variant_id` in risk/carrier.py, `canonical_key` in
    core/cftr_panel.py, `canonical_id` elsewhere), so all three are tried
    before falling back to rsID PLUS the variant name -- never the bare
    rsID.
    """
    for key in ("canonical_variant_id", "canonical_key", "canonical_id"):
        v = row.get(key)
        if v:
            return f"small:{v}"
    rsid = row.get("rsid") or "no-rsid"
    variant = row.get("variant") or row.get("variant_name") or ""
    tail = f"{rsid}:{variant}" if variant else rsid
    return f"small:{gene}:{tail}"


def _clinical_key(row: dict) -> tuple:
    """The fields that decide whether two rows are the same variant."""
    return (str(row.get("gene") or ""), str(row.get("rsid") or ""),
            str(row.get("variant") or row.get("variant_name") or ""))


def _alt_note(alts: list[dict] | None) -> str | None:
    """Describe alternate representations merged into one finding."""
    if not alts:
        return None
    out = []
    for a in alts:
        name = str(a.get("variant") or a.get("variant_name")
                   or a.get("rsid") or "alternate representation")
        why = str(a.get("reason") or a.get("unmet_requirements") or "")
        out.append(f"{name} ({why})" if why else name)
    return "; ".join(out)


def _explicit_canonical(row: dict) -> str:
    """The canonical key UPSTREAM declared, or "" if the id was derived.

    The distinction decides a duplicate's fate. When two rows carry the
    SAME explicit canonical key, the clinical layer has asserted that they
    are one biological variant; when the id was derived from rsID plus
    variant name, no such assertion exists.
    """
    for key in ("canonical_variant_id", "canonical_key", "canonical_id"):
        v = row.get(key)
        if v:
            return str(v)
    return ""


def _dedupe(rows: list[dict], gene_of,
            verdictless=frozenset()) -> tuple[list[dict], int, dict]:
    """Collapse rows that describe the SAME variant, keeping the first.

    TWO UPSTREAM DEFECTS SHARE ONE SYMPTOM and need opposite handling.

    A COLLISION is two different variants wearing one name: rs80357906
    stands for BOTH BRCA1 185delAG and 5382insC. Collapsing that loses a
    founder mutation. The composite identity (gene + rsID + variant) keeps
    them apart, so they never reach this function as a collision.

    A DUPLICATE DECLARATION is one variant written down twice. `risk/carrier.py`
    declares HFE H63D / rs1799945 twice, differing only in the disease
    wording -- "(mild variant)" versus "(mild)". Same gene, same rsID, same
    variant: one finding, two rows. Because the composite identity already
    separates genuinely different variants, ANY collision that survives it
    is this case, so it is deduped rather than raised on. Raising would
    block the whole path on a pre-existing wording inconsistency.

    A DECLARED ALTERNATE REPRESENTATION is one variant written two ways,
    with upstream saying so. `core/cftr_panel.py` emits F508del twice --
    `rs113993960` (an indel call) and `rs121909001` (the same deletion
    written at a different position, always UNRESOLVED because
    `risk/carrier.py` cannot resolve that allele) -- and gives BOTH the
    canonical key `CFTR:p.F508del`. That shared explicit key is the
    clinical layer ASSERTING one variant, so two findings would be the
    wrong denominator, not the right one. This is the exact opposite of the
    BRCA1 case, where the two founder mutations resolve to DIFFERENT
    canonical keys and so never collide here at all. The alternate row is
    merged rather than dropped: its evidence is returned to the caller so
    the reason the second representation went unresolved still reaches the
    reader.

    MERGING IS ONLY SAFE FOR A ROW THAT CARRIES NO VERDICT. `verdictless`
    holds the ids of rows that reached no clinical conclusion, and only
    those may be merged away. A row with no verdict cannot be lost as a
    finding, because it never was one -- it is evidence about coverage.
    Two rows that BOTH assert a clinical state under one canonical key are
    a genuine identity collision and must still raise: relaxing that would
    reopen the BRCA1 founder hazard through this branch, trading a loud
    failure for a silent collapse.

    The divergence is still counted and returned, so it is visible rather
    than absorbed silently.
    """
    seen_rows: dict[str, dict] = {}
    out, dropped = [], 0
    merged: dict[int, list[dict]] = {}
    for r in rows:
        fid = _canonical_id(r, gene_of(r))
        prior = seen_rows.get(fid)
        if prior is None:
            seen_rows[fid] = r
            out.append(r)
        elif _clinical_key(prior) == _clinical_key(r):
            # same gene, same rsID, same variant: one finding, two rows
            dropped += 1
        elif (id(r) in verdictless
              and _explicit_canonical(prior)
              and _explicit_canonical(prior) == _explicit_canonical(r)):
            # DECLARED ALTERNATE REPRESENTATION: upstream gave both rows one
            # canonical key AND this row reached no verdict, so it is one
            # finding observed two ways rather than two findings.
            dropped += 1
            merged.setdefault(id(prior), []).append(r)
        else:
            # SAME ID, DIFFERENT VARIANT, and no shared explicit key to
            # justify merging -- the BRCA1 founder hazard arriving by
            # another door. Keep both so `extract_all` raises rather than
            # collapsing a variant away.
            out.append(r)
    return out, dropped, merged


def _capped(items, limit: int = 6) -> str | None:
    """Join a list, capping the ITEM COUNT and stating what was omitted.

    Truncating the joined string instead cut mid-item and silently deleted
    whole gating statements -- each `unmet_requirements` entry is a
    condition like "phase: the diplotype is inferred from unphased defining
    variants", so half of one is worse than none.
    """
    vals = [str(i) for i in (items or []) if str(i).strip()]
    if not vals:
        return None
    shown = vals[:limit]
    out = "; ".join(shown)
    if len(vals) > limit:
        out += f"; (+{len(vals) - limit} more not shown)"
    return out


def _fmt(pairs: dict) -> str:
    return " ".join(f"{k}={v}" for k, v in pairs.items()
                    if v not in (None, "", [], {}))


def units_from_tier1(tier1_results: list[dict] | None
                     ) -> list[InterpretationUnit]:
    """CLINICAL_VARIANTS and RISK_SUSCEPTIBILITY, grouped by gene.

    EVERY variant is emitted. There is no `[:20]`, and that absence is the
    point of this tranche: the path this replaces sent the first twenty
    high-significance variants and discarded the rest with no record.
    """
    rows, _dropped, _merged = _dedupe(
        list(tier1_results or []),
        lambda r: str(r.get("gene") or "UNKNOWN"))
    by_gene: dict[str, list[dict]] = defaultdict(list)
    from report.dosage import copy_status_text
    for r in rows:
        gene = str(r.get("gene") or "UNKNOWN")
        by_gene[gene].append(r)

    units = []
    for gene, rows in sorted(by_gene.items()):
        fids, lines = [], []
        for r in rows:
            fid = _canonical_id(r, gene)
            fids.append(fid)
            lines.append("  - " + _fmt({
                "finding_id": fid, "gene": gene,
                "variant": r.get("variant_name"),
                "genotype": r.get("my_genotype"),
                "risk_copies": r.get("risk_copies"),
                # HV-03: the unit carried risk_copies 0 or None with no flag, which a reader takes as clear; the state is stated in words now
                "copy_status": copy_status_text(r),
                "unresolved": bool(r.get("unresolved")) or None,
                "significance": r.get("significance"),
                "category": r.get("category"),
                "source": r.get("source"),
                "summary": (str(r.get("summary") or "")[:400] or None),
            }))
        units.append(InterpretationUnit(
            unit_id=f"clinical:{gene}", section_id=Section.CLINICAL_VARIANTS.value,
            finding_ids=tuple(fids), payload="\n".join(lines),
            # A called pathogenic variant IS an observation of the variant,
            # so presence is exactly the claim this detection supports.
            may_report_presence=True,
            grouping_reason=(
                f"all {len(fids)} called variant(s) in {gene}; compound "
                f"heterozygosity is a gene-level question and cannot be "
                f"answered from a single variant")))
    return units


def _pgx_state(gene: str, g: dict):
    """The canonical PGx resolution for one gene, or None.

    `resolve_pgx_state` existed with no production caller, so the caveats it
    is built to carry never reached a model: phase not observed, copy number
    not assessed, which significant alleles were untested, and whether a
    normal-metabolizer call is even permissible. `analyze_pgx` stores only
    `_analyze_gene`'s output, which has none of that.

    Without it a model sees an activity score and a phenotype label and has
    no way to know the diplotype was INFERRED from unphased variants. That
    is the difference between "this person is *4/*5" and "we saw a
    *4-defining variant", and it is exactly how an incomplete state becomes
    a definitive metabolizer call.
    """
    try:
        from pgx.state import resolve_pgx_state
    except ImportError:
        return None
    try:
        return resolve_pgx_state(
            gene,
            diplotype=str(g.get("diplotype") or ""),
            phenotype=str(g.get("phenotype") or ""),
            activity_score=g.get("activity_score"),
            defining_rsids=tuple(
                str(vc.get("rsid")) for vc in (g.get("variant_calls") or [])
                if vc.get("rsid")),
        )
    except (AttributeError, TypeError):
        return None


def units_from_pgx(pgx_result: dict | None) -> list[InterpretationUnit]:
    """PHARMACOGENOMICS, one unit per GENE with variant_calls NESTED.

    Flattening `variant_calls` into separate batch rows is the specific
    mistake that produces a wrong metabolizer phenotype rather than a
    missing one, so the gene is the atomic unit and its calls travel inside
    it -- including both `dosage` and `effective_dosage`, which the scorer
    keeps distinct so the subsumption arithmetic stays auditable.
    """
    per_gene = (pgx_result or {}).get("per_gene") or {}
    units = []
    for gene, g in sorted(per_gene.items()):
        fid = f"pgx:{gene}"
        lines = ["  - " + _fmt({
            "finding_id": fid, "gene": gene,
            "phenotype": g.get("phenotype"),
            "activity_score": g.get("activity_score"),
            "diplotype": g.get("diplotype"),
        })]
        for vc in (g.get("variant_calls") or []):
            lines.append("      call " + _fmt({
                "rsid": vc.get("rsid"), "star_allele": vc.get("star_allele"),
                "dosage": vc.get("dosage"),
                "effective_dosage": vc.get("effective_dosage"),
                "subsumed_by": vc.get("subsumed_by"),
            }))
        # The keys `_analyze_gene` actually returns. `diplotype`,
        # `unmet_requirements` and `untested_alleles` live on PgxResolution,
        # whose resolver has no production caller, so reading them told the
        # model nothing. `ceiling_disclosure` is the one that matters most:
        # it states that a ceiling call is not a negative.
        for key in ("confidence", "confidence_note", "callability_pct",
                    "indeterminate", "ceiling_disclosure"):
            v = g.get(key)
            if v not in (None, "", [], {}):
                lines.append(f"      {key}: {str(v)[:300]}")
        for key in ("unreachable_phenotypes", "unmet_requirements",
                    "untested_alleles"):
            joined = _capped(g.get(key))
            if joined:
                lines.append(f"      {key}: {joined}")

        # THE CANONICAL STATE. Every caveat below is a reason the model
        # must not harden this into a definitive metabolizer call.
        state = _pgx_state(gene, g)
        if state is not None:
            lines.append("      canonical_state: " + _fmt({
                "diplotype": state.diplotype or None,
                "diplotype_inferred": state.diplotype_inferred,
                "may_report_phenotype": state.may_report_phenotype,
                "may_report_normal_metabolizer": state.may_report_normal,
            }))
            unmet = _capped(state.unmet_requirements, limit=8)
            if unmet:
                lines.append(f"      unmet_requirements: {unmet}")
            if state.diplotype_inferred:
                lines.append(
                    "      CAUTION: the diplotype is INFERRED from unphased "
                    "defining variants, not observed as two haplotypes. Do "
                    "not state a definitive metabolizer status on this "
                    "basis.")
            if not state.may_report_normal:
                lines.append(
                    "      CAUTION: significant alleles for this gene are "
                    "untested here, so a NORMAL metabolizer result may not "
                    "be reported. Absence of a called variant is not "
                    "evidence of normal function.")

        # PAYLOAD INTEGRITY, checked before a model sees it. Group-integrity
        # reconciliation cannot help here: a PGx gene is ONE finding id, so
        # the check that guards split groups never fires for the section
        # whose failure mode motivated it. A `subsumed_by` parent missing
        # from the same gene means the activity score is wrong rather than
        # absent, so it is caught at extraction instead.
        calls = g.get("variant_calls") or []
        present = {vc.get("rsid") for vc in calls}
        orphans = sorted(
            str(vc.get("subsumed_by")) for vc in calls
            if vc.get("subsumed_by") and vc["subsumed_by"] not in present)
        if orphans:
            lines.append(
                f"      DATA INTEGRITY WARNING: subsumed_by parent(s) "
                f"{', '.join(orphans)} are absent from this gene's calls, so "
                f"the activity score may be wrong rather than merely "
                f"incomplete; treat the phenotype as unresolved")
        decision = decision_for_row({}, gene=gene)
        units.append(InterpretationUnit(
            unit_id=fid, section_id=Section.PHARMACOGENOMICS.value,
            finding_ids=(fid,), payload="\n".join(lines),
            # The diplotype is assembled from called variants at this gene.
            may_report_presence=True,
            decision_id=(decision[0] if decision else ""),
            owner_route=(decision[1] if decision else ""),
            grouping_reason=(
                f"{gene} diplotype: star alleles are haplotypes, so every "
                f"variant call for this gene must be read together or the "
                f"activity score is wrong rather than absent")))
    return units


def units_from_carrier(carrier_result: dict | None
                       ) -> list[InterpretationUnit]:
    """CARRIER_REPRODUCTIVE, grouped by gene so compounds stay whole."""
    cr = carrier_result or {}
    # EVERY interpretable bucket, not just `carriers`.
    # `affected` is homozygous for a pathogenic allele -- the most severe
    # state in the panel -- and `compound_states` carries the six named
    # compound genotypes. Reading only `carriers` dropped both, so HbS and
    # HbC arrived as two independent carrier findings and HbSC disease never
    # appeared at all: exactly the inversion the gene grouping exists to
    # prevent, caused by the input to it rather than by the grouping.
    rows = []
    for bucket in ("affected", "carriers", "compound_states", "findings"):
        rows.extend(cr.get(bucket) or [])
    # Loci that were reached without a verdict, or absent from the input,
    # are accounted for rather than interpreted: "not screened" is a
    # reportable state and must never read as a negative.
    not_assessed = []
    for bucket, why in (("unresolved", "locus reached, no verdict possible"),
                        ("untestable", "locus absent from the input")):
        for r in cr.get(bucket) or []:
            not_assessed.append((r, why))

    not_assessed_ids = {id(r): why for r, why in not_assessed}

    # ONE dedupe over the UNION of both. Appending the not-assessed rows
    # AFTER deduping only the interpretable ones let a declared alternate
    # representation reach the duplicate-id guard untouched, and
    # `extract_all` raised -- for every CFTR F508del carrier, because the
    # alternate representation of that deletion is UNRESOLVED by
    # construction. It failed for the patient who HAS the finding and
    # passed for the one who does not.
    #
    # Interpretable rows are listed first so that when one variant is
    # declared both interpretably and as an unresolved alternate, the
    # interpretable row is the one `_dedupe` keeps.
    rows, _dropped, merged = _dedupe(
        rows + [r for r, _ in not_assessed],
        lambda r: str(r.get("gene") or "UNKNOWN"),
        verdictless=frozenset(not_assessed_ids))
    by_gene: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        by_gene[str(r.get("gene") or "UNKNOWN")].append(r)
    units = []
    for gene, rs in sorted(by_gene.items()):
        fids, lines, excluded = [], [], []
        for r in rs:
            fid = _canonical_id(r, gene)
            superseded_by = r.get("superseded_by")
            if id(r) in not_assessed_ids:
                excluded.append((fid, (
                    f"not assessed: {not_assessed_ids[id(r)]}; reported so "
                    f"the gap is visible rather than read as a negative")))
            elif str(r.get("rsid") or "") in INVALID_TAG_RSIDS:
                # rs763035 is carried here as an HLA-B*57:01 "proxy", but it
                # is not a tag for that allele at all -- it sits ~1 Mb away
                # in the class II region with no dbSNP risk annotation, and
                # pgx/core.py already replaced it with rs2395029 (HCP5).
                # This section MAY state an absence, so letting it through
                # would allow "not a carrier" about a fatal drug
                # contraindication on the strength of an invalid marker.
                excluded.append((fid, (
                    f"{r.get('rsid')} is not a validated tag for "
                    f"{r.get('gene')}; the PGx route owns this allele via "
                    f"rs2395029 (HCP5) and this row cannot support a "
                    f"presence OR absence claim")))
            elif superseded_by:
                # A contributor to a named compound. Its data stays here as
                # context -- the compound is unreadable without it -- but it
                # is NOT a finding to interpret, or HbS and HbC each become
                # an independent carrier trait instead of one HbSC disease.
                excluded.append((fid, (
                    f"contributes to the compound state {superseded_by}, "
                    f"which is the finding interpreted; interpreting this "
                    f"allele separately would report one condition twice "
                    f"and mislabel it")))
            else:
                fids.append(fid)
            lines.append("  - " + _fmt({
                "finding_id": fid, "gene": gene,
                "variant": r.get("variant") or r.get("variant_name"),
                # `disease` is the key the panel actually uses: 50 of 50
                # rows carry it and none carries `condition`, so the old
                # read was dead and the model interpreted carrier variants
                # with no disease name at all.
                "disease": str(r.get("disease")
                               or r.get("condition") or "")[:160] or None,
                "state": r.get("clinical_state") or r.get("state"),
                "superseded_by": r.get("superseded_by"),
                "unmet_requirements": _capped(
                    r.get("unmet_requirements")),
                # A declared alternate representation of THIS variant was
                # merged into it. Naming it keeps the merge auditable and
                # carries forward why the second representation could not
                # be resolved -- without it, merging would trade a crash
                # for a silent loss of evidence.
                "also_represented_as": _alt_note(merged.get(id(r))),
            }))
        if not fids and not excluded:
            continue
        if not fids:
            # every row in this gene is a superseded contributor: there is
            # nothing to interpret, but the exclusions still need a home so
            # they are accounted for
            fids = []
        decision = decision_for_row({}, gene=gene)
        units.append(InterpretationUnit(
            unit_id=f"carrier:{gene}", section_id=Section.CARRIER_REPRODUCTIVE.value,
            finding_ids=tuple(fids), payload="\n".join(lines),
            may_report_presence=True,
            decision_id=(decision[0] if decision else ""),
            owner_route=(decision[1] if decision else ""),
            excluded_finding_ids=tuple(excluded),
            grouping_reason=(
                f"all carrier findings in {gene}; two pathogenic alleles in "
                f"one gene may be a single named compound condition rather "
                f"than two carrier findings")))
    return units


def units_from_hla(hla_result: dict | None) -> list[InterpretationUnit]:
    """HLA, one unit per (allele, drug), with invalid tags filtered out."""
    rows = ((hla_result or {}).get("alleles")
            or (hla_result or {}).get("findings") or [])
    units = []
    for r in rows:
        allele = str(r.get("allele") or r.get("name") or "unknown")
        fid = f"hla:{allele}"
        # `analyze_hla` returns status/dosage/confidence/called_tags/
        # untested_tags/frequency/clinical/chip_caveat. The previous read
        # asked for drug/typing_method/state/ld_quality/tag_rsids/
        # ancestry_caveat -- none of which it produces -- and _fmt drops
        # None, so the entire payload for an HLA finding was its own id.
        # An untypeable allele was indistinguishable from a negative one.
        cap = _HLA_CAPABILITY.get(allele, {})
        drug = str(r.get("drug") or cap.get("drug") or "")
        called = [t for t in (r.get("called_tags") or [])
                  if str(t) not in INVALID_TAG_RSIDS]
        withheld = [t for t in (r.get("called_tags") or [])
                    if str(t) in INVALID_TAG_RSIDS]
        status = str(r.get("status") or "")
        line = "  - " + _fmt({
            "finding_id": fid, "allele": allele, "drug": drug or None,
            "status": status or None,
            "dosage": r.get("dosage"),
            "confidence": r.get("confidence"),
            "called_tags": ", ".join(map(str, called)) or None,
            "untested_tags": _capped(r.get("untested_tags")),
            "typing_method": cap.get("typing_method"),
            "ld_quality": cap.get("ld_quality"),
            "clinical": str(r.get("clinical") or "")[:200] or None,
            "chip_caveat": str(r.get("chip_caveat") or "")[:200] or None,
            "ancestry_caveat": str(cap.get("ancestry_caveat") or "")[:200]
                               or None,
        })
        if status == "no_tag_available":
            # HLA-A*31:01 and HLA-B*15:02 have no tag at all. Saying so is
            # the whole point: B*15:02 carries carbamazepine SJS/TEN risk at
            # 5-20% frequency in Han Chinese and Thai/Malay populations, so
            # silence here is the expensive direction.
            line += ("\n      NOT TYPEABLE: no validated tag exists for this "
                     "allele in this pipeline. This is not a negative "
                     "result and no absence may be inferred from it.")
        if withheld:
            line += (f"\n      note: {', '.join(map(str, withheld))} withheld "
                     f"-- not a validated tag for this allele")
        decision = decision_for_row({"allele": allele})
        direct = r.get("typing_method") == "direct"           # typed from the reads (pgx/hla.apply_direct_typing): may say absent
        typing = "direct" if direct else str(cap.get("typing_method") or "")
        untypeable = not direct and (status == "no_tag_available"
                                     or typing == "untypeable")
        # PRESENCE may be reported when something was positively observed.
        # ABSENCE may not be written by the model, even for a direct type: the
        # validator needs the HLA section to permit it too, and the section
        # cannot (class II and runs without an alignment are still proxies).
        # A direct type's absence is printed by the report itself (the HLA
        # card and the drug-hypersensitivity entries), deterministically.
        may_presence = not untypeable
        # The DRUG is named in the note, not only in this unit's payload,
        # because the note is what travels when ownership reassigns the
        # decision to another route. Without it the winning PGx unit
        # discussed a tag result with no indication which prescribing
        # decision it governed.
        note = (
            f"COVERAGE LIMIT for {allele}"
            + (f" (governs prescribing of {drug})" if drug else "")
            + f": typing method is {typing or 'tag proxy'}. "
            + ("This allele was typed directly from the reads (two fields); the "
               "report prints that result, present or absent, itself. "
               if direct else
               "This allele has NO validated tag in this pipeline, so it was "
               "not assessed at all. "
               if untypeable else
               "A tag proxy can support a POSITIVE call but not a negative "
               "one: a negative tag is not a negative type, and tag linkage "
               "is weaker outside the ancestry it was validated in. ")
            + "You may describe only what was positively observed. You may "
              "NOT state or imply that this allele, or any other HLA "
              "allele, is absent, negative, normal, not detected, or "
              "screened clear.")
        # A UNIT THAT MAY REPORT NEITHER PRESENCE NOR ABSENCE IS NOT AN
        # INTERPRETABLE FINDING. HLA-B*15:02 has no validated tag in this
        # pipeline, so it was never assessed: there is no positive to
        # describe and no negative that may be stated. Asking a model to
        # write prose about it can only produce a statement about coverage
        # -- which a live run did, honestly, as "No validated tag exists
        # for HLA-B*15:02 allele in this pipeline" -- or a reassurance,
        # which would be dangerous. The validator then flagged the honest
        # answer as an unsupported absence claim and blocked coverage on a
        # CORRECT interpretation.
        #
        # The limit is a deterministic property of the panel, so it is
        # stated by the pipeline and the finding is excluded with that
        # reason. Nothing is lost and nothing is invented.
        if untypeable:
            units.append(InterpretationUnit(
                unit_id=f"hla:{allele}:{drug}",
                section_id=Section.HLA.value,
                finding_ids=(), payload=line,
                decision_id=(decision[0] if decision else ""),
                owner_route=(decision[1] if decision else ""),
                may_report_presence=False, may_report_absence=False,
                capability=typing or "untypeable",
                coverage_note=note,
                excluded_finding_ids=((fid, (
                    f"not assessed: {allele} has no validated tag in this "
                    f"pipeline, so it was never typed"
                    + (f", and prescribing of {drug} cannot be informed by "
                       f"this report" if drug else "")
                    + ". This is a gap in coverage, not a negative result: "
                      "no presence and no absence may be inferred")),)))
            continue
        units.append(InterpretationUnit(
            unit_id=f"hla:{allele}:{drug}", section_id=Section.HLA.value,
            finding_ids=(fid,), payload=line,
            decision_id=(decision[0] if decision else ""),
            owner_route=(decision[1] if decision else ""),
            may_report_presence=may_presence,
            may_report_absence=False,
            capability=typing or "tag_proxy",
            coverage_note=note,
            grouping_reason=(
                f"{allele} with {drug or 'its drug'}: a tag result and a "
                f"direct type mean one clinical decision, so allele, drug, "
                f"typing method and ancestry caveat travel together")))
    return units


def units_from_prs(prs_result: dict | None) -> list[InterpretationUnit]:
    """POLYGENIC, by score_id.

    A percentile with no absolute risk and no named threshold is carried AS
    a percentile. The resolver that would turn one into a finding has no
    production caller, so this section must not emit a negative on the
    strength of the modality being permitted to.
    """
    rows = ((prs_result or {}).get("scores")
            or (prs_result or {}).get("findings") or [])
    units = []
    for r in rows:
        sid = str(r.get("score_id") or r.get("trait") or "unknown")
        fid = f"prs:{sid}"
        units.append(InterpretationUnit(
            unit_id=fid, section_id=Section.POLYGENIC.value,
            finding_ids=(fid,),
            # NO PRESENCE AUTHORITY, and this is the one that matters. A
            # polygenic score is a weighted sum over many common variants;
            # it estimates a position in a distribution and observes no
            # allele in particular. "You carry" is not a sentence a PRS can
            # support, in either direction -- this section's own SectionSpec
            # already says it must not emit a negative on the strength of a
            # permission flag, and the positive has the same defect.
            #
            # AND THE NEGATIVE, for the same reason. The section-level flag
            # returns True for POLYGENIC, so "You do not carry the risk
            # variant... this is reassuring" landed at MEDIUM/reviewable
            # while "you carry" was CRITICAL -- one sentence blocking the
            # run and its negation advisory, about the same score.
            may_report_presence=False,
            may_report_absence=False,
            payload="  - " + _fmt({
                "finding_id": fid, "score_id": sid,
                "trait": r.get("trait"),
                "percentile": r.get("percentile"),
                "absolute_risk": r.get("absolute_risk"),
                "crosses_threshold": r.get("crosses_threshold"),
                "ancestry_calibrated": r.get("ancestry_calibrated"),
            }),
            grouping_reason=""))
    return units


# ── module notes (D7c extension, 2026-11-23) ─────────────────────────────────
#
# The legacy path writes one grounded note under each module's heading (`interpret/legacy/module_ai.py`). The batched path
# had none of them. These are the notes it builds, and for each of the others, why it does not.
#
# THE RULE FOR WHAT IS BUILT: a module gets a generic note only when it is DESCRIPTIVE, that is, when no clinical section
# already owns what its result says. A note over a module a clinical section owns would interpret one decision twice, the
# duplication `interpret/ownership.py` exists to prevent. A module added to the legacy registry is neither built nor
# excused until it is classified here, and `tests/unit/test_module_notes_batched.py` fails until it is.

#: legacy `_MODULE_AI_SPECS` keys the batched path builds a note for
MODULE_NOTES_BUILT = ("neurochemistry", "deep-ancestry", "blood-type", "polygenic-traits",
                      "environmental-optimization")

#: legacy `_MODULE_AI_SPECS` keys it does not, each with the reason
MODULE_NOTES_NOT_BUILT: dict[str, str] = {
    "clinical-variants": "its findings need one unit each, with identity gating, not one note over a digest; the batched "
                         "clinical section reads the curated panel, and the ClinVar screen's findings are another set",
    "novel-variants": "computational predictions: each needs its own unit and a statement that it is a prediction and "
                      "not a clinical finding",
    "holistic-synthesis": "a cross-module score and insights that restate other modules' findings; the global "
                          "synthesis is its batched counterpart",
    "immunogenetics": "the decisions it carries are the risk section's (`interpret/ownership.py` routes immunogenetics "
                      "there), so a generic note would interpret them twice",
    "addiction-genetics": "its flags (never smoke, naltrexone response, opioid dosing) are medication decisions the "
                          "pharmacogenomics section owns",
    "family-planning": "its carrier findings are the carrier section's",
    "value-of-information": "an economics note: the batched instructions forbid money in prose, and whether a model may "
                            "write dollar figures at all is the owner's call",
}


def module_note_kwargs() -> dict[str, str]:
    """{legacy module key: the result keyword it reads} for every module note the batched path builds."""
    from .legacy.module_ai import _MODULE_AI_SPECS
    return {key: _MODULE_AI_SPECS[key]["kwarg"] for key in MODULE_NOTES_BUILT}


def units_from_modules(results: dict) -> list[InterpretationUnit]:
    """MODULE_NOTES: one unit per built module whose result was passed, by module.

    The unit is the module's digest, built by the legacy function with the legacy budgets, so a note here is about exactly
    what the legacy note was about. The finding is the module (`module:<key>`). No presence or absence authority, as for a
    polygenic score: these modules state tendencies, and the unit's `grounding` is the digest, so a figure the digest does
    not contain fails (`interpret.truth_envelope.ungrounded_figures`)."""
    from .legacy.module_ai import _MODULE_AI_SPECS, _build_module_context
    units = []
    for key in MODULE_NOTES_BUILT:
        spec = _MODULE_AI_SPECS[key]
        result = results.get(spec["kwarg"])
        if not result:
            continue
        digest = _build_module_context(**{spec["kwarg"]: result}, per_section_chars=1400, max_chars=2200)
        if not digest:
            continue
        fid = f"module:{key}"
        body = "\n".join("      " + line for line in digest.splitlines())
        units.append(InterpretationUnit(
            unit_id=fid, section_id=Section.MODULE_NOTES.value, finding_ids=(fid,),
            payload=f"  - module: {spec['title']}\n    what to explain: {spec['focus']}\n    evidence:\n{body}",
            may_report_presence=False, may_report_absence=False, grounding=digest,
            # TELL the model what it may say, and keep the validator as the second line (the rule behind
            # `InterpretationUnit.may_report_presence`). Without it a local model wrote "You have a balanced genetic
            # profile..." in three of five runs (D7c extension, 2026-11-23). The generic absence limit stays in the note,
            # because a unit that carries a coverage note no longer gets the generic one.
            coverage_note=("COVERAGE LIMIT: absence may not be asserted for this module. These are tendencies read from "
                           "the genotype, not findings about the reader. Describe them in the third person, as in "
                           "'This panel suggests an evening chronotype' or 'The panel reports a typical stress "
                           "response'; never write 'you have', 'you carry' or 'your genotype is'.")))
    return units


def _module_notes_reason(results: dict) -> str:
    """Why the module-notes section is empty. Passing nothing is not the same as having nothing to say."""
    wanted = sorted(set(module_note_kwargs().values()))
    if not set(wanted) & set(results):
        return ("none of the module results (" + ", ".join(wanted) + ") were passed to this interpretation run, so no "
                "module note was attempted; this says nothing about the modules' findings, which are in their own "
                "sections of the report")
    return "the module results passed carried nothing to interpret; this is not a negative finding"


def unsupported_units(section: Section) -> list[InterpretationUnit]:
    """Rows for an unsupported section, built from the capability record.

    These are NOT sent to a model. They exist so the section's findings
    have a terminal state (`unsupported`) and so the report can say what
    was not assessed, by name.
    """
    return [InterpretationUnit(
        unit_id=f"unsupported:{section.value}:{r['finding_id']}",
        section_id=section.value, finding_ids=(r["finding_id"],),
        # The section is unsupported: nothing here was assessed, so there is
        # no positive to state any more than there is a negative.
        may_report_presence=False,
        may_report_absence=False,
        payload="  - " + _fmt(r), grouping_reason="")
        for r in unsupported_records(section)]


#: rsIDs inside a display string like "rs1801133 (T/T)".
_RSID_RE = _re.compile(r"rs\d+")


def units_from_interactions(interactions_result: dict | None
                            ) -> list[InterpretationUnit]:
    """RISK_SUSCEPTIBILITY, one unit per interaction pattern.

    SUSCEPTIBILITY IS NOT DISEASE, and the distinction is carried
    explicitly rather than left to the model's reading of a title. A
    pathogenic disease state belongs to CLINICAL_VARIANTS; this section
    holds risk modification, and the payload says so on every row.

    An interaction is ONE unit because it means nothing variant by variant.
    MTHFR C677T + A1298C compound heterozygosity approaches homozygous
    C677T functionally, and `pgx/interactions.py` records that it is
    "missed because each variant is reported alone" -- so the pattern's
    variants are never split across batches.
    """
    rows = ((interactions_result or {}).get("findings") or [])
    units = []
    for i, r in enumerate(rows):
        title = str(r.get("title") or f"pattern {i}")
        # IDENTITY FROM BIOLOGY, NEVER FROM POSITION. `pgx/interactions.py`
        # emits title/severity/variants/interpretation/action -- it emits no
        # `genes` key at all, so the previous `genes or f"pattern{i}"` fell
        # through to the ordinal on EVERY row. Removing one upstream pattern
        # then renumbered every finding after it, silently re-pointing
        # interpretations and economics at different biology.
        variants = r.get("variants") or r.get("rsids") or []
        if isinstance(variants, str):
            variants = [variants]
        rsids = sorted({m for v in variants
                        for m in _RSID_RE.findall(str(v))})
        genes = r.get("genes") or r.get("gene") or ""
        if isinstance(genes, str):
            genes = [g for g in genes.replace("+", " ").split() if g]
        if rsids:
            key = "-".join(rsids)
        elif genes:
            key = "-".join(sorted(map(str, genes)))
        else:
            # Last resort: a digest of the TITLE. Still content-derived, so
            # inserting or removing an unrelated pattern cannot move it.
            key = "t" + _hashlib.sha1(
                title.strip().lower().encode()).hexdigest()[:10]
        fid = f"interaction:{key}"
        # CLAIM TYPE FOLLOWS THE SOURCE, it is not a constant. Hardcoding
        # "not a pathogenic disease state" flattened HFE C282Y homozygosity
        # -- a high-risk genotype -- into the same language as a mild
        # susceptibility modifier. Genotype is still not disease: a
        # high-severity pattern is reported as a genotype-level risk state
        # whose biochemical expression is unresolved without labs.
        sev = str(r.get("severity") or "").strip().lower()
        if sev == "high":
            claim_type = ("HIGH-RISK GENOTYPE. Not a diagnosis: expression "
                          "and organ involvement are unresolved without "
                          "biochemical or clinical evidence.")
        else:
            claim_type = ("SUSCEPTIBILITY / RISK MODIFICATION, not a "
                          "pathogenic disease state")
        units.append(InterpretationUnit(
            unit_id=fid, section_id=Section.RISK_SUSCEPTIBILITY.value,
            finding_ids=(fid,),
            # The interaction pattern is derived from called genotypes, so
            # the genotypes themselves may be stated as present. Whether the
            # PATTERN implies a clinical state is a different claim, and one
            # the prose fields are reviewed for elsewhere.
            may_report_presence=True,
            payload="  - " + _fmt({
                "finding_id": fid,
                "claim_type": claim_type,
                "pattern": title,
                "genes": ", ".join(map(str, genes)) or None,
                "severity": r.get("severity"),
                # The deterministic clinical text. `interpretation` and
                # `action` are what pgx/interactions.py actually emits; the
                # previous `detail`/`text` lookup matched neither, so BOTH
                # were dropped before the model ever saw them.
                "interpretation": str(r.get("interpretation") or "")[:600]
                                  or None,
                "action": str(r.get("action") or "")[:400] or None,
                "detail": str(r.get("detail") or r.get("text") or "")[:400]
                          or None,
                "variants": _capped(variants),
                "rsids": _capped(rsids) or None,
            }),
            grouping_reason=(
                f"the {title} pattern is interpreted as a whole: its "
                f"variants mean nothing individually, and reporting them "
                f"alone is how compound states are missed")))
    return units


def units_from_genome_phenotype(genome_phenotype_result: dict | None = None,
                                measurements=None, sex: str = ""
                                ) -> list[InterpretationUnit]:
    """GENOME_PHENOTYPE, one unit per declared pathway.

    CONSUMES THE EXISTING RESOLVER; it does not reinterpret labs.
    `core.genome_phenotype` already declares each pathway, which markers
    are confirmatory, and what an incomplete panel means. This extractor
    reads those declarations and, where measurements are supplied, the
    resolver's own verdict -- so the "missing lab is not a normal lab"
    invariant is enforced in one place rather than re-argued here.

    Genotype, every confirmatory marker and the organ markers form ONE
    unit: HFE requires ferritin AND transferrin saturation together
    because either alone is routinely abnormal for unrelated reasons, and
    organ markers are only meaningful once expression is confirmed. Alone
    in a batch, transaminases invite a model to connect them to iron
    overload unprompted.
    """
    try:
        from core.genome_phenotype import PHENOTYPE_SPECS
    except ImportError:
        return []
    units = []
    for pid, spec in sorted(PHENOTYPE_SPECS.items()):
        fid = f"phenotype:{pid}"
        req = spec.requirement
        fields = {
            "finding_id": fid, "pathway_id": pid, "gene": spec.gene,
            "supported": spec.supported,
            # catalog ids, not humanized names: this payload is a model
            # input, and the report renderer owns presentation. Coupling
            # interpret/ to report/ for a cosmetic map would be worse.
            "confirmatory_markers": ", ".join(
                map(str, req.confirmatory)) or None,
            "all_confirmatory_required": getattr(
                req, "require_all_confirmatory", None),
            "organ_markers": ", ".join(
                map(str, spec.organ_markers)) or None,
        }
        if not spec.supported:
            fields["state"] = "UNSUPPORTED"
            fields["reason"] = spec.unsupported_reason
        lines = ["  - " + _fmt(fields)]
        if spec.supported:
            lines.append(
                "      note: a missing marker is NOT a normal marker. With "
                "an incomplete confirmatory panel the genotype stands and "
                "current expression is simply unknown.")
            lines.append(
                "      note: organ markers are read only once biochemical "
                "expression is confirmed; on their own they say nothing "
                "about this pathway.")
        if measurements is not None and spec.supported:
            try:
                resolved = spec.resolve(measurements, sex=sex or "")
                lines.append("      resolved: " + _fmt({
                    "expression_state": getattr(
                        resolved.expression, "value", resolved.expression),
                    "phenotype_state": getattr(
                        resolved.phenotype.state, "value", None),
                    "supports_treatment": resolved.supports_treatment_pathway,
                    "management": str(
                        resolved.management_implication or "")[:200] or None,
                    "caveat": str(resolved.caveat or "")[:200] or None,
                }))
            except Exception as exc:
                lines.append(f"      resolver unavailable: {exc}")
        units.append(InterpretationUnit(
            unit_id=fid, section_id=Section.GENOME_PHENOTYPE.value,
            finding_ids=(fid,), payload="\n".join(lines),
            may_report_presence=True,
            grouping_reason=(
                f"{spec.gene} genotype with every confirmatory marker and "
                f"the organ markers: either confirmatory marker alone is "
                f"routinely abnormal for unrelated reasons")))
    return units


def units_from_other_review(other_review_result: dict | None = None
                            ) -> list[InterpretationUnit]:
    """OTHER_REVIEW: a residual bucket that gates like any other section.

    Reported, not valued -- `PathwayOwner.NONE`. The risk with a residual
    bucket is that it becomes a bypass: something that failed a capability
    or identity gate elsewhere reappearing here as an interpretable
    finding. So every row must arrive with its gate result attached, and a
    row that has not passed identity verification is carried as
    NOT_ELIGIBLE rather than interpreted.
    """
    rows = ((other_review_result or {}).get("findings")
            or (other_review_result or {}).get("items") or [])
    units = []
    for i, r in enumerate(rows):
        fid = str(r.get("finding_id") or f"other:{i}")
        identity = str(r.get("identity_status")
                       or r.get("identity") or "unverified")
        eligible = identity.lower() in ("identity_verified", "verified")
        fields = {
            "finding_id": fid,
            "identity_status": identity,
            "capability": r.get("capability") or r.get("modality"),
            "detail": str(r.get("detail") or r.get("summary") or "")[:400]
                      or None,
            "pathway_owner": "none (reported, not valued)",
        }
        if not eligible:
            fields["state"] = "NOT_ELIGIBLE"
            fields["reason"] = (
                "identity is not verified, so this may not drive a clinical "
                "claim; it is listed for review only")
        units.append(InterpretationUnit(
            unit_id=fid, section_id=Section.OTHER_REVIEW.value,
            finding_ids=(fid,) if eligible else (),
            # Tracks eligibility: a row held back at the identity gate has
            # no verified identity, and a presence claim about an
            # unidentified variant is the failure that gate exists to stop.
            may_report_presence=eligible,
            excluded_finding_ids=(
                () if eligible else
                ((fid, "identity not verified: a residual bucket must not "
                       "become a bypass around the identity gate"),)),
            payload="  - " + _fmt(fields)))
    return units


EXTRACTORS = {
    Section.CLINICAL_VARIANTS: ("tier1_results", units_from_tier1),
    Section.PHARMACOGENOMICS: ("pgx_result", units_from_pgx),
    Section.CARRIER_REPRODUCTIVE: ("carrier_result", units_from_carrier),
    Section.HLA: ("hla_result", units_from_hla),
    Section.POLYGENIC: ("prs_result", units_from_prs),
    Section.RISK_SUSCEPTIBILITY: ("interactions_result",
                                  units_from_interactions),
    Section.GENOME_PHENOTYPE: ("genome_phenotype_result",
                               units_from_genome_phenotype),
}

UNSUPPORTED_SECTIONS = (Section.STRUCTURAL_VARIANTS,
                        Section.REPEAT_EXPANSIONS,
                        Section.MITOCHONDRIAL)


class DuplicateFindingId(ValueError):
    """Two candidates in one section share a finding id."""


def no_units_unit(section: Section, reason: str) -> InterpretationUnit:
    """A placeholder so a SUPPORTED section with nothing in it still appears.

    A section that vanishes from the run is worse than one reporting zero:
    it produces no summary, no coverage rows and nothing in
    reconciliation.json, leaving a reader to infer a negative from an
    absent heading. This carries a single excluded finding so the section
    is present, accounted for, and states why it is empty.
    """
    fid = f"no_units:{section.value}"
    return InterpretationUnit(
        unit_id=fid, section_id=section.value, finding_ids=(),
        excluded_finding_ids=((fid, reason),),
        # NO_CANDIDATES. Nothing was found, which is not the same as nothing
        # being there, and is certainly not something being there.
        may_report_presence=False,
        may_report_absence=False,
        payload="  - " + _fmt({"finding_id": fid, "state": "NO_CANDIDATES",
                               "reason": reason}))


def extract_all(**results) -> dict[str, list[InterpretationUnit]]:
    """Every section's units, keyed by section id.

    THREE INVARIANTS, all learned from review:

    Unsupported sections are included with their capability rows, so a
    reader is told what was not assessed rather than being left to infer a
    negative from an absent section.

    Supported sections with no candidates are ALSO included, as an
    accounted NO_CANDIDATES state. Otherwise polygenic, risk and
    genome-phenotype simply disappeared from the run -- no summary, no
    coverage, no explanation.

    And no finding id may appear twice within one section. The coverage
    ledger holds candidates in a set, so a duplicate silently reduces the
    denominator; two different BRCA1 founder mutations sharing one rsID did
    exactly that. Raising here is deliberate: this is a data defect, and a
    run that cannot count its candidates must not proceed as if it could.
    """
    out: dict[str, list[InterpretationUnit]] = {}
    for section, (kwarg, fn) in EXTRACTORS.items():
        units = fn(results.get(kwarg))
        if units:
            out[section.value] = units
        else:
            out[section.value] = [no_units_unit(
                section,
                f"no candidates were produced for this section from "
                f"{kwarg}; this is not a negative finding")]
    # Module notes read several results, not one, so they are not in EXTRACTORS (D7c extension).
    out[Section.MODULE_NOTES.value] = units_from_modules(results) or [
        no_units_unit(Section.MODULE_NOTES, _module_notes_reason(results))]
    for section in UNSUPPORTED_SECTIONS:
        out[section.value] = unsupported_units(section)
    # Every section that HAS a producer must appear, even with zero
    # candidates, so a reader is never left to infer a negative from an
    # absent heading. Sections in NO_PRODUCER_SECTIONS are deliberately
    # skipped: padding them would be decorative completeness.
    for section in Section:
        if section.value in NO_PRODUCER_SECTIONS:
            continue
        out.setdefault(section.value, [no_units_unit(
            section,
            "no candidates were produced for this section; this is not a "
            "negative finding")])

    # ONE CLINICAL DECISION, ONE OWNING ROUTE.
    #
    # Resolved here, after every extractor has run, because a duplicate is
    # only visible once both routes' units exist. The losing route keeps
    # the evidence in its payload and its finding id moves to EXCLUDED with
    # a reason: it really did observe this, and a report should be able to
    # say so without interpreting the decision twice.
    for sid, unit_id, fid, reason in resolve_cross_route_duplicates(out):
        for u in out.get(sid, []):
            if u.unit_id != unit_id or fid not in u.finding_ids:
                continue
            u.finding_ids = tuple(f for f in u.finding_ids if f != fid)
            u.excluded_finding_ids = u.excluded_finding_ids + ((fid, reason),)

    for sid, units in out.items():
        seen: dict[str, str] = {}
        for u in units:
            for fid in list(u.finding_ids) + [f for f, _ in
                                              u.excluded_finding_ids]:
                if fid in seen:
                    raise DuplicateFindingId(
                        f"section {sid}: finding id {fid!r} is produced by "
                        f"both {seen[fid]!r} and {u.unit_id!r}; an rsID is "
                        f"not an identity and the coverage denominator "
                        f"would silently lose one of them")
                seen[fid] = u.unit_id
    return out
