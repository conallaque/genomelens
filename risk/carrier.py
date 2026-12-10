# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Carrier Status & Pathogenic-Variant Detection
---------------------------------------------

Identifies carrier (heterozygous) and affected (homozygous) status for
recessive and dominant pathogenic variants where the chip covers a
defining SNP. Useful for:

  * Family planning — recessive carriers do not have disease but can
    transmit to offspring if their partner also carries a pathogenic
    variant in the same gene.
  * Personal disease-risk awareness for dominantly-acting variants
    (Factor V Leiden, HFE C282Y, HLA-B*57:01, TREM2 R47H).

This is NOT a substitute for clinical carrier-screening panels (which
cover ~250+ recessive conditions using sequencing). It is the
chip-detectable subset.

V8 migration note
-----------------
The SNV variants in ``CARRIER_VARIANTS`` whose rsIDs are present in
``snp_registry.SNPS`` are reconciled against the registry at import time
via :func:`audit_against_registry` — any disagreement on the pathogenic
allele or the gene-symbol assignment raises ``AssertionError`` rather
than silently shipping wrong data. Indel variants (CFTR ΔF508, HEXA
1278insTATC, BRCA1 185delAG, …) remain local to this module pending the
V8.1 SNPRecord schema extension to handle non-SNV variants. See
``CHANGELOG.md`` for the full reconciliation log.
"""


import csv
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING, Any

import pandas as pd

from core import snp_registry  # V8 cross-check; see audit_against_registry below
from core.carrier_variants import (  # also re-exported for callers
    _NOT_SCREENED_STATUSES,
    CARRIER_VARIANTS,
)

if TYPE_CHECKING:
    from risk.contracts import CarrierResult


def _dose(snps_df: pd.DataFrame, rsid: str, allele: str) -> int | None:
    """Copies of the pathogenic allele, or None when the locus was not typed."""
    return _dose_and_reason(snps_df, rsid, allele)[0]


def _display_genotype(snps_df, rsid):
    """Allele string for display, or None when there genuinely is not one.

    Display only -- the dose that decides carrier status comes from
    `_dose_and_reason`, which refuses indels outright. This read the raw
    column, so a sequenced homozygous-reference locus showed no genotype
    at all on a carrier screen, which reads as "not tested" beside a row
    that was in fact tested and negative.
    """
    from core.locus_resolution import allele_string
    return allele_string(snps_df, rsid)


#: Entries whose effect allele IS the GRCh38 reference base, each adjudicated
#: against a primary source. The guard tests forbid a reference-equal
#: pathogenic allele because a letter counter would score a hom-reference
#: genome as affected; these are safe only because `_dose_and_reason` counts
#: them through the orientation-aware accessor. An entry is added here with its
#: evidence or not at all.
ADJUDICATED_REFERENCE_RISK_ALLELES = {
    "rs642961": ("IRF6 MCS9.7 enhancer; A is the orofacial-cleft associated "
                 "allele (Rahimov 2008, Nat Genet 40:1341; NHGRI-EBI GWAS "
                 "Catalog) and the GRCh38 reference base; 1000 Genomes A "
                 "frequency 0.18"),
}

#: What a record says about a dose read from a genotyping array's I/D code.
ARRAY_INDEL_NOTE = ("Read from the chip's I/D code (I is the longer allele, D the shorter), not from sequence. A chip reads rare variants "
                    "poorly, so confirm by clinical sequencing before acting.")


def _array_indel_dose(snps_df: pd.DataFrame, rsid: str, code: str | None) -> int | None:
    """Copies of an indel's pathogenic allele from a genotyping array's I/D call, or None when it cannot be read that way.

    Only on an input the assay stamp says is a chip, only for an entry that declares its chip code, and only for a two-letter call made of I and D: a
    sequence callset never writes those letters, and a no-call ("--", "00", "NN") or a half call is not a dose."""
    if code not in ("I", "D"):
        return None
    from core.assay import ARRAY, assay_of
    if assay_of(snps_df) != ARRAY or rsid not in snps_df.index:
        return None
    row = snps_df.loc[rsid]
    if isinstance(row, pd.DataFrame):
        row = row.iloc[0]
    gt = str(row.get("genotype") or "").upper().replace(" ", "").replace("/", "").replace("|", "")
    if len(gt) != 2 or set(gt) - {"I", "D"}:
        return None
    return gt.count(code)


def _dose_and_reason(
    snps_df: pd.DataFrame, rsid: str, allele: str, array_indel_code: str | None = None
) -> tuple[int | None, str]:
    """Copies of the pathogenic allele, plus WHY when there is no answer.

    A missing dose is not one situation. The locus can be absent from the
    callset, or present but carrying an annotation that could not be
    reconciled with the plus strand, or present as an indel the back-fill
    never resolved. Those are different findings and only the first one is
    "not in the file"; reporting all three under one label is how an
    unassessable indel came to be described as not being on a chip, in a
    whole-genome run where there is no chip.

    Two paths, because two kinds of variant. A substitution is one letter and
    is counted inside a two-character genotype. An indel is not one letter and
    never will be -- F508del deletes three bases -- so the whole-genome
    back-fill records how many copies of the matched ALT the caller reported,
    and that count is used directly. Before this, every indel on the panel
    failed the `len(s) != 2` test and was reported "untested", which on a 30x
    whole genome silently dropped the commonest cystic fibrosis allele in the
    world.
    """
    # AN EFFECT ALLELE THAT IS THE REFERENCE BASE cannot be counted from an ALT
    # dosage (an ALT count of 0 would be read as "no copies" when it is two).
    # The orientation-aware accessor counts letters in an explicit genotype and
    # orients a reference block or a vouched region against the canonical base.
    if len(str(allele)) == 1 and str(allele).upper() != "UNRESOLVED":
        try:
            from core.rsid_coordinates import lookup as _lookup
            _c = _lookup(rsid)
            _ref = (getattr(_c, "ref", "") or "").upper() if _c else ""
        except (ImportError, OSError, UnicodeDecodeError, csv.Error):
            _ref = ""
        if len(_ref) == 1 and str(allele).upper() == _ref:
            from core.locus_resolution import allele_dose
            ad = allele_dose(snps_df, rsid, str(allele))
            if ad.callable:
                return ad.dose, "called"
            return None, ("not_in_callset" if rsid not in snps_df.index
                          else "no_genotype")
    if rsid not in snps_df.index:
        # NO ROW IS NOT NECESSARILY NO EVIDENCE. On a variant-only WGS VCF a
        # homozygous-reference locus has no row at all; a producer-vouched
        # callable-region mask is then the evidence, and `allele_dose` is the
        # only reader allowed to say so (it refuses indels, out-of-region
        # loci and unknown builds, all of which stay "not_in_callset").
        if str(allele).upper() != "UNRESOLVED" and len(str(allele)) == 1:
            from core.locus_resolution import allele_dose
            ad = allele_dose(snps_df, rsid, str(allele))
            if ad.callable:
                return ad.dose, "called"
        elif str(allele).upper() != "UNRESOLVED":
            # AN INDEL ENTRY (INS / DEL / INDEL sentinel). A reference block
            # never excludes an indel, and a mask excludes one only when its
            # producer explicitly vouches for indels
            # (`--callable-regions-vouch-indels`); `resolve_locus` enforces
            # both and reports dosage 0 only in that case.
            from core.locus_resolution import MASK_CONFIDENT_HOM_REF, resolve_locus
            obs = resolve_locus(snps_df, rsid)
            if obs.state == MASK_CONFIDENT_HOM_REF and obs.dosage == 0:
                return 0, "called"
            # The callset's own evidence (a covering reference block at
            # adequate depth from a local-assembly caller excludes a short
            # indel) is the primary source on a gVCF; see core.evidence.
            from core.evidence import indel_dose_from_evidence
            d = indel_dose_from_evidence(rsid)
            if d is not None:
                return d, "called"
        return None, "not_in_callset"
    if str(allele).upper() == "UNRESOLVED":
        # The recorded allele could not be reconciled with the plus strand of
        # the assembly, so this locus is NOT SCREENED. Returning 0 would assert
        # a negative result nobody measured; None reports the gap honestly.
        return None, "allele_unresolved"
    row = snps_df.loc[rsid]

    # Explicit ALT count from the coordinate back-fill, set only where the
    # variant's normalized allele key matched -- so it cannot be some other
    # variant that happens to sit at the same position.
    dose = row.get("alt_dosage") if hasattr(row, "get") else None
    if dose is not None and str(dose) not in ("", "nan", "None"):
        try:
            d = int(float(dose))
        except (TypeError, ValueError):
            d = None
        if d is not None and 0 <= d <= 2:
            return d, "called"

    # No explicit dosage. The remaining path counts a letter inside a
    # two-character genotype, which is only meaningful for a substitution.
    # An indel's allele is a sentinel, not a base, and `"CC".count("INDEL")`
    # is 0 -- so falling through here would report an unmeasured indel as
    # screened negative, which is the same false negative the plus-strand
    # audit above exists to prevent. For an indel, the dosage back-fill is
    # the only evidence there is; without it the locus is not assessable.
    if len(str(allele)) != 1:
        # A GENOTYPING ARRAY'S OWN CALL (lane B, phase 3; the project's ruling): a chip writes an indel as "I" and "D", which is the allele string there. It is read for
        # the seven panel indels that declare their chip code, labeled an array indel call, and never on a sequence callset.
        _d = _array_indel_dose(snps_df, rsid, array_indel_code)
        if _d is not None:
            return _d, "array_indel_call"
        return None, "indel_not_assessable"

    gt = row.get("genotype")
    if gt is None:
        return None, "no_genotype"
    # "called" WAS THE WORST PART. The denylist admitted NN, 00, II, DD,
    # ??, NA and AN, so a no-call was returned with the state string
    # "called" beside a dose -- 0 for most of them, 1 for NA and AN. A
    # consumer reading the state had no way to tell.
    from core.allele_calls import dose as _canonical_dose
    d = _canonical_dose(gt, allele)
    if d is None:
        return None, "no_genotype"
    return d, "called"


# The curated rows live in `core.carrier_variants` (core may read them; core may not import risk).


def _canonical_targets_by_rsid() -> dict[str, tuple]:
    """rsID -> (chrom, pos, ref, alt) for every panel target.

    CFTR targets carry their canonical key on the entry itself; everything else
    comes from data/carrier_coordinates.tsv. Used only to ask the evidence
    layer about a locus -- it does not decide any verdict.
    """
    out: dict[str, tuple] = {}
    try:
        from core.genome_input import _carrier_position_map
        for (chrom, pos), rec in _carrier_position_map().items():
            rsid = getattr(rec, "rsid", "")
            r = (getattr(rec, "ref", "") or "").upper()
            a = (getattr(rec, "alt", "") or "").upper()
            if rsid and r not in ("", "-") and a not in ("", "-"):
                out[rsid] = (str(chrom), int(pos), r, a)
    except (ImportError, KeyError, TypeError, ValueError, csv.Error):
        pass
    for e in CARRIER_VARIANTS:
        ck = e.get("canonical_key")
        if ck and len(ck) == 5:
            out[e["rsid"]] = (str(ck[1]), int(ck[2]), ck[3], ck[4])
    # G3 H-23 (2026-12-03): a target with no coordinate above (HFE, F5, F2, HBB, ... 18 of 51) printed "Sequence evidence not assessed" beside a called genotype. Ask the evidence layer about it at the
    # dbSNP GRCh38 placement (data/rsid_grch38_coordinates.tsv, REF-verified against the assembly), with the target's own pathogenic allele as the ALT. Used ONLY to look up evidence; no verdict reads it.
    for e in CARRIER_VARIANTS:
        if e["rsid"] in out:
            continue
        hit = _verified_grch38().get(e["rsid"])
        alt = str(e.get("pathogenic_allele") or "").upper()
        if hit and len(hit[2]) == 1 and len(alt) == 1 and alt in hit[3]:
            out[e["rsid"]] = (hit[0], hit[1], hit[2], alt)
    return out


_READ_STATE_WORDS = {"screened_negative": "no alternate allele in the reads", "alternate_observed": "alternate allele seen in the reads",
                     "not_assessable": "not assessable from the reads", "not_covered": "no usable reads",
                     "estimated": "estimated from the reads placed in the gene"}


def attach_read_basis(carrier_result: Any, callability: dict) -> int:
    """Put what the reads say about a target onto that target's own row (G3 H-24 / L9, 2026-12-03).

    The page used to print the callset's call in the row and the reads' statement in a separate block, two voices about one position. Each row now carries `read_basis`
    ("Reads: alternate allele seen in the reads: 24 of 51 usable reads carry the alternate allele G"), so one row states one call and the basis for it. Returns the rows annotated."""
    positions = (callability or {}).get("positions") or {}
    n = 0
    for rows in carrier_result.values():
        if not isinstance(rows, list):
            continue
        for rec in rows:
            d = positions.get(rec.get("rsid")) if isinstance(rec, dict) else None
            if d:
                rec["read_basis"] = f"Reads: {_READ_STATE_WORDS.get(d.get('state'), str(d.get('state')))}" + (f": {d['reason']}" if d.get("reason") else "")
                n += 1
    return n


@lru_cache(maxsize=1)
def _verified_grch38() -> dict[str, tuple[str, int, str, tuple[str, ...]]]:
    """rsID -> (chrom, GRCh38 position, REF, ALT alleles) from the dbSNP-derived table, for single-base sites only."""
    path = Path(__file__).resolve().parents[1] / "data" / "rsid_grch38_coordinates.tsv"
    out: dict[str, tuple[str, int, str, tuple[str, ...]]] = {}
    try:
        with open(path, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                ref, alts = (r.get("ref") or "").upper(), tuple(a.upper() for a in (r.get("alt") or "").split(",") if a)
                if r.get("validation_status") == "validated" and r.get("pos_grch38", "").isdigit() and len(ref) == 1:
                    out[r["rsid"]] = (str(r["chrom"]), int(r["pos_grch38"]), ref, alts)
    except (OSError, csv.Error, KeyError):
        return {}
    return out


def analyze_carriers(snps_df: pd.DataFrame, evidence_reader=None) -> "CarrierResult":
    """Returns a dict of carrier-status findings, organized by category.

    ``evidence_reader`` is optional. When supplied, each record additionally
    carries the sequence evidence behind it -- depth, allele depths, allele
    fraction, genotype quality, FILTER, reference-block MinDP, the caller, and
    the resulting evidence state. The buckets are still decided by ``_dose``;
    the evidence is exposed alongside, not substituted for it. Two separate
    statements: what the callset genotyped, and what the callset can support.
    """
    affected: list[dict] = []
    carriers: list[dict] = []
    not_carriers: list[dict] = []
    untested: list[dict] = []

    unresolved: list[dict] = []
    untestable: list[dict] = []

    excluded: list[dict] = []
    for entry in CARRIER_VARIANTS:
        rsid = entry["rsid"]
        if entry.get("panel_status") in _NOT_SCREENED_STATUSES:
            # Not part of the screen by decision -- a redundant representation
            # of another entry, or a row whose identity was withdrawn -- so it
            # is reported as EXCLUDED with its reason, never as "untested":
            # that would imply a screen was attempted and failed.
            excluded.append({**entry, "dosage": None, "carrier_state": "excluded",
                             "reason": entry.get("retired_reason")
                             or entry.get("panel_status")})
            continue
        dose, reason = _dose_and_reason(snps_df, rsid, entry["pathogenic_allele"], entry.get("array_indel_code"))
        record = {
            **entry,
            "dosage": dose,
            "reason": reason,
            **({"call_basis": "array_indel_call", "call_basis_note": ARRAY_INDEL_NOTE} if reason == "array_indel_call" else {}),
            # `str(None).upper()` is the literal "NONE", which reads as a
            # genotype and passes naive sentinel filters. An indel or
            # block-derived row legitimately has no allele string, and the
            # dosage beside it is already correct -- so printing "NONE" made
            # one genome show two different answers on the same row.
            "genotype": _display_genotype(snps_df, rsid),
        }
        if dose == 2:
            record["carrier_state"] = "positive_homozygous"
            affected.append(record)
        elif dose == 1:
            record["carrier_state"] = "positive_heterozygous"
            carriers.append(record)
        elif dose == 0:
            record["carrier_state"] = "negative"
            not_carriers.append(record)
        elif reason == "not_in_callset":
            record["carrier_state"] = "untestable"
            untestable.append(record)
        else:
            record["carrier_state"] = "unresolved"
            unresolved.append(record)
        if dose is None:
            untested.append(record)

    # ── clinical-state resolution, authoritative over the dose buckets ──
    #
    # The buckets above answer "how many copies?". They are kept because
    # callers read them, and they are no longer the clinical answer. `dose ==
    # 1 -> carrier` is wrong for a susceptibility allele, an X-linked
    # hemizygote, a codominant intermediate and a modifier-dependent allele,
    # and it cannot see a compound genotype at all.
    _resolve_clinical_layer(affected + carriers + not_carriers + unresolved
                            + untestable)
    compound_states = _resolve_compound_layer(affected + carriers)

    if evidence_reader is not None:
        _attach_evidence(affected + carriers + not_carriers + unresolved
                         + untestable, evidence_reader)

    # THE ASSAY TRAVELS WITH THE RESULT. Downstream consumers -- carrier
    # reports, the reproductive summary -- describe what could not be
    # screened, and they only have this dict, not the frame. Without the
    # assay here they defaulted to chip wording and told a sequencing user
    # that loci "could not be tested on this chip", naming an assay that
    # person did not run. `assay_of` degrades to UNKNOWN, whose vocabulary
    # is neutral, so an unstamped frame says "input data" rather than
    # guessing.
    try:
        from core.assay import assay_of as _assay_of
        _assay = _assay_of(snps_df)
    except ImportError:
        _assay = "unknown"
    result = {
        "assay": _assay,
        "affected": affected,             # homozygous for pathogenic allele
        "carriers": carriers,             # heterozygous
        "not_carriers": not_carriers,     # homozygous reference -- a real negative
        # `untested` is the union of the two no-verdict states below and is
        # kept because callers already read it. Prefer the split: only
        # `untestable` means the locus is absent from the input, and only
        # `not_carriers` may be described as screened negative.
        "untested": untested,
        "unresolved": unresolved,         # locus reached, no verdict possible
        "untestable": untestable,         # locus absent from the input
        "excluded": excluded,             # kept for audit, not screened, with reason
        "n_excluded": len(excluded),
        # Loci that produced an actual result. The denominator for any claim
        # about how much of the panel was screened.
        "tested": affected + carriers + not_carriers,
        "n_affected": len(affected),
        "n_carriers": len(carriers),
        "n_not_carriers": len(not_carriers),
        "n_untested": len(untested),
        "n_unresolved": len(unresolved),
        "n_untestable": len(untestable),
        "n_tested": len(affected) + len(carriers) + len(not_carriers),
        "n_panel": len(CARRIER_VARIANTS) - len(excluded),
        # Gene-level compound genotypes, resolved above the per-variant layer.
        # Two heterozygous hits that together make one affected condition are
        # ONE pathway; the contributing records carry `superseded_by` so they
        # cannot each be valued.
        "compound_states": compound_states,
        "n_compound_states": len(compound_states),
    }
    # A POSITIVE FOR A RARE VARIANT ON A CHIP IS MOSTLY WRONG, as one study measured it (`risk/array_ppv.py`): a research value is attached to each positive of an
    # array input, labeled research and never read by a total, a ranking or a dollar figure. Nothing else about the result changes, and any other input is untouched.
    from risk.array_ppv import annotate_positives
    return annotate_positives(result)




def _resolve_clinical_layer(records: list[dict]) -> None:
    """Attach the declared clinical state, actionability, owner and fit.

    Writes onto each record in place. Every field is sourced from a
    declaration in `risk/carrier_clinical.py`; nothing is inferred from the
    record's bucket, its display text, or which table it came from.

    A dual-role variant contributes several entries to `clinical_contexts`
    (GBA N370S is a Gaucher carrier finding and a Parkinson's susceptibility
    finding), while the record's own top-level state describes its PRIMARY
    context so existing single-value readers stay correct.
    """
    from risk import carrier_clinical as cc

    for rec in records:
        try:
            ctxs = cc.contexts_for_row(rec)
        except KeyError as exc:
            # A row with no declaration keeps the legacy dose bucket and says
            # so, loudly. `test_no_declared_row_uses_the_legacy_fallback`
            # asserts this branch is unreachable for the current panel.
            rec["clinical_state_basis"] = "legacy_dose_bucket"
            rec["clinical_state_unavailable"] = str(exc)
            continue

        obs = cc.observation_from_record(rec)
        resolved = [cc.resolve(c, obs) for c in ctxs]
        rec["clinical_contexts"] = [{
            "context_id": r.context_id,
            "canonical_variant_id": r.canonical_id,
            "disease": r.disease,
            "clinical_state": r.clinical_state.value,
            "actionability": r.assessment.actionability.value,
            "actionability_basis": r.assessment.basis,
            "actionability_source": r.assessment.source,
            "trigger": r.assessment.trigger,
            "pathway_owner": r.owner.value,
            "parameter_fit": r.parameter_fit.value,
            "identity_status": r.identity_status,
            "canonical_benefit_id": cc.canonical_benefit_id(r),
            "unmet_requirements": list(r.unmet_requirements),
            "clinically_actionable": r.clinically_actionable,
        } for r in resolved]

        primary = resolved[0]
        rec["clinical_state_basis"] = "declared"
        rec["clinical_state"] = primary.clinical_state.value
        rec["canonical_variant_id"] = primary.canonical_id
        rec["clinical_context_id"] = primary.context_id
        rec["identity_status"] = primary.identity_status
        rec["pathway_owner"] = primary.owner.value
        rec["parameter_fit"] = primary.parameter_fit.value
        rec["actionability"] = primary.assessment.actionability.value
        rec["canonical_benefit_id"] = cc.canonical_benefit_id(primary)
        rec["unmet_requirements"] = list(primary.unmet_requirements)


def _resolve_compound_layer(records: list[dict]) -> list[dict]:
    """Resolve gene-level compound genotypes and mark what they supersede."""
    from risk import carrier_clinical as cc

    findings, owners = [], {}
    for rec in records:
        if rec.get("clinical_state_basis") != "declared":
            continue
        obs = cc.observation_from_record(rec)
        for ctx in cc.contexts_for_row(rec):
            f = cc.resolve(ctx, obs)
            findings.append(f)
            owners[f.context_id] = rec

    marked, compounds = cc.resolve_sample(findings)
    superseded = {f.context_id: f.superseded_by for f in marked
                  if f.superseded_by}
    for ctx_id, label in superseded.items():
        rec = owners.get(ctx_id)
        if rec is None:
            continue
        rec["superseded_by"] = label
        for entry in rec.get("clinical_contexts", []):
            if entry["context_id"] == ctx_id:
                entry["superseded_by"] = label

    return [{
        "gene": c.gene, "label": c.label,
        "clinical_state": c.clinical_state.value,
        "contributing_context_ids": list(c.contributing_context_ids),
        "canonical_variant_ids": list(c.canonical_ids),
        "total_pathogenic_alleles": c.total_pathogenic_alleles,
        "phase_known": c.phase_known, "phase": c.phase.value, "basis": c.basis,
        # SORTED AT THE JOIN, not only at the source. `canonical_ids` is
        # built sorted in `risk/carrier_clinical.py`, so the two agree
        # today -- but the id is a dedup key and nothing enforced that
        # ordering here. A producer that supplied the same two alleles in
        # the other order would mint a second id for one compound
        # heterozygote and book it twice.
        "canonical_benefit_id": f"benefit:compound:{c.gene}:"
                                + "+".join(sorted(c.canonical_ids)),
    } for c in compounds]

#: carrier-panel genes beside a near-identical pseudogene, where a callset reference block is not a negative (RC7 D-A-310)
PARALOG_READ_GENES = {
    g: ("GBA1 sits beside its pseudogene GBAP1: a reference block in the callset does not exclude a gene-conversion allele such as L444P. "
        "The GBA1/GBAP1 paralog reader in the hard-to-sequence genes section reads this position from both copies; its result is the one that counts.")
    for g in ("GBA", "GBA1")}


def _attach_evidence(records: list[dict], reader) -> None:
    """Attach sequence evidence to each carrier record, in place.

    Deliberately does not alter `carrier_state` or which bucket a record is
    in. Reconciling the two -- a `_dose` verdict and an evidence state that
    disagree -- is a separate change with its own predictions, and folding it
    in here would make an evidence-plumbing commit reinterpret findings.
    """
    coords = _canonical_targets_by_rsid()
    from core import position_resolver as _pr
    build = getattr(reader, "assembly", "grch38")       # a reader that states no assembly (a test stand-in) is a GRCh38 one; the production reader always states it, and an unreadable one is refused below
    for rec in records:
        t = coords.get(rec.get("rsid"))
        if t is None:
            rec["evidence_state"] = None
            rec["evidence_reason"] = "no canonical coordinate registered for this target"
            continue
        # E-860: the registry's coordinate is GRCh38; the evidence layer is asked at the position (and alleles) of the callset's own build, and nothing at all where there is none
        loc = _pr.resolve(str(rec.get("rsid")), build, t)
        if loc is None:
            rec["evidence_state"] = None
            rec["evidence_reason"] = f"no position for this target on the callset's build ({build or 'unknown'}): the evidence layer was not asked"
            continue
        target_is_ref37 = loc.build == "grch37" and not loc.strand_flipped and str(loc.ref).upper() == str(t[3]).upper()
        try:
            # E-868: where the GRCh37 reference base IS the target allele (Factor V Leiden: hg19 carries the Leiden base), a hom-reference block means two copies of the target, not none. The reader is asked about the OTHER base (the GRCh38 reference letter)
            ev = reader.at(loc.chrom, loc.pos, loc.ref, str(t[2]).upper()) if target_is_ref37 else reader.at(*loc.as_tuple())
        except Exception as e:
            rec["evidence_state"] = None
            rec["evidence_reason"] = f"evidence lookup failed: {e}"
            continue
        rec["evidence"] = ev.as_dict()
        rec["evidence_state"] = ev.state.value
        rec["evidence_reason"] = ev.reason
        rec["evidence_supports_negative"] = ev.state.is_negative_claim
        if target_is_ref37:
            _copies = 2 if (ev.evidence_source == "reference_block" and ev.state.is_negative_claim) else (2 - int(ev.alt_dosage) if ev.state.value == "positive" and ev.alt_dosage in (1, 2) else None)
            if _copies is not None:
                rec["evidence_state"] = "positive" if _copies else "negative_with_adequate_evidence"
                rec["evidence_supports_negative"] = not _copies
                rec["evidence_reason"] = (f"on GRCh37 the reference base {loc.ref} is the target allele: {_copies} copies of the target allele (the callset's {ev.evidence_source.replace('_', ' ')} says "
                                          f"{ev.alt_dosage if ev.alt_dosage is not None else 0} of the other base {str(t[2]).upper()}); {ev.reason}")
            else:
                rec["evidence_state"] = None                       # the other base could not be read as present or absent: the target's own state is not stated from it
                rec["evidence_reason"] = f"the GRCh37 reference base is the target allele and the evidence for the other base is inconclusive ({ev.reason})"
                rec["evidence_supports_negative"] = False
        if str(rec.get("gene") or "").upper() in PARALOG_READ_GENES and ev.state.is_negative_claim:
            # RC7 D-A-310: GBA1 sits beside its pseudogene GBAP1, and a callset reference block there can rest on reads placed on the wrong copy,
            # so it never excludes a conversion allele such as L444P. The GBA1/GBAP1 reader is the one state for these targets.
            rec["evidence_state"] = "unsupported_by_short_read"
            rec["evidence_reason"] = PARALOG_READ_GENES[str(rec.get("gene")).upper()]
            rec["evidence_supports_negative"] = False
        rec["depth"] = ev.depth
        rec["allele_fraction"] = ev.allele_fraction
        rec["genotype_quality"] = ev.genotype_quality
        rec["min_block_depth"] = ev.min_block_depth
        rec["caller"] = ev.caller
        rec["caller_local_assembly"] = ev.capability.local_assembly
        rec["variant_class"] = ev.variant_class


# ── canonical economic routing key ───────────────────────────────────────────
#
# WHY THIS IS DECLARED HERE RATHER THAN DERIVED. Carrier economics reached its
# cost-of-illness anchor by substring-scanning the finding's human-readable
# DISPLAY STRING (`econ.health_economics.coi_key_for_finding` against
# `_COI_ROUTES`). That is how "Cystic Fibrosis carrier -- reproductive
# planning" -- a record its own extractor had deliberately refused to price --
# came back valued at roughly $3,900, because the label contains the words
# "cystic fibrosis".
#
# A display string is not an identifier. Renaming a label for clarity must not
# silently move money, so the routing key is declared next to the clinical
# definition and read directly.
#
# The vocabulary is CLOSED: every value must be a key of
# `econ.engine.COI_KEY_TO_PARAM` (13 keys) or None. `None` is a positive
# statement -- "no defensible economic anchor exists for this condition" -- and
# is NOT equivalent to a zero estimate. A consumer that cannot find an anchor
# must report the pathway unmodeled with that reason, never $0.
#
# `candidate_coi_key` records, for review, where an anchor in the existing
# vocabulary would plausibly apply. It is deliberately INERT: activating any of
# them adds a new economic pathway, which is a modeling decision with its own
# evidence burden and does not belong in a consolidation pass.
#
# Disease strings below are reproduced byte-for-byte; they are load-bearing in
# eight places, including `pool_hint` strings that must not change.

CARRIER_COI_KEY: dict[str, str | None] = {
    # ── the six that are priced today; these reproduce current routing ──
    "Hereditary Hemochromatosis (HH, type 1)": "IronOverload",
    "Celiac Disease Susceptibility": "Celiac",
    "Broad Autoimmunity Susceptibility (T1D, RA, lupus, Graves')": "Autoimmune",
    # CHEK2 spans four organ sites, so the generic pathogenic anchor is what
    # the current routing resolves to. Recorded as-is rather than narrowed to
    # BreastOvarian, which would change the value.
    "Hereditary Breast/Colon/Prostate/Kidney Cancer Susceptibility": "Pathogenic",
    # RETIRED AS AN ANCHOR. Previously routed to `CAD` -> `coi_mace`, which
    # prices ARTERIAL MI/stroke at $85,000. Venous thromboembolism is a
    # different disease: event costs are roughly $12-15k (Grosse 2016,
    # PMID:26654719), and no VTE cost or utility parameter exists anywhere in
    # `econ/params.py` -- so there is nothing correct to re-anchor to.
    #
    # The decisive objection is not the cost mismatch but the intervention.
    # EGAPP (2011, PMID:21150787) recommends AGAINST testing asymptomatic
    # relatives for the purpose of primary prophylaxis, on the grounds that
    # potential benefits are unlikely to exceed potential harms. GeneReviews
    # NBK1368 gives the arithmetic: 1-3% per year major bleeding on warfarin
    # against under 1% per year thrombosis in the lowest-risk heterozygote,
    # whose absolute risk is about 0.5%/yr.
    #
    # So the model was booking the BENEFIT arm of an intervention that
    # guidelines reject precisely because its HARM arm dominates -- and it
    # carried no bleeding term at all. Removing $2,550 per carrier is the
    # correct direction: a false positive, not a conservative haircut.
    "Venous Thromboembolism (VTE) Susceptibility": None,
    # Cystic fibrosis is priced from the curated CF table, not the COI
    # registry, so it declares no registry key.
    "Cystic Fibrosis": None,

    # ── the thirty-six with no economic anchor ──
    # Each is UNSUPPORTED, explicitly. None is a decision, not a gap.
    "Abacavir Hypersensitivity": None,
    "Alpha-1 Antitrypsin Deficiency": None,
    "Alpha-1 Antitrypsin Deficiency (mild)": None,
    "Ankylosing Spondylitis / Acute Anterior Uveitis": None,
    "Atopic Dermatitis / Ichthyosis Vulgaris (filaggrin deficiency)": None,
    "Beta-thalassemia": None,
    "Biotinidase Deficiency": None,
    "Canavan Disease": None,
    "Celiac Disease Susceptibility (second-most-common allele)": None,
    "Classical Galactosemia": None,
    "Cystic Fibrosis (modifier-dependent)": None,
    "Familial Hypercholesterolemia (Defective ApoB)": None,
    "Familial Mediterranean Fever": None,
    "G6PD Deficiency": None,
    "Gaucher Disease Type 1 / Parkinson's Risk": None,
    "Gaucher Disease Type 2/3 / Parkinson's": None,
    "HbC / HbSC Disease": None,
    "Hereditary Breast/Ovarian Cancer": None,
    "Hereditary Breast/Ovarian/Prostate Cancer": None,
    "Hereditary Fructose Intolerance": None,
    "Hereditary Hemochromatosis (mild variant)": None,
    "Hereditary Spherocytosis": None,
    "Late-Onset Alzheimer's Disease (susceptibility)": None,
    "Lynch Syndrome (HNPCC)": None,
    "MCAD Deficiency": None,
    "Maple Syrup Urine Disease": None,
    "Niemann-Pick Disease Type A/B": None,
    "Nonsyndromic Cleft Lip / Palate": None,
    "Phenylketonuria": None,
    "Phenylketonuria (classical)": None,
    "Sickle Cell Disease": None,
    "Tay-Sachs Disease": None,
    "Wilson Disease": None,
    "Wilson Disease (variable)": None,
}

# Inert. Where an anchor in the existing closed vocabulary would plausibly
# apply, recorded for review rather than activated. Each would create economic
# value that does not exist today, so each needs its own evidence review --
# including whether a heterozygous carrier of a dominant condition is the
# at-risk state (BRCA1/2, MLH1, TREM2) or merely a carrier (recessive rows).
CARRIER_COI_CANDIDATES: dict[str, str] = {
    "Hereditary Breast/Ovarian Cancer": "BreastOvarian",
    # REMOVED with the mislabelled rs80357906 185delAG row that was its only
    # emitter. It mapped to the SAME "BreastOvarian" anchor as "Hereditary
    # Breast/Ovarian Cancer", so activating this table would have priced one
    # genotype twice -- two names differing by the word "Syndrome".
    "Hereditary Breast/Ovarian/Prostate Cancer": "BreastOvarian",
    "Lynch Syndrome (HNPCC)": "Colorectal",
    "Gaucher Disease Type 1 / Parkinson's Risk": "Parkinsons",
    "Gaucher Disease Type 2/3 / Parkinson's": "Parkinsons",
    "Late-Onset Alzheimer's Disease (susceptibility)": "Alzheimer",
    "Celiac Disease Susceptibility (second-most-common allele)": "Celiac",
    "Hereditary Hemochromatosis (mild variant)": "IronOverload",
    # REMOVED with the duplicate HFE H63D row that was its only emitter. It
    # mapped to the same "IronOverload" anchor as the surviving "(mild
    # variant)" spelling, so it was the same one-genotype-two-prices vector.
    "Familial Hypercholesterolemia (Defective ApoB)": "CAD",
}


def coi_key_for_disease(disease: str) -> str | None:
    """The declared economic anchor for a carrier condition, or None.

    Raises on an unregistered disease rather than returning None, because
    silently returning None for an unknown string is indistinguishable from a
    deliberate "no anchor" and would let a new carrier row slip in unpriced
    and unnoticed.
    """
    d = str(disease or "")
    if d not in CARRIER_COI_KEY:
        raise KeyError(
            f"carrier disease {d!r} has no declared coi_key. Add it to "
            f"CARRIER_COI_KEY with an anchor from econ.engine.COI_KEY_TO_PARAM "
            f"or an explicit None meaning no defensible anchor.")
    return CARRIER_COI_KEY[d]


# ── V8: cross-check against the unified SNP registry ───────────────────────

_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def audit_against_registry() -> dict[str, list[str]]:
    """Verify that every rsID in ``CARRIER_VARIANTS`` that is also present in
    ``snp_registry.SNPS`` agrees on (a) the gene symbol and (b) the
    pathogenic allele being either the registry's ``derived`` allele or its
    reverse-strand complement.

    The strand-flipped case is *expected*, not a bug: dbSNP reports alleles
    in the assembly's + strand orientation, while consumer chips for many
    classic carrier variants (SERPINA1 PiZ, PAH R408W, APOB R3500Q, HBB
    HbS) historically report on the gene's coding strand for human
    interpretability. The registry's invariant is "+ strand"; carrier.py
    keeps the gene-coding-strand label that clinicians recognize.

    Returns a dict with:
      * ``agreed``         — rsIDs reconciled with no strand flip
      * ``strand_flipped`` — rsIDs reconciled where local-risk == complement(registry-derived)
      * ``disagreed``      — real biology disagreements (not strand)
      * ``registry_missing`` — indels + unmigrated SNVs

    Run on module import; raises ``AssertionError`` only on real biology
    disagreements — strand flips are documented in CHANGELOG.md and allowed.
    """
    agreed: list[str] = []
    strand_flipped: list[str] = []
    disagreed: list[str] = []
    registry_missing: list[str] = []

    for entry in CARRIER_VARIANTS:
        rec = snp_registry.get(entry["rsid"])
        if rec is None:
            registry_missing.append(entry["rsid"])
            continue

        # Gene-symbol cross-check (HFE / HLA-DQA1 etc. — strict, raise on mismatch)
        local_gene = entry["gene"].upper().strip()
        reg_gene = rec.gene.upper().strip()
        # Tolerate "HLA-B*27 region" vs "HLA-B" etc. (qualifiers added in
        # carrier.py panel labels). Real conflicts are bare-symbol drift.
        if (local_gene != reg_gene
                and local_gene.split("*")[0].split(" ")[0]
                != reg_gene.split("*")[0]):
                disagreed.append(
                    f"{entry['rsid']}: gene local={entry['gene']!r} "
                    f"registry={rec.gene!r}"
                )
                continue

        # Pathogenic-allele cross-check
        local_risk = entry["pathogenic_allele"]
        if local_risk in {"DEL", "INS"}:
            # Indel — registry SNV-only schema doesn't represent it; skip.
            continue
        if local_risk == rec.derived:
            agreed.append(entry["rsid"])
        elif local_risk == _COMPLEMENT.get(rec.derived):
            strand_flipped.append(entry["rsid"])
        else:
            disagreed.append(
                f"{entry['rsid']}: risk allele local={local_risk!r} "
                f"registry-derived={rec.derived!r}"
            )

    return {
        "agreed": agreed,
        "strand_flipped": strand_flipped,
        "disagreed": disagreed,
        "registry_missing": registry_missing,
    }


# Run the audit at module import — fail fast on REAL biology disagreement.
# Strand flips are expected for classical carrier variants and tolerated.
_AUDIT = audit_against_registry()
assert not _AUDIT["disagreed"], (
    "carrier.py disagrees with snp_registry on biology (not strand) for:\n  - "
    + "\n  - ".join(_AUDIT["disagreed"])
    + "\nResolve in CHANGELOG.md before continuing."
)
