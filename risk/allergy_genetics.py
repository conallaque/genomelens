# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Allergies and hypersensitivity genetics: a deterministic reading of a genome against an evidence registry.

WHAT THIS IS. A registry of gene-condition associations (data/allergy/registry.json), each tiered by the strength of its evidence, and an engine that
reads one genome against it and reports, per entry, one of four states:

    detected        the evidence the entry needs was read and the genotype it names is present
    not_detected    the loci the entry names were read with enough support to assert the reference allele at ALL of them (never "clear": the
                    entry lists what it did not test)
    unresolved      the file could not support a statement here: no record, no covering reference block, an indel inside a block, too few
                    exons covered, a partial read of a multi-locus entry
    not_assessable  this kind of file can never answer the question: a HLA allele from a VCF, a copy-number gain from a SNP/indel call set, a
                    condition for which no genetic test is supported

WHAT THIS IS NOT. A prediction of whether anyone is allergic. Genetic susceptibility is not a diagnosis; allergy is diagnosed by history, specific
IgE, skin-prick testing or a supervised challenge, and the absence of a known risk allele rules nothing out. No text produced here may say otherwise
(tests/unit/test_allergy_genetics.py enforces it on the registry and on the report).

EVIDENCE TIERS.
    1  clinically actionable: guideline-supported, with a stated intervention or follow-up (HLA-associated medication hypersensitivity)
    2  established susceptibility: replicated, small individual predictive value; reported as an association only
    3  research-grade: preliminary, conflicting or population-dependent; listed in a research appendix, never a conclusion
    4  unsupported: looked at and no reproducible evidence; never produces a finding (the report says it was looked at)

THE READING RULES, each of which exists because a neighboring module once got it wrong:
  * An allele is counted by `core.locus_resolution.allele_dose`, which orients it against the canonical GRCh38 reference base. A reference block
    is evidence of the reference base, so a locus whose effect allele IS the reference base reads dose 2 under a block. That is a real statement
    about the genome and it is why every curated effect allele is checked against the reference base when the registry is built.
  * Silence is not reference. A locus with no record and no covering block is `unresolved`; an indel inside a block is `unresolved`.
  * HLA alleles are never inferred from SNP genotypes here. `pgx/hla.py` reports tag-SNP signals with their own limits; this module accepts only a
    typing result with a stated method and resolution (`hla_typing`), and otherwise says the allele cannot be assessed from this file.
  * Copy number is accepted only from an input that names a validated method (`copy_number`). A SNP/indel VCF is not one.
"""
from __future__ import annotations

import csv
import hashlib
import json
import pathlib
import re
from dataclasses import dataclass, field
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parent.parent
REGISTRY_PATH = ROOT / "data" / "allergy" / "registry.json"

STATE_DETECTED = "detected"
STATE_NOT_DETECTED = "not_detected"
STATE_UNRESOLVED = "unresolved"
STATE_NOT_ASSESSABLE = "not_assessable"
STATES = (STATE_DETECTED, STATE_NOT_DETECTED, STATE_UNRESOLVED, STATE_NOT_ASSESSABLE)

KIND_SNV = "snv_alleles"          # one or more named variants read by position
KIND_GENE = "gene_screen"         # a gene read for pathogenic variants by the gene-detection engine
KIND_HLA = "hla_allele"           # a named HLA allele: needs an allele-resolution typing result
KIND_CNV = "copy_number"          # a copy-number state: needs a validated copy-number method
KIND_NONE = "not_testable"        # looked at; no supported genetic test
KINDS = (KIND_SNV, KIND_GENE, KIND_HLA, KIND_CNV, KIND_NONE)

CATEGORIES = {
    "food_allergy": "Food allergy",
    "respiratory_allergy": "Environmental and respiratory allergy",
    "atopic_disease": "Atopic and immune-associated conditions",
    "drug_hypersensitivity": "Medication hypersensitivity",
    "venom_insect": "Insect and venom allergy",
    "mast_cell": "Mast cell disorders",
    "monogenic_immune": "Inherited immune disorders with severe atopy",
}
CATEGORY_ORDER = tuple(CATEGORIES)

TIER_LABELS = {
    1: "Tier 1: clinically actionable",
    2: "Tier 2: established susceptibility association",
    3: "Tier 3: research-grade",
    4: "Tier 4: unsupported",
}

#: shown in every report, every time
MANDATORY_WARNINGS = (
    "Genetic data cannot establish whether someone currently has a food or environmental allergy.",
    "The absence of a known risk allele does not rule out allergy.",
    "Genetic susceptibility does not mean that an allergic reaction will occur.",
    "Medication decisions belong to the prescribing clinician, who may order a confirmatory test.",
    "Diagnosis rests on the allergy history and, as a clinician judges appropriate, specific IgE testing, skin-prick testing or a supervised challenge. "
    "Do not try an allergen or a medicine again at home.",
)

_CITE_FIELDS = ("id", "pmid", "doi", "guideline", "citation", "url", "retrieved", "verified", "how_verified")

_SNV_BASES = frozenset("ACGT")


# ── the registry ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def load_registry(path: pathlib.Path | str | None = None) -> dict:
    """The registry document, with its file checksum so a result names the exact evidence it was read against."""
    p = pathlib.Path(path) if path else REGISTRY_PATH
    raw = p.read_bytes()
    doc = json.loads(raw)
    doc["_sha256"] = hashlib.sha256(raw).hexdigest()
    doc["_path"] = str(p)
    return doc


_REASSURING = re.compile(
    r"\bnot allergic\b|\bno risk of\b|\bsafe to (?:eat|take|use|try)\b|\byou are (?:not|un)\w* (?:at risk|allergic)\b|\bwill not (?:react|develop)\b"
    r"|\bcleared? of\b|\ballergy[- ]free\b|\bno need to (?:avoid|worry|test)\b",
    re.IGNORECASE)
_UNSUPERVISED = re.compile(r"\b(?:try|trying|eat|eating|reintroduce|re-?introduce|rechallenge|re-?challenge|test at home)\b[^.]{0,60}\b(?:at home|yourself|on your own|unsupervised)\b",
                           re.IGNORECASE)

def unsupervised_advice(text: str):
    """The first piece of advice to try an exposure, challenge or rechallenge unsupervised, or None. A prohibition ("do not try ... at home") is the opposite
    of that advice and passes."""
    for m in _UNSUPERVISED.finditer(text or ""):
        before = (text or "")[max(0, m.start() - 24):m.start()].lower()
        if not re.search(r"\b(?:not|never|don't|dont|avoid|without)\b", before):
            return m
    return None


_TEXT_FIELDS = ("condition", "mechanism", "tier_rationale", "reproducibility", "clinical_validity", "clinical_actionability", "confirmatory_testing",
                "not_allergy_note")


def validate_registry(doc: dict) -> list[str]:
    """Every way a registry can mislead, as a list of problems (empty = valid). The shipped registry is held to this by a test."""
    problems: list[str] = []
    entries = doc.get("entries")
    if not isinstance(entries, list) or not entries:
        return ["registry has no entries"]
    seen: set[str] = set()
    for e in entries:
        eid = str(e.get("entry_id") or "")
        tag = eid or "<no entry_id>"
        if not re.fullmatch(r"[a-z0-9_]+", eid):
            problems.append(f"{tag}: entry_id must match [a-z0-9_]+")
        if eid in seen:
            problems.append(f"{tag}: duplicate entry_id")
        seen.add(eid)
        if e.get("category") not in CATEGORIES:
            problems.append(f"{tag}: category {e.get('category')!r} is not one of {sorted(CATEGORIES)}")
        tier = e.get("tier")
        if tier not in (1, 2, 3, 4):
            problems.append(f"{tag}: tier must be 1, 2, 3 or 4")
        kind = (e.get("assessment") or {}).get("kind")
        if kind not in KINDS:
            problems.append(f"{tag}: assessment.kind {kind!r} is not one of {KINDS}")
        for f in ("condition", "tier_rationale", "evidence_quality", "clinical_validity", "assay_requirements", "limitations", "sources"):
            if not e.get(f):
                problems.append(f"{tag}: {f} is required")
        sources = e.get("sources") or []
        ids = [s.get("id") for s in sources]
        if len(set(ids)) != len(ids) or not all(ids):
            problems.append(f"{tag}: source ids must be unique and present")
        for s in sources:
            url = str(s.get("url") or "")
            if not (s.get("pmid") or s.get("doi") or s.get("guideline") or url.startswith(("https://", "http://", "repo:"))):
                problems.append(f"{tag}: source {s.get('id')} has no PMID, DOI, guideline or database URL")
            if "/Users/" in json.dumps(s):
                problems.append(f"{tag}: source {s.get('id')} carries a local file path")
            if not s.get("retrieved"):
                problems.append(f"{tag}: source {s.get('id')} has no retrieval date")
        verified = [s for s in sources if s.get("verified")]
        if tier in (1, 2) and not verified:
            problems.append(f"{tag}: a tier {tier} entry needs at least one verified source")
        if tier == 1:
            if e.get("evidence_quality") not in ("guideline", "meta_analysis") and not _clingen_definitive(e):
                problems.append(f"{tag}: tier 1 needs guideline or meta-analysis evidence, or a ClinGen Definitive gene-disease curation, "
                                f"not {e.get('evidence_quality')!r}")
            if not e.get("clinical_actionability"):
                problems.append(f"{tag}: tier 1 needs a stated clinical_actionability")
        if tier == 4:
            if e.get("variants"):
                problems.append(f"{tag}: a tier 4 entry must not carry variants (it may never produce a finding)")
            if kind != KIND_NONE:
                problems.append(f"{tag}: a tier 4 entry must have assessment.kind {KIND_NONE}")
        if kind == KIND_NONE and tier not in (3, 4) and not (tier == 2 and (e.get("assessment") or {}).get("reason")):
            # a tier 2 association can be held unread only with the stated reason (its allele could not be verified from the primary source)
            problems.append(f"{tag}: only tier 3 or 4 entries can be not_testable (or tier 2 with assessment.reason)")
        for v in e.get("variants") or []:
            lab = v.get("label") or v.get("rsid") or "?"
            if v.get("assembly") != "GRCh38":
                problems.append(f"{tag}/{lab}: assembly must be GRCh38")
            if kind == KIND_SNV:
                if not v.get("rsid"):
                    problems.append(f"{tag}/{lab}: a position-read variant needs an rsID")
                if v.get("type", "snv") == "snv":
                    ea, rb = v.get("effect_allele"), v.get("reference_base_at_site")
                    if ea not in _SNV_BASES:
                        problems.append(f"{tag}/{lab}: effect_allele must be one of A, C, G, T")
                    if rb not in _SNV_BASES:
                        problems.append(f"{tag}/{lab}: reference_base_at_site must be checked and recorded")
                    if v.get("effect_allele_strand") != "plus":
                        problems.append(f"{tag}/{lab}: effect_allele_strand must be 'plus'")
                    if not v.get("effect_allele_quote"):
                        problems.append(f"{tag}/{lab}: effect_allele_quote (verbatim from the primary source) is required")
                else:
                    if not v.get("effect_allele_quote"):
                        problems.append(f"{tag}/{lab}: effect_allele_quote is required")
                    if not (v.get("vcf_pos") and v.get("vcf_ref") and v.get("vcf_alt") and v.get("chrom")):
                        problems.append(f"{tag}/{lab}: an indel needs chrom, vcf_pos, vcf_ref and vcf_alt (VCF-normalized, checked against GRCh38)")
        if kind == KIND_HLA:
            if not e.get("variants") or not all(v.get("hla_resolution_needed") for v in e["variants"]):
                problems.append(f"{tag}: a HLA entry needs variants with hla_resolution_needed")
            for v in e.get("variants") or []:
                if not re.fullmatch(r"(HLA-)?[A-Z0-9]+\*\d{2,3}(:\d{2,3}){0,3}", str(v.get("hla_allele") or v.get("label") or "")):
                    problems.append(f"{tag}: HLA variant {v.get('label')!r} needs a plain allele name in hla_allele (such as HLA-B*57:01)")
        if kind == KIND_GENE and not (e.get("assessment") or {}).get("condition_id"):
            problems.append(f"{tag}: a gene_screen entry needs assessment.condition_id")
        if kind == KIND_CNV and not (e.get("assessment") or {}).get("copy_number"):
            problems.append(f"{tag}: a copy_number entry needs assessment.copy_number")
        text = " ".join(str(e.get(f) or "") for f in _TEXT_FIELDS) + " " + " ".join(str(x) for x in e.get("limitations") or [])
        for finder, why in ((_REASSURING.search, "reassuring wording"), (unsupervised_advice, "advice to try an exposure unsupervised")):
            m = finder(text)
            if m:
                problems.append(f"{tag}: {why}: {m.group(0)!r}")
    problems += _cross_entry_problems(entries)
    return problems


def gencc_records(e: dict) -> list[dict]:
    """GenCC records of an entry, whether stored for one gene ({records: [...]}) or per gene ([{gene, records}, ...])."""
    g = e.get("gencc_clingen") or []
    return [r for blk in ([g] if isinstance(g, dict) else g) for r in (blk.get("records") or [])]


def _clingen_definitive(e: dict) -> bool:
    """A monogenic entry may sit at tier 1 on case-series evidence only when ClinGen itself curated the gene-disease pair as Definitive
    (rare diseases have no trials; the curation is the evidence synthesis). A GenCC record from another submitter does not count."""
    recs = gencc_records(e)
    return e.get("tier1_basis") == "clingen_definitive" and any(
        r.get("clingen") is True and str(r.get("classification")).lower() == "definitive" for r in recs)


def _cross_entry_problems(entries: list[dict]) -> list[str]:
    """Problems that only show across entries: the same annotation twice, opposite directions for one condition, conflict left unresolved at a high tier."""
    out: list[str] = []
    seen: dict[tuple, str] = {}
    by_site: dict[tuple, list[tuple[str, str]]] = {}
    for e in entries:
        eid = str(e.get("entry_id"))
        for v in e.get("variants") or []:
            rs, ea = v.get("rsid"), v.get("effect_allele")
            if not rs:
                continue
            key = (rs, ea, e.get("condition"), e.get("specific_allergen_or_drug"))
            if key in seen:
                out.append(f"{eid}: duplicate annotation of {rs} {ea} for {e.get('condition')} (also in {seen[key]})")
            seen[key] = eid
            by_site.setdefault((rs, e.get("condition"), e.get("specific_allergen_or_drug")), []).append((eid, str(ea)))
    # two alleles at one multi-allelic site inside ONE entry (F12 c.983C>A and C>G) are two variants, not a conflict; across entries they are
        if e.get("conflicting_evidence") and e.get("tier") in (1, 2) and not e.get("conflict_resolution"):
            out.append(f"{eid}: conflicting evidence at tier {e['tier']} needs a conflict_resolution, or the entry belongs at tier 3")
    for (rs, cond, drug), rows in by_site.items():
        if len({ea for _, ea in rows}) > 1 and len({eid for eid, _ in rows}) > 1:
            out.append(f"{rs}: two different effect alleles for one condition ({cond}): {sorted(rows)}; record the conflict explicitly instead")
    return out


def check_against_coordinates(doc: dict) -> list[str]:
    """Registry variants against the canonical GRCh38 coordinate registry: the recorded reference base must be the registry's, the effect allele must be
    one of the site's alleles, and the rsID must have a validated placement. Catches an allele-direction or strand slip at build time, where it is cheap.
    Two rules in this project's supplement catalog were allele-reversed for want of this check."""
    from core.rsid_coordinates import lookup
    problems: list[str] = []
    for e in doc.get("entries", []):
        if (e.get("assessment") or {}).get("kind") != KIND_SNV:
            continue
        for v in e.get("variants") or []:
            lab = f"{e.get('entry_id')}/{v.get('label') or v.get('rsid')}"
            c = lookup(v.get("rsid") or "")
            if c is None:
                problems.append(f"{lab}: no validated GRCh38 coordinate for {v.get('rsid')} (run python3 -m tools.build_rsid_coordinates --only-missing)")
                continue
            if v.get("type", "snv") != "snv":
                continue
            ref = (c.ref or "").upper()
            alts = {a.upper() for a in c.alt_alleles}
            if v.get("reference_base_at_site") != ref:
                problems.append(f"{lab}: recorded reference base {v.get('reference_base_at_site')!r} but the coordinate registry says {ref!r} at {c.chrom}:{c.pos}")
            if v.get("effect_allele") not in ({ref} | alts):
                problems.append(f"{lab}: effect allele {v.get('effect_allele')!r} is not one of the site's alleles ({ref}/{'/'.join(sorted(alts))})")
            if v.get("chrom") and str(v["chrom"]).replace("chr", "") != str(c.chrom).replace("chr", ""):
                problems.append(f"{lab}: chromosome {v['chrom']} differs from the registry's {c.chrom}")
            if v.get("pos") and int(v["pos"]) != int(c.pos):
                problems.append(f"{lab}: position {v['pos']} differs from the registry's {c.pos}")
    return problems


# ── reading one genome ───────────────────────────────────────────────────────────────────────────────────────────────────

@dataclass
class _Locus:
    rsid: str
    label: str
    effect_allele: str
    state: str                       # detected | not_detected | unresolved | not_assessable
    copies: int | None = None
    why: str = ""
    reference_base: str | None = None
    source: str | None = None
    orientation_verified: bool = False

    def as_dict(self) -> dict:
        return {"rsid": self.rsid, "label": self.label, "effect_allele": self.effect_allele, "state": self.state, "copies": self.copies,
                "why": self.why, "reference_base": self.reference_base, "evidence": self.source, "orientation_verified": self.orientation_verified}


def _vcf_records_at(vcf_path: str, targets: set[tuple[str, int]]) -> dict[tuple[str, int], tuple[str, list[str], str]]:
    """{(chrom, pos): (REF, ALTs, GT)} for the VCF records that START at one of `targets`. One linear pass, plain or gzip text."""
    import gzip
    out: dict[tuple[str, int], tuple[str, list[str], str]] = {}
    if not targets:
        return out
    opener = gzip.open if str(vcf_path).endswith((".gz", ".bgz")) else open
    with opener(vcf_path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 10)
            if len(f) < 10:
                continue
            try:
                key = (f[0].removeprefix("chr"), int(f[1]))
            except ValueError:
                continue
            if key in targets:
                fmt = f[8].split(":")
                sample = f[9].split("\t")[0].split(":")
                gt = sample[fmt.index("GT")] if "GT" in fmt and fmt.index("GT") < len(sample) else ""
                out[key] = (f[3].upper(), [a.upper() for a in f[4].split(",")], gt)
    return out


def _indel_from_vcf(v: dict, rec, rsid: str, label: str, ea: str, read_source=None, assess=None) -> _Locus:
    """An indel read from the VCF record at its VCF-normalized position. Only an explicit record answers: a reference block that merely covers
    the position asserts no variant was called and cannot exclude a deletion. With an alignment attached (G3 H-31, 2026-12-03) the reads can: the site is counted by the shared indel rule
    (`core.indel_reads`), and where they cannot settle it the locus stays unresolved, naming both reasons."""
    if rec is None:
        why = "no variant record starts at the indel's position (a reference block cannot exclude an indel)"
        if read_source is not None and v.get("vcf_pos"):
            from core.indel_reads import indel_copies_from_reads
            kw = {"assess": assess} if assess is not None else {}
            vcf_pos = int(v["vcf_pos"])
            if getattr(read_source, "build", "grch38") == "grch37":
                from core import grch37_positions as G37
                vcf_pos = G37.allergy_indel(str(v["chrom"]), vcf_pos, str(v["vcf_ref"]), str(v["vcf_alt"])) or 0     # the registry's GRCh38 position, moved to GRCh37 (0: it does not map, so nothing is asked)
            got, reason = (indel_copies_from_reads(read_source, str(v["chrom"]).removeprefix("chr"), vcf_pos, str(v["vcf_ref"]), str(v["vcf_alt"]), **kw) if vcf_pos
                           else (None, "the indel locus does not map to GRCh37 in one piece, so the reads are not asked"))
            if got is not None:
                src = f"reads ({got['alt_reads']} of {got['depth']} usable reads carry the event)"
                return _Locus(rsid, label, ea, STATE_DETECTED if got["copies"] else STATE_NOT_DETECTED, copies=got["copies"], source=src)
            why += f"; the reads were asked and {reason}"
        return _Locus(rsid, label, ea, STATE_UNRESOLVED, why=why)
    ref, alts, gt = rec
    if ref != str(v["vcf_ref"]).upper():
        return _Locus(rsid, label, ea, STATE_UNRESOLVED, why=f"the record's reference {ref!r} differs from the expected {v['vcf_ref']!r}: a build or representation mismatch")
    idx = [str(i + 1) for i, a in enumerate(alts) if a == str(v["vcf_alt"]).upper()]
    calls = [c for c in re.split(r"[/|]", gt) if c not in ("", ".")]
    if not calls:
        return _Locus(rsid, label, ea, STATE_UNRESOLVED, why="the record has no genotype call")
    copies = sum(1 for c in calls if c in idx)
    if copies:
        return _Locus(rsid, label, ea, STATE_DETECTED, copies=copies, source="variant record")
    if all(c == "0" for c in calls):
        return _Locus(rsid, label, ea, STATE_NOT_DETECTED, copies=0, source="variant record (homozygous reference)")
    return _Locus(rsid, label, ea, STATE_UNRESOLVED, why="a different allele is called at this position")


def _read_snv(snps_df, v: dict, sex: str, region_mask, vcf_records=None, read_source=None) -> _Locus:
    from core import assay as _assay
    from core.locus_resolution import allele_dose, resolve_locus
    rsid, ea = v["rsid"], str(v.get("effect_allele") or "").upper()
    label = v.get("label") or rsid
    if vcf_records is not None and v.get("type", "snv") != "snv" and v.get("vcf_pos"):
        return _indel_from_vcf(v, vcf_records.get((str(v["chrom"]).removeprefix("chr"), int(v["vcf_pos"]))), rsid, label, ea, read_source)
    if snps_df is None:
        return _Locus(rsid, label, ea, STATE_UNRESOLVED, why="no genome was read")
    obs = resolve_locus(snps_df, rsid, sex=sex, region_mask=region_mask)
    is_indel = v.get("type", "snv") != "snv"
    if is_indel:
        # an indel is read only from an explicit record; a reference block asserts that no variant was CALLED and cannot exclude one
        if obs.state == "explicit_alt":
            return _Locus(rsid, label, ea, STATE_DETECTED, copies=obs.copies, source="variant record")
        if obs.state == "explicit_hom_ref":
            return _Locus(rsid, label, ea, STATE_NOT_DETECTED, copies=0, source="variant record (homozygous reference)")
        why = {"missing": "no record and no covering evidence", "no_call": "an indel inside a reference block cannot be called absent",
               "insufficient_coverage": "covered, but below the depth floor"}.get(obs.state, f"state {obs.state}")
        return _Locus(rsid, label, ea, STATE_UNRESOLVED, why=why)
    gt_raw = str(obs.genotype or "").upper().replace(" ", "").replace("-", "").replace("/", "").replace("|", "")
    if obs.state in ("explicit_alt", "explicit_hom_ref") and gt_raw and not (len(gt_raw) == 2 and set(gt_raw) <= _SNV_BASES):
        # an indel code (II, DI, DD) or any other non-nucleotide string at a single-base locus is not a reading: counting its letters would fabricate a
        # negative ("DI".count("A") is 0)
        return _Locus(rsid, label, ea, STATE_UNRESOLVED, why=f"the recorded genotype {gt_raw!r} is not a two-base genotype at a single-base locus")
    d = allele_dose(snps_df, rsid, ea, sex=sex)
    if d.callable and str(d.source).lower() == "explicit":
        checked = _strand_checked(rsid, label, ea, obs.genotype, d)
        if checked is not None:
            return checked
    if not d.callable or d.dose is None:
        if obs.source_state == "NOT_ASSAYED" or (_assay.assay_of(snps_df) == _assay.ARRAY and obs.state == "missing"):
            return _Locus(rsid, label, ea, STATE_NOT_ASSESSABLE, why="this array has no probe for the locus", reference_base=d.reference_base)
        return _Locus(rsid, label, ea, STATE_UNRESOLVED, why=str(d.reason).replace("_", " "), reference_base=d.reference_base)
    src = {"explicit": "variant record", "refblock": "reference block", "region_mask": "callable-region mask"}.get(str(d.source).lower(), str(d.source))
    st = STATE_DETECTED if d.dose > 0 else STATE_NOT_DETECTED
    return _Locus(rsid, label, ea, st, copies=int(d.dose), source=src, reference_base=d.reference_base, orientation_verified=bool(d.orientation_verified))


_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _strand_checked(rsid: str, label: str, ea: str, genotype: str | None, d) -> _Locus | None:
    """Validate an EXPLICIT genotype's letters against the registry's reference and alternate alleles (plus strand, GRCh38).

    Returns None when the letters fit (the caller proceeds); otherwise a locus that is either converted from the minus strand or unresolved.
    A genotype whose letters are neither the registry alleles nor their complement is a build or strand mismatch, and is never counted. A strand-ambiguous
    A/T or C/G variant on an array cannot be oriented from the letters alone and is unresolved rather than guessed."""
    gt = "".join(ch for ch in str(genotype or "").upper() if ch in _SNV_BASES)
    if len(gt) != 2:
        return None
    try:
        from core.rsid_coordinates import lookup
        c = lookup(rsid)
    except (ImportError, OSError, ValueError, csv.Error):     # the coordinate registry unreadable or malformed
        c = None
    if c is None or not c.ref or len(c.ref) != 1:
        return None                                              # orientation unverifiable: allele_dose already flags orientation_verified False
    alleles = {c.ref.upper(), *(a.upper() for a in c.alt_alleles if len(a) == 1)}
    if set(gt) <= alleles:
        return None
    comp = "".join(_COMPLEMENT[ch] for ch in gt)
    if set(comp) <= alleles:
        if len(alleles) == 2 and {_COMPLEMENT[a] for a in alleles} == alleles:
            return _Locus(rsid, label, ea, STATE_UNRESOLVED, why="the genotype letters fit only after complementing, and this A/T or C/G variant cannot be oriented from the letters",
                          reference_base=c.ref)
        n = comp.count(ea)
        return _Locus(rsid, label, ea, STATE_DETECTED if n else STATE_NOT_DETECTED, copies=n, source="variant record (minus-strand genotype converted to the plus strand)",
                      reference_base=c.ref, orientation_verified=True)
    return _Locus(rsid, label, ea, STATE_UNRESOLVED, why=f"the genotype letters {gt} match neither the registry alleles ({'/'.join(sorted(alleles))}) nor their complement: a build or strand mismatch",
                  reference_base=c.ref)


def _combine(loci: list[_Locus]) -> tuple[str, str]:
    """Entry state from its loci: detected if any is; not_detected only if every one was read; otherwise unresolved (or not_assessable if none could ever be)."""
    if any(l.state == STATE_DETECTED for l in loci):
        return STATE_DETECTED, ""
    if loci and all(l.state == STATE_NOT_DETECTED for l in loci):
        return STATE_NOT_DETECTED, ""
    if loci and all(l.state == STATE_NOT_ASSESSABLE for l in loci):
        return STATE_NOT_ASSESSABLE, "; ".join(sorted({l.why for l in loci if l.why}))
    n_read = sum(1 for l in loci if l.state == STATE_NOT_DETECTED)
    why = "; ".join(sorted({f"{l.label}: {l.why}" for l in loci if l.state in (STATE_UNRESOLVED, STATE_NOT_ASSESSABLE) and l.why}))
    return STATE_UNRESOLVED, (f"{n_read} of {len(loci)} {'locus was' if len(loci) == 1 else 'loci were'} read. " if loci else "") + why


def allergy_hla_typing(hla_typing: dict | None) -> dict | None:
    """The HLA typing the allergy section reads: the class I alleles and, when the typing carries them, the class II alleles that sit beside them (`core.hla_t1k.hla_input_from_typing`). A copy: the input is not touched."""
    if not hla_typing:
        return hla_typing
    extra = list(hla_typing.get("class_ii_alleles") or [])
    return {**hla_typing, "alleles": list(hla_typing.get("alleles") or []) + extra} if extra else hla_typing


def _hla_fields(allele: str) -> list[str]:
    return str(allele).upper().replace("HLA-", "").strip().split(":")


def _read_hla(entry: dict, hla_typing: dict | None) -> tuple[str, str, dict]:
    """A HLA entry is answered only by a typing result with a stated method, at the resolution the allele name carries.
    A typed call with fewer fields than the named allele (B*57 against B*57:01) cannot settle it. Never from SNP genotypes."""
    if not hla_typing or not hla_typing.get("alleles"):
        return STATE_NOT_ASSESSABLE, ("a HLA allele needs allele-resolution HLA typing (sequence-based typing or a validated imputation); "
                                      "a VCF of SNPs and short variants does not provide it, and tag SNPs are not accepted as a substitute here"), {}
    from core.hla_state import HlaTypingMethod
    try:
        method = HlaTypingMethod(str(hla_typing.get("method", "")).lower())
    except ValueError:
        return STATE_NOT_ASSESSABLE, f"HLA typing method {hla_typing.get('method')!r} is not recognized", {}
    if not method.supports_allele_level_claim:
        return STATE_NOT_ASSESSABLE, f"a {method.value} HLA call does not support an allele-level statement", {}
    typed = [_hla_fields(a) for a in hla_typing["alleles"]]
    detail = {"method": method.value, "resolution": hla_typing.get("resolution"), "source": hla_typing.get("source"),
              "typed_alleles": [":".join(t) for t in typed]}
    hits: list[str] = []
    short: list[str] = []
    for v in entry.get("variants") or []:
        want = _hla_fields(v.get("hla_allele") or v["label"])  # e.g. ['B*57', '01']
        locus = want[0].split("*")[0]
        at_locus = [t for t in typed if t[0].split("*")[0] == locus]
        if not at_locus:
            short.append(v["label"])                            # nothing typed at this locus: no statement either way
            continue
        if any(len(t) < len(want) for t in at_locus):
            short.append(v["label"])
            continue
        if any(t[:len(want)] == want for t in at_locus):
            hits.append(v["label"])
    if hits:
        return STATE_DETECTED, "", {**detail, "alleles_found": hits}
    if short:
        return STATE_UNRESOLVED, f"the typing result does not cover {', '.join(short)} at the resolution the allele name needs", detail
    return STATE_NOT_DETECTED, "", detail


def _read_cnv(entry: dict, copy_number: dict | None) -> tuple[str, str, dict]:
    spec = (entry.get("assessment") or {}).get("copy_number") or {}
    gene = spec.get("gene")
    got = (copy_number or {}).get(gene) if copy_number else None
    if not got:
        return STATE_NOT_ASSESSABLE, (f"copy number of {gene} needs a validated assay ({', '.join(spec.get('accepted_methods') or []) or 'a validated copy-number method'}); "
                                      "a SNP and short-variant VCF does not provide it"), {}
    if not got.get("validated") or str(got.get("method", "")).lower() not in {m.lower() for m in spec.get("accepted_methods") or []}:
        return STATE_NOT_ASSESSABLE, f"the copy-number input for {gene} does not name an accepted, validated method", {"method": got.get("method")}
    copies = got.get("copies")
    if not isinstance(copies, (int, float)):
        return STATE_UNRESOLVED, f"the copy-number input for {gene} carries no copy count", {"method": got.get("method")}
    detail = {"copies": copies, "method": got.get("method"), "metric": spec.get("metric")}
    return (STATE_DETECTED if copies >= float(spec.get("detected_min", 3)) else STATE_NOT_DETECTED), "", detail


#: gene-detection engine status -> (state, scope note)
_GENE_STATUS = {
    "pathogenic_detected": (STATE_DETECTED, ""), "genotype_detected": (STATE_DETECTED, ""), "carrier_detected": (STATE_DETECTED, "carrier state"),
    "structural_call": (STATE_DETECTED, "structural variant call"),
    "none_detected": (STATE_NOT_DETECTED, ""), "no_deletion_called": (STATE_NOT_DETECTED, ""),
    "small_variants_only": (STATE_NOT_DETECTED, "small variants only: deletions and rearrangements were not assessed"),
    "limited_review": (STATE_UNRESOLVED, "a variant was found but its evidence is below the screen's review bar; see the gene table"),
    "reading_only": (STATE_UNRESOLVED, "a variant was found that the registry reads only as context; see the gene table"),
    "not_assessed": (STATE_UNRESOLVED, ""),
}


def _read_gene(entry: dict, gene_result: dict | None) -> tuple[str, str, dict]:
    cid = (entry.get("assessment") or {}).get("condition_id")
    cond = ((gene_result or {}).get("conditions") or {}).get(cid)
    if cond is None:
        return STATE_UNRESOLVED, "the gene screen was not run for this file", {}
    state, note = _GENE_STATUS.get(cond.get("status"), (STATE_UNRESOLVED, f"gene screen status {cond.get('status')!r}"))
    why = note or (cond.get("not_assessed_reason") or "")
    detail = {"gene_screen_status": cond.get("status"), "headline": cond.get("headline"), "n_pathogenic": cond.get("n_pathogenic"),
              "n_variants_in_gene": cond.get("n_variants"), "carrier": cond.get("status") == "carrier_detected"}
    return state, why, detail


def _finding_text(entry: dict, state: str, why: str, loci: list[_Locus], detail: dict | None = None) -> str:
    cond = entry["condition"]
    tested = ", ".join(l.label for l in loci)
    if state == STATE_DETECTED and (detail or {}).get("carrier"):
        return (f"Carrier: one copy of a pathogenic variant was found. {cond} needs a variant on both copies of the gene (or, for an X-linked condition, "
                f"affects mainly males), so this is a carrier state, relevant to relatives and family planning, not a finding of the condition.")
    if state == STATE_DETECTED:
        if entry["assessment"]["kind"] == KIND_SNV:
            hit = "; ".join(f"{l.label}: {l.copies} cop{'y' if l.copies == 1 else 'ies'} of the {l.effect_allele} allele" for l in loci if l.state == STATE_DETECTED)
            if entry["assessment"].get("common_variant"):
                return (f"Carries the reported risk allele ({hit}). This is a common variant that many people carry; each copy shifts the odds of "
                        f"{cond} only slightly in population studies and says nothing about whether you have, or will develop, it.")
            return f"Detected: {hit}."
        return "Detected."
    if state == STATE_NOT_DETECTED:
        if loci:
            return (f"Not detected at the {len(loci)} variant{'s' if len(loci) != 1 else ''} this entry reads ({tested}). "
                    f"This does not rule out {cond}: other variants, and everything that is not genetic, are outside this reading.")
        return f"Not detected by this reading. This does not rule out {cond}."
    if state == STATE_UNRESOLVED:
        return f"Unresolved: the file could not support a statement. {why}".strip()
    return f"Not assessable from this file. {why}".strip()


ASSAY_CLASSES = {
    "wgs_vcf_evaluable": "Can be read from a 30x whole-genome SNP/indel VCF",
    "wgs_vcf_partial": "Can be read in part from a SNP/indel VCF; blind spots are listed",
    "needs_hla_typing": "Needs dedicated HLA typing",
    "needs_copy_number": "Needs validated copy-number testing",
    "unsupported": "No supported genetic test: looked at, not assessable",
}


def assay_class(entry: dict) -> str:
    """Which kind of input can answer this entry. Deterministic, from the entry alone, so the inventory and the engine cannot disagree."""
    a = entry.get("assessment") or {}
    kind = a.get("kind")
    req = entry.get("assay_requirements") or {}
    needs = str(req.get("needs") or "").lower()
    if kind == KIND_HLA:
        return "needs_hla_typing"
    if kind == KIND_CNV:
        return "needs_copy_number"
    if kind == KIND_NONE:
        return "unsupported"
    if kind == KIND_SNV:
        indel = any(v.get("type", "snv") != "snv" for v in entry.get("variants") or [])
        if indel or not req.get("standard_vcf_sufficient", True):
            return "wgs_vcf_partial"
        return "wgs_vcf_evaluable"
    if kind == KIND_GENE:
        return "wgs_vcf_evaluable" if req.get("standard_vcf_sufficient", True) and not (req.get("blind_spots") or []) else "wgs_vcf_partial"
    return "unsupported"


EXTRA_NEEDS = {
    "structural": "Structural-variant analysis (deletions and rearrangements a small-variant screen cannot see)",
    "copy_number": "Copy-number testing",
    "hla_typing": "Allele-resolution HLA typing",
    "long_reads": "Long-read sequencing or targeted assays (repetitive or duplicated sequence)",
}


def extra_needs(entry: dict) -> list[str]:
    """The dedicated tests that would close this entry's blind spots, from its kind and its assay_requirements.needs (comma-separated tokens)."""
    out: list[str] = []
    kind = (entry.get("assessment") or {}).get("kind")
    toks = {t.strip().lower().replace("-", "_").replace(" ", "_") for t in str((entry.get("assay_requirements") or {}).get("needs") or "").split(",")}
    if kind == KIND_HLA or "hla_typing" in toks or "hla" in toks:
        out.append("hla_typing")
    if kind == KIND_CNV or "copy_number" in toks or "cnv" in toks:
        out.append("copy_number")
    if "structural" in toks or "structural_variant" in toks or "sv" in toks:
        out.append("structural")
    if "long_reads" in toks or "long_read" in toks:
        out.append("long_reads")
    return sorted(set(out))


def _heor(entry: dict) -> dict | None:
    """The entry's health-economic status, with every number read from the repository's own source records (econ.external_cea), never retyped here.

    An entry names `heor`: {"status": "priced_elsewhere" | "external_cea_only" | "not_modelled", "pathway": ..., "external_cea": [keys], "missing": "..."}.
    This function only attaches what those records say; it never computes a value."""
    h = entry.get("heor")
    if not h:
        return None
    out = {k: h.get(k) for k in ("status", "pathway", "missing", "note")}
    recs = []
    if h.get("external_cea"):
        from econ.parameters.external_cea import EXTERNAL_CEAS
        for k in h["external_cea"]:
            r = EXTERNAL_CEAS.get(k)
            if r is None:
                recs.append({"key": k, "error": "no such source record in econ/external_cea.py"})
                continue
            recs.append({"key": k, "source": r.source, "pmid": r.pmid, "icer": r.icer, "perspective": r.perspective, "population": r.population,
                         "denominator": getattr(r.denominator, "value", str(r.denominator)), "caveat": r.caveat})
    out["external_cea"] = recs
    return out


def _population_note(entry: dict, ancestry_groups) -> dict:
    """Where the evidence comes from, and whether it is known to apply to this person.

    GenomeLens does not infer ancestry for this section: it reports the studied populations and, only if the caller supplies the person's ancestry groups,
    says whether the evidence was gathered in them."""
    pop = entry.get("populations") or {}
    studied = [str(x) for x in pop.get("studied") or []]
    note = {"studied": studied, "limitations": pop.get("limitations"), "ancestry_specific": bool(pop.get("ancestry_specific")), "applies_to_you": "not assessed"}
    if ancestry_groups:
        mine = {str(g).strip().lower() for g in ancestry_groups}
        hit = any(str(s).strip().lower() in mine or any(m in str(s).lower() for m in mine) for s in studied)
        note["applies_to_you"] = ("studied in your ancestry group" if hit else
                                  "the evidence was gathered in other populations; whether it applies to your ancestry is not established")
    return note


def _follow_up(entry: dict, state: str) -> dict:
    """Whether follow-up is warranted. Only an explicit, sourced rule creates a recommendation."""
    rule = entry.get("follow_up_if_detected") or {}
    warranted = bool(rule.get("warranted")) and state == STATE_DETECTED
    return {"warranted": warranted, "text": rule.get("text") if warranted else None, "confirmatory_testing": entry.get("confirmatory_testing")}


def analyze_allergy_genetics(snps_df, *, registry: dict | None = None, registry_path: str | None = None, gene_result: dict | None = None,
                             hla_typing: dict | None = None, copy_number: dict | None = None, sex: str | None = None, region_mask=None,
                             build: str | None = None, ancestry_groups=None, vcf_path: str | None = None, log=None, read_source=None, tryptase_estimate: dict | None = None) -> dict:
    """Read one genome against the allergy registry. `read_source`: the attached alignment, which reads an indel locus the callset has no record for (G3 H-31).

    `gene_result` is the output of the gene-detection engine run over the registry's gene_screen conditions (or any run that includes them).
    `hla_typing`: {"alleles": ["B*57:01", ...], "method": "direct" | "imputed", "resolution": "two_field", "source": "..."}.
    `copy_number`: {"TPSAB1": {"copies": 4, "method": "ddPCR", "validated": True}}.
    """
    from core import assay as _assay
    doc = registry if registry is not None else load_registry(registry_path)
    problems = validate_registry(doc)
    if problems:
        raise ValueError("the allergy registry is invalid: " + "; ".join(problems[:5]))
    assay_kind = _assay.assay_of(snps_df) if snps_df is not None else _assay.UNKNOWN
    sx = str(sex or "").strip().lower()
    entries_out: list[dict] = []
    # indels are read from the VCF itself at their VCF-normalized position: the dbSNP placement of a deletion in a repeat is not where a caller writes it
    vcf_records = None
    from core.position_resolver import norm_build as _nb
    if vcf_path and (build is None or _nb(build) == "grch38"):          # the registry's vcf_pos is GRCh38: on a GRCh37 or unreadable build the VCF is not scanned there (E-860 family); the alignment path lifts its own
        targets = {(str(v["chrom"]).removeprefix("chr"), int(v["vcf_pos"])) for e in doc["entries"] if e["assessment"]["kind"] == KIND_SNV
                   for v in e["variants"] if v.get("type", "snv") != "snv" and v.get("vcf_pos")}
        vcf_records = _vcf_records_at(vcf_path, targets)
    for e in doc["entries"]:
        kind = e["assessment"]["kind"]
        loci: list[_Locus] = []
        detail: dict[str, Any] = {}
        why = ""
        if kind == KIND_SNV:
            loci = [_read_snv(snps_df, v, sx, region_mask, vcf_records, read_source) for v in e["variants"]]
            state, why = _combine(loci)
        elif kind == KIND_GENE:
            state, why, detail = _read_gene(e, gene_result)
        elif kind == KIND_HLA:
            state, why, detail = _read_hla(e, hla_typing)
        elif kind == KIND_CNV:
            state, why, detail = _read_cnv(e, copy_number)
        else:
            reason = e["assessment"].get("reason")
            state, why = STATE_NOT_ASSESSABLE, (reason or "no supported genetic test exists for this question: " + (e.get("tier_rationale") or ""))
        tier = e["tier"]
        # a tier 3 entry is a research note and a tier 4 entry is a statement that it was looked at: neither is a finding, whatever the genotype
        # nor is a common GWAS allele: most people carry one, and a per-copy odds ratio near 1.1 says nothing about one person. It is shown in the status
        # table with its copy count, never in the findings tables
        common = bool(e["assessment"].get("common_variant"))
        # and a carrier of a recessive or X-linked condition does not have it: the carrier state is shown in the status table, worded as such
        carrier = bool(detail.get("carrier"))
        reportable = tier in (1, 2) and state == STATE_DETECTED and not common and not carrier
        entries_out.append({
            "entry_id": e["entry_id"], "category": e["category"], "condition": e["condition"], "allergen_or_drug": e.get("specific_allergen_or_drug"),
            "genes": e.get("genes") or [], "tier": tier, "tier_label": TIER_LABELS[tier], "kind": kind, "state": state, "why": why,
            "finding": _finding_text(e, state, why, loci, detail), "reportable_finding": reportable, "common_variant": common, "carrier": carrier,
            "loci": [l.as_dict() for l in loci], "detail": detail,
            "clinical_validity": e.get("clinical_validity"), "clinical_actionability": e.get("clinical_actionability"),
            "mechanism": e.get("mechanism"), "inheritance": e.get("inheritance"), "populations": e.get("populations"),
            "effect_size": e.get("effect_size") or [], "assay_requirements": e.get("assay_requirements"), "limitations": e.get("limitations") or [],
            "not_allergy_note": e.get("not_allergy_note"), "follow_up": _follow_up(e, state), "heor": _heor(e),
            "assay_class": assay_class(e), "extra_needs": extra_needs(e), "population": _population_note(e, ancestry_groups), "conflicting_evidence": e.get("conflicting_evidence") or [],
            "citations": [{k: s.get(k) for k in _CITE_FIELDS} for s in e.get("sources") or []],
            # G3 H-31: the pooled read-depth estimate of the tryptase genes, beside (never in place of) the registry's own "needs ddPCR" reading of the alpha-tryptasemia rows
            **({"read_estimate": tryptase_estimate} if tryptase_estimate and kind == KIND_CNV and (e.get("assessment") or {}).get("copy_number", {}).get("gene") == "TPSAB1" else {}),
        })
    counts = {s: sum(1 for x in entries_out if x["state"] == s) for s in STATES}
    by_tier = {t: sum(1 for x in entries_out if x["tier"] == t) for t in (1, 2, 3, 4)}
    result = {
        "available": True, "registry_version": doc.get("registry_version"), "registry_sha256": doc.get("_sha256"), "assay": assay_kind, "build": build,
        "sex": sx or None, "n_entries": len(entries_out), "counts": counts, "by_tier": by_tier, "entries": entries_out,
        "warnings": list(MANDATORY_WARNINGS),
        "inputs": {"hla_typing": bool(hla_typing and hla_typing.get("alleles")), "copy_number": sorted((copy_number or {}).keys()),
                   "gene_screen": gene_result is not None},
    }
    if log:
        log(f"  Allergy genetics: {counts[STATE_DETECTED]} detected, {counts[STATE_NOT_DETECTED]} not detected, {counts[STATE_UNRESOLVED]} unresolved, "
            f"{counts[STATE_NOT_ASSESSABLE]} not assessable (registry {doc.get('registry_version')}, {len(entries_out)} entries)")
    return result


def unavailable(reason: str) -> dict:
    """The result a run reports when the module could not run: the section says so rather than disappearing."""
    return {"available": False, "reason": reason, "warnings": list(MANDATORY_WARNINGS), "entries": [], "counts": {s: 0 for s in STATES}, "by_tier": {}}


# ── the monogenic gene screen ──────────────────────────────────────────────────────────────────────────────────────────

GENE_CONDITIONS_PATH = ROOT / "data" / "allergy" / "gene_conditions.json"


def gene_registry(path: pathlib.Path | str | None = None) -> dict | None:
    """The registry `analyze_gene_detection(registry=...)` reads for the allergy gene_screen conditions, or None when there are none.

    The conditions live in their own file (as the supplement safety conditions do), so adding them touches neither the report's own condition
    list nor its tests. Transcripts are the shared ones from the gene-detection data."""
    p = pathlib.Path(path) if path else GENE_CONDITIONS_PATH
    if not p.exists():
        return None
    from risk.gene_detection.detect import _condition, load_registry
    conds = json.loads(p.read_text(encoding="utf-8"))["conditions"]
    if not conds:
        return None
    return {"conditions": {cid: _condition(cid, c) for cid, c in conds.items()}, "transcripts": load_registry()["transcripts"]}


def screen_allergy_genes(vcf_path: str, build: str, *, inferred_sex: str | None = None, assay_scope: str = "UNKNOWN", log=None, **kw) -> dict | None:
    """Run the gene-detection engine over the allergy gene_screen conditions only. None when the registry has no such condition."""
    reg = gene_registry()
    if reg is None:
        return None
    from risk.gene_detection import analyze_gene_detection
    return analyze_gene_detection(vcf_path, build, conditions=list(reg["conditions"]), inferred_sex=inferred_sex, assay_scope=assay_scope,
                                  registry=reg, log=log, **kw)


# ── optional typing and copy-number inputs (--hla-typing, --copy-number) ───────────────────────────────────────────────

def load_typing_inputs(hla_path: str | None, cn_path: str | None) -> tuple[dict | None, dict | None, list[str]]:
    """(hla_typing, copy_number, problems). A file that cannot be used is reported and dropped, and the run goes on without it: the result then says the
    allele or the copy number could not be assessed, which is true. Nothing is guessed from a malformed file."""
    problems: list[str] = []
    hla = cn = None
    if hla_path:
        try:
            raw = json.loads(pathlib.Path(hla_path).read_text(encoding="utf-8"))
            if not isinstance(raw, dict):       # valid JSON that is not an object (a list, a string) used to raise AttributeError past this handler and take the whole allergy block with it
                raise ValueError('expected a JSON object such as {"alleles": ["B*57:01", "B*07:02"], "method": "direct"}')
            alleles = raw.get("alleles")
            if not isinstance(alleles, list) or not alleles or not all(isinstance(a, str) and "*" in a for a in alleles):
                raise ValueError('"alleles" must be a list of allele names such as "B*57:01"')
            if not raw.get("method"):
                raise ValueError('"method" is required (direct or imputed)')
            hla = {"alleles": alleles, "method": raw["method"], "resolution": raw.get("resolution"), "source": raw.get("source")}
        except (OSError, ValueError) as e:
            problems.append(f"--hla-typing {hla_path}: {e}")
    if cn_path:
        try:
            raw = json.loads(pathlib.Path(cn_path).read_text(encoding="utf-8"))
            if not isinstance(raw, dict) or not raw or not all(isinstance(v, dict) for v in raw.values()):
                raise ValueError("expected an object mapping a gene to {copies, method, validated}")
            cn = raw
        except (OSError, ValueError) as e:
            problems.append(f"--copy-number {cn_path}: {e}")
    return hla, cn, problems
