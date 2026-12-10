# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical CFTR carrier panel, keyed on validated variant identity.

## Why this module exists

The previous panel used DISPLAY NAMES as identifiers, and four of five CFTR
rows targeted the wrong variant. It was not a cosmetic defect: the panel
claimed to screen G542X, W1282X and N1303K while actually querying R117H,
394delTT and an F508del-region deletion, so those three CF-causing alleles
were NEVER TESTED and any "screened negative" for them was a false negative.

The genotype calls were sound -- every REF matched GRCh38 -- which is exactly
why the defect survived. Coordinates and alleles were right; the biological
targets were wrong. A name is an annotation, never an identity.

## Identity

`normalized_variant_key` -- assembly + chrom + left-aligned pos/ref/alt -- is
the identity. rsID, ClinVar Variation ID, HGVS and legacy name are annotations
carried alongside it and validated against it.

Validation additionally checks PROTEIN consequence, because DNA-level
normalization is blind to biological duplication: rs113993960 and rs121909001
delete different bases and left-align to different keys, yet dbSNP annotates
both `p.Phe508del`. One is a redundant representation of the other, and only a
protein-level check sees it.

## Modifier-dependent findings

R117H's clinical meaning depends on the cis poly-T/TG haplotype, and ClinVar
records that distinction explicitly: VID 7109 is `c.350G>A` alone, VID 209047
is `c.[350G>A;1210-12[5]]` -- R117H in cis with 5T. The tract sits at
chr7:117,548,607, **17,632 bp** from R117H, so short-read read-backed phasing
cannot establish cis. Phase is reported unresolved rather than inferred from
population linkage, and an unresolved modifier blocks pricing outright.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

ASSEMBLY = "GRCh38"
TRANSCRIPT = "NM_000492.4"

# The CFTR TG-repeat / poly-T tract, located by motif scan against
# reference/genome/GRCh38.fa: reference is TG11 followed by 7T.
GENE = "CFTR"

POLY_T_TG_LOCUS = {
    "chrom": "7", "pos": 117_548_607, "reference": "TG11/7T",
    "hgvs": "c.1210-12", "note": "intron 9; TG repeat then poly-T tract",
}
R117H_TO_TRACT_BP = 17_632


class GenotypeStatus(str, Enum):
    RESOLVED = "resolved"
    PARTIALLY_RESOLVED = "partially_resolved"
    UNRESOLVED = "unresolved"
    NOT_REQUIRED = "not_required"


class PhaseStatus(str, Enum):
    RESOLVED_CIS = "resolved_cis"
    RESOLVED_TRANS = "resolved_trans"
    UNRESOLVED = "unresolved"
    NOT_REQUIRED = "not_required"


class InterpretationStatus(str, Enum):
    RESOLVED = "resolved"
    UNRESOLVED = "unresolved"


class PanelStatus(str, Enum):
    ACTIVE = "active"
    REDUNDANT_REPRESENTATION = "redundant_representation"
    UNRESOLVED = "unresolved"


class ValidationError(ValueError):
    """A panel row whose annotations disagree with its identity."""


@dataclass(frozen=True)
class ModifierContext:
    required: bool
    loci: tuple[dict, ...] = ()
    genotype_status: GenotypeStatus = GenotypeStatus.NOT_REQUIRED
    phase_status: PhaseStatus = PhaseStatus.NOT_REQUIRED
    interpretation_status: InterpretationStatus = InterpretationStatus.RESOLVED
    max_phasing_distance_bp: int | None = None
    notes: str = ""

    @property
    def blocks_pricing(self) -> bool:
        """Pricing is refused unless every required input is resolved.

        No generic penetrance fallback, because a fallback is what turns an
        unresolved finding into a confident dollar figure.
        """
        if not self.required:
            return False
        return (self.genotype_status is not GenotypeStatus.RESOLVED
                or self.phase_status not in (PhaseStatus.RESOLVED_CIS,
                                             PhaseStatus.RESOLVED_TRANS)
                or self.interpretation_status is not
                InterpretationStatus.RESOLVED)


@dataclass(frozen=True)
class CFTRVariant:
    # ── identity ──
    chrom: str
    pos: int
    ref: str
    alt: str
    # ── annotations, validated against the identity ──
    rsid: str
    clinvar_variation_id: str
    hgvs_c: str
    hgvs_p: str
    legacy_name: str
    molecular_consequence: str
    protein_consequence_class: str
    clinical_classification: str
    source_provenance: str
    assembly: str = ASSEMBLY
    transcript: str = TRANSCRIPT
    status: PanelStatus = PanelStatus.ACTIVE
    modifier: ModifierContext = field(
        default_factory=lambda: ModifierContext(required=False))
    supersedes: str = ""
    notes: str = ""
    # Clinical text lives HERE, with the identity it describes. Keeping it in a
    # second module is how "Phenotype depends on poly-T tract length" ended up
    # on G85E's row: the prose followed the label rather than the variant.
    disease: str = "Cystic Fibrosis"
    carrier_implication: str = ""
    affected_implication: str = ""
    carrier_frequency: str = ""
    # How dosage is determined. A multi-base indel has no one-letter allele, so
    # it is counted from the caller's ALT dosage instead of by letter-matching
    # inside a two-character genotype.
    dose_method: str = "allele_letter"

    @property
    def normalized_variant_key(self) -> tuple[str, str, int, str, str]:
        return (self.assembly, self.chrom, self.pos, self.ref, self.alt)

    @property
    def counts_as_independent_target(self) -> bool:
        """A redundant representation must not be counted a second time."""
        return self.status is PanelStatus.ACTIVE

    def as_dict(self) -> dict:
        return {
            "assembly": self.assembly, "chrom": self.chrom, "pos": self.pos,
            "ref": self.ref, "alt": self.alt,
            "normalized_variant_key": list(self.normalized_variant_key),
            "rsid": self.rsid,
            "clinvar_variation_id": self.clinvar_variation_id,
            "transcript": self.transcript, "hgvs_c": self.hgvs_c,
            "hgvs_p": self.hgvs_p, "legacy_name": self.legacy_name,
            "molecular_consequence": self.molecular_consequence,
            "protein_consequence_class": self.protein_consequence_class,
            "clinical_classification": self.clinical_classification,
            "source_provenance": self.source_provenance,
            "status": self.status.value,
            "counts_as_independent_target": self.counts_as_independent_target,
            "modifier": {
                "required": self.modifier.required,
                "loci": list(self.modifier.loci),
                "genotype_status": self.modifier.genotype_status.value,
                "phase_status": self.modifier.phase_status.value,
                "interpretation_status":
                    self.modifier.interpretation_status.value,
                "max_phasing_distance_bp":
                    self.modifier.max_phasing_distance_bp,
                "blocks_pricing": self.modifier.blocks_pricing,
                "notes": self.modifier.notes,
            },
        }


# ── The canonical panel ───────────────────────────────────────────────────────
# Every field verified this session against dbSNP esummary (coordinate, SPDI
# alleles, HGVS, molecular consequence), ClinVar esummary (Variation ID and
# germline classification) and reference/genome/GRCh38.fa (REF allele).

_DBSNP_CLINVAR_FASTA = ("dbSNP esummary; ClinVar esummary; REF verified "
                        "against reference/genome/GRCh38.fa")

CFTR_PANEL: tuple[CFTRVariant, ...] = (
    # ── retained, and it was already correct ──
    CFTRVariant(
        chrom="7", pos=117_559_590, ref="ATCT", alt="A",
        rsid="rs113993960", clinvar_variation_id="7105",
        disease="Cystic Fibrosis",
        carrier_implication=(
            "F508del carrier (ClinVar 7105), the commonest CF-causing allele worldwide."),
        affected_implication="CF when homozygous or compound heterozygous.",
        dose_method="alt_dosage",
        hgvs_c="c.1521_1523del", hgvs_p="p.Phe508del",
        legacy_name="F508del", molecular_consequence="inframe_deletion",
        protein_consequence_class="inframe_deletion",
        clinical_classification="Pathogenic",
        source_provenance=_DBSNP_CLINVAR_FASTA,
        notes="The only row the previous panel named correctly.",
    ),
    # ── retained under CORRECTED identities ──
    CFTRVariant(
        chrom="7", pos=117_509_123, ref="G", alt="A",
        rsid="rs75961395", clinvar_variation_id="7143",
        disease="Cystic Fibrosis",
        carrier_implication=(
            "G85E missense carrier, an established CF-causing allele (ClinVar 7143)."),
        affected_implication="CF when homozygous or compound heterozygous.",
        hgvs_c="c.254G>A", hgvs_p="p.Gly85Glu",
        legacy_name="G85E", molecular_consequence="missense_variant",
        protein_consequence_class="missense",
        clinical_classification="Pathogenic",
        source_provenance=_DBSNP_CLINVAR_FASTA,
        notes=("The previous panel labeled this row R117H. It is G85E, an "
               "established CF-causing missense allele on standard expanded "
               "carrier panels -- a real target that was simply misnamed, so "
               "it is retained rather than discarded."),
    ),
    CFTRVariant(
        chrom="7", pos=117_530_975, ref="G", alt="A",
        rsid="rs78655421", clinvar_variation_id="7109",
        disease="Cystic Fibrosis (modifier-dependent)",
        carrier_implication=(
            "R117H missense carrier. Clinical consequence depends on the CIS poly-T/TG haplotype at c.1210-12: R117H;5T is CF-causing (ClinVar 209047), while R117H;7T is frequently associated with a CFTR-related disorder or no disease. Reproductive risk cannot be stated without resolving the modifier genotype AND its phase; the tract is ~17.6 kb away, so short reads cannot establish cis. Reflex haplotyping is required."),
        affected_implication=(
            "Phenotype ranges from classic CF to CFTR-related disorder to none, depending on the cis poly-T tract. Not assumed severe."),
        hgvs_c="c.350G>A", hgvs_p="p.Arg117His",
        legacy_name="R117H", molecular_consequence="missense_variant",
        protein_consequence_class="missense",
        clinical_classification="Pathogenic (variable expressivity)",
        source_provenance=_DBSNP_CLINVAR_FASTA + "; CPIC clinicalVariants "
                          "assigns this rsID ivacaftor level 1A, which is "
                          "incompatible with a nonsense allele",
        modifier=ModifierContext(
            required=True,
            loci=(POLY_T_TG_LOCUS,),
            genotype_status=GenotypeStatus.UNRESOLVED,
            phase_status=PhaseStatus.UNRESOLVED,
            interpretation_status=InterpretationStatus.UNRESOLVED,
            max_phasing_distance_bp=R117H_TO_TRACT_BP,
            notes=("R117H's clinical meaning depends on the CIS poly-T/TG "
                   "haplotype. ClinVar separates the two entities: VID 7109 is "
                   "c.350G>A alone; VID 209047 is c.[350G>A;1210-12[5]], "
                   "R117H in cis with 5T. The tract is 17,632 bp away, so "
                   "short-read read-backed phasing CANNOT establish cis -- "
                   "neither a 150 bp read nor a ~500 bp fragment spans it. "
                   "Resolution needs long reads, trio data or statistical "
                   "phasing. Population linkage is not phase and must not be "
                   "substituted. A gVCF reference block over a homopolymer "
                   "does not establish tract length either: it asserts that "
                   "nothing was called, which is not the same as 7T/7T."),
        ),
        notes=("The previous panel labeled this row G542X and described it as "
               "a severe nonsense mutation. It is R117H, a missense allele "
               "with modifier-dependent expressivity. Everything downstream "
               "inverted: eligibility, penetrance and pricing."),
    ),
    CFTRVariant(
        chrom="7", pos=117_509_127, ref="CTT", alt="C",
        rsid="rs121908769", clinvar_variation_id="7232",
        disease="Cystic Fibrosis",
        carrier_implication=(
            "394delTT frameshift carrier (c.262_263del, ClinVar 7232), a Nordic founder allele."),
        affected_implication="CF when homozygous or compound heterozygous.",
        carrier_frequency="Nordic founder allele; frequency not registered here",
        dose_method="alt_dosage",
        hgvs_c="c.262_263del", hgvs_p="p.Leu88IlefsTer22",
        legacy_name="394delTT", molecular_consequence="frameshift_variant",
        protein_consequence_class="frameshift",
        clinical_classification="Pathogenic",
        source_provenance=_DBSNP_CLINVAR_FASTA,
        notes=("The previous panel labeled this row W1282X. It is 394delTT, "
               "a CF-causing Nordic founder frameshift -- a real target, "
               "misnamed, retained."),
    ),
    # ── ADDED: intended targets that were never actually tested ──
    CFTRVariant(
        chrom="7", pos=117_587_778, ref="G", alt="T",
        rsid="rs113993959", clinvar_variation_id="7115",
        disease="Cystic Fibrosis",
        carrier_implication=(
            "G542X nonsense carrier (c.1624G>T, ClinVar 7115). Modulator-refractory: a premature termination codon is not rescued by potentiators or correctors, and no read-through therapy is approved."),
        affected_implication="Classic CF when homozygous or compound heterozygous.",
        hgvs_c="c.1624G>T", hgvs_p="p.Gly542Ter",
        legacy_name="G542X", molecular_consequence="stop_gained",
        protein_consequence_class="nonsense",
        clinical_classification="Pathogenic",
        source_provenance=_DBSNP_CLINVAR_FASTA,
        notes=("NEWLY ADDED. The previous panel claimed to screen G542X while "
               "querying R117H, so this allele was never tested and every "
               "prior 'screened negative' for it was a false negative. Note "
               "the same position also carries c.1624G>A (p.Gly542Arg), a "
               "DIFFERENT variant of uncertain significance -- the alt allele "
               "matters, not just the position."),
    ),
    CFTRVariant(
        chrom="7", pos=117_642_566, ref="G", alt="A",
        rsid="rs77010898", clinvar_variation_id="7129",
        disease="Cystic Fibrosis",
        carrier_implication=(
            "W1282X nonsense carrier (c.3846G>A, ClinVar 7129), an Ashkenazi Jewish founder allele. Modulator-refractory."),
        affected_implication="Classic CF when homozygous or compound heterozygous.",
        hgvs_c="c.3846G>A", hgvs_p="p.Trp1282Ter",
        legacy_name="W1282X", molecular_consequence="stop_gained",
        protein_consequence_class="nonsense",
        clinical_classification="Pathogenic",
        source_provenance=_DBSNP_CLINVAR_FASTA,
        notes="NEWLY ADDED. Never tested by the previous panel.",
    ),
    CFTRVariant(
        chrom="7", pos=117_652_877, ref="C", alt="G",
        rsid="rs80034486", clinvar_variation_id="7136",
        disease="Cystic Fibrosis",
        carrier_implication="N1303K missense carrier (c.3909C>G, ClinVar 7136).",
        affected_implication="CF when homozygous or compound heterozygous.",
        hgvs_c="c.3909C>G", hgvs_p="p.Asn1303Lys",
        legacy_name="N1303K", molecular_consequence="missense_variant",
        protein_consequence_class="missense",
        clinical_classification="Pathogenic",
        source_provenance=_DBSNP_CLINVAR_FASTA,
        notes="NEWLY ADDED. Never tested by the previous panel.",
    ),
    # ── redundant representation, retained for provenance only ──
    CFTRVariant(
        chrom="7", pos=117_559_592, ref="CTTT", alt="C",
        rsid="rs121909001", clinvar_variation_id="",
        disease="Cystic Fibrosis",
        carrier_implication=(
            "REDUNDANT REPRESENTATION -- excluded from independent carrier counting. dbSNP annotates this p.Phe508del, identically to rs113993960."),
        affected_implication="See rs113993960 (F508del).",
        dose_method="alt_dosage",
        hgvs_c="c.1522_1524del", hgvs_p="p.Phe508del",
        legacy_name="F508del (alternate representation)",
        molecular_consequence="inframe_deletion",
        protein_consequence_class="inframe_deletion",
        clinical_classification="unresolved",
        source_provenance="dbSNP esummary; no ClinVar record exists",
        status=PanelStatus.REDUNDANT_REPRESENTATION,
        supersedes="",
        notes=("The previous panel labeled this row N1303K. dbSNP annotates "
               "it p.Phe508del, identically to rs113993960, so it is a "
               "candidate alternate representation of the SAME biological "
               "variant -- and no ClinVar record exists to adjudicate it. "
               "EXCLUDED from independent carrier counting so one biological "
               "finding cannot be counted twice. Note DNA-level left-alignment "
               "does NOT catch this: the two delete different bases and "
               "normalize to different keys. Only the protein consequence "
               "reveals the duplication. Time-boxed as unresolved."),
    ),
)


def alternate_query_keys(panel=None) -> dict[str, tuple]:
    """Extra genomic keys that must be QUERIED for an active target.

    A redundant representation is excluded as a TARGET so one biological
    finding is not counted twice. It must not be excluded as a QUERY. The two
    F508del representations delete different bases and left-align to
    DIFFERENT keys -- ('7', 117559591, 'TCTT', 'T') and
    ('7', 117559593, 'TTT', 'T') -- so DNA normalization does not collapse
    them. A caller that emitted the second one would match no target at all,
    and the commonest CF allele in the world would report as not assessable.

    Linkage is by protein consequence, because that is the only level at which
    the duplication is visible. Derived from the panel rather than hardcoded,
    so adding a representation cannot forget to register it.
    """
    panel = CFTR_PANEL if panel is None else panel
    by_protein: dict[str, str] = {}
    for v in panel:
        if v.status is PanelStatus.ACTIVE and v.hgvs_p:
            by_protein[v.hgvs_p] = v.rsid
    out: dict[str, list] = {}
    for v in panel:
        if v.status is not PanelStatus.REDUNDANT_REPRESENTATION:
            continue
        target = by_protein.get(v.hgvs_p)
        if target:
            out.setdefault(target, []).append(v.normalized_variant_key)
    return {k: tuple(vs) for k, vs in out.items()}


# ── Validation ────────────────────────────────────────────────────────────────
_AA1_TO_3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "X": "Ter", "*": "Ter",
}


def _expected_hgvs_p(legacy: str) -> str | None:
    """Derive the expected HGVS protein string from a legacy name.

    `R117H` -> `p.Arg117His`, `G542X` -> `p.Gly542Ter`. This is the check that
    would have caught the original defect: the row labeled G542X carried
    `p.Arg117His`, and those two cannot both describe one variant.
    """
    import re
    m = re.fullmatch(r"([A-Z])(\d+)([A-Z*])", legacy.strip())
    if not m:
        return None
    a1, num, a2 = m.groups()
    if a1 not in _AA1_TO_3 or a2 not in _AA1_TO_3:
        return None
    return f"p.{_AA1_TO_3[a1]}{num}{_AA1_TO_3[a2]}"


def validate_panel(panel=None, fasta_path: str | None = None) -> list[str]:
    """Every consistency check the corrected architecture depends on.

    Returns a list of problems; empty means clean. Raises nothing, so callers
    can report all failures rather than the first.
    """
    panel = CFTR_PANEL if panel is None else panel
    problems: list[str] = []

    # 1. REF must agree with the assembly.
    if fasta_path:
        try:
            from core.variant_norm import Reference
            with Reference(fasta_path) as ref:
                for v in panel:
                    actual = ref.fetch(v.chrom, v.pos - 1,
                                       v.pos - 1 + len(v.ref))
                    if actual != v.ref:
                        problems.append(
                            f"{v.legacy_name} ({v.rsid}): REF {v.ref!r} "
                            f"disagrees with {v.assembly} {actual!r} at "
                            f"{v.chrom}:{v.pos}")
        except Exception as exc:                       # pragma: no cover
            problems.append(f"REF check unavailable: {exc}")

    # 2. Legacy name must agree with the HGVS protein consequence.
    for v in panel:
        want = _expected_hgvs_p(v.legacy_name)
        if want and want != v.hgvs_p:
            problems.append(
                f"{v.legacy_name} ({v.rsid}): legacy name implies {want} but "
                f"hgvs_p is {v.hgvs_p!r}")

    # 3. Molecular consequence must agree with the protein class.
    _ok = {"nonsense": {"stop_gained"},
           "missense": {"missense_variant"},
           "frameshift": {"frameshift_variant"},
           "inframe_deletion": {"inframe_deletion"}}
    for v in panel:
        allowed = _ok.get(v.protein_consequence_class)
        if allowed and v.molecular_consequence not in allowed:
            problems.append(
                f"{v.legacy_name} ({v.rsid}): protein class "
                f"{v.protein_consequence_class!r} is inconsistent with "
                f"consequence {v.molecular_consequence!r}")

    # 4. A nonsense variant must not be annotated with a missense-style name,
    #    which is precisely how G542X and R117H were confused.
    for v in panel:
        if v.protein_consequence_class == "nonsense" and not (
                v.hgvs_p.endswith("Ter") or "Ter" in v.hgvs_p):
            problems.append(
                f"{v.legacy_name} ({v.rsid}): nonsense variant without a Ter "
                f"protein consequence ({v.hgvs_p!r})")

    # 5. Identity keys must be unique.
    seen: dict[tuple, str] = {}
    for v in panel:
        k = v.normalized_variant_key
        if k in seen:
            problems.append(
                f"duplicate identity key {k} shared by {seen[k]} and "
                f"{v.legacy_name}")
        seen[k] = v.legacy_name

    # 6. DUPLICATE BIOLOGICAL TARGETS. Two rows with the same protein
    #    consequence are one finding, however their DNA keys differ. At most
    #    one may count as an independent target.
    by_protein: dict[str, list[CFTRVariant]] = {}
    for v in panel:
        if v.hgvs_p:
            by_protein.setdefault(v.hgvs_p, []).append(v)
    for hp, group in by_protein.items():
        independent = [g for g in group if g.counts_as_independent_target]
        if len(independent) > 1:
            problems.append(
                f"protein consequence {hp} is claimed as an independent target "
                f"by {len(independent)} rows "
                f"({', '.join(g.rsid for g in independent)}); at most one may "
                f"count or one biological finding is counted twice")

    # 7. rsID must be unique per row.
    rs_seen: dict[str, str] = {}
    for v in panel:
        if v.rsid in rs_seen:
            problems.append(f"rsID {v.rsid} appears on two rows")
        rs_seen[v.rsid] = v.legacy_name

    # 8. A modifier-dependent row must actually carry its loci.
    for v in panel:
        if v.modifier.required and not v.modifier.loci:
            problems.append(
                f"{v.legacy_name}: modifier required but no loci recorded")

    # 9. Provenance is mandatory for anything that counts.
    for v in panel:
        if v.counts_as_independent_target and not v.source_provenance.strip():
            problems.append(f"{v.legacy_name}: no source_provenance")

    # 10. Every key must BE its own left-aligned form.
    #
    # `normalized_variant_key` claimed normalization it never performed. Three
    # records stored a valid-but-not-canonical representation, so the panel's
    # key and the back-fill's key were different strings for the same event and
    # a target could be registered under one while the caller wrote the other.
    if fasta_path:
        try:
            from core.variant_norm import Reference, normalize, NormalizationError
            with Reference(fasta_path) as ref:
                for v in panel:
                    try:
                        got = normalize(ref, v.chrom, v.pos, v.ref, v.alt)
                    except NormalizationError as e:
                        problems.append(f"{v.rsid} {v.legacy_name}: will not normalize ({e})")
                        continue
                    if got.key != (v.chrom, v.pos, v.ref, v.alt):
                        problems.append(
                            f"{v.rsid} {v.legacy_name}: key is not left-aligned -- "
                            f"stored {(v.chrom, v.pos, v.ref, v.alt)}, "
                            f"canonical {got.key}")
        except Exception as e:
            problems.append(f"left-alignment check unavailable: {e}")

    # 11. Length change must agree with the stated molecular consequence.
    #
    # rs121909001 was stored as a TWO-base deletion while claiming
    # `inframe_deletion` and `p.Phe508del`. A 2 bp deletion is a frameshift;
    # it cannot delete one residue. The REF check passed because the REF was
    # real -- it was the length that was wrong, and nothing compared it to the
    # consequence the record asserted.
    for v in panel:
        delta = len(v.ref) - len(v.alt)
        if delta == 0:
            continue
        inframe = (abs(delta) % 3 == 0)
        claims_inframe = "inframe" in (v.molecular_consequence or "").lower()
        claims_fs = "frameshift" in (v.molecular_consequence or "").lower()
        if claims_inframe and not inframe:
            problems.append(
                f"{v.rsid} {v.legacy_name}: claims {v.molecular_consequence} "
                f"but length change is {delta:+d} bp, which is a frameshift")
        if claims_fs and inframe:
            problems.append(
                f"{v.rsid} {v.legacy_name}: claims {v.molecular_consequence} "
                f"but length change is {delta:+d} bp, which is in-frame")

    return problems


def active_targets(panel=None) -> tuple[CFTRVariant, ...]:
    """Rows that count as independent carrier targets."""
    panel = CFTR_PANEL if panel is None else panel
    return tuple(v for v in panel if v.counts_as_independent_target)


def by_rsid(rsid: str, panel=None) -> CFTRVariant | None:
    panel = CFTR_PANEL if panel is None else panel
    for v in panel:
        if v.rsid == rsid:
            return v
    return None


def as_carrier_entries(panel=None, include_redundant: bool = True) -> list[dict]:
    """Emit the canonical panel in `core.carrier_variants.CARRIER_VARIANTS` shape.

    This is the ONLY way CFTR targets should reach the carrier module. The
    previous arrangement kept a second hand-written copy in `risk/carrier.py`,
    which drifted: the identities were corrected in one place while the clinical
    prose stayed swapped in the other, and the report contradicted itself for
    three separate passes. One source, emitted, not duplicated.

    `pathogenic_allele` carries a SENTINEL for indels rather than a letter.
    A multi-base deletion has no one-letter allele, and leaving a letter there
    let a dosage routine count something that means nothing for the variant.
    """
    panel = CFTR_PANEL if panel is None else panel
    alternates = alternate_query_keys(panel)
    out: list[dict] = []
    for v in panel:
        if v.status is PanelStatus.REDUNDANT_REPRESENTATION:
            # Emitted so the row is REPORTED, with an allele that can never be
            # counted. `_dose` returns None on "UNRESOLVED", so this lands in
            # `unresolved` -- never in `carriers` -- and one biological finding
            # still yields at most one positive.
            #
            # It is not promoted to a priceable equivalent of rs113993960 even
            # though both representations translate to Ile-Ile-Gly and are
            # therefore both p.Phe508del. The panel's own classification for
            # this record is "unresolved": no ClinVar record adjudicates
            # whether it is a distinct allele, and `classify_match` calls the
            # pair AMBIGUOUS by design. Unresolved identity does not get
            # clinical pricing, so the equivalence is documented and reported
            # rather than acted on.
            allele = "UNRESOLVED"
        elif v.dose_method == "alt_dosage":
            allele = "INDEL"          # dosage comes from the caller's ALT count
        else:
            allele = v.alt
        out.append({
            "rsid": v.rsid,
            "gene": GENE,
            "variant": v.legacy_name,
            "disease": v.disease,
            "inheritance": "autosomal recessive",
            "pathogenic_allele": allele,
            # which code a genotyping array writes for this indel's pathogenic allele ("D": the deletion, the shorter; "I": the insertion): see `core/carrier_variants.py`
            **({"array_indel_code": "D" if "del" in v.legacy_name.lower() else "I"}
               if allele == "INDEL" and ("del" in v.legacy_name.lower() or "ins" in v.legacy_name.lower()) else {}),
            "carrier_implication": v.carrier_implication,
            "affected_implication": v.affected_implication,
            **({"carrier_frequency": v.carrier_frequency}
               if v.carrier_frequency else {}),
            # Identity travels with the entry so a consumer never has to
            # re-derive it from the display name.
            "canonical_key": v.normalized_variant_key,
            # Alternate representations of the SAME biological event. Queried
            # so the finding is detected whichever one the caller wrote;
            # never a separate target, so it cannot be counted twice.
            "alternate_keys": alternates.get(v.rsid, ()),
            "clinvar_variation_id": v.clinvar_variation_id,
            "hgvs_c": v.hgvs_c,
            "hgvs_p": v.hgvs_p,
            "modifier_required": v.modifier.required,
            "modifier_blocks_pricing": v.modifier.blocks_pricing,
            "panel_status": v.status.value,
        })
    return out
