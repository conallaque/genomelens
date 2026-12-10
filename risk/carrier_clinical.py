# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two layers: what a variant IS, and what it MEANS in a given context.

WHY `(rsid, variant)` WAS NOT ENOUGH. It conflates a genomic fact with a
clinical interpretation, and the carrier table breaks it from both directions
at once:

  * ONE KEY, TWO BIOLOGICAL EVENTS. `rs80357906` carried two rows naming
    different variants -- BRCA1 185delAG and 5382insC, 66,965 bp apart. The
    repository's own reconciliation ledger classed this
    DUPLICATE_BIOLOGICAL_TARGET and stated that at most one could belong to
    the rsID, so one of the two rows was necessarily screening the wrong
    thing. FIXED 2026-09-22: 185delAG now sits under its own verified
    rs80357914. The one-to-many mapping below is kept anyway -- an rsID
    genuinely can annotate two variants, and a model that assumes otherwise
    cannot represent the next occurrence, which is how this one survived.
  * TWO KEYS, ONE BIOLOGICAL EVENT. `rs113993960` F508del and `rs121909001`
    "F508del (alternate representation)" name the same deletion.
  * ONE KEY, TWO ROWS, NO DIFFERENCE. `rs1799945` H63D appears twice under two
    spellings of the same disease; the ledger calls it a "redundant
    duplicate".
  * ONE KEY, TWO CLINICAL MEANINGS. `rs76763715` GBA N370S is a Gaucher
    disease carrier allele AND a Parkinson's susceptibility allele. Those are
    not one pathway with one actionability and one owner, and a single
    clinical state cannot express both -- so a `RECESSIVE_CARRIER` label
    silently suppresses the PD association.

Adding conditions to a flat dictionary cannot fix a key that is wrong in four
different directions. So:

    BiologicalVariant   intrinsic, keyed on a canonical event id
    ClinicalContext     (variant x disease) binding: owner, actionability, fit

One variant may carry several contexts; several rows may share one variant.
Intrinsic biology is declared once.

IDENTITY IS DECLARED, NOT ASSUMED. Each `identity_status` below is taken from
the repository's own allele-reconciliation ledger
(`data/allele_reconciliation.tsv`, `source == "carrier"`), which compares the
stored `pathogenic_allele` against GRCh38 plus-strand dbSNP and ClinVar. It is
hard-coded here rather than read at import: the ledger is untracked, and a
missing file must not silently upgrade an unverified variant to verified.
Regenerating it is `tools/build_allele_reconciliation.py`'s job.

WHAT THIS MODULE DOES NOT DO. It assigns no dollars and imports nothing from
`econ/`. It answers biology, state, actionability and ownership; economics
consumes the result through `econ.pathway.EconEligibility`.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

from collections.abc import Mapping

from core.clinical_state import (Actionability, ActionabilityAssessment,
                                 ClinicalState, GenotypeObservation,
                                 InheritanceMode, ParameterFit, PathwayOwner,
                                 PenetranceClass, PhaseState, Sex,
                                 SignificanceState, resolve_clinical_state)

# ── identity vocabulary, matching econ.pathway's gate ───────────────────────
VERIFIED = "identity_verified"
PARTIAL = "identity_partial"
CONFLICT = "identity_conflict"
UNKNOWN = "identity_unknown"

_LEDGER = "data/allele_reconciliation.tsv (source=carrier)"


@dataclass(frozen=True)
class BiologicalVariant:
    """Facts intrinsic to the variant, independent of any disease label."""

    canonical_id: str
    rsid: str
    gene: str
    stored_name: str
    mode: InheritanceMode
    penetrance: PenetranceClass
    significance: SignificanceState
    identity_status: str = UNKNOWN
    het_meaning: str = ""
    hom_meaning: str = ""
    requires: tuple[str, ...] = ()
    """Observations required before the genotype can be interpreted at all --
    sex/ploidy for an X-linked locus, poly-T phase for CFTR R117H."""

    also_rsids: tuple[str, ...] = ()
    """Other rsIDs naming the SAME event, merged into this declaration."""

    identity_note: str = ""
    source: str = ""

    @property
    def identity_permits_interpretation(self) -> bool:
        return self.identity_status == VERIFIED


@dataclass(frozen=True)
class ClinicalContext:
    """One (variant x disease) binding. May differ where the variant does not.

    `owner` is the field that prevents double counting: the carrier panel may
    DETECT a finding whose economics belong to PGx, HLA, gut or
    clinical_variants, and detecting is not owning.
    """

    context_id: str
    canonical_id: str
    disease: str
    owner: PathwayOwner
    het: ActionabilityAssessment = field(
        default_factory=ActionabilityAssessment)
    hom: ActionabilityAssessment = field(
        default_factory=ActionabilityAssessment)
    parameter_fit: ParameterFit = ParameterFit.NOT_APPLICABLE
    table_rows: tuple[str, ...] = ()
    """The `CARRIER_VARIANTS` rows this context speaks for, by disease string.
    Two rows sharing one context is the redundancy being recorded."""

    context_mode: InheritanceMode | None = None
    """The inheritance MODEL for this variant in THIS disease, when it
    differs from the variant's primary model.

    This is not duplicated biology -- it is the point of the two-layer split.
    GBA N370S is one molecular event, inherited recessively FOR GAUCHER
    DISEASE and acting as a susceptibility allele FOR PARKINSON'S. The mode is
    therefore a property of the (variant, disease) pair, not of the variant
    alone. Leaving this None means "use the variant's primary model", which is
    the case for 48 of 50 contexts."""

    context_penetrance: PenetranceClass | None = None
    notes: str = ""


def _v(cid, rsid, gene, name, mode, pen, sig, ident, het, hom,
       *, requires=(), also=(), inote="", src="") -> BiologicalVariant:
    return BiologicalVariant(cid, rsid, gene, name, mode, pen, sig, ident,
                             het, hom, requires, also, inote, src)


M, P, S = InheritanceMode, PenetranceClass, SignificanceState
A, F, O = Actionability, ParameterFit, PathwayOwner


def _a(act, basis="", src="", trigger="") -> ActionabilityAssessment:
    return ActionabilityAssessment(act, basis, src, trigger)


# ══════════════════════════════════════════════════════════════════════════
# LAYER A — CANONICAL BIOLOGICAL VARIANTS
# ══════════════════════════════════════════════════════════════════════════

_VARIANTS: tuple[BiologicalVariant, ...] = (
    # ── iron ────────────────────────────────────────────────────────────
    _v("HFE:p.C282Y", "rs1800562", "HFE", "C282Y",
       M.AUTOSOMAL_RECESSIVE, P.INCOMPLETE, S.PATHOGENIC, VERIFIED,
       "one copy: not a disease genotype; iron indices typically normal",
       "two copies: the established iron-overload genotype, though clinical "
       "penetrance is partial and biochemical expression precedes disease",
       src="GeneReviews HFE-HH; ledger CORRECT"),
    _v("HFE:p.H63D", "rs1799945", "HFE", "H63D",
       M.AUTOSOMAL_RECESSIVE, P.LOW_OR_UNKNOWN, S.MILD_OR_MODIFYING, VERIFIED,
       "one copy: a modifying allele, not a carrier state for a disease",
       "two copies: not accepted as a cause of clinical iron overload on its "
       "own",
       inote="ledger: 'rsID listed 2 times with the same variant label' -- "
             "one biological variant, two redundant table rows. The "
             "duplicate row was REMOVED from CARRIER_VARIANTS: it differed "
             "only in the disease spelling, '(mild)' against '(mild "
             "variant)', and emitted a second identical carrier record. "
             "This declaration now speaks for one row.",
       src="GeneReviews HFE-HH; ledger CORRECT + DUPLICATE_BIOLOGICAL_TARGET"),

    # ── thrombophilia ───────────────────────────────────────────────────
    _v("F5:p.R506Q", "rs6025", "F5", "Factor V Leiden (R506Q)",
       M.AUTOSOMAL_DOMINANT, P.INCOMPLETE, S.RISK_ALLELE, VERIFIED,
       "one copy: a thrombophilia risk factor; most heterozygotes never have "
       "a VTE event",
       "two copies: substantially higher relative risk, still not a "
       "diagnosis",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter A; now the plus-strand GRCh38 ALT T of F5 c.1601G>A p.R534Q (legacy R506Q), checked against dbSNP SPDI and the ledger's recommended action",
       src="Rosendaal, Factor V Leiden reviews; ledger severity 2"),
    _v("F2:c.*97G>A", "rs1799963", "F2", "Prothrombin G20210A",
       M.AUTOSOMAL_DOMINANT, P.INCOMPLETE, S.RISK_ALLELE, VERIFIED,
       "one copy: a modest thrombophilia risk factor",
       "two copies: higher risk, still probabilistic",
       src="GeneReviews prothrombin thrombophilia; ledger CORRECT"),

    # ── neuro / dermatology susceptibility ──────────────────────────────
    _v("TREM2:p.R47H", "rs75932628", "TREM2", "R47H",
       M.SUSCEPTIBILITY, P.NOT_APPLICABLE, S.RISK_ALLELE, VERIFIED,
       "one copy: raises late-onset Alzheimer's risk; not deterministic",
       "two copies: rare; risk estimate not separately established here",
       src="TREM2 LOAD association literature; ledger CORRECT"),
    _v("FLG:p.R501X", "rs61816761", "FLG", "R501X",
       M.SEMI_DOMINANT, P.MODERATE, S.PATHOGENIC, VERIFIED,
       "one copy: ichthyosis vulgaris / atopic dermatitis predisposition, "
       "variable",
       "two copies: more consistent ichthyosis vulgaris phenotype",
       src="FLG null-allele atopy literature; ledger CORRECT"),

    # ── cancer moderate-penetrance ──────────────────────────────────────
    _v("CHEK2:p.I157T", "rs17879961", "CHEK2", "I157T",
       M.AUTOSOMAL_DOMINANT, P.MODERATE, S.RISK_ALLELE, VERIFIED,
       "one copy of I157T: a moderate-risk allele, relative risk well below "
       "the truncating-CHEK2 range",
       "two copies: rare; not separately characterized here",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter C; now the plus-strand GRCh38 ALT G of CHEK2 c.470T>C p.I157T, checked against dbSNP SPDI and the ledger's recommended action",
       src="Cybulski CHEK2 I157T series; ledger severity 2"),

    # ── HLA tags ────────────────────────────────────────────────────────
    _v("HLA-B27:tag", "rs4349859", "HLA-B*27 region", "HLA-B*27 proxy",
       M.SUSCEPTIBILITY, P.NOT_APPLICABLE, S.RISK_ALLELE, CONFLICT,
       "tag positive: raises ankylosing spondylitis / AAU risk; most "
       "carriers are unaffected",
       "two copies of the tag: no separately established increment here",
       requires=("HLA imputation or typing to move beyond a tag",),
       inote="ledger GENE_MISMATCH (severity 4): a tag SNP in the region, "
             "not the HLA-B allele itself",
       src="HLA-B*27 / AS association literature; ledger severity 4"),
    _v("HLA-B5701:tag", "rs763035", "HLA-B*57:01 (proxy)", "B*57:01 tag",
       M.PGX_HAPLOTYPE, P.NOT_APPLICABLE, S.PGX_RELEVANT, PARTIAL,
       "tag positive: abacavir hypersensitivity risk; a single positive copy "
       "is a prescribing contraindication, which is a drug rule and not a "
       "dosage statement",
       "two copies: the same prescribing consequence",
       requires=("HLA-B typing or validated imputation",),
       inote="ledger UNRESOLVED sentinel and 'record declares itself a "
             "tag/proxy rather than the causal variant'. A documented proxy "
             "is not a verified identity.",
       src="FDA abacavir label; CPIC HLA-B*57:01 guideline; ledger severity 6"),
    _v("HLA-DQA1:DQ2.5tag", "rs2187668", "HLA-DQA1", "DQ2.5 tag",
       M.SUSCEPTIBILITY, P.NOT_APPLICABLE, S.RISK_ALLELE, PARTIAL,
       "tag positive: celiac permissive haplotype; necessary but far from "
       "sufficient. Its real clinical use is the NEGATIVE predictive value",
       "two copies: higher risk gradient",
       inote="ledger SOURCE_DISAGREEMENT (severity 6): two tables give two "
             "answers, so which allele is screened depends on the code path",
       src="Celiac HLA association literature; ledger severity 6"),
    _v("HLA-DQB1:DQ8tag", "rs7454108", "HLA-DQB1", "DQ8 tag",
       M.SUSCEPTIBILITY, P.NOT_APPLICABLE, S.RISK_ALLELE, VERIFIED,
       "tag positive: second celiac permissive haplotype",
       "two copies: higher risk gradient",
       src="Celiac HLA association literature; ledger CORRECT"),

    # ── autoimmunity susceptibility ─────────────────────────────────────
    _v("PTPN22:p.R620W", "rs2476601", "PTPN22", "R620W",
       M.SUSCEPTIBILITY, P.NOT_APPLICABLE, S.RISK_ALLELE, CONFLICT,
       "one copy: a shared-autoimmunity risk allele across T1D, RA, lupus "
       "and Graves'; no intervention follows from it",
       "two copies: larger risk factor, still not a diagnosis of anything",
       inote="ledger REF_AS_PATHOGENIC (severity 1): the stored allele IS the "
             "GRCh38 reference, so a homozygous-reference genome scores two "
             "copies and every possible genotype screens positive",
       src="PTPN22 autoimmunity GWAS literature; ledger severity 1"),

    # ── hemoglobinopathies ──────────────────────────────────────────────
    _v("HBB:p.E6V", "rs334", "HBB", "HbS (Glu6Val)",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: sickle cell trait -- not a disease, with narrow "
       "exceptions under extreme hypoxic stress",
       "two copies: sickle cell anemia (HbSS)",
       src="GeneReviews sickle cell disease; ledger CORRECT"),
    _v("HBB:p.E6K", "rs33930165", "HBB", "HbC (Glu6Lys)",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: HbC trait, clinically silent alone",
       "two copies: HbCC, a mild hemolytic anemia; in trans with HbS it is "
       "HbSC disease",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter A; now the plus-strand GRCh38 ALT T of HBB c.19G>A p.E7K (legacy E6K), checked against dbSNP SPDI and the ledger's recommended action",
       src="GeneReviews HbC; ledger severity 2"),
    _v("HBB:p.Q39X", "rs11549407", "HBB", "Codon 39 (Q39X) beta-thal",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, PARTIAL,
       "one copy: beta-thalassemia trait",
       "two copies: beta-thalassemia major",
       inote="ledger SOURCE_DISAGREEMENT (severity 6)",
       src="GeneReviews beta-thalassemia; ledger severity 6"),

    # ── AAT, codominant ─────────────────────────────────────────────────
    _v("SERPINA1:p.E342K", "rs28929474", "SERPINA1", "Z allele (Glu342Lys)",
       M.AUTOSOMAL_CODOMINANT, P.HIGH, S.PATHOGENIC, VERIFIED,
       "MZ: an intermediate AAT level. Not a silent carrier and not the ZZ "
       "phenotype -- the risk is conditional on smoking and inhalational "
       "exposure",
       "ZZ: alpha-1 antitrypsin deficiency, with emphysema and liver risk",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter A; now the plus-strand GRCh38 ALT T of SERPINA1 c.1096G>A p.E366K (legacy E342K), checked against dbSNP SPDI and the ledger's recommended action",
       src="ATS/ERS alpha-1 statement; GeneReviews AATD; ledger severity 2"),
    _v("SERPINA1:p.E264V", "rs17580", "SERPINA1", "S allele (Glu264Val)",
       M.AUTOSOMAL_CODOMINANT, P.MODERATE, S.MILD_OR_MODIFYING, VERIFIED,
       "MS: a mildly reduced AAT level, generally not clinically "
       "significant alone",
       "SS: mildly reduced levels; SZ compound is the clinically relevant "
       "combination",
       src="ATS/ERS alpha-1 statement; ledger CORRECT"),

    # ── metabolic, newborn-screened ─────────────────────────────────────
    _v("PAH:p.R408W", "rs5030858", "PAH", "R408W",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, PARTIAL,
       "one copy: PKU carrier, unaffected",
       "two copies: classical phenylketonuria",
       inote="ledger SOURCE_DISAGREEMENT (severity 6)",
       src="GeneReviews PAH deficiency; ledger severity 6"),
    _v("PAH:p.R261Q", "rs5030849", "PAH", "R261Q",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: PKU carrier, unaffected",
       "two copies: phenylketonuria (R261Q is often BH4-responsive)",
       inote="re-identified 2026-09-26: the declaration named c.1066-11G>A "
             "and the panel IVS12+1G>A, but rs5030849 is c.782G>A p.R261Q "
             "(dbSNP SPDI 12:102852875 C>T); plus-strand ALT T",
       src="GeneReviews PAH deficiency; dbSNP rs5030849"),
    _v("GALT:p.Q188R", "rs75391579", "GALT", "Q188R",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: galactosemia carrier",
       "two copies: classical galactosemia",
       src="GeneReviews classic galactosemia; ledger CORRECT"),
    _v("BCKDHA:p.Y393N", "rs121964939", "BCKDHA", "Y393N",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, CONFLICT,
       "one copy: MSUD carrier",
       "two copies: maple syrup urine disease",
       inote="ledger GENE_MISMATCH;PROTEIN_CONSEQUENCE_MISMATCH (severity 4)",
       src="GeneReviews MSUD; ledger severity 4"),
    _v("BCKDHA:p.Y438N", "rs137852870", "BCKDHA", "Y438N (c.1312T>A; Y393N in older papers)",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: MSUD carrier",
       "two copies: classical maple syrup urine disease",
       inote="E-174 (2026-11-28): BCKDHA c.1312T>A, p.Tyr438Asn, rs137852870, GRCh38 chr19:41,424,582 T>A; ClinVar VCV000100009 Pathogenic/Likely pathogenic, two stars, no conflict",
       src="Puffenberger 2003 (PMID 12888983); Morton 2002 (PMID 12042535)"),
    _v("BCKDHB:p.R183P", "rs79761867", "BCKDHB", "R183P (c.548G>C)",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: MSUD carrier",
       "two copies: maple syrup urine disease",
       inote="E-174 (2026-11-28): BCKDHB c.548G>C, p.Arg183Pro, rs79761867, GRCh38 chr6:80,168,945 G>C; ClinVar VCV000011937 Pathogenic/Likely pathogenic, two stars, no conflict",
       src="Edelmann 2001 (PMID 11509994); Morton 2002 (PMID 12042535)"),
    _v("ACADM:p.K304E", "rs77931234", "ACADM", "K304E",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: MCAD deficiency carrier",
       "two copies: MCAD deficiency -- fasting avoidance is decisive and the "
       "condition is on newborn-screening panels",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter C; now the plus-strand GRCh38 ALT G of ACADM c.985A>G p.K329E (legacy K304E), checked against dbSNP SPDI and the ledger's recommended action",
       src="GeneReviews MCADD; ledger severity 2"),
    _v("BTD:p.Q456H", "rs80338685", "BTD", "Q456H",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: biotinidase deficiency carrier",
       "two copies: profound biotinidase deficiency, treatable with oral "
       "biotin",
       inote="re-keyed 2026-10-06: the row was labeled Q456H on rs80338686, "
             "which is p.Arg518Ser/Cys. Q456H is the legacy NM_000060 "
             "numbering of NM_001370658.1 p.Gln436His, c.1308A>C, rs80338685, "
             "GRCh38 3:15645224 A>C (ClinVar VCV000001902, "
             "Pathogenic/Likely pathogenic, multiple submitters, no conflicts)",
       src="GeneReviews biotinidase deficiency; ClinVar VCV000001902"),
    _v("ALDOB:p.A149P", "rs1800546", "ALDOB", "A149P",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: hereditary fructose intolerance carrier",
       "two copies: HFI -- dietary fructose exclusion is the treatment",
       inote="resolved 2026-10-06: ALDOB is minus-strand, c.448G>C p.Ala150Pro "
             "(legacy A149P) is the plus-strand C>G; GRCh38 REF C checked "
             "against the FASTA; ClinVar VCV000000464 Pathogenic/Likely "
             "pathogenic, multiple submitters, no conflicts",
       src="GeneReviews HFI; ClinVar VCV000000464"),

    # ── lysosomal / storage ─────────────────────────────────────────────
    _v("GBA:p.N370S", "rs76763715", "GBA", "N370S",
       M.AUTOSOMAL_RECESSIVE, P.MODERATE, S.PATHOGENIC, VERIFIED,
       "one copy: Gaucher carrier AND an established Parkinson's disease "
       "susceptibility allele -- two different clinical consequences of one "
       "genotype",
       "two copies: Gaucher disease type 1, for which enzyme replacement and "
       "substrate reduction exist",
       src="GeneReviews Gaucher; GBA-PD association literature; ledger CORRECT"),
    _v("GBA:p.L444P", "rs421016", "GBA", "L444P",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: Gaucher carrier AND a Parkinson's susceptibility allele, "
       "with a larger reported PD effect than N370S",
       "two copies: neuronopathic Gaucher (type 2/3)",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter C; now the plus-strand GRCh38 ALT G of GBA1 c.1448T>C p.L483P (legacy L444P), checked against dbSNP SPDI and the ledger's recommended action",
       src="GeneReviews Gaucher; GBA-PD literature; ledger severity 2"),
    _v("HEXA:c.1274_1277dup", "rs387906309", "HEXA", "1278insTATC",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: Tay-Sachs carrier -- the classical reproductive-screening "
       "indication",
       "two copies: infantile Tay-Sachs disease, for which no "
       "disease-modifying therapy exists",
       src="GeneReviews HEXA disorders; ledger CORRECT"),
    _v("SMPD1:p.R608del", "rs120074118", "SMPD1", "R608del",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: acid sphingomyelinase deficiency carrier",
       "two copies: ASMD type A/B; enzyme replacement now exists for the "
       "non-neuronopathic form",
       src="GeneReviews ASMD; ledger CORRECT"),
    _v("ASPA:p.E285A", "rs28940279", "ASPA", "E285A",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: Canavan disease carrier",
       "two copies: Canavan disease; no disease-modifying therapy",
       src="GeneReviews Canavan; ledger CORRECT"),

    # ── inflammatory / hepatic ──────────────────────────────────────────
    _v("MEFV:p.M694V", "rs61752717", "MEFV", "M694V",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: FMF is inherited recessively, though some heterozygotes "
       "have attenuated attacks",
       "two copies: familial Mediterranean fever; colchicine both controls "
       "attacks and prevents AA amyloidosis",
       src="GeneReviews FMF; EULAR FMF recommendations; ledger CORRECT"),
    _v("MEFV:p.V726A", "rs28940579", "MEFV", "V726A",
       M.AUTOSOMAL_RECESSIVE, P.MODERATE, S.PATHOGENIC, VERIFIED,
       "one copy: milder FMF allele; commonly seen in compound "
       "heterozygotes with M694V",
       "two copies: FMF, typically milder than M694V homozygosity",
       src="GeneReviews FMF; ledger CORRECT"),
    _v("ATP7B:p.H1069Q", "rs76151636", "ATP7B", "H1069Q",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: Wilson disease carrier",
       "two copies: Wilson disease -- chelation or zinc is decisive and "
       "untreated disease is fatal",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter A; now the plus-strand GRCh38 ALT T of ATP7B c.3207C>A p.H1069Q, checked against dbSNP SPDI and the ledger's recommended action",
       src="GeneReviews Wilson disease; AASLD guidance; ledger severity 2"),
    _v("ATP7B:p.K832R", "rs1061472", "ATP7B", "K832R",
       M.AUTOSOMAL_RECESSIVE, P.LOW_OR_UNKNOWN, S.UNCERTAIN_SIGNIFICANCE,
       VERIFIED,
       "one copy: significance uncertain; commonly reported as a "
       "polymorphism rather than a disease allele",
       "two copies: not established as causing Wilson disease alone",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter G; now the plus-strand GRCh38 ALT C of ATP7B c.2495A>G p.K832R, checked against dbSNP SPDI and the ledger's recommended action",
       src="ATP7B variant databases; ledger severity 2"),

    # ── X-linked ────────────────────────────────────────────────────────
    _v("G6PD:p.V68M", "rs1050828", "G6PD", "V68M (A- variant)",
       M.X_LINKED_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "heterozygous female: variable expression through skewed "
       "X-inactivation -- deficient heterozygotes exist, so this is not a "
       "silent carrier state",
       "hemizygous male or homozygous female: G6PD deficiency, where "
       "avoiding oxidative drugs and fava beans prevents acute hemolysis",
       requires=("sex or ploidy: one ALT allele on chrX is a hemizygous "
                 "affected male or a heterozygous female, and nothing "
                 "downstream can tell them apart",),
       src="CPIC/G6PD guidance; GeneReviews G6PD deficiency; ledger CORRECT"),

    # ── high-penetrance dominant cancer ─────────────────────────────────
    _v("BRCA1:185delAG", "rs80357914", "BRCA1", "185delAG (AJ founder)",
       M.AUTOSOMAL_DOMINANT, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: high lifetime breast and ovarian cancer risk; the "
       "at-risk individual is the person sequenced",
       "two copies: not a described human phenotype at these founder alleles",
       requires=("indel-capable calling: single-base allele fields cannot "
                 "represent this event",),
       inote="RESOLVED 2026-09-22. This row previously sat under rs80357906 "
             "with identity CONFLICT, the ledger's DUPLICATE_BIOLOGICAL_TARGET "
             "(severity 6): one rsID standing for two variants 66,965 bp "
             "apart, so one row was necessarily screening the wrong thing. "
             "185delAG is rs80357914 -- agreed by three independent sources: "
             "dbSNP SPDI NC_000017.11:43124027:CTCT:CT; left-alignment "
             "against reference/genome/GRCh38.fa (context GGGACACTCTAAGATT) "
             "giving 1-based 43124027 ACT>A after trimming the shared CT; and "
             "this repository's own tests/unit/test_variant_identity_contract "
             "which declared 17:43124027 ACT>A rs80357914 before the panel "
             "carried it. BRCA1 is minus-strand, so the clinical name's "
             "deleted AG is plus-strand CT = revcomp(AG). Identity is "
             "VERIFIED because the only stated basis for CONFLICT was the "
             "shared rsID, and the coordinate row states explicit REF/ALT "
             "(ACT>A) -- the same standard under which the ledger rated the "
             "5382insC coordinate row CORRECT. The ledger's rs80357906 "
             "DUPLICATE_BIOLOGICAL_TARGET rows describe the pre-fix tree and "
             "are superseded by this entry. "
             "PER-ALT IDENTITY, ESTABLISHED 2026-11-24 (lane B, phase 3): "
             "rs80357914 is MULTIALLELIC. dbSNP registers CTCT>CT (this "
             "two-base deletion: ClinVar VID 17662, NM_007294.4(BRCA1):"
             "c.68_69del, p.Glu23fs, Pathogenic, reviewed by expert panel; the "
             "record's own cross-references name it BIC 185delAG and OMIM "
             "113705.0003) AND CTCT>CTCTCT (a two-base duplication: VID "
             "55667, c.68_69dup, p.Cys24fs, also Pathogenic, a different "
             "variant that this panel does not screen). "
             "data/multiallelic_intent.tsv now records both of this rsID's "
             "rows INTENT_CONFIRMED / IDENTITY_VERIFIED: the coordinate row "
             "because the stored ACT>A laid against the named CTCT>CT is the "
             "same edit (decided from the two records alone, no reference "
             "file), and the panel's 'DEL' because the site has exactly one "
             "deletion ALT, it has a named record, and that coordinate backs "
             "it. The duplication is never claimed. This closes "
             "BRCA1_185DELAG_PER_ALT_INTENT_UNDECLARED: the ClinVar "
             "confirmation the blocker asked for, not an argument from the "
             "name.",
       src="NCCN genetic/familial high-risk assessment; dbSNP rs80357914; "
           "GRCh38 left-alignment; repo variant-identity contract"),
    _v("BRCA1:5382insC", "rs80357906", "BRCA1", "5382insC (Slavic founder)",
       M.AUTOSOMAL_DOMINANT, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: high lifetime breast and ovarian cancer risk",
       "two copies: not a described human phenotype",
       requires=("indel-capable calling",),
       inote="Formerly shared rs80357906 with BRCA1:185delAG, which is why "
             "both carried identity CONFLICT. 185delAG moved to its own "
             "verified rs80357914 on 2026-09-22, so this rsID now stands for "
             "exactly one biological event. The ledger rates this variant's "
             "coordinate row (T>TG) CORRECT against GRCh38 plus-strand dbSNP.",
       src="NCCN high-risk assessment; ledger carrier_coordinates CORRECT"),
    _v("BRCA2:6174delT", "rs80359550", "BRCA2", "6174delT (AJ founder)",
       M.AUTOSOMAL_DOMINANT, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: high breast, ovarian and prostate cancer risk",
       "two copies: not a described human phenotype",
       requires=("indel-capable calling",),
       inote="ledger: indel correctly encoded with a non-base sentinel; "
             "ClinVar Pathogenic (S1982fs). Identity is sound -- what is "
             "missing is the ability to CALL it, which is an evidence "
             "question, not an identity one",
       src="NCCN high-risk assessment; ledger CORRECT"),
    _v("MLH1:Lynch-splice", "rs63750449", "MLH1", "Lynch splice variant",
       M.AUTOSOMAL_DOMINANT, P.HIGH, S.IDENTITY_BLOCKED, UNKNOWN,
       "one copy: Lynch syndrome, if the variant were what the row claims",
       "two copies: not applicable",
       inote="ledger SOURCE_DISAGREEMENT;UNRESOLVED with the carrier allele "
             "stored as the sentinel 'UNRESOLVED'; snp_database stores the "
             "REFERENCE base as pathogenic (REF_AS_PATHOGENIC, "
             "false_positive_risk=high), so a homozygous-reference genome "
             "would score two copies. The ledger also records that ClinVar "
             "describes this position as p.Lys618 MISSENSE "
             "(Benign/Likely benign/Conflicting), not a splice variant -- so "
             "the row's own rarity and pathogenicity claim is contradicted.",
       src="ledger severity 1/6; ClinVar position record"),

    # ── lipids ──────────────────────────────────────────────────────────
    _v("APOB:p.R3500Q", "rs5742904", "APOB", "R3500Q (FDB)",
       M.AUTOSOMAL_DOMINANT, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: familial defective apolipoprotein B -- lifelong LDL "
       "elevation for which statin therapy and cascade screening are "
       "indicated",
       "two copies: rare, more severe hypercholesterolemia",
       inote="repaired 2026-09-26: the panel stored the minus-strand letter A; now the plus-strand GRCh38 ALT T of APOB c.10580G>A p.R3527Q (legacy R3500Q), checked against dbSNP SPDI and the ledger's recommended action",
       src="Familial hypercholesterolemia guidance; ledger severity 2"),

    # ── hematology dominant ─────────────────────────────────────────────
    _v("SLC4A1:HS-unnamed", "rs121912745", "SLC4A1",
       "Hereditary Spherocytosis",
       M.AUTOSOMAL_DOMINANT, P.LOW_OR_UNKNOWN, S.UNCERTAIN_SIGNIFICANCE,
       PARTIAL,
       "one copy: hereditary spherocytosis is usually dominant, but this row "
       "names no specific variant",
       "two copies: not interpretable without a named variant",
       inote="The `variant` field holds a DISEASE NAME, not a variant "
             "designation, so there is no protein change to verify. The "
             "carrier row's allele does match the intended ALT per the "
             "ledger; snp_database stores the complement, which the ledger "
             "identifies as R589S, and assigns the rsID to ANK1 rather than "
             "SLC4A1 (GENE_MISMATCH).",
       src="GeneReviews hereditary spherocytosis; ledger severity 6"),

    # ── complex ─────────────────────────────────────────────────────────
    _v("IRF6:cleft-assoc", "rs642961", "IRF6", "Cleft lip / palate",
       M.COMPLEX, P.NOT_APPLICABLE, S.RISK_ALLELE, VERIFIED,
       "one copy: a small shift in nonsyndromic cleft risk within a "
       "multifactorial architecture",
       "two copies: a larger shift; still multifactorial",
       inote="resolved 2026-10-06: the associated allele is A (Rahimov 2008, "
             "Nat Genet 40:1341; GWAS Catalog orofacial clefts), which is also "
             "the GRCh38 reference base, so dosage is oriented against the "
             "reference rather than read from an ALT count",
       src="Rahimov 2008 Nat Genet 40:1341; GWAS Catalog"),

    # ── CFTR ────────────────────────────────────────────────────────────
    _v("CFTR:p.F508del", "rs113993960", "CFTR", "F508del",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: CF carrier, unaffected",
       "two copies: cystic fibrosis; CFTR modulator therapy is indicated",
       also=("rs121909001",),
       inote="`rs121909001` is carried in the table as 'F508del (alternate "
             "representation)' and names the SAME deletion. Merged here: two "
             "rsIDs, one biological event -- the inverse of the rs80357906 "
             "case, and equally invisible to `(rsid, variant)` keying.",
       src="GeneReviews CF; CFF care guidelines; ledger CORRECT"),
    _v("CFTR:p.G85E", "rs75961395", "CFTR", "G85E",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: CF carrier", "two copies: cystic fibrosis",
       src="GeneReviews CF; ledger CORRECT"),
    _v("CFTR:p.R117H", "rs78655421", "CFTR", "R117H",
       M.AUTOSOMAL_RECESSIVE, P.LOW_OR_UNKNOWN, S.MODIFIER_DEPENDENT,
       VERIFIED,
       "one copy: consequence depends on the poly-T tract in cis. R117H-5T "
       "can cause CF; R117H-7T is usually mild or non-CF-causing",
       "two copies: still modifier-dependent -- dosage does not resolve what "
       "the allele does",
       requires=("poly-T (5T/7T/9T) tract phase in cis, which this pipeline "
                 "does not observe",),
       inote="Allele identity is CORRECT per the ledger. The block is "
             "biological, not identity: without poly-T phase the allele's "
             "consequence is undetermined.",
       src="CFF/ACMG R117H poly-T guidance; ledger CORRECT"),
    _v("CFTR:394delTT", "rs121908769", "CFTR", "394delTT",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, PARTIAL,
       "one copy: CF carrier", "two copies: cystic fibrosis",
       inote="ledger SOURCE_DISAGREEMENT (severity 6)",
       src="GeneReviews CF; ledger severity 6"),
    _v("CFTR:p.G542X", "rs113993959", "CFTR", "G542X",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: CF carrier", "two copies: cystic fibrosis",
       src="GeneReviews CF; ledger CORRECT"),
    _v("CFTR:p.W1282X", "rs77010898", "CFTR", "W1282X",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: CF carrier", "two copies: cystic fibrosis",
       src="GeneReviews CF; ledger CORRECT"),
    _v("CFTR:p.N1303K", "rs80034486", "CFTR", "N1303K",
       M.AUTOSOMAL_RECESSIVE, P.HIGH, S.PATHOGENIC, VERIFIED,
       "one copy: CF carrier", "two copies: cystic fibrosis",
       src="GeneReviews CF; ledger CORRECT"),
)

BIOLOGICAL_VARIANTS: dict[str, BiologicalVariant] = {
    v.canonical_id: v for v in _VARIANTS}
assert len(BIOLOGICAL_VARIANTS) == len(_VARIANTS), "canonical_id collision"

# rsID -> canonical ids. One-to-many in BOTH directions, which is the point.
RSID_TO_CANONICAL: dict[str, tuple[str, ...]] = {}
for _v_ in _VARIANTS:
    for _r in (_v_.rsid,) + _v_.also_rsids:
        RSID_TO_CANONICAL[_r] = RSID_TO_CANONICAL.get(_r, ()) + (_v_.canonical_id,)


# ══════════════════════════════════════════════════════════════════════════
# LAYER B — CLINICAL CONTEXTS
# ══════════════════════════════════════════════════════════════════════════
#
# One binding per (variant x disease). Actionability is declared PER ZYGOSITY
# because that is where it actually differs: MEFV M694V homozygosity is a
# colchicine indication that prevents AA amyloidosis, while M694V
# heterozygosity is a reproductive finding. One number for both -- which is
# what the condition-anchored engine produced -- is wrong in both directions.
#
# OWNERSHIP IS MEASURED, NOT ASSUMED. Each `owner` below was checked against
# the module that actually handles the target: `pgx/hla.py` for the HLA tags,
# `wellness/gut_health.py` for celiac DQ2/DQ8, `wellness/immunogenetics.py`
# for PTPN22, `risk/clinical_variants.py` for BRCA1/BRCA2/MLH1/APOB.

_ALREADY_NBS = ("The condition is on standard newborn-screening panels, so "
                "an adult genomic report is not the ascertaining test and "
                "cannot claim the averted burden.")
_REPRO = ("Carrier status bears on a reproductive decision, which the "
          "reproductive arm owns and does not monetize.")
_EGAPP = ("EGAPP (PMID:21150787) recommends AGAINST testing asymptomatic "
          "relatives for primary prophylaxis: GeneReviews NBK1368 puts major "
          "bleeding on anticoagulation at 1-3%/yr against a <1%/yr thrombosis "
          "rate, so the harm arm dominates and booking a benefit inverts the "
          "evidence.")

_CONTEXTS: tuple[ClinicalContext, ...] = (
    # ── iron ────────────────────────────────────────────────────────────
    ClinicalContext(
        "ctx:HFE-HH1", "HFE:p.C282Y",
        "Hereditary Hemochromatosis (HH, type 1)", O.CARRIER,
        het=_a(A.NO_KNOWN_INTERVENTION,
               "C282Y heterozygosity does not require iron monitoring.",
               "GeneReviews HFE-HH"),
        hom=_a(A.GUIDELINE_INDICATED,
               "C282Y homozygosity with raised ferritin/transferrin "
               "saturation is monitored, and phlebotomy prevents organ "
               "damage before it occurs.",
               "GeneReviews HFE-HH; AASLD guidance"),
        parameter_fit=F.DISEASE_POPULATION_PROXY,
        table_rows=("Hereditary Hemochromatosis (HH, type 1)",),
        notes="THE ONE live carrier valuation, and it is double-counted. "
              "`INTERACTION_ECONOMICS` carries a second HFE C282Y homozygous "
              "record; the pre-registry dedup keys on a display string, so "
              "'hfe c282y homozygous' and 'hfe c282y/c282y' do not collide "
              "and one genotype books $1,560 twice ($3,120). Both records "
              "route to the same 'IronOverload' anchor, which is what makes "
              "it visible. Reachable, not hypothetical: "
              "`pgx/interactions.py` emits the interaction title for any "
              "C282Y homozygote, and both rsIDs are standard chip content.\n"
              "\n"
              "PARAMETER FIT IS A PROXY, NOT STATE-SPECIFIC. The $1,560 is "
              "0.2 x 0.3 x 0.65 x $40,000: a generic "
              "`baseline_event_probability`, a generic `actionable_rrr`, a "
              "generic screening adherence, and only the "
              "`coi_iron_overload` anchor carrying any hemochromatosis "
              "content. One of four factors is condition-specific, and the "
              "0.2 is not C282Y penetrance -- `pgx/interactions.py` states "
              "25-60% in its own prose. So the chain that converts a "
              "disease-population cost into the value of identifying a "
              "pre-disease genotype is generic, which is what "
              "DISEASE_POPULATION_PROXY names."),
    ClinicalContext(
        "ctx:HFE-mild", "HFE:p.H63D",
        "Hereditary Hemochromatosis (mild variant)", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, "A modifying allele.",
               "GeneReviews HFE-HH"),
        hom=_a(A.BELOW_ACTIONABILITY_THRESHOLD,
               "H63D homozygosity is not accepted as a cause of clinical "
               "iron overload on its own.", "GeneReviews HFE-HH"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Hereditary Hemochromatosis (mild variant)",),
        notes="ONE table row, one context. There were two, differing only in "
              "the disease spelling '(mild)' against '(mild variant)'; the "
              "ledger called them a redundant duplicate and the second row "
              "has been removed, because one dosage emitted two identical "
              "carrier records. Nothing about the biology differs."),

    # ── thrombophilia: kept retired ─────────────────────────────────────
    ClinicalContext(
        "ctx:F5-VTE", "F5:p.R506Q",
        "Venous Thromboembolism (VTE) Susceptibility", O.NONE,
        het=_a(A.GUIDELINE_RECOMMENDS_AGAINST, _EGAPP, "EGAPP 2011"),
        hom=_a(A.CONDITIONAL_ON_CONTEXT,
               "Homozygosity carries higher relative risk, and management "
               "still changes only around a trigger.",
               "GeneReviews NBK1368", trigger="surgery, pregnancy, estrogen"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Venous Thromboembolism (VTE) Susceptibility",),
        notes="Retired in c5ec421 and kept retired. No VTE parameter exists "
              "in the closed vocabulary, and the arterial CAD/MACE anchor it "
              "previously borrowed models the wrong disease."),
    ClinicalContext(
        "ctx:F2-VTE", "F2:c.*97G>A",
        "Venous Thromboembolism (VTE) Susceptibility", O.NONE,
        het=_a(A.GUIDELINE_RECOMMENDS_AGAINST, _EGAPP, "EGAPP 2011"),
        hom=_a(A.CONDITIONAL_ON_CONTEXT, "As for Factor V Leiden.",
               "GeneReviews NBK1368", trigger="surgery, pregnancy, estrogen"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Venous Thromboembolism (VTE) Susceptibility",)),

    # ── susceptibility, correctly excluded ──────────────────────────────
    ClinicalContext(
        "ctx:TREM2-LOAD", "TREM2:p.R47H",
        "Late-Onset Alzheimer's Disease (susceptibility)", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION,
               "No disease-modifying action follows from a LOAD risk allele.",
               "TREM2 literature"),
        hom=_a(A.NO_KNOWN_INTERVENTION, "As above."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Late-Onset Alzheimer's Disease (susceptibility)",)),
    ClinicalContext(
        "ctx:PTPN22-autoimmune", "PTPN22:p.R620W",
        "Broad Autoimmunity Susceptibility (T1D, RA, lupus, Graves')",
        O.IMMUNOGENETICS,
        het=_a(A.NO_KNOWN_INTERVENTION,
               "A shared-autoimmunity risk allele with no indicated "
               "intervention. 'Anti-inflammatory lifestyle' and 'autoimmune "
               "panel monitoring' are not genotype-directed care.",
               "PTPN22 GWAS literature"),
        hom=_a(A.NO_KNOWN_INTERVENTION,
               "Two copies is a larger risk factor, not a diagnosis."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Broad Autoimmunity Susceptibility (T1D, RA, lupus, "
                    "Graves')",),
        notes="Kept removed. This drew $3,705 from the 'Autoimmune' disease "
              "anchor in BOTH zygosities -- identical figures, which is the "
              "signature of a condition anchor that never saw the genotype. "
              "`wellness/immunogenetics.py` already reports the locus."),
    ClinicalContext(
        "ctx:CHEK2-I157T", "CHEK2:p.I157T",
        "Hereditary Breast/Colon/Prostate/Kidney Cancer Susceptibility",
        O.NONE,
        het=_a(A.BELOW_ACTIONABILITY_THRESHOLD,
               "I157T is a moderate-risk allele whose effect size does not "
               "reach the threshold at which surveillance guidance changes. "
               "Truncating CHEK2 variants are a different question, and this "
               "context speaks only for I157T.",
               "Cybulski CHEK2 I157T series; NCCN"),
        hom=_a(A.NOT_ASSESSED, "Homozygosity is rare and not characterized "
               "separately here."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Hereditary Breast/Colon/Prostate/Kidney Cancer "
                    "Susceptibility",),
        notes="Kept removed, now for two independent reasons: the "
              "actionability threshold, and the ledger finding that the "
              "stored allele is p.I157S rather than I157T at all."),
    ClinicalContext(
        "ctx:FLG-AD", "FLG:p.R501X",
        "Atopic Dermatitis / Ichthyosis Vulgaris (filaggrin deficiency)",
        O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION,
               "Emollient-based care is standard for the phenotype and is "
               "not changed by knowing the genotype.", "FLG literature"),
        hom=_a(A.NO_KNOWN_INTERVENTION, "As above."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Atopic Dermatitis / Ichthyosis Vulgaris (filaggrin "
                    "deficiency)",)),
    ClinicalContext(
        "ctx:IRF6-cleft", "IRF6:cleft-assoc",
        "Nonsyndromic Cleft Lip / Palate", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, "Multifactorial risk shift."),
        hom=_a(A.NO_KNOWN_INTERVENTION, "As above."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Nonsyndromic Cleft Lip / Palate",)),

    # ── owned by HLA / PGx / gut ────────────────────────────────────────
    ClinicalContext(
        "ctx:HLAB27-AS", "HLA-B27:tag",
        "Ankylosing Spondylitis / Acute Anterior Uveitis", O.HLA,
        het=_a(A.NO_KNOWN_INTERVENTION,
               "AS diagnosis is clinical and radiographic; a positive tag in "
               "an asymptomatic person does not start treatment.",
               "ASAS/EULAR axSpA guidance"),
        hom=_a(A.NO_KNOWN_INTERVENTION, "As above."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Ankylosing Spondylitis / Acute Anterior Uveitis",),
        notes="`pgx/hla.py` handles the HLA-B*27 tag."),
    ClinicalContext(
        "ctx:HLAB5701-abacavir", "HLA-B5701:tag",
        "Abacavir Hypersensitivity", O.PGX,
        het=_a(A.GUIDELINE_INDICATED,
               "A single positive copy contraindicates abacavir. This is one "
               "of the best-established pharmacogenomic actions in practice.",
               "FDA abacavir label; CPIC HLA-B*57:01"),
        hom=_a(A.GUIDELINE_INDICATED, "Same prescribing consequence."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Abacavir Hypersensitivity",),
        notes="GENUINELY ACTIONABLE AND NOT THE CARRIER ROUTE'S TO VALUE. "
              "`pgx/hla.py` and `pgx/core.py` own abacavir avoidance; a "
              "second economic pathway from the carrier detection would "
              "count one prescribing decision twice. Note also that this row "
              "is a TAG, not the causal allele."),
    ClinicalContext(
        "ctx:DQ25-celiac", "HLA-DQA1:DQ2.5tag",
        "Celiac Disease Susceptibility", O.GUT,
        het=_a(A.CONDITIONAL_ON_CONTEXT,
               "The clinically useful direction is NEGATIVE: absence of "
               "DQ2.5/DQ8 makes celiac disease very unlikely. A positive tag "
               "prompts serology only alongside symptoms.",
               "Celiac guidance", trigger="GI symptoms prompting tTG-IgA"),
        hom=_a(A.CONDITIONAL_ON_CONTEXT, "As above, at a higher gradient."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Celiac Disease Susceptibility",),
        notes="`wellness/gut_health.py` owns this haplotype with the serology "
              "decision it bears on. The carrier panel previously emitted it "
              "as well, with byte-identical economics, differing only in how "
              "the two tables spelled the gene -- which is why the "
              "one-gene-one-finding check could not see it. The current "
              "suppression is `_NOT_A_CARRIER_STATE`, a hand-maintained "
              "display-string prefix tuple holding exactly this one entry."),
    ClinicalContext(
        "ctx:DQ8-celiac", "HLA-DQB1:DQ8tag",
        "Celiac Disease Susceptibility (second-most-common allele)", O.GUT,
        het=_a(A.CONDITIONAL_ON_CONTEXT, "As for DQ2.5.",
               "Celiac guidance", trigger="GI symptoms prompting tTG-IgA"),
        hom=_a(A.CONDITIONAL_ON_CONTEXT, "As above."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Celiac Disease Susceptibility (second-most-common "
                    "allele)",)),

    # ── hemoglobinopathies: actionable, unmodeled ───────────────────────
    ClinicalContext(
        "ctx:HBB-SCD", "HBB:p.E6V", "Sickle Cell Disease", O.NONE,
        het=_a(A.CONDITIONAL_ON_CONTEXT,
               "Sickle cell trait is not a disease; it matters for "
               "reproductive planning and, rarely, extreme exertional or "
               "hypoxic stress.", "GeneReviews SCD",
               trigger="reproductive planning; extreme hypoxic stress"),
        hom=_a(A.GUIDELINE_INDICATED,
               "HbSS management is unambiguous: hydroxyurea, penicillin "
               "prophylaxis in childhood, TCD screening, vaccination.",
               "GeneReviews SCD; NHLBI SCD guidance"),
        parameter_fit=F.MISSING,
        table_rows=("Sickle Cell Disease",),
        notes="ACTIONABLE BUT UNMODELED. The closed cost-of-illness "
              "vocabulary has no sickle key. Forcing the nearest anchor "
              "would model a different disease, so the honest output is a "
              "named gap."),
    ClinicalContext(
        "ctx:HBB-HbC", "HBB:p.E6K", "HbC / HbSC Disease", O.NONE,
        het=_a(A.CONDITIONAL_ON_CONTEXT,
               "HbC trait is silent alone; in trans with HbS it is HbSC "
               "disease, which is why it cannot be read variant by variant.",
               "GeneReviews HbC", trigger="a second HBB pathogenic allele"),
        hom=_a(A.GUIDELINE_INDICATED,
               "HbCC is a mild hemolytic anemia with defined follow-up.",
               "GeneReviews HbC"),
        parameter_fit=F.MISSING,
        table_rows=("HbC / HbSC Disease",)),
    ClinicalContext(
        "ctx:HBB-bthal", "HBB:p.Q39X", "Beta-thalassemia", O.NONE,
        het=_a(A.CONDITIONAL_ON_CONTEXT,
               "Beta-thalassemia trait; reproductive relevance, and it can "
               "be mistaken for iron deficiency.", "GeneReviews beta-thal",
               trigger="reproductive planning; microcytosis workup"),
        hom=_a(A.GUIDELINE_INDICATED,
               "Transfusion and iron-chelation management.",
               "GeneReviews beta-thal"),
        parameter_fit=F.MISSING,
        table_rows=("Beta-thalassemia",)),

    # ── AAT: codominant intermediate matters ────────────────────────────
    ClinicalContext(
        "ctx:SERPINA1-Z", "SERPINA1:p.E342K",
        "Alpha-1 Antitrypsin Deficiency", O.NONE,
        het=_a(A.CONDITIONAL_ON_CONTEXT,
               "MZ carries an intermediate AAT level. The actionable content "
               "is avoiding smoking and inhalational exposure, which is "
               "conditional on that exposure rather than unconditional care.",
               "ATS/ERS alpha-1 statement",
               trigger="smoking or occupational inhalational exposure"),
        hom=_a(A.GUIDELINE_INDICATED,
               "ZZ deficiency: augmentation therapy, spirometry "
               "surveillance, liver monitoring.",
               "ATS/ERS alpha-1 statement"),
        parameter_fit=F.MISSING,
        table_rows=("Alpha-1 Antitrypsin Deficiency",),
        notes="The codominant intermediate is the reason "
              "CODOMINANT_INTERMEDIATE exists as a state: MZ is neither a "
              "silent carrier nor the ZZ phenotype."),
    ClinicalContext(
        "ctx:SERPINA1-S", "SERPINA1:p.E264V",
        "Alpha-1 Antitrypsin Deficiency (mild)", O.NONE,
        het=_a(A.BELOW_ACTIONABILITY_THRESHOLD,
               "MS is generally not clinically significant."),
        hom=_a(A.BELOW_ACTIONABILITY_THRESHOLD,
               "SS gives mildly reduced levels; SZ is the combination that "
               "matters, which is a compound question."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Alpha-1 Antitrypsin Deficiency (mild)",)),

    # ── newborn-screened metabolic ──────────────────────────────────────
    ClinicalContext(
        "ctx:PAH-classical", "PAH:p.R408W",
        "Phenylketonuria (classical)", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.ALREADY_ASCERTAINED, _ALREADY_NBS, "NBS panels"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Phenylketonuria (classical)",)),
    ClinicalContext(
        "ctx:PAH-R261Q", "PAH:p.R261Q", "Phenylketonuria", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.ALREADY_ASCERTAINED, _ALREADY_NBS, "NBS panels"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Phenylketonuria",)),
    ClinicalContext(
        "ctx:GALT-galactosemia", "GALT:p.Q188R",
        "Classical Galactosemia", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.ALREADY_ASCERTAINED, _ALREADY_NBS, "NBS panels"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Classical Galactosemia",)),
    ClinicalContext(
        "ctx:BCKDHA-msud", "BCKDHA:p.Y393N",
        "Maple Syrup Urine Disease", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.ALREADY_ASCERTAINED, _ALREADY_NBS, "NBS panels"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Maple Syrup Urine Disease",)),
    ClinicalContext(
        "ctx:BCKDHA-msud-y438n", "BCKDHA:p.Y438N",
        "Maple Syrup Urine Disease", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.ALREADY_ASCERTAINED, _ALREADY_NBS, "NBS panels"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Maple Syrup Urine Disease",)),
    ClinicalContext(
        "ctx:BCKDHB-msud-r183p", "BCKDHB:p.R183P",
        "Maple Syrup Urine Disease", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.ALREADY_ASCERTAINED, _ALREADY_NBS, "NBS panels"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Maple Syrup Urine Disease",)),
    ClinicalContext(
        "ctx:ACADM-mcadd", "ACADM:p.K304E", "MCAD Deficiency", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.ALREADY_ASCERTAINED, _ALREADY_NBS, "NBS panels"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("MCAD Deficiency",)),
    ClinicalContext(
        "ctx:BTD-biotinidase", "BTD:p.Q456H",
        "Biotinidase Deficiency", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.ALREADY_ASCERTAINED, _ALREADY_NBS, "NBS panels"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Biotinidase Deficiency",),
        notes="Identity is blocked independently: the row's label Q456H "
              "matches no variant ClinVar registers at that position."),
    ClinicalContext(
        "ctx:ALDOB-hfi", "ALDOB:p.A149P",
        "Hereditary Fructose Intolerance", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED,
               "Dietary fructose/sucrose/sorbitol exclusion is the "
               "treatment, and HFI is NOT on standard newborn-screening "
               "panels -- so unlike PKU or MCADD, a genomic finding can be "
               "the ascertaining test.", "GeneReviews HFI"),
        parameter_fit=F.MISSING,
        table_rows=("Hereditary Fructose Intolerance",)),

    # ── lysosomal, with GBA's dual role ─────────────────────────────────
    ClinicalContext(
        "ctx:GBA-gaucher1", "GBA:p.N370S", "Gaucher Disease Type 1", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED,
               "Enzyme replacement and substrate reduction therapy exist for "
               "type 1 Gaucher disease.", "GeneReviews Gaucher"),
        parameter_fit=F.MISSING,
        table_rows=("Gaucher Disease Type 1 / Parkinson's Risk",)),
    ClinicalContext(
        "ctx:GBA-pd-N370S", "GBA:p.N370S",
        "Parkinson's Disease (GBA susceptibility)", O.NONE,
        context_mode=M.SUSCEPTIBILITY,
        context_penetrance=P.NOT_APPLICABLE,
        het=_a(A.NO_KNOWN_INTERVENTION,
               "GBA heterozygosity is an established PD susceptibility "
               "factor with no disease-modifying intervention available.",
               "GBA-PD literature"),
        hom=_a(A.NO_KNOWN_INTERVENTION, "As above."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Gaucher Disease Type 1 / Parkinson's Risk",),
        notes="THE DUAL-ROLE CASE. One genotype, two clinical consequences "
              "with different actionability. The table encodes this as the "
              "free-text inheritance string 'autosomal recessive; "
              "heterozygotes have PD risk' -- two interpretations in one "
              "field that no consumer could act on. A single ClinicalState "
              "cannot express it either: RECESSIVE_CARRIER would silently "
              "suppress the PD association."),
    ClinicalContext(
        "ctx:GBA-gaucher23", "GBA:p.L444P",
        "Gaucher Disease Type 2/3", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.CONDITIONAL_ON_CONTEXT,
               "Neuronopathic Gaucher: ERT does not cross the blood-brain "
               "barrier, so the systemic benefit is real and the neurologic "
               "course is not altered.", "GeneReviews Gaucher"),
        parameter_fit=F.MISSING,
        table_rows=("Gaucher Disease Type 2/3 / Parkinson's",)),
    ClinicalContext(
        "ctx:GBA-pd-L444P", "GBA:p.L444P",
        "Parkinson's Disease (GBA susceptibility)", O.NONE,
        context_mode=M.SUSCEPTIBILITY,
        context_penetrance=P.NOT_APPLICABLE,
        het=_a(A.NO_KNOWN_INTERVENTION,
               "A larger reported PD effect than N370S, and still no "
               "disease-modifying intervention.", "GBA-PD literature"),
        hom=_a(A.NO_KNOWN_INTERVENTION, "As above."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Gaucher Disease Type 2/3 / Parkinson's",)),
    ClinicalContext(
        "ctx:HEXA-taysachs", "HEXA:c.1274_1277dup", "Tay-Sachs Disease",
        O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION,
               "The classical reproductive carrier-screening indication. " +
               _REPRO),
        hom=_a(A.NO_KNOWN_INTERVENTION,
               "No disease-modifying therapy exists for infantile "
               "Tay-Sachs.", "GeneReviews HEXA"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Tay-Sachs Disease",)),
    ClinicalContext(
        "ctx:SMPD1-asmd", "SMPD1:p.R608del",
        "Niemann-Pick Disease Type A/B", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED,
               "Enzyme replacement is available for the non-neuronopathic "
               "(type B) form.", "GeneReviews ASMD"),
        parameter_fit=F.MISSING,
        table_rows=("Niemann-Pick Disease Type A/B",)),
    ClinicalContext(
        "ctx:ASPA-canavan", "ASPA:p.E285A", "Canavan Disease", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.NO_KNOWN_INTERVENTION,
               "No disease-modifying therapy.", "GeneReviews Canavan"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Canavan Disease",)),

    # ── inflammatory / hepatic: strongly actionable, unmodeled ──────────
    ClinicalContext(
        "ctx:MEFV-fmf-M694V", "MEFV:p.M694V",
        "Familial Mediterranean Fever", O.NONE,
        het=_a(A.CONDITIONAL_ON_CONTEXT,
               "Some heterozygotes have attenuated attacks, and M694V is "
               "commonly the second allele in a compound heterozygote -- so "
               "a single hit is a prompt to look at the rest of the gene.",
               "GeneReviews FMF", trigger="a second MEFV pathogenic allele"),
        hom=_a(A.GUIDELINE_INDICATED,
               "Colchicine both controls attacks and prevents AA "
               "amyloidosis, which is the outcome that determines renal "
               "survival.", "GeneReviews FMF; EULAR FMF recommendations"),
        parameter_fit=F.MISSING,
        table_rows=("Familial Mediterranean Fever",),
        notes="One of the strongest actionable-but-unmodeled candidates: a "
              "cheap oral drug preventing an organ-failure endpoint."),
    ClinicalContext(
        "ctx:MEFV-fmf-V726A", "MEFV:p.V726A",
        "Familial Mediterranean Fever", O.NONE,
        het=_a(A.CONDITIONAL_ON_CONTEXT,
               "A milder allele, frequently seen in compound heterozygotes "
               "with M694V.", "GeneReviews FMF",
               trigger="a second MEFV pathogenic allele"),
        hom=_a(A.GUIDELINE_INDICATED,
               "Colchicine, as for M694V homozygosity, typically milder "
               "disease.", "GeneReviews FMF"),
        parameter_fit=F.MISSING,
        table_rows=("Familial Mediterranean Fever",)),
    ClinicalContext(
        "ctx:ATP7B-wilson", "ATP7B:p.H1069Q", "Wilson Disease", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED,
               "Chelation or zinc is decisive and untreated Wilson disease "
               "is fatal, so the value of pre-symptomatic identification is "
               "unusually high.", "GeneReviews Wilson; AASLD guidance"),
        parameter_fit=F.MISSING,
        table_rows=("Wilson Disease",),
        notes="The highest-consequence actionable-but-unmodeled entry."),
    ClinicalContext(
        "ctx:ATP7B-variable", "ATP7B:p.K832R", "Wilson Disease (variable)",
        O.NONE,
        het=_a(A.NOT_ASSESSED, "Significance uncertain."),
        hom=_a(A.NOT_ASSESSED, "Not established as causing disease alone."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Wilson Disease (variable)",)),

    # ── X-linked ────────────────────────────────────────────────────────
    ClinicalContext(
        "ctx:G6PD-deficiency", "G6PD:p.V68M", "G6PD Deficiency", O.PGX,
        het=_a(A.CONDITIONAL_ON_CONTEXT,
               "Heterozygous females show variable expression through skewed "
               "X-inactivation, so the same drug-avoidance advice applies "
               "conditionally rather than being dismissed.",
               "CPIC G6PD", trigger="oxidative drug exposure"),
        hom=_a(A.GUIDELINE_INDICATED,
               "Avoiding rasburicase, dapsone, primaquine and related "
               "oxidative agents prevents acute hemolysis. CPIC provides "
               "genotype-directed prescribing.", "CPIC G6PD"),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("G6PD Deficiency",),
        notes="ACTIONABLE AND OWNED ELSEWHERE. `wellness/metal_oxidative.py` "
              "and the PGx route handle G6PD. The carrier route's "
              "contribution is a DETECTION defect worth fixing on its own "
              "terms: a hemizygous male call does not fit the two-character "
              "diploid genotype string the parser expected, so a deficient "
              "male could receive no verdict at all."),

    # ── high-penetrance dominant, owned by clinical_variants ────────────
    ClinicalContext(
        "ctx:BRCA1-185delAG", "BRCA1:185delAG",
        "Hereditary Breast/Ovarian Cancer Syndrome", O.CLINICAL_VARIANTS,
        het=_a(A.GUIDELINE_INDICATED,
               "NCCN-directed enhanced surveillance and risk-reducing "
               "options; the sequenced person is the at-risk individual.",
               "NCCN high-risk assessment"),
        hom=_a(A.NOT_ASSESSED, "Not a described human phenotype."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Hereditary Breast/Ovarian Cancer Syndrome",),
        notes="Owned by `risk/clinical_variants.py`. The double count is "
              "real but dormant: `deduplicate_by_target` takes `pool_hint` "
              "before text extraction, so a carrier record hinting "
              "'reproductive:<disease>' and a clinical-variant record "
              "hinting 'BRCA1' land in different pools. It has never shipped "
              "a wrong number only because chip data cannot call the indel."),
    ClinicalContext(
        "ctx:BRCA1-5382insC", "BRCA1:5382insC",
        "Hereditary Breast/Ovarian Cancer", O.CLINICAL_VARIANTS,
        het=_a(A.GUIDELINE_INDICATED, "As for 185delAG.",
               "NCCN high-risk assessment"),
        hom=_a(A.NOT_ASSESSED, "Not a described human phenotype."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Hereditary Breast/Ovarian Cancer",)),
    ClinicalContext(
        "ctx:BRCA2-6174delT", "BRCA2:6174delT",
        "Hereditary Breast/Ovarian/Prostate Cancer", O.CLINICAL_VARIANTS,
        het=_a(A.GUIDELINE_INDICATED,
               "NCCN-directed surveillance including prostate.",
               "NCCN high-risk assessment"),
        hom=_a(A.NOT_ASSESSED, "Not a described human phenotype."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Hereditary Breast/Ovarian/Prostate Cancer",)),
    ClinicalContext(
        "ctx:MLH1-lynch", "MLH1:Lynch-splice", "Lynch Syndrome (HNPCC)",
        O.CLINICAL_VARIANTS,
        het=_a(A.GUIDELINE_INDICATED,
               "Lynch syndrome surveillance -- colonoscopy every 1-2 years "
               "-- is among the highest-value interventions in clinical "
               "genomics, IF the variant is what the row claims.",
               "NCCN Lynch/colorectal"),
        hom=_a(A.NOT_ASSESSED, "Not applicable."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Lynch Syndrome (HNPCC)",),
        notes="Identity is blocked, so the actionability is hypothetical "
              "here: the carrier allele is the sentinel 'UNRESOLVED', "
              "snp_database stores the REFERENCE base as pathogenic, and "
              "ClinVar describes the position as a benign/conflicting "
              "missense rather than a splice variant."),
    ClinicalContext(
        "ctx:APOB-fdb", "APOB:p.R3500Q",
        "Familial Hypercholesterolemia (Defective ApoB)",
        O.CLINICAL_VARIANTS,
        het=_a(A.GUIDELINE_INDICATED,
               "Lifelong LDL elevation with statin therapy and cascade "
               "screening indicated. A genuine single-variant actionable "
               "finding.", "FH guidance"),
        hom=_a(A.GUIDELINE_INDICATED,
               "More severe hypercholesterolemia; same direction of care."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Familial Hypercholesterolemia (Defective ApoB)",),
        notes="ONE ROUTE ONLY. `risk/clinical_variants.py` owns the "
              "individual-health benefit; the carrier route may contribute "
              "detection and must not create a second pathway. The $2,550 it "
              "previously produced came from the generic "
              "0.20 x 0.30 x 0.50 x $85,000 chain, which is the same figure "
              "Factor V Leiden heterozygosity produced -- identical value for "
              "two unrelated diseases."),
    ClinicalContext(
        "ctx:SLC4A1-hs", "SLC4A1:HS-unnamed", "Hereditary Spherocytosis",
        O.NONE,
        het=_a(A.NOT_ASSESSED,
               "The row names a disease rather than a variant, so there is "
               "nothing specific to assess."),
        hom=_a(A.NOT_ASSESSED, "As above."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Hereditary Spherocytosis",)),

    # ── CFTR ────────────────────────────────────────────────────────────
    ClinicalContext(
        "ctx:CFTR-F508del", "CFTR:p.F508del", "Cystic Fibrosis", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED,
               "CFTR modulator therapy is indicated and transformative for "
               "F508del genotypes.", "CFF care guidelines"),
        parameter_fit=F.MISSING,
        table_rows=("Cystic Fibrosis",),
        notes="Two table rows, one biological event: rs113993960 and "
              "rs121909001 ('alternate representation'). The curated "
              "$300,000 affected figure is a DISEASE BURDEN, not the value "
              "of the information, and is preserved beside the zero rather "
              "than booked."),
    ClinicalContext(
        "ctx:CFTR-G85E", "CFTR:p.G85E", "Cystic Fibrosis", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED, "CF management and modulator "
               "eligibility by genotype.", "CFF care guidelines"),
        parameter_fit=F.MISSING, table_rows=("Cystic Fibrosis",)),
    ClinicalContext(
        "ctx:CFTR-R117H", "CFTR:p.R117H",
        "Cystic Fibrosis (modifier-dependent)", O.NONE,
        het=_a(A.NOT_ASSESSED,
               "Consequence depends on the poly-T tract in cis, which is not "
               "observed. R117H-5T can cause CF; R117H-7T is usually mild or "
               "non-CF-causing.", "CFF/ACMG R117H guidance"),
        hom=_a(A.NOT_ASSESSED,
               "Dosage does not resolve a modifier-dependent allele."),
        parameter_fit=F.NOT_APPLICABLE,
        table_rows=("Cystic Fibrosis (modifier-dependent)",),
        notes="MODIFIER-DEPENDENT, and the allele identity is CORRECT per "
              "the ledger -- so this is a biological block, not an identity "
              "one. Treating R117H as an ordinary resolved recessive allele "
              "would assert a CF diagnosis the data cannot support."),
    ClinicalContext(
        "ctx:CFTR-394delTT", "CFTR:394delTT", "Cystic Fibrosis", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED, "CF management.",
               "CFF care guidelines"),
        parameter_fit=F.MISSING, table_rows=("Cystic Fibrosis",)),
    ClinicalContext(
        "ctx:CFTR-G542X", "CFTR:p.G542X", "Cystic Fibrosis", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED, "CF management; a nonsense allele, so "
               "modulator eligibility differs from F508del.",
               "CFF care guidelines"),
        parameter_fit=F.MISSING, table_rows=("Cystic Fibrosis",)),
    ClinicalContext(
        "ctx:CFTR-W1282X", "CFTR:p.W1282X", "Cystic Fibrosis", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED, "CF management.",
               "CFF care guidelines"),
        parameter_fit=F.MISSING, table_rows=("Cystic Fibrosis",)),
    ClinicalContext(
        "ctx:CFTR-N1303K", "CFTR:p.N1303K", "Cystic Fibrosis", O.NONE,
        het=_a(A.NO_KNOWN_INTERVENTION, _REPRO),
        hom=_a(A.GUIDELINE_INDICATED, "CF management.",
               "CFF care guidelines"),
        parameter_fit=F.MISSING, table_rows=("Cystic Fibrosis",)),
)

CLINICAL_CONTEXTS: dict[str, ClinicalContext] = {
    c.context_id: c for c in _CONTEXTS}
assert len(CLINICAL_CONTEXTS) == len(_CONTEXTS), "context_id collision"

CONTEXTS_BY_VARIANT: dict[str, tuple[ClinicalContext, ...]] = {}
for _c in _CONTEXTS:
    assert _c.canonical_id in BIOLOGICAL_VARIANTS, (
        f"{_c.context_id} references undeclared variant {_c.canonical_id}")
    CONTEXTS_BY_VARIANT[_c.canonical_id] = (
        CONTEXTS_BY_VARIANT.get(_c.canonical_id, ()) + (_c,))


# ══════════════════════════════════════════════════════════════════════════
# RESOLUTION
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class ResolvedFinding:
    """One context resolved against one observation.

    Carries the four answers separately, so a reader can see that a finding is
    clinically actionable AND owned elsewhere AND unparameterized without any
    of those facts erasing the others.
    """

    context_id: str
    canonical_id: str
    rsid: str
    gene: str
    disease: str
    clinical_state: ClinicalState
    assessment: ActionabilityAssessment
    owner: PathwayOwner
    parameter_fit: ParameterFit
    identity_status: str
    zygosity_label: str = ""
    superseded_by: str = ""
    """Set when a gene-level compound state replaces this per-variant
    finding. A superseded finding must not be valued: two carrier hits that
    together make one affected condition are one pathway, not two."""

    unmet_requirements: tuple[str, ...] = ()
    notes: str = ""

    @property
    def clinically_actionable(self) -> bool:
        return self.assessment.actionability.is_clinically_actionable

    def eligibility_kwargs(self) -> dict:
        """Inputs for `econ.pathway.EconEligibility`.

        A dict rather than the object itself: this module imports nothing
        from `econ/`, so biology cannot come to depend on economics.
        """
        return {
            "finding_id": self.context_id,
            "identity_status": self.identity_status,
            "clinical_state": self.clinical_state,
            "actionability": self.assessment.actionability,
            "parameter_fit": self.parameter_fit,
            "owner": self.owner,
            "clinically_actionable": self.clinically_actionable,
            "coi_key": None,
            "zygosity": self.zygosity_label,
            "policy_exclusion": (
                f"superseded by the gene-level compound state "
                f"{self.superseded_by!r}: valuing this allele separately "
                f"would count one condition twice"
                if self.superseded_by else ""),
        }


def resolve(context: ClinicalContext,
            obs: GenotypeObservation) -> ResolvedFinding:
    """(context, observation) -> a resolved finding.

    Actionability is looked up per zygosity AFTER the state resolves, which is
    what makes MEFV M694V homozygosity a colchicine indication and M694V
    heterozygosity a reproductive finding rather than one averaged number.
    """
    var = BIOLOGICAL_VARIANTS[context.canonical_id]
    mode = context.context_mode or var.mode
    pen = context.context_penetrance or var.penetrance
    sig = var.significance
    if context.context_mode is InheritanceMode.SUSCEPTIBILITY:
        # A susceptibility CONTEXT reads the same molecular event as a risk
        # allele. Without this the Parkinson's context inherited
        # RECESSIVE_CARRIER from the Gaucher model and the PD association
        # disappeared into a carrier label.
        sig = SignificanceState.RISK_ALLELE
    state = resolve_clinical_state(mode, sig, pen, obs)

    n = obs.allele_count or 0
    if state.is_affected_state or n >= 2:
        assessment, zyg = context.hom, ("hom" if n >= 2 else "hemi")
    elif n == 1:
        assessment, zyg = context.het, "het"
    else:
        assessment, zyg = ActionabilityAssessment(), ""

    # An unresolved requirement is reported, not silently tolerated. G6PD
    # without sex is the case that matters: the state is already UNCERTAIN,
    # and naming the missing input is what makes the gap fixable.
    unmet: tuple[str, ...] = ()
    if var.requires:
        if var.mode.is_x_linked and obs.sex is Sex.UNKNOWN:
            # SEX, NOT PLOIDY, is the missing input to report. A diploid
            # genotype string with no sex call is the production shape: the
            # state correctly resolves to UNCERTAIN, and requiring
            # `ploidy is None` here meant the reason went unnamed in exactly
            # that case.
            unmet += var.requires
        elif (var.significance is SignificanceState.MODIFIER_DEPENDENT
                and not obs.modifiers_resolved):
            unmet += var.requires
        elif not var.mode.is_x_linked and var.significance is not SignificanceState.MODIFIER_DEPENDENT:
            unmet += var.requires

    return ResolvedFinding(
        context_id=context.context_id, canonical_id=context.canonical_id,
        rsid=var.rsid, gene=var.gene, disease=context.disease,
        clinical_state=state, assessment=assessment, owner=context.owner,
        parameter_fit=context.parameter_fit,
        identity_status=var.identity_status, zygosity_label=zyg,
        unmet_requirements=unmet, notes=context.notes)


def resolve_all(context_id: str, obs: GenotypeObservation
                ) -> tuple[ResolvedFinding, ...]:
    """Resolve every context attached to one variant.

    GBA is the reason this exists: one observation produces a Gaucher finding
    and a Parkinson's finding with different actionability and different
    owners.
    """
    ctx = CLINICAL_CONTEXTS[context_id]
    return tuple(resolve(c, obs)
                 for c in CONTEXTS_BY_VARIANT[ctx.canonical_id])


# ── compound states, above the single-variant layer ────────────────────────
#
# A per-variant resolver cannot see HbS + HbC. Each allele in isolation is a
# heterozygous trait; together, in trans, they are HbSC disease -- one
# condition needing one pathway, not two carrier findings to be valued
# separately.

_NAMED_COMBINATIONS: dict[frozenset, tuple[str, str]] = {
    frozenset({"HBB:p.E6V", "HBB:p.E6K"}): (
        "HbSC disease",
        "A clinically significant sickling disorder in its own right -- "
        "milder than HbSS and emphatically not two silent traits."),
    frozenset({"HBB:p.E6V", "HBB:p.Q39X"}): (
        "HbS/beta-thalassemia",
        "Sickling disease whose severity tracks the beta-thalassemia allele; "
        "with a beta-zero allele such as Q39X it behaves much like HbSS."),
    frozenset({"HBB:p.E6K", "HBB:p.Q39X"}): (
        "HbC/beta-thalassemia",
        "A mild-to-moderate hemolytic anemia."),
    frozenset({"SERPINA1:p.E342K", "SERPINA1:p.E264V"}): (
        "SZ alpha-1 antitrypsin phenotype",
        "The compound that carries real deficiency risk, which neither the "
        "MS nor the MZ state does on its own."),
    frozenset({"HFE:p.C282Y", "HFE:p.H63D"}): (
        "HFE C282Y/H63D compound heterozygote",
        "A recognized genotype with a small excess iron-overload risk over "
        "C282Y heterozygosity alone -- far below C282Y homozygosity. "
        "`pgx/interactions.py` already handles it, which is why it must be "
        "resolvable here rather than appearing as two unrelated hits."),
    frozenset({"MEFV:p.M694V", "MEFV:p.V726A"}): (
        "FMF compound heterozygote (M694V/V726A)",
        "A recognized FMF genotype; colchicine applies as it does to "
        "homozygotes."),
}


@dataclass(frozen=True)
class CompoundState:
    """A gene-level state that supersedes its contributing per-variant hits."""

    gene: str
    label: str
    clinical_state: ClinicalState
    contributing_context_ids: tuple[str, ...]
    canonical_ids: tuple[str, ...]
    total_pathogenic_alleles: int
    phase_known: bool
    basis: str = ""
    phase: PhaseState = PhaseState.UNKNOWN
    """The phase this state rests on: trans (affected), cis (a carrier of one chromosome that holds both alleles) or unknown (a candidate). `phase_known` is "phase is not unknown"."""

    @property
    def is_affected(self) -> bool:
        return self.clinical_state is ClinicalState.RECESSIVE_AFFECTED


def resolve_sample(findings: list[ResolvedFinding], *,
                   phase_known: bool = False,
                   phase: PhaseState | Mapping[str, PhaseState] | None = None
                   ) -> tuple[list[ResolvedFinding], list[CompoundState]]:
    """individual variant states -> gene composition -> compound state.

    Returns the findings with any superseded ones marked, plus one
    `CompoundState` per gene that reached a compound genotype. The marking is
    the load-bearing part: without it, HbS and HbC would each be reported as a
    carrier finding and could each be valued, which double-counts a single
    condition while also mislabeling it.

    PHASE IS PER GENE AND THREE-STATE (lane B, phase 3). `phase` is a `PhaseState` for every gene or a mapping from a gene to its state (a gene the mapping omits is UNKNOWN):
    TRANS makes the compound an affected genotype, CIS a carrier of one chromosome that holds both alleles (never affected, and never two carrier findings), UNKNOWN a candidate.
    `phase_known=True` is the legacy bool and means TRANS for every gene, as it always did; `phase` wins when both are given.
    """
    if phase is None:
        phase = PhaseState.TRANS if phase_known else PhaseState.UNKNOWN

    def phase_of(gene: str) -> PhaseState:
        got = phase.get(gene) if isinstance(phase, Mapping) else phase
        return got if isinstance(got, PhaseState) else PhaseState.UNKNOWN

    by_gene: dict[str, list[ResolvedFinding]] = {}
    for f in findings:
        var = BIOLOGICAL_VARIANTS[f.canonical_id]
        if var.mode not in (InheritanceMode.AUTOSOMAL_RECESSIVE,
                            InheritanceMode.AUTOSOMAL_CODOMINANT):
            continue
        if var.significance not in (SignificanceState.PATHOGENIC,
                                    SignificanceState.LIKELY_PATHOGENIC,
                                    SignificanceState.MILD_OR_MODIFYING):
            # A variant of uncertain significance or a modifier-dependent
            # allele cannot complete a compound affected genotype. CFTR R117H
            # without poly-T is the case: counting it as the second hit would
            # manufacture a CF diagnosis.
            continue
        if f.clinical_state in (ClinicalState.NOT_OBSERVED,
                                ClinicalState.IDENTITY_BLOCKED):
            continue
        by_gene.setdefault(var.gene, []).append(f)

    # ONLY SINGLE-COPY ALLELES FORM A COMPOUND, and a homozygous allele in the
    # gene ends the question. Without this, C282Y/C282Y together with
    # H63D/H63D was reported as an "HFE C282Y/H63D compound heterozygote" --
    # four alleles described as two, and the wrong two. Where one variant is
    # already homozygous, that variant's own affected state is the finding;
    # naming a compound instead would relabel a stronger genotype as a weaker
    # one.
    for gene, group in list(by_gene.items()):
        if any(f.zygosity_label in ("hom", "hemi") for f in group):
            del by_gene[gene]
            continue
        by_gene[gene] = [f for f in group if f.zygosity_label == "het"]

    compounds: list[CompoundState] = []
    superseded: dict[str, str] = {}

    for gene, group in by_gene.items():
        # One context per canonical variant, so a dual-role variant does not
        # contribute its allele twice.
        per_variant: dict[str, ResolvedFinding] = {}
        for f in group:
            prev = per_variant.get(f.canonical_id)
            if prev is None:
                per_variant[f.canonical_id] = f
        if len(per_variant) < 2:
            continue

        counts = {cid: 1 for cid in per_variant}
        total = sum(counts.values())
        if total < 2:
            continue

        key = frozenset(per_variant)
        ph = phase_of(gene)
        named = _NAMED_COMBINATIONS.get(key) if ph is not PhaseState.CIS else None
        # A MILD allele may complete a NAMED compound and nothing else. SZ
        # alpha-1 and HFE C282Y/H63D are real genotypes whose second allele is
        # mild on its own, so excluding mild alleles outright made both
        # unreachable. Allowing them generally would be worse: it would let
        # any mild allele manufacture an unnamed "compound heterozygote" from
        # a benign polymorphism.
        if not named and any(
                BIOLOGICAL_VARIANTS[c].significance
                is SignificanceState.MILD_OR_MODIFYING for c in per_variant):
            continue
        if named:
            label, basis = named
        elif ph is PhaseState.CIS:
            label = (f"{gene} two pathogenic alleles on one chromosome ("
                     + "/".join(sorted(BIOLOGICAL_VARIANTS[c].stored_name
                                       for c in per_variant)) + ")")
            basis = ("Two distinct pathogenic alleles in one gene, observed in cis: both on the same chromosome. "
                     "The other chromosome carries neither, so this is a carrier, not an affected genotype, and it is one finding, not two.")
        else:
            label = (f"{gene} compound heterozygote ("
                     + "/".join(sorted(BIOLOGICAL_VARIANTS[c].stored_name
                                       for c in per_variant)) + ")")
            basis = ("Two distinct pathogenic alleles in one gene. In trans "
                     "this is an affected genotype; in cis it is a carrier. "
                     "Phase is not observed here, so neither is asserted.")

        state = (ClinicalState.RECESSIVE_AFFECTED if ph is PhaseState.TRANS
                 else ClinicalState.RECESSIVE_CARRIER if ph is PhaseState.CIS
                 else ClinicalState.COMPOUND_HET_CANDIDATE)
        ctx_ids = tuple(sorted(f.context_id for f in per_variant.values()))
        compounds.append(CompoundState(
            gene=gene, label=label, clinical_state=state,
            contributing_context_ids=ctx_ids,
            canonical_ids=tuple(sorted(per_variant)),
            total_pathogenic_alleles=total, phase_known=ph is not PhaseState.UNKNOWN,
            basis=basis, phase=ph))
        for cid in ctx_ids:
            superseded[cid] = label

    out = [replace(f, superseded_by=superseded[f.context_id])
           if f.context_id in superseded else f
           for f in findings]
    return out, compounds


# ══════════════════════════════════════════════════════════════════════════
# IDENTITY GATE
# ══════════════════════════════════════════════════════════════════════════

_VALID_IDENTITY = frozenset({VERIFIED, PARTIAL, CONFLICT, UNKNOWN})


def audit_identity_declarations() -> list[str]:
    """Verify this table gates identity rather than bypassing one.

    Named as the identity gate for `risk.carrier_clinical.BIOLOGICAL_VARIANTS`
    in `core.curated_sources.DECLARED`. Fails CLOSED in the sense that
    matters: an unrecognized or absent identity status is reported as a
    problem rather than treated as verified, because the failure mode being
    guarded against is a curated table quietly asserting a finding no one
    checked.

    Returns a list of problems; empty means clean.
    """
    problems: list[str] = []

    for cid, v in BIOLOGICAL_VARIANTS.items():
        if v.identity_status not in _VALID_IDENTITY:
            problems.append(
                f"{cid}: identity_status {v.identity_status!r} is not one of "
                f"{sorted(_VALID_IDENTITY)}")
        if v.identity_status != VERIFIED and not v.identity_note:
            problems.append(
                f"{cid}: identity is {v.identity_status} with no note saying "
                f"why -- an unverified identity must carry its evidence")
        if not v.source:
            problems.append(f"{cid}: no source recorded")
        if v.significance is SignificanceState.IDENTITY_BLOCKED and (
                v.identity_status == VERIFIED):
            problems.append(
                f"{cid}: significance is IDENTITY_BLOCKED but identity_status "
                f"says verified")

    for ctx in CLINICAL_CONTEXTS.values():
        if ctx.canonical_id not in BIOLOGICAL_VARIANTS:
            problems.append(
                f"{ctx.context_id}: references undeclared variant "
                f"{ctx.canonical_id}")
            continue
        if ctx.parameter_fit.supports_value_alone and ctx.owner is PathwayOwner.NONE:
            problems.append(
                f"{ctx.context_id}: claims a value-supporting parameter fit "
                f"with no owning route")
        if not ctx.table_rows:
            problems.append(
                f"{ctx.context_id}: speaks for no CARRIER_VARIANTS row")

    return problems


# ══════════════════════════════════════════════════════════════════════════
# PRODUCTION BRIDGE — carrier table row -> declarations
# ══════════════════════════════════════════════════════════════════════════
#
# Built once at import and ASSERTED complete: every `CARRIER_VARIANTS` row
# must map to a declaration. A row that fell through to a legacy default would
# be a silent regression to `dose == 1 -> carrier`, which is the rule this
# layer exists to replace.

_ROW_ALIASES: dict[tuple[str, str], str] = {
    # The table calls this "alternate representation"; it is the same deletion.
    ("rs121909001", "F508del (alternate representation)"): "CFTR:p.F508del",
}


def _norm(s: str) -> str:
    """Fold the spellings that differ only typographically.

    The table writes "Codon 39 (Q39X) β-thal" with a Greek beta. Matching on
    the raw string would drop the row into a legacy fallback over a character
    encoding, so the fold is explicit rather than accidental.
    """
    return (str(s or "").replace("β", "beta").replace("—", "-")
            .replace("–", "-").strip().lower())


def _build_row_index() -> dict[tuple[str, str], tuple[ClinicalContext, ...]]:
    by_key: dict[tuple[str, str], str] = {}
    for v in _VARIANTS:
        for r in (v.rsid,) + v.also_rsids:
            by_key[(r, _norm(v.stored_name))] = v.canonical_id
    for (r, name), cid in _ROW_ALIASES.items():
        by_key[(r, _norm(name))] = cid

    index: dict[tuple[str, str], tuple[ClinicalContext, ...]] = {}
    from risk.carrier import CARRIER_VARIANTS
    unmapped: list[tuple[str, str]] = []
    for row in CARRIER_VARIANTS:
        rsid, variant = row.get("rsid", ""), row.get("variant", "")
        cid = by_key.get((rsid, _norm(variant)))
        if cid is None:
            unmapped.append((rsid, variant))
            continue
        disease = row.get("disease", "")
        # A row binds to the contexts that name its disease. GBA rows name one
        # disease and carry two contexts, so the PD context is reached through
        # `CONTEXTS_BY_VARIANT` rather than by the disease string.
        ctxs = tuple(c for c in CONTEXTS_BY_VARIANT[cid]
                     if disease in c.table_rows) or CONTEXTS_BY_VARIANT[cid]
        index[(rsid, _norm(variant))] = ctxs
    if unmapped:
        raise AssertionError(
            "carrier rows with no clinical-state declaration: "
            + "; ".join(f"{r}/{v}" for r, v in unmapped))
    return index


def contexts_for_row(row: dict) -> tuple[ClinicalContext, ...]:
    """Every clinical context this carrier row speaks for. Never empty.

    Returns all contexts attached to the row's biological variant, so a
    dual-role variant produces both. Raises rather than returning () -- a
    missing declaration is a wiring bug, not a finding.
    """
    key = (row.get("rsid", ""), _norm(row.get("variant", "")))
    ctxs = _ROW_INDEX.get(key)
    if ctxs is None:
        raise KeyError(
            f"no clinical-state declaration for {row.get('rsid')!r} / "
            f"{row.get('variant')!r}")
    cid = ctxs[0].canonical_id
    return CONTEXTS_BY_VARIANT[cid]


def has_declaration(row: dict) -> bool:
    """Whether a row is migrated. Used by the legacy fallback's guard test."""
    return (row.get("rsid", ""), _norm(row.get("variant", ""))) in _ROW_INDEX


def observation_from_record(record: dict) -> GenotypeObservation:
    """Build an observation from a carrier record produced by `_dose_and_reason`.

    Reads ploidy and sex when the record carries them and does NOT invent
    them: an X-linked locus with no sex call yields `sex=UNKNOWN`, which
    resolves to an explicit uncertainty rather than a guessed diploid state.
    """
    dose = record.get("dosage")
    sex_raw = str(record.get("sex") or record.get("inferred_sex") or "").lower()
    sex = (Sex.MALE if sex_raw.startswith("m")
           else Sex.FEMALE if sex_raw.startswith("f") else Sex.UNKNOWN)
    ploidy = record.get("ploidy")
    if ploidy is None:
        gt = str(record.get("genotype") or "")
        # A one-character genotype at an X-linked locus is a haploid call.
        if len(gt) == 1 and gt.isalpha():
            ploidy = 1
        elif len(gt) == 2 and gt.isalpha():
            ploidy = 2
    return GenotypeObservation(
        allele_count=dose, ploidy=ploidy, sex=sex,
        modifiers_resolved=bool(record.get("modifiers_resolved")),
        phase_known=bool(record.get("phase_known")),
        phase=PhaseState.parse(record.get("phase")),
        evidence_state=str(record.get("evidence_state") or ""))


_ROW_INDEX = _build_row_index()


def canonical_benefit_id(finding: "ResolvedFinding") -> str:
    """The identity of the CLINICAL BENEFIT, not of the record describing it.

    This is the deduplication key, and it is built from declared identifiers
    only. The previous key was
    `finding["finding"].lower().split("-")[0].strip()` -- a display string --
    which is why one HFE C282Y homozygote booked $1,560 twice: the carrier
    table spells the genotype "HFE C282Y homozygous" and
    `INTERACTION_ECONOMICS` spells it "HFE C282Y/C282Y", so the keys never
    collided even though both routed to the same 'IronOverload' anchor.

    Keyed on (context, resolved state). The state belongs in the key because
    the carrier benefit and the affected benefit are genuinely different
    pathways for the same variant, and collapsing them is the het/hom defect
    from the other direction.
    """
    return f"benefit:{finding.context_id}:{finding.clinical_state.value}"
