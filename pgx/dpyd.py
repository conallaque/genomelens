# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""DPYD: identity repaired first, economics only afterwards.

WHY THIS FILE EXISTS SEPARATELY. DPYD was the highest-consequence
pharmacogenomic gap in the repository and also the most broken: economic
parameters were declared in `econ/value_of_information.py` with a published
cost-saving source, a named pathway existed in `econ/frontier.py`, and there
was NO entry in `pgx.core.GENES` -- so the value had no genotype behind it.
Worse, `core/variant_identity.py` recorded two DPYD variants with their rsIDs
exchanged, and `tools/build_allele_reconciliation.py` documents the swap
directly:

    rs55886062  c.1679T>G  p.Ile560Ser  labeled D949V
    rs67376798  c.2846A>T  p.Asp949Val  labeled I560S

An attractive pathway is exactly the situation in which an identity gate gets
quietly relaxed, so the identity was settled before any number was written.

HOW IDENTITY WAS ESTABLISHED. DPYD is on the minus strand, so a coding-strand
HGVS reference base must equal the COMPLEMENT of the GRCh38 plus-strand
reference. That is a test, not an assumption: if the gene were plus-strand, or
a variant were assigned to the wrong position, the complement would not match.
Checked against `data/dbsnp_alleles.tsv` (REF-verified GRCh38):

    rs3918290   c.1905+1G>A   1:97450058  REF C  = complement(G)   ALT T   PASS
    rs55886062  c.1679T>G     1:97515787  REF A  = complement(T)   ALT C   PASS
    rs67376798  c.2846A>T     1:97082391  REF T  = complement(A)   ALT A   PASS
    rs56038477  c.1236G>A     absent from the extract                      UNVERIFIED

Three independent loci agreeing on orientation is what makes this a
verification rather than a coincidence.

THE SIBLING-ALLELE TRAP, avoided explicitly. rs55886062 registers TWO ALTs,
C and T. The intended allele is C. Storing T would screen a different
registered variant at the same position -- the precise defect class
(`WRONG_SIBLING_ALT`) that put CHEK2 on p.I157S and Factor V Leiden on a
complement. rs3918290 registers three ALTs and the intended one is T.

HapB3 (rs56038477) WAS UNVERIFIED, and therefore economically blocked, because
the REF-verified extract above lacked it. It is one of the four variants EMA
requires, so that was a real coverage gap and not a rounding error. It is
verified now (2026-11-23, lane B, B9), by the same test on a table the repository
already carried: `data/rsid_grch38_coordinates.tsv` (dbSNP esummary, 2026-09-12)
has it at 1:97573863 with REF C, and the GRCh38 reference FASTA agrees:

    rs56038477  c.1236G>A     1:97573863  REF C  = complement(G)   ALT T   PASS

THE ONE THING TO KEEP IN VIEW: c.1236G>A is a TAG. It is the synonymous exonic
variant (E412E) of the HapB3 haplotype; CPIC (January 2024 update, vendored in
`cpic_data/PA166109594.json`) names the deep-intronic c.1129-5923C>G
(rs75017182) as the likely cause, keeps the haplotype definition for tests that
type only the tag, asks that such a result say the function was INFERRED from the
tag, and notes that in rare cases the causal variant is absent despite it.
`HAPB3_TAG_DISCLOSURE` carries that sentence to every place the call is shown.
"""
from __future__ import annotations

from dataclasses import dataclass

VERIFIED = "identity_verified"
UNKNOWN = "identity_unknown"


@dataclass(frozen=True)
class DpydAllele:
    """One DPYD variant with a plus-strand identity and an activity value."""

    rsid: str
    coding: str
    protein: str
    star_allele: str
    chrom: str
    pos_grch38: int | None
    plus_ref: str
    plus_alt: str
    registered_alts: tuple[str, ...]
    activity_value: float
    """CPIC activity value per allele: 0 no function, 0.5 decreased, 1
    normal. Summed across two alleles to give the activity score."""

    identity_status: str = VERIFIED
    identity_evidence: str = ""
    mislabelled_as: str = ""
    source: str = ""
    tag_of: str = ""
    """What this allele stands in for, when it is a tag rather than the cause: the call infers a function from it."""

    @property
    def sibling_alt_risk(self) -> bool:
        """Whether a wrong-strand or wrong-sibling store would land on
        another registered variant here rather than failing loudly."""
        return len(self.registered_alts) > 1


DPYD_ALLELES: dict[str, DpydAllele] = {
    "rs3918290": DpydAllele(
        rsid="rs3918290", coding="c.1905+1G>A", protein="splice donor loss",
        star_allele="*2A", chrom="1", pos_grch38=97_450_058,
        plus_ref="C", plus_alt="T", registered_alts=("A", "G", "T"),
        activity_value=0.0, identity_status=VERIFIED,
        identity_evidence="plus-strand REF C equals complement(G) from "
                          "c.1905+1G>A; intended ALT T is among the three "
                          "registered ALTs",
        source="CPIC fluoropyrimidine guideline; data/dbsnp_alleles.tsv"),
    "rs55886062": DpydAllele(
        rsid="rs55886062", coding="c.1679T>G", protein="p.Ile560Ser",
        star_allele="*13", chrom="1", pos_grch38=97_515_787,
        plus_ref="A", plus_alt="C", registered_alts=("C", "T"),
        activity_value=0.0, identity_status=VERIFIED,
        identity_evidence="plus-strand REF A equals complement(T) from "
                          "c.1679T>G; intended ALT is C, and T is a DIFFERENT "
                          "registered variant at this position",
        mislabelled_as="D949V",
        source="CPIC fluoropyrimidine guideline; data/dbsnp_alleles.tsv"),
    "rs67376798": DpydAllele(
        rsid="rs67376798", coding="c.2846A>T", protein="p.Asp949Val",
        star_allele="c.2846A>T", chrom="1", pos_grch38=97_082_391,
        plus_ref="T", plus_alt="A", registered_alts=("A",),
        activity_value=0.5, identity_status=VERIFIED,
        identity_evidence="plus-strand REF T equals complement(A) from "
                          "c.2846A>T; sole registered ALT is A",
        mislabelled_as="I560S",
        source="CPIC fluoropyrimidine guideline; data/dbsnp_alleles.tsv"),
    "rs56038477": DpydAllele(
        rsid="rs56038477", coding="c.1236G>A", protein="p.Glu412= (E412E; HapB3 tag)",
        star_allele="HapB3", chrom="1", pos_grch38=97_573_863,
        plus_ref="C", plus_alt="T", registered_alts=("A", "G", "T"),
        activity_value=0.5, identity_status=VERIFIED,
        identity_evidence="plus-strand REF C (GRCh38 FASTA 1:97573863, and the "
                          "dbSNP esummary row of data/rsid_grch38_coordinates.tsv) "
                          "equals complement(G) from c.1236G>A; intended ALT T is "
                          "among the three registered ALTs, and A and G are "
                          "DIFFERENT registered variants at this position",
        source="CPIC fluoropyrimidine guideline update notes (cpic_data/"
               "PA166109594.json); AEMPS/SEFF/SEOM table (cpic_data/PA166254881.json, "
               "which gives E412E, activity score 0.5, 4.1-4.8% in Europeans); "
               "data/rsid_grch38_coordinates.tsv",
        tag_of="c.1129-5923C>G (rs75017182), the likely causal deep-intronic variant of the HapB3 haplotype"),
    "rs115232898": DpydAllele(
        rsid="rs115232898", coding="c.557A>G", protein="p.Tyr186Cys",
        star_allele="c.557A>G", chrom="1", pos_grch38=97_699_474,
        plus_ref="T", plus_alt="C", registered_alts=("A", "C"),
        activity_value=0.5, identity_status=VERIFIED,
        identity_evidence="plus-strand REF T (dbSNP esummary 2026-12-05 and the GRCh38 base held in data/pgx_definitions/allele_definitions.json, 1:97699474) equals "
                          "complement(A) from c.557A>G; the intended ALT C is the one CPIC's definition lists (g.97699474T>C) and is among the two registered ALTs, "
                          "and A (c.557A>T) is a DIFFERENT registered variant at this position",
        source="CPIC DPYD allele definitions and diplotype table (data/pgx_definitions/allele_definitions.json: c.557A>G with Reference is an Intermediate "
               "Metabolizer); AEMPS/SEFF/SEOM table 3 (cpic_data/PA166254881.json: decreased function)"),
}

# Dose recommendations by genotype, taken from the AIOM guideline annotation
# already vendored in this repository at `cpic_data/PA166312801.json`. Quoted
# rather than paraphrased so the mapping is checkable.
DPYD_DOSE_BY_GENOTYPE: dict[str, str] = {
    "c.1905+1GG": "100% of the normal dose",
    "c.1905+1GA": "50% of the normal dose",
    "c.1905+1AA": "avoid fluoropyrimidines",
    "c.1679TT": "100% of the normal dose",
    "c.1679TG": "50% of the normal dose",
    "c.1679GG": "avoid fluoropyrimidines",
    "c.2846AA": "100% of the normal dose",
    "c.2846AT": "50% of the normal dose",
    "c.2846TT": "avoid fluoropyrimidines",
    "c.1236GG": "100% of the normal dose",
    "c.1236GA": "75% of the normal dose",
    "c.1236AA": "50% of the normal dose",
    # c.557A>G: the AEMPS/SEFF/SEOM table (cpic_data/PA166254881.json) gives 50% for every intermediate metabolizer, and CPIC's table makes c.557A>G an intermediate metabolizer
    # on its own or homozygous (activity score 1.0), so both carrier genotypes read 50% of the normal dose, the same sentence the intermediate band already states.
    "c.557AA": "100% of the normal dose",
    "c.557AG": "50% of the normal dose",
    "c.557GG": "50% of the normal dose",
}

#: WHERE THE VENDORED GUIDELINES DISAGREE ON A DOSE. The table above is the Italian AIOM/SIF annotation. For one genotype it differs from
#: CPIC (November 2018 update: 50% for every activity score 1.5, among them HapB3 heterozygotes) and from the Spanish AEMPS/SEFF/SEOM table
#: (`cpic_data/PA166254881.json`: 50% for every intermediate metabolizer, HapB3 included). A disagreement is stated on the recommendation,
#: with each source and its number, and is never resolved by picking one.
DPYD_DOSE_DISAGREEMENTS: dict[str, dict[str, str]] = {
    "c.1236GA": {"AIOM/SIF": "75% of the normal dose",
                 "CPIC (November 2018 update) and AEMPS/SEFF/SEOM": "50% of the normal dose"},
}

DOSE_SOURCE = ("AIOM/SIF recommendations as vendored in "
               "cpic_data/PA166312801.json; EMA/PRAC 2020 "
               "(EMA/125891/2020) recommends DPYD pre-treatment testing")

HAPB3_RSID = "rs56038477"

#: THE SENTENCE CPIC ASKS FOR when HapB3 is called from its exonic tag (January 2024 update): that the decreased function was inferred from
#: the tag, and that in rare cases the causal variant may be absent despite it. Carried to the gene card, the recommendation and the row.
HAPB3_TAG_DISCLOSURE = ("HapB3 is called here from its exonic tag, c.1236G>A (rs56038477): the decreased function is inferred from the tag. "
                        "CPIC recommends typing the causal variant, c.1129-5923C>G (rs75017182), directly where possible, and notes that in rare "
                        "cases it is absent despite the tag.")

#: CPIC's notes on HapB3 (vendored guideline annotation `cpic_data/PA166109594.json`, ClinPGx data under CC BY-SA 4.0), in order. Facts only.
CPIC_HAPB3_NOTES: tuple[tuple[str, str], ...] = (
    ("2018-11", "a prospective study supports a 50% dose reduction for heterozygous carriers of c.2846A>T or HapB3 (c.1129-5923C>G, or its "
                "tag c.1236G>A); all intermediate metabolizers with an activity score of 1.5 should receive a 50% reduction"),
    ("2024-01", "c.1129-5923C>G is defined separately as the likely cause and the HapB3 definition is kept for tag-only tests; a publication "
                "reports possibly reduced effectiveness, and more toxicity, in c.1236G>A carriers dosed 25% lower; the authors want more "
                "studies before changing the dose and stress titration after the first cycle for activity score 1.5"),
    ("2026-07", "c.1129-5923C>G is given an allele value of 0.75 (activity score 1.75 for a heterozygote; start at 75% of the intended dose "
                "in cycle 1, then consider escalation); the change is specific to that variant and is not applied to others that shared its "
                "earlier value; pending the full guideline"),
)

#: DPYD variants the screen does not type. HapB3's cause is among them (the call is inferred from the tag); the other five are the rarer
#: variants the AEMPS/SEFF/SEOM table lists as supported by moderate evidence (`cpic_data/PA166254881.json`, Table 3); c.557A>G is typed now.
NOT_TYPED_DPYD_ALLELES: tuple[str, ...] = (
    "c.1129-5923C>G (rs75017182), the likely cause of HapB3, which is called here only through its tag",
    "five rarer variants with moderate evidence: c.1898del (*3), c.295_298del (*7), c.703C>T (*8), c.2983G>T (*10) and c.1156G>T (*12)",
)


def activity_score(observed: dict[str, int]) -> tuple[float | None, str]:
    """Activity score from observed allele counts, or None with a reason.

    `observed` maps rsID to copies of the variant allele. Returns None if any
    contributing variant's identity is unverified -- a score computed partly
    from an unverified allele is not a score, and DPD activity is the input to
    a dose decision that can be fatal if wrong.
    """
    blocked = [rs for rs, n in observed.items()
               if n and DPYD_ALLELES.get(rs, None) is not None
               and DPYD_ALLELES[rs].identity_status != VERIFIED]
    if blocked:
        return None, (f"identity unverified for {', '.join(blocked)}, so no "
                      f"activity score may be computed")
    unknown = [rs for rs in observed if rs not in DPYD_ALLELES]
    if unknown:
        return None, f"undeclared DPYD variant(s): {', '.join(unknown)}"

    # Two alleles, each starting at normal function. EVERY variant copy counts (a variant allele cannot be carried more than twice, so
    # a single allele's copies are capped at two). Until 2026-11-23 the total was also capped at two copies, in dictionary order,
    # which was harmless while only one allele was a decreased-function one; with HapB3 beside c.2846A>T a person can carry three or
    # four decreased-function copies (two variants on one chromosome), and counting only the first two scored such a person Intermediate
    # when the sum is Poor. Phase is unknown, so the conservative reading stands: false reassurance is the worst output here.
    score = 2.0
    for rs, n in observed.items():
        if not n:
            continue
        score -= min(n, 2) * (1.0 - DPYD_ALLELES[rs].activity_value)
    return max(score, 0.0), ""


def phenotype_for(score: float | None) -> str:
    """CPIC phenotype bands. Returns an explicit unknown rather than a guess."""
    if score is None:
        return "Indeterminate"
    if score >= 2.0:
        return "Normal Metabolizer (NM)"
    if score >= 1.0:
        return "Intermediate Metabolizer (IM)"
    return "Poor Metabolizer (PM)"


def identity_report() -> list[dict]:
    return [{
        "rsid": a.rsid, "coding": a.coding, "protein": a.protein,
        "star_allele": a.star_allele,
        "position": (f"{a.chrom}:{a.pos_grch38}" if a.pos_grch38 else ""),
        "plus_ref": a.plus_ref, "plus_alt": a.plus_alt,
        "n_registered_alts": len(a.registered_alts),
        "sibling_alt_risk": a.sibling_alt_risk,
        "activity_value": a.activity_value,
        "identity_status": a.identity_status,
        "was_mislabelled_as": a.mislabelled_as,
        "identity_evidence": a.identity_evidence,
        "tag_of": a.tag_of,
    } for a in DPYD_ALLELES.values()]


def verified_alleles() -> tuple[str, ...]:
    return tuple(rs for rs, a in DPYD_ALLELES.items()
                 if a.identity_status == VERIFIED)


def audit_identity_declarations() -> list[str]:
    """The identity gate for `DPYD_ALLELES`, named in `curated_sources`.

    Fails closed: a verified allele must carry a position, a plus-strand
    REF/ALT pair and its evidence, and an unverified one must NOT carry a
    position that could be mistaken for a verified coordinate.
    """
    problems: list[str] = []
    for rs, a in DPYD_ALLELES.items():
        if a.identity_status == VERIFIED:
            if not (a.chrom and a.pos_grch38 and a.plus_ref and a.plus_alt):
                problems.append(
                    f"{rs}: marked verified without a complete plus-strand "
                    f"identity")
            if not a.identity_evidence:
                problems.append(f"{rs}: verified with no stated evidence")
            if a.plus_alt not in a.registered_alts:
                problems.append(
                    f"{rs}: intended ALT {a.plus_alt} is not among the "
                    f"registered ALTs {a.registered_alts}")
        else:
            if a.pos_grch38 is not None:
                problems.append(
                    f"{rs}: unverified but carries a position, which could "
                    f"be read as a verified coordinate")
        if not a.source:
            problems.append(f"{rs}: no source recorded")
    return problems


def coverage_caveat() -> str:
    """The coverage limit the DPYD panel states: which of the EMA-recommended variants are typed, how HapB3 is called, what is not typed, and that a Normal Metabolizer result does
    not rule out reduced activity. Empty only when every variant is typed directly and nothing is a tag."""
    uncovered = [a for rs, a in DPYD_ALLELES.items() if rs not in verified_alleles()]
    tags = [DPYD_ALLELES[rs] for rs in verified_alleles() if DPYD_ALLELES[rs].tag_of]
    parts = []
    if uncovered:
        names = ", ".join(f"{a.star_allele} ({a.coding}, {a.rsid})" for a in uncovered)
        parts.append(f"this panel scores {len(verified_alleles())} of {len(DPYD_ALLELES)} guideline DPYD alleles. Not assessed: {names} -- {uncovered[0].identity_evidence}.")
    elif tags:
        parts.append(f"this panel types all {len(DPYD_ALLELES)} EMA-recommended DPYD variants.")
    parts.extend(HAPB3_TAG_DISCLOSURE for a in tags if a.rsid == HAPB3_RSID)
    parts.append("It does not type " + "; nor ".join(NOT_TYPED_DPYD_ALLELES) + ". A Normal Metabolizer result here does not rule out reduced DPD activity from an allele this panel cannot read.")
    return "COVERAGE LIMIT: " + " ".join(parts) if (uncovered or tags) else ""


def het_dose_exceptions(keys: dict[str, tuple[str, str, str]]) -> str:
    """One sentence for each typed heterozygote genotype the vendored guidelines disagree on (`DPYD_DOSE_DISAGREEMENTS`), naming each source and its dose; empty when they agree.

    `keys` maps an rsID to its three genotype keys (reference homozygote, heterozygote, variant homozygote) in the dose table's notation."""
    out = ""
    for rs in verified_alleles():
        het = keys[rs][1]
        if het in DPYD_DOSE_DISAGREEMENTS:
            label = DPYD_ALLELES[rs].coding + (" (HapB3)" if rs == HAPB3_RSID else "")
            out += f" For a {label} heterozygote the sources differ. " + " ".join(f"{src}: {dose}." for src, dose in DPYD_DOSE_DISAGREEMENTS[het].items())
    return out
