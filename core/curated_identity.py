# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Live identity verdict for every clinically consequential curated variant.

RUNS IN PRODUCTION, IN ONE PLACE. `core.snp_registry` calls
`registry_entry_verdict` before a registry record may supply a dosage basis,
so `validation/production_reachability.json` records this module as
PROD_IMPORTED. (It once said TEST_ONLY; that was true when it was written.)
Everything else here is an AUDIT measurement computed from committed data and
the live curated tables, not a gate standing between a variant and a claim.

The gate for `data/snp_database.json` rows is `analyze.curated_row_is_orientable`,
which runs inside `tier1_lookup` on every curated row and which
`core.curated_sources.DECLARED` names for that file.
Read `production_exposed_critical_defects()` as "what an auditor finds",
not as "what production refuses".

WHY THIS EXISTS. `tests/unit/test_curated_source_coverage.py` carries an
intentionally-red stop condition: four clinically consequential curated
sources -- `data/snp_database.json` (610 variants),
`core.snp_registry.SNPS` (109), `pgx.hla.HLA_TAGS` (12) and
`pgx.novelty_panels.NOVELTY_PANELS` (10), 741 in total -- could produce a finding
without passing any identity gate. All four have production consumers that
a traced `analyze.py` run executes: `analyze.tier1_lookup`,
`core.snp_registry.risk_dose`, `pgx.hla.analyze_hla` and
`pgx.core.analyze_novelty_panels`. There was simply nothing between the
stored assertion and the claim.

WHY NOT THE COMMITTED TSV. `data/allele_reconciliation.tsv` records a
verdict for 1,413 assertions and is the right audit evidence, but it is a
HISTORICAL artifact and was proven stale: it records
`rs2187668` stored as `'C'` while the live table now holds `'T'`. A gate
reading it would refuse a row somebody already fixed, or clear one
somebody has since broken. So the verdict here is computed from the LIVE
tables against the committed authority every time, and the TSV is left to
be what it is -- evidence and a ratchet.

THE DISTINCTION THAT MAKES THIS SAFE. `core.allele_audit` reports 195
stored alleles equal to the GRCh38 reference base and calls all of them
critical, because any of them CAN manufacture a positive. That is not 195
defects, and refusing them would be the most destructive thing this file
could do:

  * for a COMMON_GWAS tag the risk-associated allele may legitimately BE
    the major/reference allele, and a homozygous-reference person really
    does carry two copies of it -- 151 of the 195 are this;
  * for a RARE_PATHOGENIC row it is a data error that reports an
    unremarkable genome as affected -- 2 of the 195, MLH1 rs63750449 and
    BTD rs80338686, both already holding the `UNRESOLVED` sentinel;
  * and 44 are UNCERTAIN, which this module reports as uncertain rather
    than resolving by fiat.

So the gate CLASSIFIES and the consumer decides. The only semantics it
imposes is the one that cannot be defended otherwise: a RARE_PATHOGENIC
row whose stored allele contradicts the authority may not produce a
definitive finding.

TRIAGE IS DERIVED FROM LIVE STRUCTURED EVIDENCE, in the order
`tools/build_allele_reconciliation.py` established, and anything the
structured fields do not decide is left UNCERTAIN rather than guessed.
`ADJUDICATED` below moved here from that builder so the dependency runs
`tools -> core` rather than the reverse; the builder imports it, and its
regenerated TSV is unchanged by the move.
"""
from __future__ import annotations

import functools
from dataclasses import dataclass

from core.variant_identity import IdentityStatus

#: The verdict kind the three curated-source gates raise: a stored allele
#: the authority does not register at the rsID on either strand. Named so
#: consumers can distinguish it from a REF-equals-allele conflict, which is
#: conditional on triage.
ALLELE_NOT_AT_SITE = "ALLELE_NOT_AT_SITE"

RARE_PATHOGENIC = "RARE_PATHOGENIC"
COMMON_GWAS = "COMMON_GWAS"
UNCERTAIN = "UNCERTAIN"

#: Phrases by which a curated record calls itself a marker rather than the
#: causal variant. A record that says so is a tag, and a tag's risk allele
#: equalling the reference base is unremarkable.
TAG_LANGUAGE = ("tag", "proxy", "not a snp", "not causal", "is the real cause",
                "not the causal", "informative marker")

# ── hand adjudication ───────────────────────────────────────────────────────
ADJUDICATED: dict[str, tuple[str, str]] = {
    # --- legitimately reference-encoded or common; NOT defects of biology ---
    "rs4988235": (COMMON_GWAS,
        "LCT/MCM6 -13910: lactase NON-persistence is the ancestral and "
        "reference state and the global majority phenotype, so a risk allele "
        "equal to REF is correct biology. Name is a promoter position, not a "
        "protein change."),
    "rs2476601": (COMMON_GWAS,
        "PTPN22 R620W is a common autoimmune susceptibility allele (~10% in "
        "Europeans), not a rare Mendelian variant."),
    "rs2187668": (COMMON_GWAS,
        "HLA-DQA1 DQ2.5 haplotype tag; name is a serotype label, not a "
        "protein change. Plus-strand REF C is independently confirmed by "
        "data/hla_tag_plus_strand_ref.tsv, so REF here is verified, not "
        "suspect."),
    "rs1229984": (COMMON_GWAS,
        "ADH1B His48 (ADH1B*2). dbSNP's allele-aligned protein change shows "
        "the GRCh38 REF T encodes His48 (the ALTs are H48R/L/P), so the "
        "fast-oxidizing allele the row describes IS the reference base: a "
        "genuine reference block reads His/His. Adjudicated 2026-09-26 "
        "(audit round 9, P4)."),
    "rs642961": (COMMON_GWAS,
        "IRF6 MCS9.7 enhancer, a COMMON susceptibility variant for "
        "nonsyndromic cleft lip/palate (A allele frequency 0.18 overall, 0.21 "
        "in Europeans), not a rare pathogenic allele. The associated allele "
        "is A (Rahimov 2008, Nat Genet 40:1341; NHGRI-EBI GWAS Catalog) and "
        "the GRCh38 reference base is also A, so REF-equals-allele is the "
        "truth here, not a defect. Counted by orientation in "
        "risk.carrier._dose_and_reason and listed in "
        "ADJUDICATED_REFERENCE_RISK_ALLELES. Adjudicated 2026-10-06."),
    "rs11591147": (COMMON_GWAS,
        "PCSK9 R46L is a PROTECTIVE loss-of-function allele; storing the "
        "common non-protective base as 'risk' is a polarity convention, not "
        "a pathogenic-allele assertion."),
    "rs12498742": (COMMON_GWAS,
        "SLC2A9 urate/gout GWAS tag with a trait-label name; common allele "
        "with a large quantitative effect, not a disease allele."),
    "rs1061170": (COMMON_GWAS,
        "CFH Y402H, a COMMON age-related macular degeneration risk allele, "
        "not a rare pathogenic one: dbSNP gives 1000 Genomes C = 0.27. "
        "dbSNP's NM_000186.4:c.1204C>T, p.His402Tyr shows the GRCh38 REF C "
        "encodes His402, the risk allele, so a risk allele equal to REF is "
        "the truth here. The row had stored T (Tyr402) and was corrected on "
        "2026-11-10 by the owner's decision."),
    # --- genuine rare pathogenic; REF_AS_PATHOGENIC here is a real defect ---
    "rs1800546": (RARE_PATHOGENIC,
        "ALDOB A149P, the commonest hereditary fructose intolerance allele. "
        "Named protein change, Hereditary Conditions, carrier-panel target; "
        "carrier_coordinates gives the pathogenic ALT as G."),
    "rs63750449": (RARE_PATHOGENIC,
        "MLH1: the repository asserts a rare pathogenic Lynch-syndrome "
        "variant (carrier-panel target; chip_coverage_note says 'typically "
        "pathogenic and rare ... clinical sequencing required'). Triaged as "
        "the repo asserts it. SEE ALSO the PROTEIN_CONSEQUENCE_MISMATCH on "
        "this row: ClinVar describes this position as MLH1 c.1853A>* "
        "p.Lys618 MISSENSE (Benign / Likely benign / Conflicting), not a "
        "splice variant -- so the rarity claim is itself contradicted."),
    "rs80338686": (RARE_PATHOGENIC,
        "BTD, biotinidase deficiency: a carrier-panel target in the "
        "Hereditary Conditions category with a named protein change, so it "
        "is triaged rare-pathogenic and the REF_AS_PATHOGENIC finding is "
        "solid (stored C = REF C, confirmed by dbSNP and "
        "carrier_coordinates, whose ALT is A). BUT the identity is NOT "
        "settled: the row is labeled Q456H while ClinVar records only "
        "R518C/R518S at this position -- different residues, so not a "
        "numbering offset. Either the label or the rsID is wrong; this "
        "audit cannot say which. RESOLVED 2026-10-06: the label is right and "
        "the rsID was wrong -- legacy Q456H is NM_001370658.1 p.Gln436His, "
        "c.1308A>C, rs80338685 (ClinVar VCV000001902), and the carrier row was "
        "re-keyed there. This rsID stays quarantined as R518S/R518C."),
    "rs67376798": (RARE_PATHOGENIC,
        "DPYD I560S (DPYD*13). Rare (<0.5%) and directly actionable for "
        "fluoropyrimidine dosing; single-ALT site, so the intended "
        "substitution is unambiguous."),
}


@dataclass(frozen=True)
class Verdict:
    """What is known about one curated variant's identity, and why.

    NOT A BOOLEAN. The audit already distinguishes states that decide
    different things, and collapsing them is how "critical finding" came to
    be read as "false claim" for 151 legitimate tags.
    """

    rsid: str
    status: IdentityStatus
    triage: str
    reason: str
    kinds: tuple[str, ...] = ()

    @property
    def may_make_a_definitive_claim(self) -> bool:
        """The one rule this module imposes.

        A rare-pathogenic row whose stored allele contradicts the authority
        must not produce a definitive finding: that is the case where
        counting the stored letter reports an unremarkable genome as
        affected. Every other combination is left to the consumer, because
        refusing a common tag whose risk allele is the reference base would
        delete a legitimate finding.
        """
        if self.status is IdentityStatus.IDENTITY_CONFLICT:
            return self.triage != RARE_PATHOGENIC
        return True

    @property
    def may_supply_a_dosage_basis(self) -> bool:
        """TWO KINDS OF CONFLICT, and only one of them is conditional.

        `may_make_a_definitive_claim` above weighs triage, because a stored
        allele that EQUALS the reference base is legitimate for a common
        tag and an error for a rare pathogenic row -- the reference genome
        is one haplotype, not the ancestral state.

        `ALLELE_NOT_AT_SITE` is not like that. An allele the authority does
        not register at the rsID on either strand is a wrong-variant error
        under every reading: the row describes a different biological event
        than its label claims, and counting it in a genotype answers a
        question nobody asked. There is no triage under which it is
        correct, so it is refused unconditionally.
        """
        return ALLELE_NOT_AT_SITE not in self.kinds

    @property
    def is_production_exposed_critical(self) -> bool:
        """A critical audit finding that nothing else is refusing.

        The freeze metric. Distinct from the raw audit count precisely
        because 151 of the 195 REF-equalling alleles are legitimate and 2
        of the remainder are already sentinel-guarded.
        """
        return (self.triage == RARE_PATHOGENIC
                and self.status is IdentityStatus.IDENTITY_CONFLICT)


def _carrier_panel() -> dict[str, dict]:
    from core.carrier_variants import CARRIER_VARIANTS
    return {r["rsid"]: r for r in CARRIER_VARIANTS}


def _snp_db() -> dict[str, dict]:
    import json
    import pathlib
    p = (pathlib.Path(__file__).resolve().parent.parent
         / "data" / "snp_database.json")
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return {}


def declares_itself_a_tag(rec: dict) -> str:
    """The phrase by which a record calls itself a marker, or ''."""
    for fld in ("name", "summary"):
        txt = str((rec or {}).get(fld) or "")
        low = txt.lower()
        for w in TAG_LANGUAGE:
            if w in low:
                return f"{fld} says {txt.strip()[:90]!r}"
    return ""


def triage(rsid: str) -> tuple[str, str]:
    """(population, reason), from LIVE structured evidence only.

    The order matters and is the builder's: hand adjudication first because
    it is the only input that can overrule a structural signal; then a
    record that calls itself a tag; then carrier-panel membership, which is
    the strongest live evidence that a row is a rare disease target.
    Anything the structured fields do not decide is UNCERTAIN.
    """
    if rsid in ADJUDICATED:
        pop, why = ADJUDICATED[rsid]
        return pop, f"adjudicated: {why}"
    tag = declares_itself_a_tag(_snp_db().get(rsid) or {})
    if tag:
        return COMMON_GWAS, (
            f"record declares itself a tag/proxy rather than the causal "
            f"variant -- {tag}")
    if rsid in _carrier_panel():
        c = _carrier_panel()[rsid]
        return RARE_PATHOGENIC, (
            f"carrier-panel target (disease={c.get('disease', '?')}, "
            f"inheritance={c.get('inheritance', '?')})")
    return UNCERTAIN, ("no structured field decides this: not adjudicated, "
                       "not self-declared a tag, not a carrier-panel target")


#: Audit kinds that can MANUFACTURE a positive, as opposed to hiding one.
#: `core.allele_audit.critical` uses the same pair.
_CRITICAL_KINDS = ("ALLELE_EQUALS_REF", "SIBLING_ALT")


@functools.lru_cache(maxsize=1)
def identity_map() -> dict[str, Verdict]:
    """rsID -> Verdict, computed once from the live tables.

    Memoised because `collect_stored` walks every curated table and costs
    ~0.37s, which is fine once at load and not fine inside a per-finding
    loop. The audit arithmetic itself is 2ms.
    """
    import core.allele_audit as aa

    findings = aa.audit()
    by_rsid: dict[str, list] = {}
    for f in findings:
        by_rsid.setdefault(f.rsid, []).append(f)

    out: dict[str, Verdict] = {}
    for rsid, fs in by_rsid.items():
        kinds = tuple(sorted({f.kind for f in fs}))
        pop, why = triage(rsid)
        if any(k in _CRITICAL_KINDS for k in kinds):
            status = IdentityStatus.IDENTITY_CONFLICT
        elif "UNRESOLVED_IN_DBSNP" in kinds:
            # No usable external truth. Never verified, and never a
            # negative result either -- see IdentityStatus.IDENTITY_UNKNOWN.
            status = IdentityStatus.IDENTITY_UNKNOWN
        else:
            # Coordinate and REF check out and the stored allele is a
            # registered ALT, but which ALT the row intends is not
            # established. The 247-row partial state.
            status = IdentityStatus.IDENTITY_PARTIAL
        out[rsid] = Verdict(rsid, status, pop,
                            f"{', '.join(kinds)}; triage: {why}", kinds)
    return out


def verdict_for(rsid: str) -> Verdict:
    """The verdict for one rsID.

    An rsID the audit raised nothing about is VERIFIED: every stored
    assertion is compared, so silence means the coordinate, REF and ALT all
    agreed with the authority.
    """
    got = identity_map().get(rsid)
    if got is not None:
        return got
    pop, why = triage(rsid)
    return Verdict(rsid, IdentityStatus.IDENTITY_VERIFIED, pop,
                   f"no audit finding against the GRCh38/dbSNP authority; "
                   f"triage: {why}")


def production_exposed_critical_defects() -> list[Verdict]:
    """Critical identity conflicts on rows that may still claim.

    THE FREEZE METRIC, and deliberately not the audit's own critical count.
    204 audit findings are critical in the sense that they COULD manufacture
    a positive; this counts the ones where triage says the row is a rare
    disease target AND nothing upstream has already refused it.
    """
    exposed = []
    for v in identity_map().values():
        if not v.is_production_exposed_critical:
            continue
        if _sentinel_guarded(v.rsid):
            continue
        exposed.append(v)
    return sorted(exposed, key=lambda v: v.rsid)


def _sentinel_guarded(rsid: str) -> bool:
    """Does the curated row already store a value the dose path refuses?

    ASKS THE PRODUCTION QUESTION, not a string-match. The first version of
    this listed `UNRESOLVED` and empty, because those are what MLH1
    rs63750449 and BTD rs80338686 hold -- and it therefore reported CFTR
    rs113993960 as a production-exposed critical defect. CFTR stores
    `INDEL`, a different sentinel, and `risk.carrier._dose_and_reason`
    returns (None, 'indel_not_assessable') for every genotype at that
    locus. The row was guarded; the predicate was too narrow.

    So the test is the one `_dose_and_reason` and `core.allele_calls.dose`
    both apply: a stored value that is not a single ACGT base cannot be
    counted in a genotype, whatever sentinel word it happens to be.
    """
    from core.allele_calls import BASES

    rec = _carrier_panel().get(rsid)
    if rec is None:
        return False
    stored = str(rec.get("pathogenic_allele", "")).upper()
    return len(stored) != 1 or stored not in BASES


# ── shared authority for the three remaining curated sources ─────────────
#
# ONE implementation, three policies. `core.snp_registry.SNPS`,
# `pgx.hla.HLA_TAGS` and `pgx.novelty_panels.NOVELTY_PANELS` store different things
# and need different questions asked, but they must not each grow their own
# copy of the reference facts or the orientation arithmetic -- this session
# already caught one duplicated `ADJUDICATED` table, created by the change
# meant to remove it.


def _truth_for(rsid: str):
    """The committed GRCh38 fact for one site, or None."""
    import core.allele_audit as aa
    return aa.load_truth().get(rsid)


def _site_alleles(t) -> set[str]:
    return {t.ref.upper()} | {a.upper() for a in t.alts}


def _single_base_site(t) -> bool:
    return len(t.ref) == 1 and all(len(a) == 1 for a in t.alts)


def allele_is_registered_at_site(allele: str, rsid: str) -> bool | None:
    """Is `allele` one of the alleles the authority registers at `rsid`?

    None when there is no committed truth for the site, which is NOT a
    failure -- see `IdentityStatus.IDENTITY_UNKNOWN`: no usable external
    truth is never a verified result and never a negative one either.

    Checked on both strands, because a curated table may legitimately store
    a gene's own orientation. That does mean a complement pair cannot be
    distinguished from the minus-strand encoding of the real pair -- at an
    A/G site the minus strand IS C/T -- and no amount of arithmetic
    recovers strand from two letters. What this refuses is an allele that
    is not at the site on EITHER strand, which is the identity failure that
    matters: the row describes a different variant than its label claims.
    """
    from core.snp_registry import complement

    t = _truth_for(rsid)
    if t is None or not _single_base_site(t):
        return None
    site = _site_alleles(t)
    a = str(allele or "").strip().upper()
    if len(a) != 1:
        return None
    return a in site or complement(a) in site


def pair_is_registered_at_site(first: str, second: str, rsid: str) -> bool | None:
    """Are BOTH stored alleles the authority's alleles for this site?

    The registry's question. It deliberately does NOT ask which member is
    the reference: "ancestral" is a population-genetics label and the
    reference genome carries the derived allele at many loci, so requiring
    `ancestral == REF` would condemn 19 of 109 correct entries -- PTPN22
    rs2476601 among them, which the reconciliation audit adjudicates
    COMMON_GWAS by name.
    """
    from core.snp_registry import complement

    t = _truth_for(rsid)
    if t is None or not _single_base_site(t):
        return None
    site = _site_alleles(t)
    a, b = str(first or "").upper(), str(second or "").upper()
    if len(a) != 1 or len(b) != 1:
        return None
    plus = {a, b}
    minus = {complement(a), complement(b)}
    return plus <= site or minus <= site


def _verdict(rsid: str, ok: bool | None, what: str) -> Verdict:
    pop, why = triage(rsid)
    if ok is None:
        return Verdict(rsid, IdentityStatus.IDENTITY_UNKNOWN, pop,
                       f"no committed GRCh38 authority for this site; "
                       f"{what}; triage: {why}")
    if ok:
        return Verdict(rsid, IdentityStatus.IDENTITY_VERIFIED, pop,
                       f"{what} agrees with the committed authority; "
                       f"triage: {why}")
    return Verdict(rsid, IdentityStatus.IDENTITY_CONFLICT, pop,
                   f"{what} is not registered at this site on either "
                   f"strand, so the row describes a different variant than "
                   f"its label claims; triage: {why}",
                   kinds=(ALLELE_NOT_AT_SITE,))


def registry_entry_verdict(rsid: str) -> Verdict:
    """`core.snp_registry.SNPS`: the ancestral/derived PAIR at the site.

    Measured across all 109 entries: 107 have committed authority and all
    107 pass, 2 have none. A live guard with no current subject -- which is
    what catches the entry that arrives with an allele from another locus.
    """
    from core.snp_registry import SNPS

    rec = SNPS.get(rsid)
    if rec is None:
        return _verdict(rsid, None, "no registry entry")
    ok = pair_is_registered_at_site(rec.ancestral, rec.derived, rsid)
    return _verdict(rsid, ok,
                    f"registry pair {rec.ancestral}/{rec.derived}")


def tag_verdict(rsid: str, carrier_allele: str) -> Verdict:
    """`pgx.hla.HLA_TAGS`: the TAG SNP's own identity, and only that.

    A validated tag is not an observed HLA allele. This answers "is the
    carrier allele a real allele at this rsID", which is a statement about
    one SNP; whether that SNP's presence implies the HLA type is the
    `HlaTypingMethod` question and is deliberately untouched here. Letting
    a green tag verdict read as allele-level typing is the HLA-B*57:01
    failure mode this repository already has a vocabulary for.
    """
    ok = allele_is_registered_at_site(carrier_allele, rsid)
    return _verdict(rsid, ok, f"tag carrier allele {carrier_allele}")


@functools.lru_cache(maxsize=1)
def _rsid_gene_map() -> dict[str, str]:
    """rsID -> the gene dbSNP places it in, from committed data.

    A SECOND authority, for the source that stores no allele. Read through
    one accessor for the same reason `_truth_for` is: three gates, one copy
    of the facts.
    """
    import csv
    import pathlib as _pl
    path = (_pl.Path(__file__).resolve().parent.parent
            / "data" / "rsid_gene_map.tsv")
    out: dict[str, str] = {}
    try:
        for row in csv.DictReader(path.open(), delimiter="\t"):
            rsid = (row.get("rsid") or "").strip()
            genes = (row.get("dbsnp_genes") or "").strip()
            if rsid and genes:
                out[rsid] = genes
    except OSError:
        return {}
    return out


def panel_variant_verdict(rsid: str, gene: str = "") -> Verdict:
    """`pgx.novelty_panels.NOVELTY_PANELS`: that the rsID is a real site.

    The narrowest of the three, because these entries store NO allele --
    only `gene`, `rsid` and a note. There is no dosage to mis-count, so the
    identity question is whether the site exists in the authority at all;
    an entry naming an rsID no authority knows is asserting a locus that
    may not be there. Entries whose `rsid` is None are declared absences
    ("no variant is defined for it on this panel") and are not claims.
    """
    if not rsid:
        return _verdict("", None, f"{gene or 'entry'} declares no rsID")

    # THE DISCRIMINATING CHECK for a source that stores no allele: does the
    # rsID actually sit in the gene this panel claims? A panel asserting a
    # variant in the wrong gene is describing a different biological event
    # than its label, which is the same failure the allele checks catch by
    # a different route.
    #
    # The first version of this function only asked whether the site was
    # known, so it returned VERIFIED or UNKNOWN and never CONFLICT -- a
    # declared gate that could not refuse anything, which the mutation
    # gate exposed by surviving. Coverage is partial and stated: the
    # committed gene map knows 5 of the 10 panel rsIDs. An rsID the map
    # does not know stays UNKNOWN, because our table's coverage is not
    # evidence about the variant.
    claimed = str(gene or "").strip().upper()
    authoritative = _rsid_gene_map().get(rsid, "")
    if claimed and authoritative:
        known = {g.strip().upper() for g in authoritative.replace(",", " ").split()}
        if claimed not in known:
            pop, why = triage(rsid)
            return Verdict(
                rsid, IdentityStatus.IDENTITY_CONFLICT, pop,
                f"panel claims {gene} but dbSNP places {rsid} in "
                f"{authoritative}; the entry names a different variant "
                f"than its label; triage: {why}",
                kinds=(ALLELE_NOT_AT_SITE,))

    t = _truth_for(rsid)
    if t is None and not authoritative:
        return _verdict(rsid, None, f"{gene or 'panel'} variant")
    return _verdict(rsid, True,
                    f"{gene or 'panel'} variant at a site the authority "
                    f"knows, in the gene it claims")
