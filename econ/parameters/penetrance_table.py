# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One penetrance basis per gene, and what the model does when a gene has none (A18, 2026-11-24; review B4).

WHAT WAS WRONG. A carrier's penetrance entered the economics four ways, and no two agreed on what had been done to it:

* a hard-coded "ascertainment correction" in `value_of_information.analyze_penetrance_posterior` divided the odds by 2.0 and
  multiplied them by 0.8 (a net 0.4 on the odds) for **every gene**, from no source: of the two papers it cited, Gabai-Kapara 2014
  found that carriers ascertained irrespective of personal or family history have risks "as high as" carriers ascertained
  through disease;
* the pooled engines took a verified quote per gene (`penetrance_horizon.QUOTED`) and corrected it again, except for one gene;
* the curated findings read the anchor's figure uncorrected, so the same gene was worth one number as a curated finding and
  another as a ClinVar finding;
* the representative figure behind the chip-versus-genome headline multiplied a registered figure by a registered multiplier of
  its own (`ascertainment_shrinkage`).

THE RULE. Each gene has at most ONE chosen estimate, tagged by how its carriers were found (`Basis`), and every consumer reads it
through `resolve`. A tabled estimate is used **as published**: it is on a basis that already allows for how carriers were found,
so a second correction would count the same bias twice. A gene with no tabled estimate gets one labeled default, the registered
`ascertainment_shrinkage` multiplier on the literature figure, in every consumer alike (the conservative direction: population
penetrance runs below family-series penetrance, which is the one claim the old constant rested on). Nothing moves except where a
source says it should.

HOW A FIGURE IS CHOSEN. The best basis available for the anchor's outcome (genotype-first, then ascertainment-adjusted, then clinic
ascertained, which is biased upward in a known direction), at the age the model needs; a test pins that no unchosen estimate is on
a better basis than the chosen one unless a reason is written beside it.

WHAT "READ" MEANS HERE. `read` says exactly how much of each source was read. PubMed Central sent no full text for most of these
papers (a publisher restriction), so most entries were read at the abstract, which in every case states how carriers were found and
prints the figure; one (the Prospective Lynch Syndrome Database) was read in full. An entry read at the abstract becomes a full
reading when the author saves the paper: it is the project's file, counted as verified and labeled owner-attested.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class Basis(str, Enum):
    """How the carriers behind a penetrance figure were found, which decides whether it transports to a person found by sequencing.

    The first three display strings are the carrier-value layer's own (`modeled_total._PENETRANCE_RANK`), so a table entry and a
    carrier row speak one language.
    """

    GENOTYPE_FIRST = "genotype-first"
    ASCERTAINMENT_ADJUSTED = "family-based, ascertainment-corrected"
    CLINIC_ASCERTAINED = "family-based, not corrected"
    #: The gene has no tabled estimate: the literature figure times the registered multiplier. Named so a row never reads as sourced.
    DEFAULT = "no tabled estimate: literature figure times the registered ascertainment multiplier"

    @property
    def quality(self) -> int:
        """0 is best. A clinic-ascertained figure is biased upward, in a known direction and by an unknown amount."""
        return {Basis.GENOTYPE_FIRST: 0, Basis.ASCERTAINMENT_ADJUSTED: 1, Basis.CLINIC_ASCERTAINED: 2, Basis.DEFAULT: 3}[self]

    @property
    def needs_no_further_correction(self) -> bool:
        """Genotype-first and ascertainment-adjusted figures already allow for how carriers were found."""
        return self in (Basis.GENOTYPE_FIRST, Basis.ASCERTAINMENT_ADJUSTED)


@dataclass(frozen=True)
class PenetranceEstimate:
    """One published cumulative-risk figure for one gene, with everything needed to use it or to refuse it."""

    gene: str
    outcome: str
    to_age: int | None
    #: (sex, value) pairs, sex one of "f", "m" or "both"; a risk the source does not give for a sex is simply not listed
    by_sex: tuple[tuple[str, float], ...]
    #: the interval or spread exactly as the source prints it
    printed_interval: str
    basis: Basis
    citation: str
    pmid: str
    #: how the carriers were found, in the source's own terms
    how_carriers_were_found: str
    #: how much of the source was read, and when
    read: str
    chosen: bool = False
    #: why this one is or is not the chosen estimate
    why: str = ""

    def __post_init__(self) -> None:
        if not self.by_sex or any(s not in ("f", "m", "both") or not 0.0 < v < 1.0 for s, v in self.by_sex):
            raise ValueError(f"{self.gene} {self.citation}: by_sex must hold (f|m|both, 0 < risk < 1) pairs, got {self.by_sex!r}")
        if self.basis is Basis.DEFAULT:
            raise ValueError(f"{self.gene}: a tabled estimate cannot be on the default basis")

    def value_for(self, sex: str | None) -> float | None:
        """The figure for a sex, or None where the source gives none. With the sex unknown, the lower of the figures it gives."""
        d = dict(self.by_sex)
        sx = str(sex or "").strip().lower()[:1]
        if "both" in d:
            return d["both"]
        if sx in ("m", "f"):
            return d.get(sx)
        return min(d.values())


_JUN = "2026-11-24"
_NO_FULL_TEXT = f"abstract only, read {_JUN}: PubMed Central sent no full text for this paper"

ESTIMATES: tuple[PenetranceEstimate, ...] = (
    # ── BRCA1 and BRCA2: breast or ovarian cancer, the outcome the gene anchors price ─────────────────────────────────────
    PenetranceEstimate(
        gene="BRCA1", outcome="breast or ovarian cancer", to_age=80, by_sex=(("f", 0.83),), printed_interval="0.83 (± 0.07)",
        basis=Basis.GENOTYPE_FIRST,
        citation="Gabai-Kapara E et al., Proc Natl Acad Sci USA 2014;111:14205-10", pmid="25192939",
        how_carriers_were_found=("carriers identified among healthy Ashkenazi Jewish men recruited at health screening centers and "
                                 "outpatient clinics, irrespective of personal or family history of cancer; their female relatives "
                                 "were then enrolled and genotyped (risk 0.60 by 60)"),
        read=_NO_FULL_TEXT + " (its significance statement says the risks are as high as for carriers ascertained through disease)",
        chosen=True,
        why=("the only estimate here on a genotype-first basis, and for the same outcome the anchor prices (either cancer, to 80). "
             "Kuchenbaecker's breast and ovarian figures combine to about the same number (1 - 0.28 x 0.56 = 0.84, as arithmetic "
             "only), so the two datasets agree and the old 0.4 correction is not supported by either")),
    PenetranceEstimate(
        gene="BRCA1", outcome="breast cancer", to_age=80, by_sex=(("f", 0.72),), printed_interval="95% CI 65%-79%",
        basis=Basis.CLINIC_ASCERTAINED,
        citation="Kuchenbaecker KB et al., JAMA 2017;317:2402-2416", pmid="28632866",
        how_carriers_were_found=("prospective follow-up of 6036 BRCA1 and 3820 BRCA2 carriers, ascertained through family clinics (94%) "
                                 "and population-based studies (6%); median follow-up 5 years"),
        read=f"abstract only, read {_JUN}: not in PubMed Central",
        why="breast only, and clinic ascertained: kept as the comparison the chosen estimate agrees with"),
    PenetranceEstimate(
        gene="BRCA1", outcome="ovarian cancer", to_age=80, by_sex=(("f", 0.44),), printed_interval="95% CI 36%-53%",
        basis=Basis.CLINIC_ASCERTAINED,
        citation="Kuchenbaecker KB et al., JAMA 2017;317:2402-2416", pmid="28632866",
        how_carriers_were_found="as the breast figure above", read=f"abstract only, read {_JUN}: not in PubMed Central",
        why="ovarian only, and clinic ascertained"),
    PenetranceEstimate(
        gene="BRCA2", outcome="breast or ovarian cancer", to_age=80, by_sex=(("f", 0.76),), printed_interval="0.76 (± 0.13)",
        basis=Basis.GENOTYPE_FIRST,
        citation="Gabai-Kapara E et al., Proc Natl Acad Sci USA 2014;111:14205-10", pmid="25192939",
        how_carriers_were_found="as BRCA1 above (risk 0.33 by 60)",
        read=_NO_FULL_TEXT, chosen=True,
        why=("genotype-first, same outcome and age as the anchor. Kuchenbaecker's figures combine to 1 - 0.31 x 0.83 = 0.74 "
             "(arithmetic only), against this 0.76")),
    PenetranceEstimate(
        gene="BRCA2", outcome="breast cancer", to_age=80, by_sex=(("f", 0.69),), printed_interval="95% CI 61%-77%",
        basis=Basis.CLINIC_ASCERTAINED,
        citation="Kuchenbaecker KB et al., JAMA 2017;317:2402-2416", pmid="28632866",
        how_carriers_were_found="as BRCA1's Kuchenbaecker figure", read=f"abstract only, read {_JUN}: not in PubMed Central",
        why="breast only, and clinic ascertained"),
    PenetranceEstimate(
        gene="BRCA2", outcome="ovarian cancer", to_age=80, by_sex=(("f", 0.17),), printed_interval="95% CI 11%-25%",
        basis=Basis.CLINIC_ASCERTAINED,
        citation="Kuchenbaecker KB et al., JAMA 2017;317:2402-2416", pmid="28632866",
        how_carriers_were_found="as BRCA1's Kuchenbaecker figure", read=f"abstract only, read {_JUN}: not in PubMed Central",
        why="ovarian only, and clinic ascertained"),
    # ── PALB2: breast cancer ────────────────────────────────────────────────────────────────────────────────────────────
    PenetranceEstimate(
        gene="PALB2", outcome="breast cancer", to_age=70, by_sex=(("f", 0.33),), printed_interval="95% CI 25-44",
        basis=Basis.ASCERTAINMENT_ADJUSTED,
        citation="Antoniou AC et al., N Engl J Med 2014;371:497-506", pmid="25099575",
        how_carriers_were_found=("362 members of 154 families with PALB2 mutations, a modified segregation analysis that allowed for the "
                                 "effects of PALB2 genotype and residual familial aggregation; this is the figure for women with NO "
                                 "family history of breast cancer (35% by 70, and 14% by 50, for all carriers)"),
        read=("abstract only: verified 2026-09-14 (audit round 7) and re-read 2026-11-24 for the figures; the abstract does not use the "
              "word 'ascertainment', so that this analysis allows for it rests on audit round 7's reading, which A18 did not repeat"),
        chosen=True,
        why=("the person this model prices is a carrier found by screening (not because of symptoms or family history), which is what this "
             "figure is for (audit round 7, A4: the overall 35% was being corrected a second time). Yang 2020's 53% to 80 is the "
             "combined figure for all families, on the same basis; it is the comparison, not the choice")),
    PenetranceEstimate(
        gene="PALB2", outcome="breast cancer", to_age=80, by_sex=(("f", 0.53),), printed_interval="95% CI 44%-63%",
        basis=Basis.ASCERTAINMENT_ADJUSTED,
        citation="Yang X et al., J Clin Oncol 2020;38:674-685", pmid="31841383",
        how_carriers_were_found=("complex segregation analysis of 524 families from 21 countries, adjusted for the family-specific "
                                 "ascertainment schemes; after adjustment, multiple-case families gave estimates similar to "
                                 "families ascertained through population-based studies (P for difference = .41)"),
        read=_NO_FULL_TEXT,
        why="all families combined, not the no-family-history figure; ovarian risk to 80 is 5% (95% CI 2%-10%)"),
    # ── Lynch syndrome: colorectal cancer, the outcome the gene anchors price ───────────────────────────────────────────────
    PenetranceEstimate(
        gene="MLH1", outcome="colorectal cancer", to_age=70, by_sex=(("both", 0.41),), printed_interval="95% CI 25%-70%",
        basis=Basis.ASCERTAINMENT_ADJUSTED,
        citation="Bonadona V et al., JAMA 2011;305:2304-10", pmid="21642682",
        how_carriers_were_found=("537 Lynch syndrome families (248 MLH1, 256 MSH2, 33 MSH6) from 40 French cancer genetics clinics; "
                                 "genotype restricted likelihood accounting for ascertainment bias"),
        read=f"abstract only, read {_JUN}: no PubMed Central copy",
        chosen=True,
        why=("ascertainment-adjusted, for colorectal cancer at 70, the age the quote window already uses. Prospective Lynch Syndrome "
             "Database 2020 (read in full) is the comparison: the same order of size, clinic ascertained")),
    PenetranceEstimate(
        gene="MLH1", outcome="colorectal cancer", to_age=70, by_sex=(("f", 0.441), ("m", 0.528)),
        printed_interval="females 37.4-51.8, males 45.2-61.6 (95% CI, Table 1)", basis=Basis.CLINIC_ASCERTAINED,
        citation="Dominguez-Valentin M et al., Genet Med 2020;22:15-25 (Prospective Lynch Syndrome Database)", pmid="31337882",
        how_carriers_were_found=("prospective follow-up of 6350 carriers (probands and relatives) from the first prospectively planned "
                                 "colonoscopy; carriers found through families and clinics, not adjusted for ascertainment (the "
                                 "authors name selection and surveillance as biases that can raise or lower the figures)"),
        read=f"full text, read {_JUN} (PMC7371626)",
        why=("clinic ascertained. The repository quoted 52% in men and 41% in women for this gene before A18, as this database's; "
             "Table 1 prints 52.8% and 44.1% at age 70, so the men's figure agrees and the women's does not")),
    PenetranceEstimate(
        gene="MSH2", outcome="colorectal cancer", to_age=70, by_sex=(("both", 0.48),), printed_interval="95% CI 30%-77%",
        basis=Basis.ASCERTAINMENT_ADJUSTED,
        citation="Bonadona V et al., JAMA 2011;305:2304-10", pmid="21642682",
        how_carriers_were_found="as MLH1 above", read=f"abstract only, read {_JUN}: no PubMed Central copy", chosen=True,
        why="ascertainment-adjusted, colorectal cancer at 70"),
    PenetranceEstimate(
        gene="MSH2", outcome="colorectal cancer", to_age=70, by_sex=(("f", 0.419), ("m", 0.463)),
        printed_interval="females 34.9-49.7, males 36.9-58.8 (95% CI, Table 1)", basis=Basis.CLINIC_ASCERTAINED,
        citation="Dominguez-Valentin M et al., Genet Med 2020;22:15-25 (Prospective Lynch Syndrome Database)", pmid="31337882",
        how_carriers_were_found="as MLH1's Prospective Lynch Syndrome Database figure", read=f"full text, read {_JUN} (PMC7371626)",
        why="clinic ascertained; the repository quoted 50% (men) and 39% (women) before A18, and Table 1 prints 46.3% and 41.9% at 70"),
    PenetranceEstimate(
        gene="MSH6", outcome="colorectal cancer", to_age=70, by_sex=(("both", 0.12),), printed_interval="95% CI 8%-22%",
        basis=Basis.ASCERTAINMENT_ADJUSTED,
        citation="Bonadona V et al., JAMA 2011;305:2304-10", pmid="21642682",
        how_carriers_were_found="as MLH1 above (33 MSH6 families)", read=f"abstract only, read {_JUN}: no PubMed Central copy",
        chosen=True, why="ascertainment-adjusted, colorectal cancer at 70; only 33 families, which the wide interval shows"),
    PenetranceEstimate(
        gene="MSH6", outcome="colorectal cancer", to_age=70, by_sex=(("f", 0.203), ("m", 0.117)),
        printed_interval="females 11.8-40.5, males 4.7-35.2 (95% CI, Table 1)", basis=Basis.CLINIC_ASCERTAINED,
        citation="Dominguez-Valentin M et al., Genet Med 2020;22:15-25 (Prospective Lynch Syndrome Database)", pmid="31337882",
        how_carriers_were_found="as MLH1's Prospective Lynch Syndrome Database figure", read=f"full text, read {_JUN} (PMC7371626)",
        why="clinic ascertained; the repository quoted 13% (men) and 17% (women) before A18, and Table 1 prints 11.7% and 20.3% at 70"),
    PenetranceEstimate(
        gene="PMS2", outcome="colorectal cancer", to_age=80, by_sex=(("f", 0.12), ("m", 0.13)),
        printed_interval="females 95% CI 6.7%-21%, males 7.9%-22%", basis=Basis.ASCERTAINMENT_ADJUSTED,
        citation="ten Broeke SW et al., J Clin Oncol 2018;36:2961-2968", pmid="30161022",
        how_carriers_were_found=("modified segregation analysis of 284 families (4,878 first- and second-degree relatives) from a "
                                 "worldwide collaboration, genotyped and not genotyped relatives, conditioned on ascertainment"),
        read=f"abstract only, read {_JUN}: its PubMed Central copy was not fetched", chosen=True,
        why=("the dedicated ascertainment-adjusted analysis for PMS2, to age 80 (the window moves from 70 to 80 with it). The "
             "colorectal general-population risks it prints for comparison are 6.6% for men and 4.7% for women")),
    PenetranceEstimate(
        gene="PMS2", outcome="colorectal cancer", to_age=70, by_sex=(("both", 0.034),),
        printed_interval="95% CI 0.6-34.5 (Table 1)", basis=Basis.CLINIC_ASCERTAINED,
        citation="Dominguez-Valentin M et al., Genet Med 2020;22:15-25 (Prospective Lynch Syndrome Database)", pmid="31337882",
        how_carriers_were_found="as MLH1's Prospective Lynch Syndrome Database figure (407 PMS2 carriers; few observation years)",
        read=f"full text, read {_JUN} (PMC7371626)",
        why=("clinic ascertained, with few PMS2 carrier-years (10.4% by 75, interval 2.9-40.8). The repository quoted 11% in men and "
             "8% in women before A18; Table 1 prints neither")),
)

def _fh_estimate(gene: str) -> PenetranceEstimate:
    """The EVENT the anchors price (a coronary artery disease event), not the paper's lipid threshold: see `fh_discovehr.lifetime_event_probability`."""
    from econ.parameters import fh_discovehr as _fh
    return PenetranceEstimate(
        gene=gene, outcome=("EXCESS lifetime coronary artery disease event probability over the non-carrier baseline (derived: printed odds ratio applied "
                            "to a US baseline lifetime risk, baseline subtracted)"),
        to_age=None,
        by_sex=(("m", _fh.lifetime_excess_probability(gene, "m")), ("f", _fh.lifetime_excess_probability(gene, "f"))),
        printed_interval=("DERIVED, not printed: " + _fh.event_probability_text(gene) +
                          f"; the paper prints the odds ratio with its interval ({_fh.cad_odds_ratio_text(gene)})"),
        basis=Basis.GENOTYPE_FIRST, citation=_fh.CITATION, pmid=_fh.PMID,
        how_carriers_were_found=("exome sequencing of 50,726 health-system participants (DiscovEHR, Geisinger), then the electronic "
                                 "health record; carriers were not found through a clinic or a family"),
        read=f"full text, owner-attested (paywalled), read 2026-12-03; extract {_fh.EXTRACT_FILE}; supplementary tables not in the PDF",
        chosen=True,
        why=("Derived from published data. The anchors multiply this figure by the value of a cardiac event and by the treatment effect, so it is the "
             "EXCESS event probability over the non-carrier baseline (the absolute carrier risk would overstate what treatment can change; it is printed "
             "beside this as context), not the share with LDL cholesterol at or above 190 mg/dl (that share, kept beside the anchor for lipid-treatment decisions, "
             f"is {_fh.derived_penetrance(gene):.1%}). The baseline is {_fh.BASELINE_CITATION} (PMID {_fh.BASELINE_PMID}). "
             "No age window is printed, so the figure is not converted to a horizon." + (" Only 24 PCSK9 carriers, and its own odds ratio was not in the text." if gene == "PCSK9" else "")))


# Familial hypercholesterolemia: the three FH genes are tabled from one genotype-first cohort (the project's copy of the paper).
ESTIMATES = ESTIMATES + tuple(_fh_estimate(g) for g in ("LDLR", "APOB", "PCSK9"))

#: Genes the anchors price whose penetrance no source in this table prints. Named, so a gene cannot be left out by omission: a test
#: requires every anchor gene to be tabled or listed here. Empty since 2026-12-03, when Abul-Husn 2016 tabled LDLR, APOB and PCSK9.
UNTABLED_ANCHOR_GENES: frozenset[str] = frozenset()

#: Why a listed gene has no window either (`penetrance_horizon` refuses to convert it, rather than assume a conventional 70 or 80).
UNTABLED_REASON: dict[str, str] = {}


def estimates_for(gene: str) -> tuple[PenetranceEstimate, ...]:
    return tuple(e for e in ESTIMATES if e.gene == str(gene or "").upper())


def chosen(gene: str) -> PenetranceEstimate | None:
    """The gene's one chosen estimate, or None."""
    found = [e for e in estimates_for(gene) if e.chosen]
    if len(found) > 1:
        raise ValueError(f"{gene}: {len(found)} chosen estimates; a gene has one basis")
    return found[0] if found else None


def tabled_genes() -> tuple[str, ...]:
    return tuple(sorted({e.gene for e in ESTIMATES if e.chosen}))


def ascertainment_multiplier() -> float:
    """The registered default, used only where a gene has no tabled estimate (`params.ascertainment_shrinkage`)."""
    from econ.parameters import params as _p
    return float(_p.value("ascertainment_shrinkage"))


@dataclass(frozen=True)
class Resolution:
    """The one penetrance a consumer uses for a gene, and how it got there."""

    gene: str
    value: float
    basis: Basis
    tabled: bool
    #: the figure the consumer held for the gene (an anchor's literature figure), whatever was done to it
    literature: float | None
    #: the registered multiplier, where one was applied (the default path, or a chosen clinic-ascertained figure); None otherwise
    multiplier: float | None
    citation: str
    pmid: str
    to_age: int | None
    outcome: str
    note: str

    def as_dict(self) -> dict:
        return {"gene": self.gene, "value": self.value, "basis": self.basis.value, "tabled": self.tabled,
                "literature_figure": self.literature, "multiplier": self.multiplier, "citation": self.citation,
                "pmid": self.pmid, "to_age": self.to_age, "outcome": self.outcome, "note": self.note}


def resolve(gene: str, sex: str | None = None, literature: float | None = None) -> Resolution | None:
    """THE penetrance for a gene: its tabled estimate as published, else `literature` times the registered multiplier, else None.

    `literature` is the figure the consumer holds for the gene (an anchor's `penetrance`, clinic ascertained). A tabled estimate
    that gives no figure for this sex falls to the default, with the reason written in the note, never to a guess.
    """
    g = str(gene or "").strip().upper()
    est = chosen(g)
    if est is not None:
        v = est.value_for(sex)
        if v is not None and est.basis.needs_no_further_correction:
            return Resolution(g, v, est.basis, True, literature, None, est.citation, est.pmid, est.to_age, est.outcome,
                              f"as published, {est.basis.value}; no further correction")
        if v is not None:
            # a clinic-ascertained figure is biased upward in a known direction: the registered multiplier stands in, labeled
            m = ascertainment_multiplier()
            return Resolution(g, round(v * m, 4), est.basis, True, literature, m, est.citation, est.pmid, est.to_age, est.outcome,
                              f"published {v:g} is {est.basis.value}: times the registered ascertainment multiplier {m:g}")
        note = f"the tabled estimate ({est.citation}) gives no figure for this sex, so the default applies"
    else:
        note = "no tabled estimate for this gene, so the default applies"
    if literature is None:
        return None
    m = ascertainment_multiplier()
    return Resolution(g, round(float(literature) * m, 4), Basis.DEFAULT, False, float(literature), m, "", "", None, "",
                      f"{note}: {float(literature):g} x the registered ascertainment multiplier {m:g}")
