# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One call per genotype for the single-variant traits that more than one section reads (D-A-508, 2026-12-03).

Layer: risk. Trait genetics (`risk.polygenic_traits`), Trait predictions (`risk.traits`) and the wellness panel (`wellness.core`,
`wellness.holistic_synthesis`) each read these SNPs with a rule of their own, and for one genotype they printed opposite calls
(photic sneeze, cilantro, asparagus) or different classes (CLOCK and CYP1A2 heterozygotes). Every section now takes its call from
here: the CLASS only. Each section prints its own existing text for that class, byte for byte as the author wrote it (hard rule,
coordinator 2026-12-03); the "call" and "detail" strings below are this module's description of each class and are not printed by any
section. Letters are plus-strand (GRCh38), as the genotype table stores them; each rule cites the study whose own genotype table or
per-allele odds ratio sets its direction:

  * rs10427255, photic sneeze (2q22.3): Eriksson 2010, PMID 20585627, Table 10: sneeze in 40.1% of CC, 32.1% of TC, 27.6% of TT,
    so C raises it (OR 1.32 per C).
  * rs4481887, asparagus-odor anosmia (OR2M7 region): same paper, its genotype table: anosmic 43.3% of GG, 29.1% of GA, 26.0% of AA,
    so G raises anosmia (OR 0.60 per A).
  * rs72921001, cilantro soapy taste (OR6A2 region): Eriksson 2012, arXiv 1209.2096: odds ratio 0.81 per A allele for detecting a
    soapy taste, so C raises it. The effect is small; most people of every genotype do not taste soap.
  * rs1801260, CLOCK 3111T>C (CLOCK is on the minus strand; 3111C is plus-strand G): 0, 1 and 2 copies of 3111C lean morning,
    intermediate and evening (Katzenberg 1998; Garcia-Rios 2014). Small effects.
  * rs762551, CYP1A2 -163C>A (*1F is A, the inducible allele): AA fast, AC intermediate, CC slow (Sachse 1999, PMID 10233211;
    Cornelis 2006, PMID 16522833, groups AC with CC as slow, so the intermediate class is the more cautious reading of it).
"""
from __future__ import annotations

#: rsID -> (the two plus-strand letters at the site, the letter whose copies are counted)
SITES: dict[str, tuple[str, str, str]] = {
    "rs10427255": ("C", "T", "C"),
    "rs4481887": ("A", "G", "G"),
    "rs72921001": ("A", "C", "C"),
    "rs1801260": ("A", "G", "G"),
    "rs762551": ("A", "C", "C"),
}

_CALLS: dict[str, tuple[dict, dict, dict]] = {
    "rs10427255": (
        {"class": "less_likely", "label": "photic sneeze less likely", "call": "Photic sneeze reflex less likely",
         "detail": "No copy of the C allele: 27.6% of TT people sneeze on sudden bright light (Eriksson 2010, PMID 20585627)."},
        {"class": "intermediate", "label": "photic sneeze somewhat more likely", "call": "Photic sneeze reflex somewhat more likely",
         "detail": "One copy of the C allele: 32.1% of TC people sneeze on sudden bright light, against 27.6% of TT (Eriksson 2010, PMID 20585627)."},
        {"class": "more_likely", "label": "photic sneeze more likely", "call": "Photic sneeze reflex more likely (ACHOO)",
         "detail": "Two copies of the C allele: 40.1% of CC people sneeze on sudden bright light, against 27.6% of TT (Eriksson 2010, PMID 20585627). Harmless; sunglasses help."},
    ),
    "rs4481887": (
        {"class": "less_likely", "label": "can likely smell asparagus metabolites", "call": "Can likely smell asparagus metabolites",
         "detail": "No copy of the G allele: 26.0% of AA people cannot smell the asparagus-urine odor (Eriksson 2010, PMID 20585627)."},
        {"class": "intermediate", "label": "can likely smell asparagus metabolites", "call": "Can likely smell asparagus metabolites (one anosmia allele)",
         "detail": "One copy of the G allele: 29.1% of GA people cannot smell the asparagus-urine odor, against 26.0% of AA (Eriksson 2010, PMID 20585627)."},
        {"class": "more_likely", "label": "asparagus anosmia more likely", "call": "Asparagus-odor anosmia more likely",
         "detail": "Two copies of the G allele: 43.3% of GG people cannot smell the asparagus-urine odor, against 26.0% of AA; most still can (Eriksson 2010, PMID 20585627)."},
    ),
    "rs72921001": (
        {"class": "less_likely", "label": "cilantro soapy taste least likely", "call": "Cilantro soapy taste least likely",
         "detail": "Two copies of the A allele, which lowers the odds of tasting cilantro as soapy (odds ratio 0.81 per A; Eriksson 2012, arXiv 1209.2096)."},
        {"class": "intermediate", "label": "cilantro soapy taste: typical odds", "call": "Cilantro soapy taste: typical odds",
         "detail": "One copy of the A allele (odds ratio 0.81 per A for tasting cilantro as soapy; Eriksson 2012, arXiv 1209.2096). The effect is small."},
        {"class": "more_likely", "label": "cilantro soapy taste slightly more likely", "call": "Cilantro soapy taste slightly more likely",
         "detail": "No copy of the A allele, so the higher odds of the two letters (odds ratio 0.81 per A; Eriksson 2012, arXiv 1209.2096). Most people of this genotype still do not taste soap."},
    ),
    "rs1801260": (
        {"class": "morning", "label": "morning-leaning chronotype", "call": "Morning-leaning tendency (CLOCK 3111 T/T)",
         "detail": "No copy of CLOCK 3111C (plus-strand A/A): on average a slightly earlier chronotype. Small effect; sleep timing is mostly behavioral and light-driven."},
        {"class": "intermediate", "label": "intermediate chronotype", "call": "Intermediate chronotype (CLOCK 3111 T/C)",
         "detail": "One copy of CLOCK 3111C (plus-strand A/G): an intermediate morning/evening tendency. Small effect."},
        {"class": "evening", "label": "evening-leaning chronotype", "call": "Evening-leaning tendency (CLOCK 3111 C/C)",
         "detail": "Two copies of CLOCK 3111C (plus-strand G/G): on average a later chronotype and slightly higher eveningness in questionnaire studies. Small effect."},
    ),
    "rs762551": (
        {"class": "fast", "label": "fast caffeine metabolizer", "call": "Fast caffeine metabolizer (CYP1A2 rs762551 AA, *1F/*1F)",
         "detail": "Two copies of the inducible *1F allele: caffeine is cleared quickly, more so in smokers and heavy coffee drinkers."},
        {"class": "intermediate", "label": "intermediate caffeine metabolizer", "call": "Intermediate caffeine metabolizer (CYP1A2 rs762551 AC)",
         "detail": "One copy of the inducible *1F allele. Some studies group AC with CC as slow metabolizers (Cornelis 2006, PMID 16522833)."},
        {"class": "slow", "label": "slow caffeine metabolizer", "call": "Slow caffeine metabolizer (CYP1A2 rs762551 CC)",
         "detail": "No copy of the inducible *1F allele: caffeine half-life is longer, so afternoon caffeine is more likely to disturb sleep."},
    ),
}


def call(rsid: str, genotype: str | None) -> dict | None:
    """The call for a plus-strand genotype at one of `SITES`, or None when the genotype is missing or holds a letter that is not
    an allele at the site."""
    site = SITES.get(rsid)
    g = "".join(ch for ch in str(genotype or "").upper() if ch.isalpha())
    if site is None or len(g) != 2 or any(ch not in site[:2] for ch in g):
        return None
    return dict(_CALLS[rsid][g.count(site[2])], rsid=rsid, genotype=g)


#: The one sentence a two-class section adds for a heterozygote (project 2026-12-03, "add intermediate text"): the paper's own figure and
#: citation. The section's existing sentences stay as written; this is printed beside them as its own line.
HETEROZYGOTE_NOTE: dict[str, str] = {
    "rs10427255": ("One copy of the C allele (C/T): in the study 32.1% of C/T people reported the photic sneeze, against 40.1% of "
                   "C/C and 27.6% of T/T (Eriksson 2010, PMID 20585627, Table 10)."),
    "rs4481887": ("One copy of the G allele (A/G): in the study 29.1% of A/G people could not smell asparagus in urine, against "
                  "43.3% of G/G and 26.0% of A/A (Eriksson 2010, PMID 20585627)."),
    "rs72921001": ("One copy of the A allele (A/C): each A allele lowered the odds of tasting cilantro as soapy (odds ratio 0.81 per A), so "
                   "A/C sits between C/C and A/A (Eriksson 2012, arXiv 1209.2096)."),
    "rs1801260": ("One copy of CLOCK 3111C (plus-strand A/G): carriers of 3111C had lower, more evening-type Horne-Ostberg scores and "
                  "preferred activity or sleep 10 to 44 minutes later on average (Katzenberg 1998, PMID 9779516)."),
}


def heterozygote_note(rsid: str, genotype: str | None) -> dict:
    """{"genotype_note": sentence} for a heterozygote at a two-class site in `HETEROZYGOTE_NOTE`, else {}."""
    c = call(rsid, genotype)
    if c is None or c["class"] != "intermediate" or rsid not in HETEROZYGOTE_NOTE:
        return {}
    return {"genotype_note": HETEROZYGOTE_NOTE[rsid]}
