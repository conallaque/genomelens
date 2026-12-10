# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What Abul-Husn et al. (Science 2016;354(6319):aaf7000, PMID 28008010, doi 10.1126/science.aaf7000) print about familial hypercholesterolemia.

THE COHORT. DiscovEHR / Geisinger MyCode: 50,726 exome-sequenced health-system participants, lipids from the electronic health record for
42,696. Carriers were found by SEQUENCING, then looked up in the record: a genotype-first basis, not a clinic or family series. 35 known and
predicted pathogenic variants (29 LDLR, 4 PCSK9, 2 APOB); 229 carriers (98 LDLR, 102 APOB, 29 PCSK9).

THE PENETRANCE PROXY IS A LIPID LEVEL, NOT A HEART EVENT. The paper's "penetrance" is severe hypercholesterolemia: maximum recorded LDL
cholesterol at or above 190 mg/dl. It is present in 112 of 204 carriers with a recorded LDL (54.9%, Published) and in 10.2% of noncarriers
(4,309 of 42,442). The record is incomplete and treated patients' levels are lowered, which the paper names as caveats.

PER GENE, THE PAPER PRINTS QUARTILES, NOT A SHARE (Fig. 1B; n = 88 LDLR, 92 APOB, 24 PCSK9). The share at or above 190 is therefore DERIVED here,
as a band that the quartiles allow, and the one point the economics needs is the band's midpoint: a derived, flagged figure.
PCSK9 rests on 24 carriers.

SOURCE FILE. The full text was read by the author (paywalled; owner-attested); the reading notes are not distributed. Supplementary tables S1-S8 were NOT in the PDF, so PCSK9's own odds ratio,
which is in Fig. 2 or table S3, is not available here.
"""
from __future__ import annotations

EXTRACT_FILE = "abul-husn-2016-fh-discovehr.md (the author's reading notes on the full text; not distributed)"
CITATION = "Abul-Husn NS et al., Science 2016;354(6319):aaf7000"
PMID = "28008010"
THRESHOLD_MG_DL = 190.0

#: Published: carriers with a recorded LDL cholesterol, and those whose maximum was at or above the threshold.
CARRIERS_WITH_LDL = 204
CARRIERS_SEVERE = 112
OVERALL_PENETRANCE = round(CARRIERS_SEVERE / CARRIERS_WITH_LDL, 3)          # 0.549, printed as 54.9%
NONCARRIER_SEVERE_SHARE = round(4_309 / 42_442, 3)                          # 0.102, printed as 10.2%

#: Published, Fig. 1B: maximum LDL cholesterol in carriers of each gene, (first quartile, median, third quartile), mg/dl.
MAX_LDL_QUARTILES: dict[str, tuple[float, float, float]] = {
    "LDLR": (196.5, 240.3, 303.5),
    "APOB": (148.0, 178.0, 210.0),
    "PCSK9": (107.5, 155.0, 173.0),
}

#: DERIVED from those quartiles, not printed: the band the share at or above 190 mg/dl must lie in.
#: LDLR: the first quartile (196.5) is above 190, so more than 75% are. APOB: 190 lies between the median (178) and the third quartile (210), so
#: between 25% and 50% above it; the paper's own reading of the figure gives roughly 35 to 45%. PCSK9: the third quartile (173) is below 190, so
#: fewer than 25%.
BANDS: dict[str, tuple[float, float]] = {"LDLR": (0.75, 1.0), "APOB": (0.35, 0.45), "PCSK9": (0.0, 0.25)}

#: Published, Fig. 2: odds ratio (point, low, high) for coronary artery disease, adjusted for age, sex and ancestry components.
#: The premature figure (men up to 55, women up to 65) is stored beside it; its interval is stored where the extract has one.
CAD_ODDS_RATIOS: dict[str, dict[str, tuple[float, ...]]] = {
    "ANY_FH": {"general": (2.6, 2.0, 3.5), "premature": (3.7,)},
    "LDLR": {"general": (5.5, 3.4, 8.7), "premature": (10.3, 6.1, 17.3)},     # predicted loss-of-function variants
    "APOB": {"general": (1.9, 1.2, 3.1), "premature": (1.7, 0.9, 3.5)},
}


#: Published, Lloyd-Jones DM et al., Lancet 1999;353(9147):89-92 (PMID 10023892, doi 10.1016/S0140-6736(98)10279-9): Framingham Heart Study, 7,733
#: participants free of coronary heart disease at examination, multiple-decrement life table. The lifetime risk of a coronary artery disease
#: EVENT at age 40, with isolated angina excluded, was 42.4% for men and 24.9% for women (48.6% and 31.7% with angina counted). A 1971-1975
#: Massachusetts cohort: US, but not today's incidence, which is lower; the figure is therefore an upper reading of today's baseline. Flagged.
BASELINE_CITATION = "Lloyd-Jones DM et al., Lancet 1999;353(9147):89-92"
BASELINE_PMID = "10023892"
BASELINE_LIFETIME_CAD_RISK: dict[str, float] = {"m": 0.424, "f": 0.249}


def lifetime_event_probability(gene: str, sex: str | None = None) -> float:
    """The carrier's lifetime probability of a coronary artery disease EVENT: the printed odds ratio applied to the US baseline lifetime risk.

    odds(carrier) = OR x odds(baseline), so p = OR x b / (1 - b + OR x b). This is Derived from published data and flagged: the odds ratio was
    estimated in a health-system cohort of mostly middle-aged adults and is held constant over a lifetime; the baseline is a 1999 Framingham figure.
    The paper's lipid share (`derived_penetrance`) answers a different question (who needs lipid treatment), and is not used for this one.
    With the sex unknown, the lower of the two is returned.
    """
    key = gene.upper() if gene.upper() in CAD_ODDS_RATIOS else "ANY_FH"
    odds_ratio = CAD_ODDS_RATIOS[key]["general"][0]
    sx = str(sex or "").strip().lower()[:1]
    sexes = (sx,) if sx in BASELINE_LIFETIME_CAD_RISK else tuple(BASELINE_LIFETIME_CAD_RISK)
    out = []
    for k in sexes:
        b = BASELINE_LIFETIME_CAD_RISK[k]
        out.append(odds_ratio * b / (1.0 - b + odds_ratio * b))
    return round(min(out), 4)


def lifetime_excess_probability(gene: str, sex: str | None = None) -> float:
    """What finding FH can change: the carrier's lifetime event probability MINUS the non-carrier baseline, for the person's sex.

    The coordinator's ruling (2026-12-03, E-563): the value of the finding is what treatment can change, (carrier probability - baseline) x the
    treatment effect, so the absolute carrier risk would overstate it by the share of events that happen without the variant. The absolute
    probability stays printed beside it (`lifetime_event_probability`). With the sex unknown, the lower of the two excesses.
    """
    sx = str(sex or "").strip().lower()[:1]
    sexes = (sx,) if sx in BASELINE_LIFETIME_CAD_RISK else tuple(BASELINE_LIFETIME_CAD_RISK)
    return round(min(lifetime_event_probability(gene, k) - BASELINE_LIFETIME_CAD_RISK[k] for k in sexes), 4)


def event_probability_text(gene: str) -> str:
    key = gene.upper() if gene.upper() in CAD_ODDS_RATIOS else "ANY_FH"
    m, f = lifetime_event_probability(gene, "m"), lifetime_event_probability(gene, "f")
    s = (f"lifetime probability of a coronary artery disease event {m:.1%} for a man and {f:.1%} for a woman: the printed odds ratio "
         f"{CAD_ODDS_RATIOS[key]['general'][0]:g} applied to the US baseline lifetime risk of "
         f"{BASELINE_LIFETIME_CAD_RISK['m']:.1%} (men) and {BASELINE_LIFETIME_CAD_RISK['f']:.1%} (women), {BASELINE_CITATION} (PMID {BASELINE_PMID}); "
         f"Derived from published data, flagged: the odds ratio is held constant over a lifetime (a stated assumption) and the baseline is a 1999 cohort; "
         f"the value priced is the EXCESS over the baseline ({lifetime_excess_probability(gene, 'm'):.1%} for a man, {lifetime_excess_probability(gene, 'f'):.1%} "
         f"for a woman), because only that part is what treatment can change")
    if gene.upper() != key:
        s += f"; the any-FH odds ratio is borrowed for {gene.upper()}"
    return s


def derived_penetrance(gene: str) -> float:
    """The midpoint of the gene's derived band: the single point the economics uses, labeled Derived from published data."""
    low, high = BANDS[gene.upper()]
    return round((low + high) / 2.0, 4)


def band_text(gene: str) -> str:
    low, high = BANDS[gene.upper()]
    q = MAX_LDL_QUARTILES[gene.upper()]
    return (f"share of carriers with maximum LDL cholesterol at or above {THRESHOLD_MG_DL:g} mg/dl lies between {low:.0%} and {high:.0%} "
            f"(derived from the printed quartiles {q[0]:g}, {q[1]:g}, {q[2]:g} mg/dl); the point used is the band's midpoint")


def cad_odds_ratio_text(gene: str) -> str:
    key = gene.upper() if gene.upper() in CAD_ODDS_RATIOS else "ANY_FH"
    p, lo, hi = CAD_ODDS_RATIOS[key]["general"]
    prem = CAD_ODDS_RATIOS[key]["premature"][0]
    who = {"ANY_FH": "any FH variant", "LDLR": "LDLR predicted loss-of-function", "APOB": "APOB"}[key]
    s = f"coronary artery disease odds ratio {p:g} ({lo:g}-{hi:g}) for {who}, {prem:g} for premature disease"
    if gene.upper() != key:
        s += f"; the paper's figure for {gene.upper()} is in Fig. 2 or table S3, which were not in the text, so the any-FH figure is borrowed"
    return s
