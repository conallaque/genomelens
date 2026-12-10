# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reproductive decision information for a recessive carrier: what partner
testing resolves, and at what cost per couple found at risk.

A carrier here includes one copy in a dominant gene that also causes a
recessive childhood disorder (BRCA2 and Fanconi anemia D1, ATM and
ataxia-telangiectasia; RC7 D-A-312): the condition's cost is a labeled floor,
the cost of a prospective child's condition, in no total.

Kept OUT of every personal-health total. Nothing here values a pregnancy
outcome, and no reproductive choice is scored as better than another: the
outputs are probabilities, test counts and prices, which are facts about the
decision rather than preferences about its result.

For a sequenced carrier of a recessive condition, before partner testing:

    P(at-risk couple)            = p            (partner heterozygote freq.)
    P(affected, each pregnancy)  = p / 4
    partner tests per at-risk couple identified = 1 / p
    cost per at-risk couple identified          = test price / p
    after a NEGATIVE partner test with detection d:
        P(partner carrier | negative) = p (1 - d) / (1 - p d)
        residual risk per pregnancy   = that / 4

p is pan-ancestry because the partner's ancestry is not known to the report;
the range across gnomAD ancestry groups is carried beside it. Detection is a
property of the partner's test, not of this genome; it is shown at 90% and
99% rather than assumed at one value.

Sources: heterozygote frequencies from gnomAD v4 via Gruzin et al. 2025
(data/econ/carrier_frequency_gnomad4.json, provenance inside); partner test
price CMS Clinical Laboratory Fee Schedule 2025, CPT 81220 (CFTR common
variants), $556.60 (econ/reproductive_canonical.py); every other gene's
partner test is the expanded carrier screening panel, CPT 81443, $2,448.56 on
the CY2026 CLFS (2026-12-03). A ClinGen recessive gene the panel table lacks
takes the table's method (data/econ/carrier_frequency_ar_genes.json), else a
labeled default, and its child's risk is priced with the program's two-copy
value, labeled Estimated, in no total. Counseling is not priced: the
repository's $400 is uncited.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.reproductive_information` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.reproductive_information"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "reproductive_information", _sys.modules[__name__])

import json
import pathlib
from functools import lru_cache

ROOT = pathlib.Path(__file__).resolve().parents[3]
TABLE = ROOT / "data" / "econ" / "carrier_frequency_gnomad4.json"
SOURCE = "Gruzin 2025, PMID 40677268 (gnomAD v4 joint x ClinVar P/LP)"
#: RC7 D-A-312: dominant genes with a recessive childhood disorder that the panel table lacks (BRCA1, BRCA2, PALB2, BRIP1), built by the
#: table's own method (tools/builders/build_dual_mode_carrier_frequency.py; its provenance holds two reproduced panel genes)
DUAL_TABLE = ROOT / "data" / "econ" / "carrier_frequency_dual_mode.json"
DUAL_SOURCE = ("gnomAD v4 joint x ClinVar P/LP, computed by the carrier-panel table's method "
               "(data/econ/carrier_frequency_dual_mode.json)")
#: Coordinator follow-up to batch 37 (2026-12-03): ClinGen recessive genes the panel table lacks, by the same method
#: (tools/builders/build_ar_carrier_frequency.py)
AR_TABLE = ROOT / "data" / "econ" / "carrier_frequency_ar_genes.json"
AR_SOURCE = ("gnomAD v4 joint x ClinVar P/LP, computed by the carrier-panel table's method "
             "(data/econ/carrier_frequency_ar_genes.json)")
#: SNV-level data cannot see these carriers' main mechanism.
NOT_MEASURABLE = frozenset({"SMN1", "HBA1", "HBA2", "CYP21A2", "FMR1", "DMD"})
#: Sourced US partner-test prices, (USD, year, citation).
PARTNER_TEST_PRICE = {"CFTR": (556.60, 2025, "CMS CLFS 2025, CPT 81220")}
#: Any other gene's partner test: the expanded carrier screening panel, CY2026 CLFS national rate (docs/evidence/CMS-RATES.md, the figure
#: D-A-122 uses). Never "no sourced price" (coordinator, 2026-12-03).
PANEL_TEST_PRICE = (2448.56, 2026, "CMS CLFS CY2026, CPT 81443 (expanded carrier screening panel)")
DETECTION = (0.90, 0.99)
ANCESTRIES = ("afr", "amr", "asj", "eas", "fin", "nfe", "sas")

#: WHERE THE TABLE AND THE PUBLISHED ESTIMATES DISAGREE (2026-09-30).
#:
#: The table counts ClinVar pathogenic and likely pathogenic variants with
#: review criteria and nothing else. For ABCA3 that is 96 variants and a
#: pan-ancestry heterozygote frequency of 0.071%, which implies about one
#: affected person in 7.9 million. The published estimates below imply
#: carrier frequencies of roughly 1% to 3.6%, because they count variants
#: ClinVar does not classify as pathogenic. The table's figure is kept: it is
#: one method applied to every gene, and the largest published estimate
#: counts computationally predicted variants, which this repository never
#: treats as carriers. The disagreement is stated beside it, not resolved.
#:
#: THE COST OF THE CONDITION IS A LABELED DEFAULT (project, 2026-10-30, under
#: the 2026-10-15 rule that everything has a cost). No ABCA3 cost of illness
#: is published, and the nearest proxy, an all-cause childhood-ILD study, says
#: it cannot estimate burden. The figure is built from US prices of the two
#: hospital events the first year is known to include, each at the share of
#: affected children who had it, and it is a floor. It is the cost of a
#: prospective child's condition: never the carrier's value, never in a
#: total. See docs/evidence/ECONOMIC-EVIDENCE-REGISTRY.md.
_WAMBACH_2012 = ("Wambach JA et al. Pediatrics 2012;130(6):e1575-82. "
                 "PMID:23166334 doi:10.1542/peds.2012-0918")
_WAMBACH_BASIS = ("biallelic frequency under Hardy-Weinberg from carrier rates "
                  "in a Missouri newborn cohort, counting computationally "
                  "predicted variants the authors note may not impair function")
_WAMBACH_2014 = ("Wambach JA et al. Am J Respir Crit Care Med 2014;189(12):"
                 "1538-43. PMID:24871971 doi:10.1164/rccm.201402-0342OC")
_HCUP_SB163 = ("HCUP Statistical Brief #163, Hospital Stays for Newborns, 2011 "
               "(AHRQ, October 2013), Table 2: 75,100 stays, mean 31.3 days, "
               "mean cost $55,000; charges converted to costs by HCUP "
               "cost-to-charge ratios")
_DRG_007 = ("CMS Medicare Inpatient Hospitals by Geography and Service, CY2024, "
            "national, MS-DRG 007 (lung transplant): 639 discharges, average "
            "total payment $186,440.33")


def _target_year() -> int:
    from econ.parameters.currency import TARGET_YEAR
    return TARGET_YEAR


def _priced_part(what: str, share: float, share_basis: str, usd: float,
                 year: int, source: str) -> dict:
    from econ.parameters.currency import TARGET_YEAR, inflate_usd
    return {"what": what, "share": share, "share_basis": share_basis,
            "usd": usd, "price_year": year,
            "usd_target_year": round(inflate_usd(usd, year, TARGET_YEAR), 2),
            "source": source}


_ABCA3_PARTS = (
    _priced_part("a newborn stay with respiratory distress syndrome, mean "
                 "hospital cost", 0.81, "presented with respiratory symptoms "
                 "at birth: 149 of 185 (Wambach 2014)", 55_000.0, 2011,
                 _HCUP_SB163),
    _priced_part("a lung transplant, Medicare national average total payment",
                 0.09, "lung transplant by age one: 17 of 185 (Wambach 2014)",  # decision D-002
                 186_440.33, 2024, _DRG_007),
)
#: FANCONI ANEMIA AND ATAXIA-TELANGIECTASIA (RC7 D-A-312; coordinator, 2026-12-02): a dominant gene that also causes one of these when both
#: copies carry a P/LP variant. No cost of illness is published for either (PubMed searched 2026-12-02), so each is a floor built the ABCA3
#: way: a US price of the main event at the share of affected people who had it, a paper's printed figure, labeled, in no total.
_RICCI_2025 = ("Ricci E et al. Am J Hematol 2025;100(8):1387-96. PMID:40478605 doi:10.1002/ajh.27724 (Italian Fanconi anemia registry)")
_DRG_014 = ("CMS Medicare Inpatient Hospitals by Geography and Service, CY2024, national, MS-DRG 014 (allogeneic bone marrow transplant): "
            "1,178 discharges, average total payment $150,978.32")
_STAPLES_2008 = ("Staples ER et al. Clin Exp Immunol 2008;153(2):214-20. PMID:18505428 doi:10.1111/j.1365-2249.2008.03684.x "
                 "(80 consecutive patients, UK national A-T clinic)")
_ASP_J1459 = ("CMS Part B ASP pricing file, October 2025, HCPCS J1459 (immune globulin, Privigen, 500 mg): payment limit $50.737; "
              "dose 400 mg/kg every 4 weeks, the low end of the Bonilla 2015 practice parameter range (PMID 26371839)")
#: a year of immunoglobulin for a 30 kg child: 0.4 g/kg x 30 kg = 12 g per infusion, 13 infusions, $50.737 per 500 mg
_IG_YEAR_USD = round(0.4 * 30 * 13 * 2 * 50.737, 2)
_FA_PARTS = (
    _priced_part("an allogeneic stem cell transplant, Medicare national average total payment", 130 / 193,
                 "transplanted: 130 of 193 in the Italian registry (Ricci 2025)", 150_978.32, 2024, _DRG_014),
)
_AT_PARTS = (
    _priced_part("a year of immunoglobulin replacement for a 30 kg child at the Medicare Part B payment limit", 10 / 80,
                 "needed immunoglobulin replacement: 10 of 80 (Staples 2008)", _IG_YEAR_USD, 2025, _ASP_J1459),
)


def _floor(condition: str, meaning: str, parts: tuple, assumptions: tuple, note: str) -> dict:
    return {"condition": condition, "published_incidence": (),
            "disagreement": "",
            "cost_of_condition": {
                "state": "labeled_default", "label": "Hypothetical, based on assumptions", "meaning": meaning,
                "usd": round(sum(p["share"] * p["usd_target_year"] for p in parts), 2), "price_year": _target_year(),
                "parts": parts, "assumptions": assumptions, "note": note}}


def _fa(group: str, extra: tuple = ()) -> dict:
    return _floor(
        f"Fanconi anemia, complementation group {group} (when a child inherits a P/LP variant from each parent)",
        "transplant cost per affected child", _FA_PARTS,
        ("the transplant share is one national registry's (Italy, 193 patients, median follow-up 7 years), mostly FANCA patients",
         "the price is Medicare's adult-weighted payment for the transplant stay; donor search, care before and after the stay, cancer "
         "treatment and surveillance are not priced", *extra),
        "a floor built from a US price, since no cost of illness is published; the cost of a prospective child's condition, in no total")


_FA_D1_N = ("biallelic BRCA2 (group D1) and PALB2 (group N) disease is dominated by early leukemia and solid tumors of childhood, so a "
            "transplant share from a mostly FANCA registry may not apply",)

CONDITION_EVIDENCE: dict[str, dict] = {
    "BRCA2": _fa("D1", _FA_D1_N),
    "PALB2": _fa("N", _FA_D1_N),
    "BRCA1": _fa("S", ("group S is known from very few patients",)),
    "BRIP1": _fa("J"),
    "RAD51C": _fa("O", ("ClinGen rates RAD51C and Fanconi anemia group O Limited: few families are known",)),
    "ATM": _floor(
        "Ataxia-telangiectasia (when a child inherits a P/LP variant from each parent)", "immunoglobulin cost per affected child per year",
        _AT_PARTS,
        ("the share is one clinic's (80 UK patients, 1994-2006)", "a 30 kg child at the low end of the dose range",
         "not priced: neurological and respiratory care, cancer treatment, which is the main cause of death, and the years of care"),
        "a floor built from a US price, since no A-T cost of illness is published; the cost of a prospective child's condition, in no total"),
    "ABCA3": {
        "condition": "ABCA3 deficiency (surfactant metabolism dysfunction)",
        "published_incidence": (
            {"one_in": 3100, "population": "European descent",
             "citation": "Wambach 2012", "status": "likely overestimate",
             "basis": _WAMBACH_BASIS, "source": _WAMBACH_2012},
            {"one_in": 18000, "population": "African descent",
             "citation": "Wambach 2012", "status": "likely overestimate",
             "basis": _WAMBACH_BASIS, "source": _WAMBACH_2012},
            {"one_in": 40000, "population": "US births",
             "citation": "Nevel 2025", "status": "secondary estimate",
             "basis": ("a review citing a textbook chapter (Wambach and "
                       "Nogee 2024) and gnomAD (Karczewski 2020)"),
             "source": ("Nevel RJ, Brennan SK, Wambach JA. NeoReviews 2025. "
                        "PMID:40306683 doi:10.1542/neo.26-5-014")},
        ),
        "disagreement": ("The table counts only ClinVar pathogenic or likely "
                         "pathogenic variants; the published figures count "
                         "more, so neither replaces the other."),
        "cost_of_condition": {
            "state": "labeled_default",
            "label": "Hypothetical, based on assumptions",
            "meaning": "first-year hospital cost per affected child",
            "usd": round(sum(p["share"] * p["usd_target_year"]
                             for p in _ABCA3_PARTS), 2),
            "price_year": _target_year(),
            "parts": _ABCA3_PARTS,
            "assumptions": (
                "the newborn stay is the HCUP mean for respiratory distress "
                "syndrome, mostly in preterm infants; a term infant with the "
                "condition usually stays longer",
                "the transplant price is Medicare's adult-weighted payment, "
                "which leaves out organ acquisition (paid separately)",
                "the shares come from 185 symptomatic children referred to two "
                "centers (Wambach 2014), not a population",
                "not priced: care after the first year for the 28% alive at "
                "one year, children whose disease starts after birth, and "
                "physician fees"),
            "note": ("a floor built from US prices, since no cost of illness "
                     "is published; the cost of a prospective child's "
                     "condition, in no total"),
        },
    },
}


def _implied_one_in(het: float) -> float:
    """1 / q^2 for the heterozygote frequency het = 2q(1 - q)."""
    q = (1.0 - (1.0 - 2.0 * het) ** 0.5) / 2.0
    return 1.0 / (q * q)


@lru_cache(maxsize=1)
def _table() -> dict:
    return json.loads(TABLE.read_text())["genes"]


@lru_cache(maxsize=1)
def _dual_table() -> dict:
    try:
        return json.loads(DUAL_TABLE.read_text())["genes"]
    except (OSError, ValueError, KeyError):
        return {}


@lru_cache(maxsize=1)
def _ar_table() -> dict:
    try:
        return json.loads(AR_TABLE.read_text())["genes"]
    except (OSError, ValueError, KeyError):
        return {}


def _median_panel_frequency() -> float:
    h = sorted(float(r["het_freq_all"]) for r in _table().values() if float(r.get("het_freq_all") or 0) > 0)
    n = len(h)
    return round((h[n // 2] if n % 2 else (h[n // 2 - 1] + h[n // 2]) / 2), 6) if n else 0.0


#: A ClinGen recessive gene no table holds (estimate, don't refuse): the median heterozygote frequency of the carrier-panel genes, labeled
DEFAULT_PARTNER_FREQUENCY = _median_panel_frequency()
DEFAULT_SOURCE = (f"labeled default: the median heterozygote frequency of the {len(_table()):,} carrier-panel genes "
                  "(Gruzin 2025, PMID 40677268), for a recessive gene no table holds")


def _two_copy_value() -> float:
    """The value the program gives two pathogenic copies of a recessive gene with no model (econ/totals/unanchored_variants.burden)."""
    from econ.parameters.params import value as _param
    from econ.totals import unanchored_variants as _uv
    return _uv.burden(_uv._load(_uv.DEFAULTS_PATH), _param("wtp_per_qaly"), "recessive_two_copies")


def partner_testing(gene: str, ancestry: str | None = None) -> dict | None:
    """The decision-information outputs for one recessive carrier gene, or
    None when the partner frequency is not measurable or not tabulated.

    `ancestry` (a gnomAD group in ANCESTRIES) uses the partner's own group's
    heterozygote frequency instead of the pan-ancestry one -- for a couple
    whose ancestry is known, as in a public reference cohort. A group the
    table lacks, or a zero there, falls back to pan-ancestry and says so."""
    g = str(gene or "").upper()
    if g in NOT_MEASURABLE:
        return None
    from core import provenance_labels as _pl
    from risk import inheritance_modes as _inh
    row, source, label = _table().get(g), SOURCE, _pl.CALCULATED_FROM_PUBLISHED
    if not row:
        row, source = _dual_table().get(g), DUAL_SOURCE
    recessive = _inh.recessive_disorder(g)
    if (not row or row["het_freq_all"] <= 0) and recessive:
        row, source = _ar_table().get(g), AR_SOURCE
        if not row or row["het_freq_all"] <= 0:
            row = {"het_freq_all": DEFAULT_PARTNER_FREQUENCY, "n_variants": None}
            source, label = DEFAULT_SOURCE, _pl.ESTIMATED
    if not row or row["het_freq_all"] <= 0:
        return None
    by_anc = {a: row.get(f"het_{a}") for a in ANCESTRIES
              if row.get(f"het_{a}") is not None}
    used = ancestry if ancestry in by_anc and (by_anc[ancestry] or 0) > 0 else None
    p = float(by_anc[used]) if used else float(row["het_freq_all"])
    residual = {f"detection_{int(d * 100)}": (p * (1 - d) / (1 - p * d)) / 4.0
                for d in DETECTION}
    out = {"gene": g, "partner_carrier_probability": p,
           "ancestry": used or "all",
           "ancestry_requested": ancestry,
           "partner_carrier_range_by_ancestry": ([min(by_anc.values()), max(by_anc.values())]
                                                 if by_anc else None),
           "p_at_risk_couple": p, "p_affected_per_pregnancy": p / 4.0,
           "partner_tests_per_at_risk_couple": 1.0 / p,
           "residual_risk_per_pregnancy_after_negative": residual,
           "n_pathogenic_variants_tabulated": row.get("n_variants"),
           "partner_frequency_source": source, "partner_frequency_label": label,
           "sources": [source]}
    usd, yr, cite = PARTNER_TEST_PRICE.get(g) or PANEL_TEST_PRICE
    out["partner_test_price"] = {"usd": usd, "year": yr, "source": cite}
    out["cost_per_at_risk_couple_identified"] = usd / p
    out["sources"].append(cite)
    ev = CONDITION_EVIDENCE.get(g)
    if ev:
        out["condition_evidence"] = {
            **ev, "published_incidence": [dict(e) for e in ev["published_incidence"]],
            "cost_of_condition": {
                **ev["cost_of_condition"],
                "parts": [dict(x) for x in ev["cost_of_condition"]["parts"]],
                "assumptions": list(ev["cost_of_condition"]["assumptions"])},
            "table_implied_incidence_one_in": _implied_one_in(p)}
    elif recessive and g not in PARTNER_TEST_PRICE:
        # THE CHILD'S RISK, PRICED (coordinator, 2026-12-03): a ClinGen recessive gene with no condition model of its own takes the value the
        # program gives two pathogenic copies (the rare-disease defaults), times the chance of an affected child per pregnancy
        v = _two_copy_value()
        out["child_risk"] = {
            "label": _pl.ESTIMATED, "two_copy_value": round(v, 2), "p_affected_per_pregnancy": p / 4.0,
            "expected_value_per_pregnancy": round(p / 4.0 * v, 2), "condition": recessive.get("disease"),
            "basis": ("partner carrier frequency x 1/4 x the two-copy value; the two-copy value is the chance-weighted burden of two "
                      "pathogenic copies (penetrance, annual medical cost and utility decrement over the discounted years of illness, "
                      "data/econ/rare_disease_defaults.json, labeled estimates), not this condition's own cost. The cost of a "
                      "prospective child's condition, in no total")}
    return out
