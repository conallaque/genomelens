# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which numbers in the two curated tables a cited source actually prints: one map, read by the provenance audit and by the
rows that use the numbers (HEOR-RWE review 2026-11-18, L2-02).

An entry's single `src` names a paper. Naming a paper is not the paper giving every number in the entry. The provenance audit
credited each entry's citation to every numeric field in it, so the economics report printed that 3.9% of the model rests on
judgment; the row builders credited none of them, so sourced event costs and trial rates sat beside round numbers as
"assumptions". Neither was right field by field, and the two disagreed.

A field listed here is one whose number its source prints ("sourced"), or derives from printed numbers by the arithmetic
stated ("derived"). Every other numeric field of `PGX_ECONOMICS` and `GENE_ANCHORS` rests on judgment, and is counted as such:
the exposure probabilities (`p_rx`), the dosing-guideline rows (VKORC1, CYP2D6, CYP3A5's effect), the gene anchors'
penetrances and the like. A field whose table value no longer equals the value recorded here is judgment too: a change to a
number is not sourced by the paper that printed the old one. A field added to either table counts as judgment until it is
listed here (fail closed).

Built 2026-11-19 from a field-by-field reading of each entry's code comments and sources: 9 values against full text (Brooks
2022 Table 1; Schackman 2008 Tables 1-2), 11 against abstracts and 13 against the code's own derivation, with every PMID's
identity checked in Europe PMC and every CMS payment against the CMS API. `value` is the table's value as typed, with the price year
the table restates it from, so a refresh of the price index does not unsource a field.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from econ.parameters import fh_discovehr as _fh

SOURCED, DERIVED = "sourced", "derived"

_CMS_DRG = ("https://data.cms.gov/data-api/v1/dataset/2941ab09-8cee-49d8-9703-f3c5b854e388/data"
            "?filter[Rndrng_Prvdr_Geo_Lvl]=National&filter[DRG_Cd]=")
_CMS_CPT = ("https://data.cms.gov/data-api/v1/dataset/6fea9d79-0129-4e4c-b1b8-23cd86a4f435/data"
            "?filter[Rndrng_Prvdr_Geo_Lvl]=National&filter[HCPCS_Cd]=")
_GIFT = "PMID:28973620 doi:10.1001/jama.2017.11469"
_TAILOR = "PMID:32840598 doi:10.1001/jama.2020.12443"
_TOPIC = "PMID:26072396 doi:10.1053/j.gastro.2015.06.002"
_ROBERTS = "PMID:40548539 doi:10.1111/apt.70232"
_HULSHOF = "PMID:34998046 doi:10.1016/j.ejca.2021.12.009"
_BROOKS = "PMID:35668003 doi:10.1016/j.clcc.2022.05.001"
_SCHACKMAN = "PMID:18784465 doi:10.1097/qad.0b013e3283103ce6"
_KANG = "PMID:35809086 doi:10.1016/j.gim.2022.05.016"
_BREAST_FLOOR = f"{_CMS_CPT}77049 {_CMS_CPT}77067 PMID:38334999 doi:10.1001/jamanetworkopen.2023.55324"
_KASTRINOS = "PMID:33839100 doi:10.1053/j.gastro.2021.04.010"
_ABUL_HUSN = "PMID:28008010 doi:10.1126/science.aaf7000"
_LLOYD_JONES = "PMID:10023892"


@dataclass(frozen=True)
class FieldSource:
    """Where one curated number comes from."""

    status: str     # SOURCED or DERIVED
    id: str         # what a reader can follow: PMIDs, DOIs or the payment file's URL
    value: float    # the table value it supports, as typed: in `price_year` dollars where the table restates it
    basis: str      # the printed number or the arithmetic
    price_year: int | None = None   # the table restates `value` from this year (`currency.usd`); None: compared as typed

    def supports(self, table_value: float) -> bool:
        """Whether the table's runtime value is the one this source gives (restated, where the table restates it)."""
        if self.price_year is None:
            return math.isclose(float(table_value), self.value, rel_tol=1e-9, abs_tol=1e-12)
        from econ.parameters.currency import usd
        return math.isclose(float(table_value), usd(self.value, self.price_year), rel_tol=0.0, abs_tol=0.005)  # to the cent


PGX_FIELD_SOURCES: dict[str, dict[str, FieldSource]] = {
    "CYP2C9": {
        "p_adr": FieldSource(DERIVED, _GIFT, 0.0101, "GIFT: 8 major bleeds among 789 clinically guided patients"),
        "rrr": FieldSource(DERIVED, _GIFT, 0.76, "GIFT: 1 - RR 0.24 (95% CI 0.05-1.15) for major bleeding; not significant"),
        "adr_cost": FieldSource(DERIVED, f"{_CMS_DRG}065 {_CMS_DRG}378", 9_530.78,
                                "(125 x $9,913.60 + 337 x $9,388.78) / 462 = $9,530.78: CY2024 Medicare MS-DRG 065 and 378 "
                                "payments at the ARISTOTLE site mix", 2024),
    },
    "CYP2C19": {
        "p_adr": FieldSource(SOURCED, _TAILOR, 0.059, "TAILOR-PCI: 54 of 946 (5.9%) LOF carriers on clopidogrel at 12 months"),
        "rrr": FieldSource(DERIVED, _TAILOR, 0.34, "TAILOR-PCI: 1 - HR 0.66 (95% CI 0.43-1.02); not significant"),
    },
    "CYP3A5": {
        "adr_cost": FieldSource(SOURCED, f"{_CMS_DRG}699", 10_420.45,
                                "a kidney rejection admission, CY2024 Medicare MS-DRG 699", 2024),
    },
    "TPMT": {
        "p_adr": FieldSource(SOURCED, _TOPIC, 0.229, "TOPIC: hematologic ADR in 22.9% of variant carriers at standard dosing"),
        "rrr": FieldSource(DERIVED, _TOPIC, 0.89, "TOPIC: 1 - per-carrier RR 0.11 (95% CI 0.01-0.85); per patient tested "
                                                  "the trial is null (RR 0.93)"),
        "qaly_gain": FieldSource(DERIVED, _ROBERTS, 0.033, "Roberts 2025 utilities: 0.765 x 0.292 x 38.5/365 + 0.235 x "
                                                           "(0.70 x 7/365 + 0.292 x 31.5/365) = 0.0326, an upper bound for "
                                                           "TOPIC's milder endpoint"),
    },
    "NUDT15": {
        "p_adr": FieldSource(SOURCED, _ROBERTS, 0.113, "Roberts 2025: severe myelosuppression in 11.3% of NUDT15 carriers"),
        "adr_cost": FieldSource(DERIVED, f"{_ROBERTS} {_CMS_DRG}809", 3_121.0,
                                "0.235 admitted x $13,282.31 (CY2024 MS-DRG 809) = $3,121; outpatient care excluded, so low",
                                2024),
        "qaly_gain": FieldSource(DERIVED, _ROBERTS, 0.033, "the TPMT derivation from Roberts 2025's utilities, 0.0326; here "
                                                           "the endpoint matches the utilities"),
    },
    "SLCO1B1": {
        "adr_cost": FieldSource(DERIVED, (f"PMID:31952675 doi:10.1016/j.jval.2019.08.002 PMID:15572716 doi:10.1001/"
                                          f"jama.292.21.2585 PMID:16453090 doi:10.1007/s10557-005-5686-z {_CMS_DRG}558"),
                                401.47, "0.000419 x $8,690.49 (CY2024 MS-DRG 558) + 0.999581 x $398 (Dong 2020) = $401.47; "
                                        "the $398 is 2016 dollars, so the blend mixes two price years", 2024),
    },
    "UGT1A1": {
        "p_adr": FieldSource(SOURCED, _HULSHOF, 0.24, "Hulshof 2022: febrile neutropenia in 24% of historical-control poor "
                                                       "metabolizers at full dose"),
        "rrr": FieldSource(DERIVED, _HULSHOF, 0.73, "Hulshof 2022: 1 - 6.5/24 = 0.729; a historical-control comparison"),
        "adr_cost": FieldSource(SOURCED, f"{_CMS_DRG}809", 13_282.31,
                                "a febrile neutropenia admission, CY2024 Medicare MS-DRG 809", 2024),
    },
    "DPYD": {
        "cost": FieldSource(SOURCED, _BROOKS, 174.42, "Brooks 2022 Table 1: test fee $174.42 (2020 USD)", 2020),
        "p_adr": FieldSource(SOURCED, f"{_BROOKS} PMID:26573078 doi:10.1200/jco.2015.63.1325", 0.73,
                             "Brooks 2022 Table 1, from Deenen 2016: grade 3-4 toxicity 0.73 in carriers at the standard dose"),
        "rrr": FieldSource(DERIVED, f"{_BROOKS} PMID:26573078 doi:10.1200/jco.2015.63.1325 PMID:30348537 "
                                    "doi:10.1016/s1470-2045(18)30686-7", 0.466,
                           "Brooks 2022 Table 1: 1 - 0.39/0.73 = 0.466; a cross-study, historical-control ratio"),
        "adr_cost": FieldSource(DERIVED, _BROOKS, 5_408.31,
                                "Brooks 2022 Table 1: (0.297 - 0.188) x $15,524.04 averted per carrier / 0.340 = $4,977 "
                                "(2020 USD) x 1.0867 = $5,408.31 (2024 USD), back-solved per event", 2024),
        "prevalence": FieldSource(SOURCED, _BROOKS, 0.063, "Brooks 2022 Table 1: carrier prevalence 0.063 (it includes "
                                                           "HapB3, which this panel cannot read)"),
        "qaly_gain": FieldSource(DERIVED, _BROOKS, 0.179, "Brooks 2022: 0.0038 QALYs / (0.063 x 0.99) / 0.340 = 0.179 per "
                                                          "averted event"),
    },
    "HLA-B*57:01": {
        "cost": FieldSource(DERIVED, "https://bms.wv.gov/media/40517/download", 169.90,
                            "West Virginia Medicaid rate $152.91 / 0.90 = $169.90, the repo's fee-schedule rule; not read "
                            "from the CMS fee schedule", 2025),
        "p_adr": FieldSource(SOURCED, _SCHACKMAN, 0.479, "Schackman 2008 Table 1: PREDICT-1's positive predictive value, 0.479"),
        "rrr": FieldSource(DERIVED, "PMID:18256392 doi:10.1056/nejmoa0706135", 1.0,
                           "PREDICT-1: confirmed hypersensitivity 0% with screening against 2.7% without"),
        "adr_cost": FieldSource(DERIVED, _SCHACKMAN, 2_918.89,
                                "Schackman 2008 Tables 1-2: 0.585 x $105 + 0.408 x $3,566 + 0.007 x $31,999 = $1,740.35 "
                                "(2006 USD) x 1.6772 = $2,918.89 (2024 USD)", 2024),
        "qaly_gain": FieldSource(DERIVED, _SCHACKMAN, 0.116, "Schackman 2008: 0.585 x 0.01/12 + 0.408 x 0.04/12 + 0.007 x "
                                                             "(0.18/12 + 16.23) = 0.1156"),
    },
}

ANCHOR_FIELD_SOURCES: dict[str, dict[str, FieldSource]] = {
    **{g: {"cost": FieldSource(DERIVED, _BREAST_FLOOR, 4_508.53,
                               "the discounted imaging schedule (MRI 30-49, mammography 40-69; CY2024 Medicare office "
                               "payments for CPT 77049 and 77067) = $4,508.53, a declared lower bound")}
       for g in ("BRCA1", "BRCA2", "PALB2")},
    "MLH1": {
        "cost": FieldSource(SOURCED, _KASTRINOS, 40_784, "Kastrinos 2021 Table 2 (PMC9330543, read in full 2026-11-23): the "
                                                         "optimal strategy, annual colonoscopy from 25, costs $40,783.80 per "
                                                         "carrier over a lifetime (2019 USD, discounted 3%); the table here rounds "
                                                         "it to the dollar and does not restate it to the price year"),
        "rrr": FieldSource(DERIVED, _KANG, 0.513, "Kang 2022 Appendix 1.2: HR 0.587 at 3-yearly colonoscopy, 0.05 "
                                                  "lower per year shorter; yearly 0.487"),
    },
    "MSH2": {
        "cost": FieldSource(SOURCED, _KASTRINOS, 26_232, "Kastrinos 2021 Table 2: the optimal strategy, biennial colonoscopy from "
                                                         "25, costs $26,231.66 (2019 USD), rounded to the dollar and not "
                                                         "restated. The paper's text gives this strategy $32,261.21, which Table 2 "
                                                         "prints for annual colonoscopy; the table's row is used"),
        "rrr": FieldSource(DERIVED, _KANG, 0.465, "Kang 2022 Appendix 1.2: 2-yearly HR 0.535"),
    },
    "MSH6": {
        "cost": FieldSource(SOURCED, _KASTRINOS, 14_072, "Kastrinos 2021 Table 2: the optimal strategy, colonoscopy every 3 years "
                                                         "from 35, costs $14,072.41 (2019 USD), rounded to the dollar and not "
                                                         "restated"),
        "rrr": FieldSource(DERIVED, _KANG, 0.413, "Kang 2022 Appendix 1.2: 3-yearly HR 0.587"),
    },
    **{g: {
        "penetrance": FieldSource(DERIVED, f"{_ABUL_HUSN} {_LLOYD_JONES}", _fh.lifetime_excess_probability(g),
                                  "the carrier's lifetime coronary event probability (the paper's printed odds ratio scaled onto the cited US "
                                  "lifetime baseline, men 0.424 and women 0.249) minus that baseline; the lower of the two sexes, an unknown sex "
                                  "being priced low"),
        "lipid_severe_share": FieldSource(DERIVED, _ABUL_HUSN, _fh.derived_penetrance(g),
                                          f"the midpoint of the band the paper's printed quartiles allow for the share at or above 190 mg/dl: "
                                          f"{_fh.band_text(g)}"),
    } for g in ("LDLR", "APOB", "PCSK9")},
    "PMS2": {
        "cost": FieldSource(SOURCED, _KASTRINOS, 11_491, "Kastrinos 2021 Table 2: the optimal strategy, colonoscopy every 3 years "
                                                         "from 40, costs $11,491.14 (2019 USD), rounded to the dollar and not "
                                                         "restated"),
    },
}

#: The two FLAT tables (A14, 2026-11-23): one entry, named for the table, none of whose four figures a source prints. Listed with no
#: field mapped so that each figure is counted on its own, as unsourced, and not credited with the entry's one `src` (which says it
#: has no source). Mapping a field here is how one of them becomes sourced.
FLAT_TABLE_FIELD_SOURCES: dict[str, dict[str, dict[str, FieldSource]]] = {
    "APOE_E4_ECONOMICS": {"APOE_E4_ECONOMICS": {}},
    "VO2MAX_ECONOMICS": {"VO2MAX_ECONOMICS": {}},
}

#: The table each map describes, by the name the provenance audit gives it.
BY_TABLE: dict[str, dict[str, dict[str, FieldSource]]] = {"PGX_ECONOMICS": PGX_FIELD_SOURCES,
                                                          "GENE_ANCHORS": ANCHOR_FIELD_SOURCES,
                                                          **FLAT_TABLE_FIELD_SOURCES}


def source_of(table: str, entry: str, field: str, value: object) -> FieldSource | None:
    """The field's own source, or None: none recorded, or the table's value is no longer the one it supports."""
    fs = BY_TABLE.get(table, {}).get(str(entry), {}).get(field)
    if fs is None or not isinstance(value, int | float) or isinstance(value, bool):
        return None
    return fs if fs.supports(value) else None
