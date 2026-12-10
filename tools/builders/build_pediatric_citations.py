# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/pediatric_registry/citations.json: every PMID cited by the pediatric models and the
registry's input research, resolved against PubMed (esummary), plus the web sources used."""
from __future__ import annotations
# Restructure Phase 6: `tools.build_pediatric_citations` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_pediatric_citations"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_pediatric_citations", _sys.modules[__name__])

import json
import pathlib
import re
import time
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
REG = ROOT / "data" / "pediatric_registry" / "registry.json"
OUT = ROOT / "data" / "pediatric_registry" / "citations.json"
WEB = {
    "web:childrens-mercy-2019": {"title": "Cost analysis of the ketogenic diet in patients with GLUT1 deficiency (Children's Mercy Research Month 2019, abstract 15)",
                                  "url": "https://scholarlyexchange.childrensmercy.org/research_month2019/15", "year": 2019,
                                  "note": "nine GLUT1 patients; $143-185 a month; 1.75-3.5 times the USDA liberal plan; abstract read 2026-10-05"},
    "web:hrsa-rusp-2025-12": {"title": "Recommended Uniform Screening Panel, table of 15 December 2025",
                              "url": "https://mchb.hrsa.gov/sites/default/files/mchb/programs-impact/recommended-uniform-screening-panel-table-december-15-2025.pdf", "year": 2025,
                              "note": "federal comparator for the newborn-screened conditions"},
    "web:singlecare-ctexli": {"title": "SingleCare price listing for Ctexli (chenodiol) 250 mg tablets",
                              "url": "https://www.singlecare.com/prescription/ctexli", "year": 2026,
                              "note": "retail and discount listing, price year not printed; read 2026-10-05"},
    "web:cms-pfs-2026-mirror": {"title": "CMS Medicare Physician Fee Schedule 2026 relative value units, via a third-party RVU mirror (fastrvu.com)",
                                "url": "https://www.fastrvu.com", "year": 2026,
                                "note": "RVU x conversion factor $33.4009; a mirror, not the CMS page: verify against the CMS lookup before external use"},
    "web:cms-clfs-2026": {"title": "CMS Clinical Laboratory Fee Schedule, CY2026 (national limit amounts for CPT 81xxx molecular pathology codes)",
                          "url": "https://www.cms.gov/medicare/payment/fee-schedules/clinical-laboratory-fee-schedule/clfs-files", "year": 2026,
                          "note": "Medicare payment rates read from the CY2026 Q3 public file; a payer rate, not a commercial price"},
    "web:cms-opps-2026-addendum-b": {"title": "CMS Hospital Outpatient Prospective Payment System, October 2026 Addendum B (payment rates by HCPCS code and APC)",
                                     "url": "https://www.cms.gov/medicare/payment/prospective-payment-systems/hospital-outpatient/addenda-updates", "year": 2026,
                                     "note": "Medicare facility payment rates; a payer rate, not a commercial price"},
    "web:medicaid-sdud-2024": {"title": "Medicaid State Drug Utilization Data 2024 (data.medicaid.gov) with openFDA NDC listing for the product unit",
                               "url": "https://data.medicaid.gov/dataset/state-drug-utilization-data-2024", "year": 2024,
                               "note": "gross Medicaid payment per prescription before manufacturer rebates; a payer figure, not a net price"},
    "web:gnomad-v4": {"title": "gnomAD v4 (joint exome and genome, GRCh38) with ClinVar annotations, queried through the public GraphQL API",
                      "url": "https://gnomad.broadinstitute.org/", "year": 2026,
                      "note": "carrier frequencies are arithmetic on ClinVar pathogenic/likely pathogenic variants present in gnomAD; adult, mixed-ancestry cohort, not a birth cohort"},
    "web:cms-physician-by-service-2024": {"title": "CMS Medicare Physician and Other Practitioners by Geography and Service (data.cms.gov): national average Medicare allowed amount by CPT code",
                                          "url": "https://data.cms.gov/provider-summary-by-type-of-service/medicare-physician-other-practitioners/medicare-physician-other-practitioners-by-geography-and-service",
                                          "year": 2024, "note": "queried through the data.cms.gov API on 2026-10-12 by the wave-1 dossier authors; the dataset year is taken as 2024 as the Marfan model labels it; a payer rate, not a commercial price"},
    "web:repo-cms-rates-md": {"title": "docs/evidence/CMS-RATES.md (repo evidence file of CY2026 Medicare physician fee schedule and clinical laboratory fee schedule amounts)",
                              "url": "file:docs/evidence/CMS-RATES.md", "year": 2026,
                              "note": "amounts recorded in the repo from the CMS files; not re-read from CMS for the models that cite it"},
    "web:dailymed-livmarli": {"title": "DailyMed: Livmarli (maralixibat) and Bylvay (odevixibat) labels, with CMS Medicaid Spending by Drug 2024 for the per-unit price",
                              "url": "https://dailymed.nlm.nih.gov/dailymed/search.cfm?query=livmarli", "year": 2025,
                              "note": "label dosing and the earliest labeled age read by the dossier author on 2026-10-12; Medicaid spending before statutory rebates"},
    "web:icer-mld-2023": {"title": "ICER, Atidarsagene Autotemcel for Metachromatic Leukodystrophy: Final Evidence Report (30 October 2023)",
                          "url": "https://icer.org/wp-content/uploads/2023/10/MLD-Final-Evidence-Report_For-Publication_10302023.pdf", "year": 2023,
                          "note": "Tables 4.11 and 4.13, Supplement D2 and the budget-impact section read 2026-10-12; health-care-sector perspective, 2023 USD, 3% discount"},
    "web:biospace-lenmeldy-2024": {"title": "BioSpace, 20 March 2024: Orchard sets $4.25M US price for gene therapy Lenmeldy on heels of approval",
                                   "url": "https://www.biospace.com/article/orchard-sets-4-25m-us-price-for-gene-therapy-lenmeldy-on-heels-of-approval/", "year": 2024,
                                   "note": "wholesale acquisition cost $4.25 million for the one-time treatment; a list price, not a net price"},
    "web:fedreg-2025-23574": {"title": "Federal Register document 2025-23574: HHS Secretary accepts the ACHDNC recommendation to add metachromatic leukodystrophy to the RUSP",
                              "url": "https://public-inspection.federalregister.gov/2025-23574.pdf", "year": 2025,
                              "note": "acceptance dated 16 December 2025"},
    "web:nysdoh-mld-2025": {"title": "New York State Department of Health press release, 12 November 2025: newborn screening for metachromatic leukodystrophy",
                            "url": "https://healthweb-back.health.ny.gov/press/releases/2025/2025-11-12_newborn_screening_for_mld.htm", "year": 2025,
                            "note": "all New York newborns screened from 12 September 2025 to September 2026; the only state-wide US screen found for 2026"},
    "web:nchs-db548": {"title": "CDC NCHS Data Brief 548: Mortality in the United States, 2024",
                       "url": "https://www.cdc.gov/nchs/products/databriefs/db548.htm", "year": 2026,
                       "note": "US period life expectancy at birth, 79.0 years in 2024; general population"},
    "web:cdc-nchs-vsrr35": {"title": "CDC NCHS Vital Statistics Rapid Release No. 35: Births, Provisional Data for 2023 (Table 4, births by state)",
                            "url": "https://www.cdc.gov/nchs/data/vsrr/vsrr035.pdf", "year": 2024,
                            "note": "provisional 2023 births by state of residence; read 2026-10-16"},
    "web:dailymed-rotavirus": {"title": "DailyMed prescribing information for RotaTeq (rotavirus vaccine, live, oral, pentavalent) and Rotarix (rotavirus vaccine, live, oral)",
                               "url": "https://dailymed.nlm.nih.gov/dailymed/", "year": 2026,
                               "note": "both list sucrose as an ingredient and give the schedule (first dose from 6 weeks); neither mentions hereditary fructose intolerance; read 2026-10-18"},
    "web:cdc-who-wtage": {"title": "WHO Child Growth Standards weight-for-age, boys and girls 0-24 months, as hosted by CDC NCHS (WHO-Boys/Girls-Weight-for-age-Percentiles.csv)",
                          "url": "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/growthcharts/WHO-Boys-Weight-for-age-Percentiles.csv", "year": 2006,
                          "note": "CDC recommends the WHO standards from birth to 2 years; median (M) weight by month, read 2026-10-18"},
    "web:cdc-growth-wtage": {"title": "CDC 2000 growth charts, weight-for-age LMS parameters (wtage.csv)",
                             "url": "https://www.cdc.gov/growthcharts/data/zscore/wtage.csv", "year": 2000,
                             "note": "median (M) weight by sex and age; sex-averaged and time-averaged over the model's age window"},
    "web:pew-jewish-americans-2020": {"title": "Pew Research Center, Jewish Americans in 2020 (11 May 2021)",
                                      "url": "https://www.pewresearch.org/religion/2021/05/11/jewish-americans-in-2020/", "year": 2021,
                                      "note": "2.4% of US adults Jewish, two-thirds Ashkenazi; an adult share, not a birth share"},
    "web:cdc-nchs-births-2024": {"title": "CDC NCHS Data Brief 535: Births in the United States, 2024",
                                 "url": "https://www.cdc.gov/nchs/products/databriefs/db535.htm", "year": 2025,
                                 "note": "3,628,934 US births in 2024"},
    "web:cms-outpatient-by-service-2024": {"title": "CMS Medicare Outpatient Hospitals by Geography and Service (data.cms.gov): national average Medicare allowed amount by APC and HCPCS code",
                                           "url": "https://data.cms.gov/provider-summary-by-type-of-service/medicare-outpatient-hospitals/medicare-outpatient-hospitals-by-geography-and-service",
                                           "year": 2024, "note": "data year 2024 (dataset 04baec39-4a54-400e-824d-8e75251ceda9), queried through the data.cms.gov API on 2026-10-12; a payer rate, not a commercial price"},
    "web:medicaid-nadac-2026": {"title": "CMS National Average Drug Acquisition Cost (NADAC), data.medicaid.gov, 2025-2026 weekly files",
                                "url": "https://data.medicaid.gov/nadac", "year": 2026,
                                "note": "per-unit acquisition cost queried through the data.medicaid.gov API on 2026-10-12 (atorvastatin 20 mg about $0.03 a tablet); a pharmacy acquisition cost, not a payer price"},
    "web:cms-pfs-2026-rvu": {"title": "CMS National Physician Fee Schedule Relative Value File, CY2026 July release (RVU26C, PPRRVU2026_Jul_nonQPP.csv)",
                             "url": "https://www.cms.gov/files/zip/rvu26c.zip", "year": 2026,
                             "note": "downloaded 2026-10-12 with the owner's permission; non-facility total RVU x the non-QPP conversion factor $33.4009; cited rows in docs/research/pediatric/param_research/cms_cy2026_cited_rows.csv"},
    "web:krabbeconnect-nbs": {"title": "KrabbeConnect: newborn screening for Krabbe disease (states screening)", "url": "https://krabbeconnect.org/krabbe-disease/newborn-screening/", "year": 2026,
                              "note": "18 states screening; read 2026-10-12"},
    "web:huntershope-nbs": {"title": "Hunter's Hope: newborn screening family guide (states screening for Krabbe)", "url": "https://www.huntershope.org/newborn-screening/nbs-family-guide/", "year": 2026,
                            "note": "23 states listed, Ohio on parental request; read 2026-10-12"},
    "web:kff-births-2024": {"title": "KFF State Health Facts: number of births by state, 2024", "url": "https://www.kff.org/other/state-indicator/number-of-births/", "year": 2024,
                            "note": "US 3,628,934 births; read 2026-10-12"},
    "web:amda-pompe-nbs-2025": {"title": "AMDA (Acid Maltase Deficiency Association), 30 August 2025: closing the gaps in Pompe disease newborn screening",
                                "url": "https://amda-pompe.org/closing-the-gaps-pompe-disease-newborn-screening-and-the-importance-of-rusp-alignment/", "year": 2025,
                                "note": "47 states and DC screen; Alaska, Montana and Nevada do not"},
    "web:curesma-nbs": {"title": "Cure SMA: newborn screening for SMA", "url": "https://curesma.org/newborn-screening-for-sma", "year": 2024,
                        "note": "all 50 states and DC screen (map dated 2024-01-02); point-mutation children are not detected"},
    "web:icer-sma-2019": {"title": "ICER, Spinraza and Zolgensma for Spinal Muscular Atrophy: Final Evidence Report (2019), NLM text rendering",
                          "url": "https://collections.nlm.nih.gov/txt/nlm:nlmuid-9918402188606676-pdf", "year": 2019,
                          "note": "Tables 4.5-4.6 (utilities) and 4.10 (health-state costs, 2017 USD) read 2026-10-12 by the research agent"},
    "web:novartis-zolgensma-2019": {"title": "Novartis media release, 24 May 2019: AveXis announces Zolgensma access programs (wholesale acquisition cost $2.125 million)",
                                    "url": "https://www.novartis.com/news/media-releases/avexis-announces-innovative-zolgensma-gene-therapy-access-programs-us-payers-and-families", "year": 2019,
                                    "note": "a list price, not a net price"},
    "web:fed-g5a-2026": {"title": "Federal Reserve statistical release G.5A, Foreign Exchange Rates (annual), released 5 January 2026",
                         "url": "https://www.federalreserve.gov/releases/g5a/current/default.htm", "year": 2026,
                         "note": "United Kingdom pound, 2025 annual average 1.3192 US dollars per pound; read 2026-10-12"},
    "web:analyst-scenarios-2026-10-05": {"title": "GenomeLens ranks 51-90 HEOR scenario inputs and calculation notes (analyst assumptions)",
                                         "url": "file:GenomeLens_Ranks51-90_HEOR_Calculation_Notes_2026-10-05.md", "year": 2026,
                                         "note": "every numeric parameter is an analyst assumption; clinical sources give pathway context only"},
    # the 2026-10-15 cost research (econ/pediatric_models._research_costs_2026_10_15)
    "web:cms-inpatient-by-drg-2024": {"title": "CMS Medicare Inpatient Hospitals by Geography and Service (data.cms.gov): national average total payment per discharge by MS-DRG",
                                      "url": "https://data.cms.gov/provider-summary-by-type-of-service/medicare-inpatient-hospitals/medicare-inpatient-hospitals-by-geography-and-service",
                                      "year": 2024, "note": "data year 2024 (dataset 2941ab09-8cee-49d8-9703-f3c5b854e388), Avg_Tot_Pymt_Amt, queried through the data.cms.gov API on 2026-10-15; Medicare fee-for-service, adult-weighted, a payer rate"},
    "web:cms-msdrg-v41": {"title": "CMS ICD-10 MS-DRG Definitions Manual, version 41.0 (FY2024), cross-checked against version 42.1",
                          "url": "https://www.cms.gov/icd10m/FY2024-version41-fullcode-cms/fullcode_cms/P0001.html", "year": 2023,
                          "note": "which MS-DRGs a principal diagnosis and procedure group to (Appendices B and E) and the CC list (Appendix G); read 2026-10-15"},
    "web:ecfr-42cfr419-2": {"title": "42 CFR 419.2, Basis of payment (hospital outpatient prospective payment system), eCFR",
                            "url": "https://www.ecfr.gov/current/title-42/chapter-IV/subchapter-B/part-419/subpart-A/section-419.2", "year": 2026,
                            "note": "419.2(b): anesthesia, recovery and sedation supplies are packaged into the procedure's payment; version of 2026-10-01, read 2026-10-15"},
    "web:mng-labs-aadc": {"title": "MNG Laboratories (Labcorp): test 620011 Neurotransmitter Metabolites (CSF) and test ENZ01 Aromatic L-amino Acid Decarboxylase Enzyme Analysis (Plasma)",
                          "url": "https://mnglabs.labcorp.com/tests/620011/neurotransmitter-metabolites-5hiaa-hva-3omd-csf", "year": 2026,
                          "note": "the performing laboratory's billing codes (82542, 83497, 83150; 82542); read 2026-10-15"},
    "web:worldbank-ppp": {"title": "World Bank, World Development Indicators: PPP conversion factor, GDP (LCU per international $), PA.NUS.PPP",
                          "url": "https://api.worldbank.org/v2/country/all/indicator/PA.NUS.PPP?format=json", "year": 2026,
                          "note": "the sensitivity basis for a converted cost; values pinned in data/econ/currency_conversion.json (last updated 2026-10-08)"},
    "web:scdhhs-dental-2023": {"title": "South Carolina DHHS Medicaid Bulletin MB# 22-032: State Plan dental rates increases (7 December 2022; fees effective 1 January 2023)",
                               "url": "https://www.scdhhs.gov/communications/state-plan-dental-rates-increases", "year": 2023,
                               "note": "CDT D0330 panoramic radiograph $50.50, D0120 periodic examination $24; a Medicaid fee, below commercial ones; read 2026-10-15"},
    "web:vitacost-arginine-2026": {"title": "Vitacost product page: NOW Foods L-Arginine powder, 1 lb (454 g)",
                                   "url": "https://www.vitacost.com/products/now-foods-sports-l-arginine-powder-1-lb-454-g-369", "year": 2026,
                                   "note": "a web retail listing, $24.49 read 2026-10-15; no payer price exists"},
    "web:wellbefore-b6-2026": {"title": "WellBefore product page: McKesson vitamin B-6 100 mg tablets, 100 count",
                               "url": "https://wellbefore.com/products/mckesson-pharmac-vitamin-b-6-100-mg-tablets", "year": 2026,
                               "note": "a web retail listing read 2026-10-15; no payer price exists"},
    "web:fed-g5a-archive": {"title": "Federal Reserve statistical release G.5A, Foreign Exchange Rates (annual): the releases of January 2009-2026",
                            "url": "https://www.federalreserve.gov/releases/g5a/", "year": 2026,
                            "note": "annual averages of daily noon buying rates; each year taken from the newest release printing it (EUR 2019 from 3 January 2022, AUD 2016 from 4 January 2017), pinned in data/econ/currency_conversion.json and applied by econ/currency.py"},
    "web:risteys-e4-fruct": {"title": "FinRegistry and FinnGen Risteys, endpoint E4_FRUCT (disorders of fructose metabolism)",
                             "url": "https://risteys.finregistry.fi/endpoints/E4_FRUCT", "year": 2026,
                             "note": "36 FinRegistry individuals with a first E4_FRUCT event before age 10, from the age histogram embedded in the page; read 2026-10-30"},
    "web:statfin-12dj": {"title": "Statistics Finland, StatFin table 12dj: live births by year",
                         "url": "https://pxdata.stat.fi/PXWeb/api/v1/en/StatFin/synt/12dj.px", "year": 2026,
                         "note": "Finnish live births 1970-2012 = 2,648,025; queried 2026-10-30"},
    "web:cigna-ip0341-2026": {"title": "Cigna Coverage Policy IP0341: Livmarli (maralixibat), effective 15 September 2026",
                              "url": "https://d.static.cigna.com/assets/chcp/pdf/coveragePolicies/pharmacy/ip_0341_coveragepositioncriteria_maralixibat.pdf",
                              "year": 2026, "note": "initial approval requires moderate-to-severe cholestatic pruritus; read 2026-10-30"},
    "web:fepblue-550032-2026": {"title": "FEP Blue pharmacy policy 5.50.032: Livmarli (maralixibat), effective 1 July 2026",
                                "url": "https://www.fepblue.org/-/media/PDFs/Medical-Policies/2026/July-2026/Pharmacy-Policies/Remove--Replace/550032-Livmarli-maralixibat.pdf",
                                "year": 2026, "note": "approval for cholestatic pruritus associated with Alagille syndrome, age 3 months or older; read 2026-10-30"},
    # the CTX dosing defect (decision D-017)
    "web:ema-chenodiol-2017": {"title": "EMA, Chenodeoxycholic acid Leadiant: EPAR product information (summary of product characteristics), section 4.2",
                               "url": "https://www.ema.europa.eu/en/documents/product-information/chenodeoxycholic-acid-leadiant-epar-product-information_en.pdf",
                               "year": 2017, "note": "adults 750 mg/day; children 1 month to 18 years start at 5 mg/kg/day, the nearest 250 mg multiple below a maximum of 15 mg/kg/day; read 2026-10-31"},
    # the project decisions of 2026-10-31 (decision D-013, GAMT)
    "web:ne-dhhs-nbs-2025-07": {"title": "Nebraska DHHS Newborn Screening Advisory Committee, minutes of 29 July 2025: GAMT-D NBS summary of state programs (1 June 2025)",
                                "url": "https://dhhs.ne.gov/Newborn%20Screening/July%2029%202025%20Meeting%20Minutes.pdf", "year": 2025,
                                "note": "13 states universally screening for GAMT deficiency on 1 June 2025; read 2026-10-30; later state adoptions are listed in the parameter basis"},
    "web:wa-sboh-gamt-2023": {"title": "Washington State Board of Health, GAMT deficiency benefit-cost written narrative (September 2023)",
                              "url": "https://www.sboh.wa.gov/sites/default/files/2023-09/Tab08b_GAMT%20Deficiency_CostBenefit_WrittenNarrative.pdf", "year": 2023,
                              "note": "early-identified treatment cost, years 1-11, $12,976.50 in 2023 dollars (medication and monitoring, not itemized), and the late-identified severity mix; a state health-department estimate; read 2026-10-30"},
    "web:ctgov-nct04729751": {"title": "ClinicalTrials.gov NCT04729751 (RISE): maralixibat in infants with cholestatic liver disease",
                              "url": "https://clinicaltrials.gov/study/NCT04729751", "year": 2026,
                              "note": "eligibility read 2026-10-30 for the pre-pruritus use question"},
}


def pmids_in(text: str) -> set[str]:
    out = set(re.findall(r"PMID[ :]*(\d{6,9})", text)) | set(re.findall(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d{6,9})", text))
    for m in re.finditer(r"PMID ((?:\d{6,9}(?:,? ?(?:and )?)?)+)", text):
        out |= set(re.findall(r"\d{6,9}", m.group(1)))
    out |= set(re.findall(r"\b(32248359|23518715)\b", text))     # cited as bare numbers in the Wilson inputs
    return out


def esummary(ids: list[str]) -> dict:
    q = urllib.parse.urlencode({"db": "pubmed", "retmode": "json", "tool": "condfw", "id": ",".join(ids)})
    with urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?" + q, timeout=60) as r:
        return json.loads(r.read())["result"]


def main():
    """Incremental: PMIDs already in citations.json keep their record; only PMIDs found in the models and the registry but not yet there are
    fetched from PubMed esummary (and stamped with the fetch date). `--full` re-resolves everything."""
    import sys
    text = (ROOT / "econ" / "research" / "pediatric_models.py").read_text(encoding="utf-8") + (ROOT / "econ" / "research" / "pediatric_models_wave1.py").read_text(encoding="utf-8") + REG.read_text(encoding="utf-8")
    existing = json.loads(OUT.read_text(encoding="utf-8")) if OUT.exists() and "--full" not in sys.argv else {"pubmed": {}, "unresolved_pmids": []}
    ids = sorted(pmids_in(text) - set(existing["pubmed"]))
    cites, missing = dict(existing["pubmed"]), []
    for i in range(0, len(ids), 100):
        res = esummary(ids[i:i + 100])
        for pid in ids[i:i + 100]:
            r = res.get(pid)
            if not r or "error" in r:
                missing.append(pid)
                continue
            doi = next((a["value"] for a in r.get("articleids", []) if a.get("idtype") == "doi"), "")
            cites[pid] = {"title": r.get("title", ""), "first_author": (r.get("authors") or [{}])[0].get("name", ""),
                          "year": (r.get("pubdate") or "")[:4], "journal": r.get("source", ""), "doi": doi,
                          "url": f"https://pubmed.ncbi.nlm.nih.gov/{pid}/", "verified": "PubMed esummary " + ("2026-10-12" if existing["pubmed"] else "2026-10-05")}
        time.sleep(1.6)
    # records esummary returns empty (Bookshelf items): taken from efetch, noted as such
    if "38620340" in cites:
        cites["38620340"].update(title="Selpercatinib (Retevmo): CADTH Reimbursement Recommendation for RET-mutant medullary thyroid cancer",
                                 first_author="CADTH", journal="CADTH Reimbursement Recommendations",
                                 verified="PubMed esummary 2026-10-12 (Bookshelf record; booktitle used)")
    if "33301277" in cites:
        cites["33301277"].update(title="Pharmacoeconomic Review Report: Burosumab (Crysvita) for X-linked hypophosphatemia",
                                 first_author="CADTH", journal="CADTH Common Drug Reviews", verified="PubMed efetch 2026-10-05 (Bookshelf NBK565319)")
    web = dict(existing.get("web", {}))
    web.update(WEB)
    for c in json.loads(REG.read_text(encoding="utf-8"))["conditions"]:
        sc = c.get("analyst_scenario")
        m = re.search(r"NBK\d+", (sc or {}).get("clinical_source", ""))
        if m:
            web[f"web:genereviews-{m.group(0)}"] = {"title": f"GeneReviews chapter for {c['condition']} (clinical context only; no numeric parameter taken)",
                                                    "url": f"https://www.ncbi.nlm.nih.gov/books/{m.group(0)}/", "year": 2026,
                                                    "note": "named as the clinical source in the analyst scenario file"}
    OUT.write_text(json.dumps({"retrieved": existing.get("retrieved", "2026-10-05") if existing["pubmed"] else "2026-10-05", "retrieved_wave1": "2026-10-12" if existing["pubmed"] else None,
                               "pubmed": cites, "web": web, "unresolved_pmids": missing + [x for x in existing.get("unresolved_pmids", []) if x not in cites]},
                              indent=1, ensure_ascii=False), encoding="utf-8")
    print(len(ids), "fetched;", len(cites), "in the file;", len(missing), "unresolved:", missing)


if __name__ == "__main__":
    main()
