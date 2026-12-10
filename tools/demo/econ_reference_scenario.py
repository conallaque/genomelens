# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§62. One synthetic reference scenario that exercises every economic category.

Synthetic genotypes and fictional labs only; no personal file is read. The
scenario runs the real producers end to end -- analyzers, the economics
engine, the value-of-information model, the personal sheet, the replacement
and reproductive arms, the payload and the three rendered artifacts -- so a
check over its output measures what production actually emits.

Categories it carries, and what produces each:

    UNRESOLVED              CYP2C19 poor metabolizer (curated and parametric)
    REFUSED                 CCR5-delta32 (signal-only), OPRM1 and vitamin D
                            (source-genre mismatch), HFE H63D and MEFV carrier
                            (eligibility)
    ACTIONABLE_BUT_UNVALUED HLA-B*58:01
    POOLED / VOI            the value-of-information model over these findings
    REPLACEMENT             the assays a whole genome substitutes for (payer)
    REPRODUCTIVE            MEFV carrier (prospective child)
    PERSONAL SHEET          prediabetes (DPP) and a measured, older PhenoAge

QUALIFIED is absent on purpose: no production pathway is evidence-qualified
today, so the honest headline for every synthetic profile is NOT AVAILABLE.
The qualified path is exercised by the constructed fixture in
tests/unit/test_headline_reconciliation.py.

    python3 -m tools.econ_reference_scenario          # summary
"""
from __future__ import annotations
# Restructure Phase 6: `tools.econ_reference_scenario` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.econ_reference_scenario"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "econ_reference_scenario", _sys.modules[__name__])

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

#: Fictional genotypes. Coordinates are GRCh38 and only locate the variant.
GENOTYPES = (
    ("rs333", "3", 46373453, "DI"),          # CCR5-delta32 heterozygote
    ("rs1799971", "6", 154039662, "AG"),     # OPRM1 A118G
    ("rs10741657", "11", 14893332, "GG"),    # vitamin D synthesis
    ("rs2282679", "4", 71742666, "TG"),      # GC, plus strand (was coding "AC")
    ("rs1799945", "6", 26090951, "CG"),      # HFE H63D carrier
    ("rs61752717", "16", 3243407, "CT"),     # MEFV M694V carrier
)

PGX = {"CYP2C19": {"phenotype": "Poor Metabolizer", "confidence": "high"}}
HLA = {"carrier_alleles": ["HLA-B*58:01"]}

#: Fictional labs: fasting glucose in the prediabetic band and a measured,
#: older PhenoAge. No real person's values.
BLOODWORK = {"clinical": {"advanced": {"indices": [], "biological_age": {
    "inputs": {"glucose": 110}, "accel": 4.0, "chronological": 50,
    "mortality_10yr_pct": 5.0, "provenance_status": "PHENOAGE_MEASURED"}},
    "flags": []}}

LABEL = "SYNTHETIC-REFERENCE-001"

#: A fictional APOE genotype for the POOLED variant. Every finding the
#: scenario itself carries is refused, so its pool is empty and it renders no
#: pooled NMB, interval, ICER or probability -- which leaves the parity checks
#: on those figures with nothing to check. An e3/e4 genotype puts one
#: unresolved finding into the pool, so the same producers render all of them.
POOLED_APOE = "E3/E4"

#: THE POOLED VARIANT, A BRCA1 WOMAN OF 45 (2026-09-26, after the Lynch
#: adjudication): every engine now prices Lynch genes per carrier, never by
#: the ten-year pool, so MLH1 no longer pools. A BRCA1 pathogenic
#: heterozygote in a woman of 45 passes every pool gate -- the Kuchenbaecker
#: window, an observed age and sex, the MRI years of the protocol inside the
#: window -- so the pooled NMB, interval, ICER and probability still render.
#: THE POOLED VARIANT, NOW A MONOGENIC FINDING (2026-09-26, audit round 9 P6).
#: APOE e3/e4 no longer pools: its guideline (ACMG/NSGC; the modeled total's
#: no-change table) prices it at $0 on every surface. A ClinVar MLH1
#: pathogenic heterozygote in this 50-year-old man passes every gate -- a
#: verified PLSD window, an observed age and sex, the Kastrinos protocol
#: running in the window -- so the pooled NMB, interval, ICER and
#: probability are still rendered for the parity checks to test.
POOLED_GENE = "BRCA1"


def build(*, apoe_genotype: str | None = None,
          pooled_gene: str | None = None) -> dict:
    """Run the producers. Returns every intermediate the artifacts read.

    `apoe_genotype` (e.g. `POOLED_APOE`) adds that genotype to the synthetic
    profile; the default is the reference scenario itself.
    """
    import pandas as pd

    import econ.totals.health_economics as he
    from econ.qualification.qualified_surface import collect
    from econ.pathways.reproductive.reproductive_value import value_carrier_findings
    from econ.pathways.testing.test_substitution import substitution_value
    from econ.voi.value_of_information import analyze_value_of_information
    from pgx.interactions import detect_interactions
    from report.payload import build_report_payload
    from risk.carrier import analyze_carriers
    from wellness.core import analyze_wellness
    from wellness.immunogenetics import analyze_immunogenetics
    from wellness.neurochemistry import analyze_neurochemistry

    df = pd.DataFrame(list(GENOTYPES), columns=["rsid", "chromosome",
                                                "position", "genotype"])
    df = df.set_index("rsid", drop=False)
    mods = dict(carrier_result=analyze_carriers(df),
                interactions_result=detect_interactions(df),
                wellness_result=analyze_wellness(df),
                neurochemistry_result=analyze_neurochemistry(df),
                immunogenetics_result=analyze_immunogenetics(df))
    findings = {"pgx_summary": PGX}
    if apoe_genotype:
        findings["apoe_genotype"] = apoe_genotype
    person = {"sex": "male", "age": 50}
    cvr = None
    if pooled_gene:
        from risk.clinical_variants import _classify
        if pooled_gene in ("BRCA1", "BRCA2"):
            person = {"sex": "female", "age": 45}
        cvr = _classify([{"chrom": "17" if pooled_gene == "BRCA1" else "3",
                          "pos": 43000000 if pooled_gene == "BRCA1" else 37000000,
                          "ref": "C", "alt": "T", "gene": pooled_gene, "condition": "",
                          "significance": "Pathogenic", "stars": 2,
                          "vc": "SNV", "is_vus": False,
                          "zygosity": "heterozygous"}], 1000, person["sex"])
    econ = he.analyze_health_economics(findings, df,
                                       hla_result=HLA,
                                       clinical_variants_result=cvr,
                                       person=person, **mods)
    voi = analyze_value_of_information(economics_result=econ,
                                       clinical_variants_result=cvr,
                                       person=person,
                                       input_type="wgs", seed=1)
    personal = he.analyze_personal_economics(
        econ, bloodwork_result=BLOODWORK, hla_result=HLA,
        carrier_result=mods["carrier_result"],
        interactions_result=mods["interactions_result"],
        neurochemistry_result=mods["neurochemistry_result"],
        wellness_result=mods["wellness_result"])
    carriers = mods["carrier_result"].get("carriers") or []
    reproductive = value_carrier_findings(
        sorted({c.get("gene") for c in carriers if c.get("gene")}),
        carrier_rsids=sorted({c.get("rsid") for c in carriers
                              if c.get("rsid")}))
    substitution = substitution_value(input_type="wgs", has_reads=False)
    from econ.pathways.reproductive.reproductive_risk_costs import reproductive_risk_costs
    risk_costs = reproductive_risk_costs(mods["carrier_result"], ancestry="European", sex=str(person.get("sex") or ""))
    payload = build_report_payload(econ, voi, personal, {},
                                   substitution_econ=substitution,
                                   reproductive_econ=reproductive,
                                   reproductive_risk_costs=risk_costs,
                                   metadata={"is_synthetic": True,
                                             "input_label": LABEL})
    qualified = collect(economics_result=econ, voi_result=voi,
                        substitution_econ=substitution,
                        reproductive_econ=reproductive,
                        personal_econ=personal)
    return dict(economics_result=econ, voi_result=voi,
                personal_econ=personal, reproductive_econ=reproductive, reproductive_risk_costs=risk_costs,
                substitution_econ=substitution, payload=payload,
                qualified=qualified, modules=mods)


def artifacts(built: dict) -> dict[str, str]:
    """The three economic artifacts, rendered as the pipeline renders them.

    The canonical block is injected at the report's named slot, exactly as
    the pipeline does after writing the report.
    """
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from pipeline import _build_consolidated_econ_page
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    from report.renderers import (CANONICAL_ECON_SLOT, build_html_report,
                                  render_canonical_economic_summary)

    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        report = build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={},
            exec_summary=None, dna_filepath=f"/synthetic/{LABEL}.vcf.gz",
            no_ai=True, model="none",
            economics_result=built["economics_result"],
            voi_result=built["voi_result"],
            substitution_econ=built["substitution_econ"],
            reproductive_econ=built["reproductive_econ"],
            personal_econ=built["personal_econ"])
    finally:
        set_active_mode(prev)
    from report.economic_opportunity import render_hypothetical_value
    block = render_canonical_economic_summary(built["payload"]) + render_hypothetical_value(built["payload"], standalone=True)
    if CANONICAL_ECON_SLOT in report:
        report = report.replace(CANONICAL_ECON_SLOT, block, 1)
    sheet = render_economic_analysis_html(built["personal_econ"],
                                          file_label=LABEL,
                                          payload=built["payload"])
    return {"report.html": report, "economic_analysis.html": sheet,
            "economics.html": _build_consolidated_econ_page(report, sheet,
                                                            LABEL)}


def main() -> int:
    b = build()
    q = b["qualified"]
    rec = q.reconciliation()
    print(f"canonical results: {len(q.results)} across "
          f"{[s.value for s in q.surfaces_present]}")
    print(f"headline: {rec['headline_value']} "
          f"({len(rec['contributions'])} contributions)")
    for name, html in artifacts(b).items():
        print(f"{name}: {len(html):,} characters")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
