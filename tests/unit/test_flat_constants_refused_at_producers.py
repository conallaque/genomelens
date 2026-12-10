# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P4/P5: flat per-carrier constants are refused where they are produced.

A cohort projection reached $534.4M and 14,440 QALYs across 100,000 members
from seven flat constants: four expanded polygenic panels, the obesity PRS
and both MTHFR genotypes. That profile was keyed on table keys. From a
production genome the same rows reach at most $222.5M, because the expanded
panels arrive keyed by slug and the two MTHFR titles are mutually exclusive.
None of those rows survives its evidence chain, and the repository already
says so: `value_of_information.NOT_VALUED` declines both polygenic
categories, the MTHFR row cites the ACMG guideline that recommends against
the test, and the MR module calls itself educational only.

These tests pin the refusal at the producers, so every consumer that reads
`economic_refusal` declines the rows: the cohort, the canonical ledger, the
personal sheet and VOI. Each guard has a plant: the same input with the
guard removed, asserted to price materially, so no guard passes vacuously.

Synthetic inputs only.
"""
from __future__ import annotations

import pandas as pd
import pytest

import econ.health_economics as he
from econ.pathway import economic_refusal
from econ.qualified_surface import collect
from econ.value_of_information import NOT_VALUED

N = 100_000
MTHFR_TITLES = ("MTHFR C677T Homozygous (T/T)", "MTHFR A1298C Homozygous (C/C)")


def _df(rows):
    df = pd.DataFrame(rows, columns=["rsid", "chromosome", "position",
                                     "genotype"])
    return df.set_index("rsid", drop=False)


def _cohort(econ) -> tuple[float, float]:
    """Cohort dollars averted and QALYs, 100,000 members."""
    p = he.scale_to_payer(econ, N)
    return (p.get("total_cost_averted") or 0, p.get("total_qalys") or 0.0)


def _declined(econ) -> set[str]:
    p = he.scale_to_payer(econ, N)
    return {e["finding"] for e in
            (p.get("correction") or {}).get("excluded_not_valued") or []}


def _unguarded_value(econ) -> float:
    """What the rows would publish without their refusal: the largest
    curated value on a row no refusal covers. The cohort cannot show it any
    more -- it projects qualified rows only -- so the anti-vacuity plants
    read the row, which is where a flat constant would reappear."""
    return max((float(f.get("outcome_value") or 0.0)
                for f in econ["findings_with_economics"]
                if not economic_refusal(f)), default=0.0)


def _offsets(econ, needle: str) -> list:
    """Every canonical offset or NPV published for rows naming `needle`."""
    d = collect(economics_result=econ).as_dict()
    return [r["value"] for r in d["results"]
            if r["quantity"] in ("EXPECTED_COST_OFFSET",
                                 "NPV_BENEFIT_MINUS_SPEND")
            and needle.lower() in (r.get("source_finding") or "").lower()]


# ── A. polygenic rows: the VOI policy, at the producer ─────────────────────

PRS_ALL = {k: {"tier": "High", "percentile": 99.0} for k in he.PRS_ECONOMICS}
#: Keyed by LABEL, the shape the table expects. The producer keys by slug and
#: so reaches none of these rows today; this is the one-line re-key that would.
PGS_BY_LABEL = {"panels": {k: {"result": {"tier": "High", "percentile": 99.0}}
                           for k in he.EXPANDED_PGS_ECONOMICS}}


def _polygenic():
    return he.analyze_health_economics({"prs_summary": PRS_ALL}, None,
                                       expanded_pgs_result=PGS_BY_LABEL)


def test_every_polygenic_row_carries_the_voi_policy_text() -> None:
    rows = _polygenic()["findings_with_economics"]
    cats = [f["category"] for f in rows]
    assert cats.count("Polygenic Risk") == len(he.PRS_ECONOMICS)
    assert cats.count("Expanded Polygenic Score") == len(
        he.EXPANDED_PGS_ECONOMICS)
    for f in rows:
        assert f["not_valued_reason"] == NOT_VALUED[f["category"]]
        assert economic_refusal(f) == NOT_VALUED[f["category"]]
        assert f["outcome_value"] is None and f["qaly_gain"] is None   # withheld, not zero
        # Refused, not erased: the curated figure is kept beside it.
        assert f["curated_outcome_value"] > 0


def test_polygenic_rows_carry_their_source() -> None:
    srcs = {e["src"] for t in (he.PRS_ECONOMICS, he.EXPANDED_PGS_ECONOMICS)
            for e in t.values()}
    for f in _polygenic()["findings_with_economics"]:
        assert f["src"] in srcs


def test_no_polygenic_value_reaches_the_cohort_or_the_ledger() -> None:
    econ = _polygenic()
    assert _cohort(econ) == (0, 0.0)
    assert len(_declined(econ)) == (len(he.PRS_ECONOMICS)
                                    + len(he.EXPANDED_PGS_ECONOMICS))
    assert _offsets(econ, "polygenic risk")
    assert all(v is None for v in _offsets(econ, "polygenic risk"))


def test_plant_polygenic_guard_is_not_vacuous(monkeypatch) -> None:
    """Without the refusal the same input prices $680.9M and 18,995 QALYs."""
    monkeypatch.setattr(he, "_voi_not_valued", lambda category: "")
    assert _unguarded_value(_polygenic()) >= 10_000


def test_the_producer_shaped_expanded_result_prices_nothing() -> None:
    """`analyze_expanded_pgs` keys panels by slug. Whatever that shape yields
    today (nothing) or after a re-key to labels (refused rows), it books
    nothing."""
    from risk.pgs_catalog import CONDITIONS
    by_slug = {"available": True, "panels": {
        slug: {**info, "result": {"status": "computed", "tier": "High",
                                  "percentile": 99.0}}
        for slug, info in CONDITIONS.items()}}
    econ = he.analyze_health_economics({}, None, expanded_pgs_result=by_slug)
    assert all(economic_refusal(f) for f in econ["findings_with_economics"])
    assert _cohort(econ) == (0, 0.0)
    by_label = {"available": True, "panels": {
        p["label"]: p for p in by_slug["panels"].values()}}
    econ = he.analyze_health_economics({}, None, expanded_pgs_result=by_label)
    assert econ["findings_with_economics"], "the re-keyed shape must reach it"
    assert _cohort(econ) == (0, 0.0)


# ── B/D. interaction rows: src passes through; MTHFR is not bookable ───────

MTHFR_GENOMES = {
    # PLUS-STRAND genotypes (MTHFR is on the minus strand): 677TT is AA at
    # rs1801133 (REF G), 1298CC is GG at rs1801131 (REF T).
    "677TT": [("rs1801133", "1", 11856378, "AA"),
              ("rs1801131", "1", 11854476, "TT")],
    "1298CC": [("rs1801133", "1", 11856378, "GG"),
               ("rs1801131", "1", 11854476, "GG")],
}


def _mthfr(tag):
    """The real interactions producer on a synthetic genotype."""
    from pgx.interactions import detect_interactions
    df = _df(MTHFR_GENOMES[tag])
    ir = detect_interactions(df)
    econ = he.analyze_health_economics({}, df, interactions_result=ir)
    return econ, he.analyze_personal_economics(econ, interactions_result=ir)


def mthfr_unsupported_booked_value(econ, personal) -> dict:
    """MTHFR_UNSUPPORTED_BOOKED_VALUE, one component per construct.

    The components are not addable -- dollars, QALYs, a count of published
    canonical figures and a count of priced sheet items -- so each is
    reported and asserted on its own."""
    items, _ = he._corrected_cohort_items(econ)
    mine = [i for i in items if "MTHFR" in i["finding"]]
    return {
        "cohort_usd": sum(N * i["prevalence"] * i["avoided"] for i in mine),
        "cohort_qalys": sum(N * i["prevalence"] * i["qaly"] for i in mine),
        "canonical_figures": sum(1 for v in _offsets(econ, "MTHFR")
                                 if v is not None),
        "priced_sheet_items": sum(1 for i in personal["items"]
                                  if "MTHFR" in i["finding"]),
    }


@pytest.mark.parametrize("tag", sorted(MTHFR_GENOMES))
def test_mthfr_unsupported_booked_value_is_zero(tag) -> None:
    econ, pe = _mthfr(tag)
    rows = [f for f in econ["findings_with_economics"] if "MTHFR" in f["finding"]]
    assert len(rows) == 1, "the real producer must still emit the finding"
    gate = mthfr_unsupported_booked_value(econ, pe)
    assert all(v == 0 for v in gate.values()), gate
    # Refused by the POLICY, not only by the source marker: the reason the
    # reader sees names the guideline.
    assert "23288205" in economic_refusal(rows[0])
    (entry,) = [n for n in pe["not_monetized"] if "MTHFR" in n["finding"]]
    assert entry["withheld_by_policy"] is True
    assert "23288205" in entry["reason"]


@pytest.mark.parametrize("title", MTHFR_TITLES)
def test_the_mthfr_citation_declares_its_own_mismatch(title) -> None:
    assert he._src_declares_genre_mismatch(
        {"src": he.INTERACTION_ECONOMICS[title]["src"]})


def test_voi_marks_mthfr_inert() -> None:
    from econ.value_of_information import _collect
    econ, _ = _mthfr("677TT")
    rows = [c for c in _collect(econ, None, None) if "MTHFR" in c["label"]]
    assert rows and all(c["econ_inert"] for c in rows)


def test_plant_mthfr_guard_is_not_vacuous(monkeypatch) -> None:
    """With neither declaration the real 677TT genome books $67.3M."""
    for title in MTHFR_TITLES:
        e = dict(he.INTERACTION_ECONOMICS[title])
        e.pop("not_valued_reason")
        e["src"] = "planted attribution that declares nothing"
        monkeypatch.setitem(he.INTERACTION_ECONOMICS, title, e)
    econ, pe = _mthfr("677TT")
    gate = mthfr_unsupported_booked_value(econ, pe)
    assert gate["cohort_usd"] > 60_000_000
    assert gate["cohort_qalys"] > 2_000 and gate["canonical_figures"] == 2


def test_every_interaction_row_carries_its_source() -> None:
    econ = he.analyze_health_economics({}, None, interactions_result={
        "findings": [{"title": t, "severity": "high"}
                     for t in he.INTERACTION_ECONOMICS]})
    rows = econ["findings_with_economics"]
    assert len(rows) == len(he.INTERACTION_ECONOMICS)
    for f in rows:
        (entry,) = [e for e in he.INTERACTION_ECONOMICS.values()
                    if e["finding"] == f["finding"]]
        assert f["src"] == entry["src"]


# ── C. Mendelian randomization: exact names, provenance, refusal ───────────

IRON = "Cardiovascular Mortality (in iron-overload range)"


def test_the_iron_overload_outcome_no_longer_matches_alzheimers() -> None:
    # PLANT: the retired two-way substring rule really did land on AD.
    old = next((k for k in he.MR_OUTCOME_COSTS
                if k.lower() in IRON.lower() or IRON.lower() in k.lower()),
               None)
    assert old == "AD"
    assert he._mr_outcome_costs(IRON) is None


def test_every_producer_outcome_maps_only_by_declared_name() -> None:
    from risk.mendelian_randomization import MR_LIBRARY
    for e in MR_LIBRARY:
        key = he._MR_OUTCOME_KEY.get(e["outcome"])
        oc = he._mr_outcome_costs(e["outcome"])
        assert (oc is None) == (key is None), e["outcome"]
        if key:
            assert oc is he.MR_OUTCOME_COSTS[key]


def _mr_live():
    """The real MR producer on a synthetic C282Y homozygote, as emitted. The
    extractor compared with "computed" until 2026-11-13; it now reads the
    producer's own "ok", so the path is live."""
    from risk.mendelian_randomization import analyze_mr
    df = _df([("rs1800562", "6", 26092913, "AA"),
              ("rs1799945", "6", 26090951, "CC"),
              ("rs727428", "17", 7633209, "GG"),
              ("rs1799941", "17", 7629981, "GG"),
              ("rs6259", "17", 7633209, "GG")])
    mr = analyze_mr(df, sex="male")
    return he.analyze_health_economics({}, df, mr_result=mr), mr


def test_the_mr_path_admits_the_producers_rows_and_books_nothing() -> None:
    econ, mr = _mr_live()
    assert he._mr_findings(mr), "the producer's own status must reach the extractor"
    rows = econ["findings_with_economics"]
    assert rows, "the fixed path must emit rows for this test to mean anything"
    for f in rows:
        assert economic_refusal(f) == he._MR_NOT_VALUED
        assert f["src"] in {v["src"] for v in he.MR_OUTCOME_COSTS.values()}
        assert "iron" not in f["finding"].lower()
    assert _cohort(econ) == (0, 0.0)


def test_plant_mr_guard_is_not_vacuous(monkeypatch) -> None:
    """With the refusal planted off the live MR row books a material value. It was over $1,000 on the old projection (relative risks 4 to 19 times too large, E-113) and is $2,550 on the exposure's own shift and the source's printed SHBG value (E-114)."""
    monkeypatch.setattr(he, "_MR_NOT_VALUED", "")
    assert _unguarded_value(_mr_live()[0]) > 500


# ── P5. HbS and IL28B: unreachable, and refused by their sources ───────────

def _immuno(gene):
    return he.analyze_health_economics({}, None, immunogenetics_result={
        "available": True, "findings": [
            {"gene": gene, "impact": "protective", "confidence": "high",
             "genotype": "AT"}]})


@pytest.mark.parametrize("gene", ["HbS", "IL28B"])
def test_an_alias_to_the_table_key_books_nothing(gene) -> None:
    assert he._src_declares_genre_mismatch(
        {"src": he.IMMUNOGENETICS_ECONOMICS[gene]["src"]})
    econ = _immuno(gene)
    (row,) = econ["findings_with_economics"]
    assert row["registry_basis"] == "source-genre-mismatch"
    assert economic_refusal(row)
    assert _cohort(econ) == (0, 0.0)


def test_the_real_immunogenetics_producer_books_nothing_for_either() -> None:
    from wellness.immunogenetics import analyze_immunogenetics
    df = _df([("rs12979860", "19", 39248147, "CC"),
              ("rs334", "11", 5227002, "AT")])
    ig = analyze_immunogenetics(df)
    assert {"HBB", "IL28B (IFNL4)"} <= {f["gene"] for f in ig["findings"]}
    econ = he.analyze_health_economics({}, df, immunogenetics_result=ig)
    assert all(economic_refusal(f) for f in econ["findings_with_economics"]
               if f["category"] == "Immunogenetics")
    assert _cohort(econ) == (0, 0.0)


def test_plant_hbs_guard_is_not_vacuous(monkeypatch) -> None:
    e = dict(he.IMMUNOGENETICS_ECONOMICS["HbS"])
    e["src"] = "Tsaras et al. (2009) Am J Med — sickle trait complications"
    monkeypatch.setitem(he.IMMUNOGENETICS_ECONOMICS, "HbS", e)
    assert _unguarded_value(_immuno("HbS")) >= 15_000


# ── dedup: a producer-refused route never withholds a priced duplicate ─────

def test_a_refused_route_does_not_withhold_a_priced_duplicate() -> None:
    uro = {"available": True, "findings": [
        {"gene": "HOXB13", "category": "BPH/Prostate", "impact": "elevated",
         "trait": "prostate risk", "result": "risk allele",
         "confidence": "high"}]}
    econ = he.analyze_health_economics(
        {"prs_summary": {"Prostate Cancer": {"tier": "High",
                                             "percentile": 95}}},
        pd.DataFrame(columns=["rsid", "genotype"]), urologic_result=uro)
    (row,) = econ["findings_with_economics"]
    assert row["category"] == "Urologic/GU"
    assert not economic_refusal(row) and row["qaly_gain"] > 0
    assert [d["category"] for d in row["duplicate_routes_collapsed"]] == [
        "Polygenic Risk"]


# ── the gate ───────────────────────────────────────────────────────────────

P4P5_CATEGORIES = ("Polygenic Risk", "Expanded Polygenic Score",
                   "Mendelian Randomization")
P4P5_NAMES = ("MTHFR", "HbS", "IL28B")


def flat_constant_unqualified_cohort_value(econ) -> dict:
    """FLAT_CONSTANT_UNQUALIFIED_COHORT_VALUE, scoped to the P4/P5 rows:
    cohort dollars and, separately, cohort QALYs from rows valued on their
    curated figure rather than a registry anchor and not bookable."""
    rows = {f["finding"]: f for f in econ["findings_with_economics"]}
    items, _ = he._corrected_cohort_items(econ)
    flat = [i for i in items
            if not i.get("registry_anchored")
            and not rows.get(i["finding"], {}).get("result_bookable")
            and (i["category"] in P4P5_CATEGORIES
                 or any(n in i["finding"] for n in P4P5_NAMES))]
    return {"cohort_usd": sum(N * i["prevalence"] * i["avoided"] for i in flat),
            "cohort_qalys": sum(N * i["prevalence"] * i["qaly"] for i in flat)}


def test_flat_constant_unqualified_cohort_value_is_zero() -> None:
    """Over the harness profile that triggers every table key, reachable or
    not -- the upper bound."""
    from tools.econ_large_values import broad_profile
    p = broad_profile()
    econ = he.analyze_health_economics(p.pop("findings"), None, **p)
    gate = flat_constant_unqualified_cohort_value(econ)
    assert gate == {"cohort_usd": 0, "cohort_qalys": 0}, gate


def test_plant_the_gate_measures_what_it_claims(monkeypatch) -> None:
    """An unrefused flat MTHFR-named row moves the gate by its cohort value."""
    monkeypatch.setitem(he.INTERACTION_ECONOMICS, "MTHFR PLANTED (T/T)", {
        "finding": "MTHFR planted — flat constant", "clinical_benefit": "x",
        "cost": 300, "outcome_value": 20_000, "prevalence": 0.10,
        "qaly_gain": 0.40, "src": "planted attribution"})
    econ = he.analyze_health_economics({}, None, interactions_result={
        "findings": [{"title": "MTHFR PLANTED (T/T)", "severity": "high"}]})
    assert flat_constant_unqualified_cohort_value(econ)["cohort_usd"] > 60_000_000
