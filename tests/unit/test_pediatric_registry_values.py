# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Registry-built carrier values: the TP53 child row and the validated-slot route."""
from __future__ import annotations

import contextlib
import copy
import io

import pytest

from econ import modeled_total as MT
from econ import pediatric_registry_values as prv
from econ.parameters import params as ep
from risk import pediatric_registry as pr
from unit import test_monetization_pathways_2026_09_26 as T


def _tp53(age):
    return T._mt([("TP53", "Li-Fraumeni_syndrome")], "female", age)


def test_a_child_with_tp53_gets_the_researched_model_not_the_kunst_fallback():
    """Rank 11 now carries a researched model, so it speaks and the Kunst 2022 fallback is retired: both would price the
    same child for the same decision, and Kunst counts life-years as QALYs and charges the test for every birth."""
    mt = _tp53(0)
    ids = [x["decision"] for x in mt["decisions"]]
    assert "carrier_tp53_child_kunst2022" not in ids
    (d,) = [x for x in mt["decisions"] if x["decision"] == "carrier_ped_ped011"]
    assert d["status"] == "EXPECTED / MODELED"
    assert mt["evidence_supported_value"] == 0.0


def test_the_kunst_fallback_returns_when_the_registry_has_no_model_for_tp53():
    doc = prv.load()
    tp = next(c for c in doc["conditions"] if c["original_rank"] == 11)
    tp["calculation"]["status"] = "awaiting_calculation"
    rows = prv.build(lambda **kw: kw, lambda *a, **k: ("cited", a, k), lambda *a, **k: ("assumed", a, k), doc=doc,
                     citations={"pubmed": {}, "web": {}})
    assert "carrier_tp53_child_kunst2022" in [r["key"] for r in rows]


def test_the_model_row_carries_its_assumptions_as_inputs():
    (d,) = [x for x in _tp53(0)["decisions"] if x["decision"] == "carrier_ped_ped011"]
    names = " | ".join(i["name"] for i in d["inputs"])
    assert "surveillance_disutility_year" in names and "stage_shift" in names
    assert "childhood surveillance only" in str(d)
    assert any(i["name"].startswith("payer cost per carrier") for i in d["inputs"])


def test_the_tp53_row_is_valued_at_birth_only_and_an_older_child_is_told_why():
    """2026-10-09: the TP53 row is the childhood-surveillance block, most of whose benefit falls before school age, so the
    newborn value is not shown for an older child, with the reason, and the Kunst fallback does not step in."""
    mt = _tp53(5)
    assert not [x for x in mt["decisions"] if x["decision"] in ("carrier_tp53_child_kunst2022", "carrier_ped_ped011")]
    (e,) = [x for x in mt["excluded"] if x["label"].startswith("TP53")]
    assert "valued for a result at birth" in e["reason"]


def test_an_adult_keeps_the_withheld_disposition_with_its_reason():
    mt = _tp53(40)
    assert not [x for x in mt["decisions"] if x["decision"] in ("carrier_tp53_child_kunst2022", "carrier_ped_ped011")]
    (e,) = [x for x in mt["excluded"] if x["label"].startswith("TP53")]
    assert "Tak 2019" in e["reason"]


def test_genes_come_from_the_registry_without_noise():
    doc = prv.load()
    tp = next(c for c in doc["conditions"] if c["original_rank"] == 11)
    assert prv.genes_of(tp) == frozenset({"TP53"})
    assert all(g.isupper() for c in doc["conditions"] for g in prv.genes_of(c))


def _validated(doc, rank):
    c = next(x for x in doc["conditions"] if x["original_rank"] == rank)
    k = c["calculation"]
    k.update(status="validated", perspective="health system", horizon="lifetime",
             discount_rate=0.03, cost_year=2022, population="US births",
             comparator="usual care", intervention="genomic result", source="synthetic test source",
             printed="synthetic")
    k["outputs"].update(incremental_cost=12_000.0, incremental_qaly=0.5, incremental_life_years=0.6, icer=24_000.0)
    for i in k["inputs"].values():
        i["note"] = "n/a"
    k["outputs"].pop("cost_to_individual", None)          # a synthetic slot charges its whole cost
    return c


def test_a_validated_slot_becomes_a_child_row_with_the_states_of_its_inheritance():
    doc = copy.deepcopy(prv.load())
    _validated(doc, 48)                      # CTX: autosomal recessive
    built = prv.build(MT.CarrierValue, MT._cited, MT._assumed, doc=doc)
    (cv,) = [c for c in built if c.key == "carrier_ped_ped048"]
    assert cv.states == frozenset({"recessive_affected"}) and cv.min_age == 0.0
    assert cv.rows == ((0.0, 0.5, 12_000.0),) and cv.genes == frozenset({"CYP27A1"})
    assert pr.problems(doc) == []


def test_a_validated_x_linked_slot_is_skipped_and_refused_by_the_validator():
    doc = copy.deepcopy(prv.load())
    _validated(doc, 52)                      # XLH: X-linked
    assert not [c for c in prv.build(MT.CarrierValue, MT._cited, MT._assumed, doc=doc)
                if c.key == "carrier_ped_ped052"]
    assert prv.skipped(doc) == [("ped052", "inheritance 'XL' has no state reading")]
    assert any("inheritance AD or AR" in p for p in pr.problems(doc))


# ── RET: a queue entry written for MEN2 is not attached to Hirschsprung disease ──
def _excl(gene, cond, age):
    mt = T._mt([(gene, cond)], "female", age)
    return [e for e in mt["excluded"] if e["label"].startswith(gene)]


def test_ret_for_hirschsprung_does_not_carry_the_men2_reason():
    (e,) = _excl("RET", "Hirschsprung_disease", 5)
    assert "different condition" in e["reason"] and "Hirschsprung" in e["reason"]
    assert "ATA" not in e["reason"]


def _men2_child(chrom, pos, ref, alt, age=0.0):
    from risk.clinical_variants import _classify
    from econ import health_economics as he, value_of_information as voi
    v = {**T._cv("RET", "Multiple_endocrine_neoplasia,_type_2A", 100), "chrom": chrom, "pos": pos, "ref": ref, "alt": alt}
    cvr = _classify([v], 1000, "female")
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person={"sex": "female", "age": age})
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person={"sex": "female", "age": age})
    return r["modeled_total"]


def test_ret_for_men2_is_priced_for_a_child_and_keeps_the_queue_reason_for_an_adult():
    # 2026-10-13: the MEN2 value is gated on the ATA high / highest-risk alleles (econ/pediatric_models.py _research_gates), so the
    # child carries M918T (was: a synthetic RET allele at position 100, which the allowlist now refuses)
    child = _men2_child("10", 43121968, "T", "C")
    assert "carrier_ped_ped102" in {d["decision"] for d in child["decisions"]}
    assert "carrier_ped_ped102" not in {d["decision"] for d in _men2_child("10", 43119548, "G", "A")["decisions"]}   # V804M
    (e,) = _excl("RET", "Multiple_endocrine_neoplasia,_type_2A", 45)
    assert e["reason"].startswith("evidence insufficient after a search")


# ── a gene outside the actionable bucket reaches its registry value ──────────
def test_a_gene_outside_the_actionable_map_reaches_a_validated_slot(monkeypatch):
    doc = copy.deepcopy(prv.load())
    _validated(doc, 70)                      # VHL: autosomal dominant, no model of its own
    extra = prv.build(MT.CarrierValue, MT._cited, MT._assumed, doc=doc)
    monkeypatch.setattr(MT, "CARRIER_VALUES", MT.CARRIER_VALUES + tuple(
        c for c in extra if c.key == "carrier_ped_ped070"))
    child = T._mt([("VHL", "Von_Hippel-Lindau_syndrome")], "female", 5)
    (d,) = [x for x in child["decisions"] if x["decision"] == "carrier_ped_ped070"]
    assert d["nmb"] == pytest.approx(0.5 * float(ep.value("wtp_per_qaly")) - 12_000 * MT.price_factor(2022), abs=1.0)   # 2026 dollars (D-038): was 0.5 x 100,000
    adult = T._mt([("VHL", "Von_Hippel-Lindau_syndrome")], "female", 40)
    assert not [x for x in adult["decisions"] if x["decision"] == "carrier_ped_ped070"]


def test_a_gene_without_a_slot_stays_a_reported_unvalued_finding():
    out = T._mt([("NF2", "Neurofibromatosis,_type_2")], "female", 5)
    assert not out["decisions"] and out["evidence_supported_value"] == 0.0


def test_a_rebuilt_kunst_fallback_still_carries_its_two_disclosed_assumptions(monkeypatch):
    """Ported 2026-10-09 from the Yeh-era test lost when the researched TP53 model retired the fallback: if rank 11 ever loses its
    model, the Kunst row that comes back must still say it counts life-years as QALYs and that its price year is assumed."""
    from econ import modeled_total as MT
    doc = prv.load()
    next(c for c in doc["conditions"] if c["original_rank"] == 11)["calculation"]["status"] = "awaiting_calculation"
    cv = next(c for c in prv.build(MT.CarrierValue, MT._cited, MT._assumed, doc=doc, tiers=(MT.TIER_PUBLISHED, MT.TIER_DERIVED))
              if c.key == "carrier_tp53_child_kunst2022")
    monkeypatch.setattr(MT, "CARRIER_VALUES", tuple(c for c in MT.CARRIER_VALUES if c.key != "carrier_ped_ped011") + (cv,))
    (d,) = [x for x in _tp53(5)["decisions"] if x["decision"] == "carrier_tp53_child_kunst2022"]
    names = " | ".join(i["name"] for i in d["inputs"])
    assert "life-years counted as QALYs" in names
    assert "price year of the source's costs" in names


# ── held models beside their reason (project, 2026-10-31) ──
def test_the_held_values_are_the_evidence_holds_only():
    """Only models held on the evidence, which a short variant can fire. A hold because the screen cannot read the genotype (a repeat
    expansion, imprinting, a deletion, mitochondrial DNA, an X-linked gene) is never shown on an unrelated short variant."""
    keys = {cv.key for cv in MT.HELD_VALUES}
    assert keys == {"carrier_ped_ped008", "carrier_ped_ped023", "carrier_ped_ped050", "carrier_ped_ped068", "carrier_ped_ped081",
                    "carrier_ped_ped086", "carrier_ped_ped092", "carrier_ped_ped095", "carrier_ped_ped066_ptch1", "carrier_ped_ped022_col11a1"}
    assert all("kept as research" in cv.held_reason for cv in MT.HELD_VALUES)
    assert not keys & {cv.key for cv in MT.CARRIER_VALUES} and not any(cv.held_reason for cv in MT.CARRIER_VALUES)


def _mt_rows(rows, age):
    import econ.health_economics as he
    import econ.value_of_information as voi
    from risk.clinical_variants import _classify
    cvr = _classify([{"chrom": "1", "pos": 100 + i, "ref": "C", "alt": "T", "gene": g, "condition": c, "significance": "Pathogenic",
                      "stars": 3, "vc": "SNV", "is_vus": False, "zygosity": z} for i, (g, c, z) in enumerate(rows)], 1000, "female")
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person={"sex": "female", "age": age})
        return voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1,
                                                person={"sex": "female", "age": age})["modeled_total"]


def test_a_held_genotype_is_shown_beside_its_reason_and_changes_nothing_else(monkeypatch):
    rows = [("ALDOB", "Hereditary fructose intolerance", "homozygous"), ("ABCC8", "Hyperinsulinemic hypoglycemia, familial, 1", "homozygous"),
            ("SLC2A1", "GLUT1 deficiency syndrome", "heterozygous"), ("ALDOB", "Hereditary fructose intolerance", "heterozygous")]
    on = _mt_rows(rows, 0)
    monkeypatch.setattr(MT, "HELD_VALUES", ())
    off = _mt_rows(rows, 0)
    held = {h["decision"]: h for h in on.pop("held_values")}
    # the one text that moves: a finding a held model covers says so, not "no economic anchor yet"
    moved = [(a, b) for a, b in zip(on["excluded"], off["excluded"]) if a != b]
    assert moved and all(a["reason"] == MT.EXCL_HELD_MODEL and b["reason"] == MT.EXCL_NO_ANCHOR and {**a, "reason": ""} == {**b, "reason": ""}
                         for a, b in moved)
    on["excluded"] = off["excluded"]
    assert set(held) == {"carrier_ped_ped050", "carrier_ped_ped086"} and "held_values" not in off
    assert held["carrier_ped_ped050"]["value_to_person"] > 0 and "u_diet" in held["carrier_ped_ped050"]["held_reason"]
    assert all(h["summed"] is False and h["valued_at"] == "a result at birth" for h in held.values())
    assert on == off                                         # every total, row, exclusion and headline is as it was

