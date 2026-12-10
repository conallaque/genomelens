# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The additivity guard on the PEDIATRIC REGISTRY's rows (v1.11).

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Every finding below is a hand-made
candidate row for a gene the registry names; no genome is involved.

WHAT THIS PINS. The pediatric registry values a child from the CONSUMER's side
("the consumer, assuming full insurance coverage ... the payer cost is reported
apart and not charged"; "the individual, assuming full insurance coverage of
medical costs ..."), and carries that declaration on the row (`perspective`)
beside the payer's cost (`payer_cost`). The repository's own enum says a figure
from the person's side "must not be added to a healthcare-sector arm" and that a
societal one "CONTAINS" it, so the guard (`econ.additivity`):

  * reads the row's own `perspective` field and normalizes it
    (`econ.economic_attribution.Perspective.PATIENT_OUT_OF_POCKET`);
  * adds pediatric rows to each other whatever their wording, and to rows that
    state no perspective (missing metadata is a disclosure, never a conflict);
  * refuses a total that mixes a pediatric consumer row with a row that
    explicitly declares the health-care sector (payer included) or a societal
    perspective, and keeps each side's own valid subtotal;
  * never reads the payer's cost as a value or a perspective: it is reported
    apart and never an addend.

Numbers are unchanged: a pediatric total is the plain sum of its rows, to the cent.
"""
from __future__ import annotations

import json
import pathlib

import pytest

from econ import additivity as A
from econ import modeled_identity as MI
from econ import modeled_total as MT
from econ.value_of_information import _evidence_haircut

ROOT = pathlib.Path(__file__).resolve().parents[2]
REGISTRY = json.loads((ROOT / "data" / "pediatric_registry" / "registry.json").read_text())
PGX_TABLE = {"CYP2C19": {"p_rx": 0.10, "p_adr": 0.20, "rrr": 0.34,
                         "adr_cost": 30_000, "qaly_gain": 0.35}}
AGE = 0.0     # a registry value is per carrier identified at birth (final audit R2 F1: age_rules.json)


def _pgx(label, gene, drug, phenotype):
    return {"kind": "pgx", "finding": label, "gene": gene, "drug": drug,
            "phenotype": phenotype, "registry_basis": "curated",
            "cea_effect_status": "RANDOMISED_CONCURRENT",
            "cea_parameter_status": "COST_AND_UTILITY_SOURCED",
            "canonical_benefit_id": f"benefit:pgx:{drug}"}


#: drug decisions that price for a child and state no perspective of their own
PGX_ROWS = [_pgx("CYP2C19 *2/*2", "CYP2C19", "clopidogrel", "Poor Metabolizer (PM)"),
            _pgx("DPYD", "DPYD", "fluorouracil", "Intermediate Metabolizer (IM)")]


def _registry_values():
    return [cv for cv in MT.CARRIER_VALUES if cv.key.startswith("carrier_ped_")]


def _candidate(cv, gene):
    """A finding that satisfies THIS row's own gates: its inheritance state, a
    gene it names, and the condition tokens it requires."""
    state = "recessive_affected" if "recessive_affected" in cv.states else "pathogenic"
    tokens = " ".join(cv.require_tokens)
    return {"kind": "coi", "gene": gene, "label": f"{gene} pathogenic {tokens} (ClinVar)".replace("  ", " "),
            "clinical_state": state, "coi_key": "Pathogenic", "economic_pathway_id": "x"}


def _build(candidates=(), fwe=(), sex="female", age=AGE):
    return MT.build(disease_rows=[], fwe_rows=list(fwe), pgx_table=PGX_TABLE,
                    evidence_haircut=_evidence_haircut, wtp=100_000.0, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age, carrier_candidates=list(candidates))


def _priced(cv):
    """(the priced decision row, the whole build) for one registry value, or
    (None, build) when its own gates are not met by any gene it names."""
    out = None
    for sex in ([cv.sex] if cv.sex else ["female", "male"]):
        for gene in sorted(cv.genes):
            out = _build([_candidate(cv, gene)], sex=sex)
            row = next((d for d in out["decisions"] if d["decision"] == cv.key), None)
            if row is not None:
                return row, out
    return None, out


@pytest.fixture(scope="module")
def priced():
    """{key: (row, build)} for every registry value that prices a number."""
    got = {}
    for cv in _registry_values():
        row, out = _priced(cv)
        if row is not None:
            got[cv.key] = (row, out)
    return got


def _two_priced(priced):
    """Two different conditions that price, from the registry's two wordings."""
    by = {}
    for key, (row, _out) in priced.items():
        by.setdefault(row["perspective"].split(",")[0], (key, row))
    assert len(by) >= 2, "anti-vacuity: both registry wordings price"
    return list(by.values())[:2]


# ── what the registry declares, and what reaches a row ──────────────────────

def test_every_perspective_the_registry_declares_is_the_consumers_and_unambiguous():
    """Pinned by CLASS: a new wording that is still the consumer's passes; one
    the guard cannot classify, or that is another perspective, fails here and
    is decided, not inherited."""
    declared = {c["calculation"]["perspective"]
                for c in REGISTRY["conditions"]
                if c["calculation"]["status"] in ("modeled", "modelled_not_wired")
                and c["calculation"].get("perspective")}
    assert len(declared) >= 2, "anti-vacuity: the registry declares its perspectives"
    for text in sorted(declared):
        assert A.perspective_parse(text) == (A.PERSPECTIVE_CONSUMER, False), text
    n = sum(1 for c in REGISTRY["conditions"] if c["calculation"]["status"] == "modeled")
    assert n >= 40, "anti-vacuity: the registry's modeled calculations were read"


def test_every_priced_pediatric_row_carries_its_perspective_and_the_guard_reads_it(priced):
    assert len(priced) >= 40, "anti-vacuity: the registry's rows price"
    for key, (row, out) in priced.items():
        assert row.get("perspective"), key
        claim, contradictions = A.claim_of(row, "decision")
        assert (claim.perspective, claim.perspective_source, contradictions) == (
            A.PERSPECTIVE_CONSUMER, "row", ()), key
        v = out["additivity"]["research"]
        assert v["additive"], (key, v["conflicts"])
        if row["nmb"] == 0.0:
            # a zero adds nothing to a sum, so the guard skips it and it declares nothing. Classic MSUD is a priced zero (decision D-015);
            # Usher is valued at zero for the person while the insurer still pays for the care the report starts, a cost stated beside
            # the row and listed in the payer's view, never summed (decision D-028)
            assert v["disclosed"]["zero_rows_skipped"] >= 1, key
            assert row["payer_cost"] == 0.0 or (key == "carrier_ped_ped057" and row["payer_cost"] > 0), key
            continue
        assert list(v["disclosed"]["perspective_declarations"]) == [A.PERSPECTIVE_CONSUMER], key


def test_no_pediatric_row_is_evidence_supported_so_the_evidence_policy_has_not_met_them(priced):
    """Characterization, not a wish. These rows have no authored (intervention,
    outcome) identity, so a pediatric row in the EVIDENCE tier would refuse that
    total (the evidence tier fails closed on an unverifiable row). Today every
    one is research (EXPECTED / MODELED), where it is disclosed. If a registry
    calculation ever becomes evidence-supported this fails and the identity is
    authored first."""
    for key, (row, _out) in priced.items():
        assert row["status"] in MT.RESEARCH, (key, row["status"])


def test_tp53_declares_no_perspective_and_none_is_inferred(monkeypatch):
    """The Kunst 2022 fallback row's source text says its costs are 'health-care
    and non-health-care resources' (a societal-looking scope), but it states no
    perspective, and the guard does not infer one from prose. The fallback is
    retired while rank 11 carries a researched model (2026-10-09), so it is
    rebuilt here exactly as the registry would build it without that model."""
    from econ import pediatric_registry_values as PRV
    doc = PRV.load()
    next(c for c in doc["conditions"] if c["original_rank"] == 11)["calculation"]["status"] = "awaiting_calculation"
    cv = next(c for c in PRV.build(MT.CarrierValue, MT._cited, MT._assumed, doc=doc, tiers=(MT.TIER_PUBLISHED, MT.TIER_DERIVED))
              if c.key == "carrier_tp53_child_kunst2022")
    assert "non-health-care resources" in " ".join(cv.printed)
    assert cv.perspective == ""
    monkeypatch.setattr(MT, "CARRIER_VALUES", tuple(c for c in MT.CARRIER_VALUES if c.key != "carrier_ped_ped011") + (cv,))
    out = _build([{"kind": "coi", "gene": "TP53", "label": "TP53 pathogenic (ClinVar)",
                   "clinical_state": "pathogenic", "coi_key": "Pathogenic",
                   "economic_pathway_id": "x"}])
    row = next(d for d in out["decisions"] if d["decision"] == cv.key)
    assert "perspective" not in row
    claim, _ = A.claim_of(row, "decision")
    assert (claim.perspective, claim.perspective_source) == (None, None)
    assert out["additivity"]["research"]["additive"]


# ── compatible rows are added, to the cent ──────────────────────────────────

def test_two_pediatric_conditions_in_two_wordings_add_to_the_plain_sum(priced):
    (ka, ra), (kb, rb) = _two_priced(priced)
    ca = next(c for c in _registry_values() if c.key == ka)
    cb = next(c for c in _registry_values() if c.key == kb)
    out = _build([_candidate(ca, sorted(ca.genes)[0]), _candidate(cb, sorted(cb.genes)[0])],
                 sex="female")
    rows = [d for d in out["decisions"] if d["decision"] in (ka, kb)]
    assert len(rows) == 2, "anti-vacuity: both priced in one child"
    assert out["additivity"]["research"]["additive"], out["not_summed"]
    assert out["research_value"] == round(sum(float(r["nmb"]) for r in rows), 2)
    (wordings,) = out["additivity"]["research"]["disclosed"]["perspective_declarations"].values()
    assert len(wordings) == 2, "two wordings, one perspective"
    assert out["not_summed"] == {}


def test_a_pediatric_row_beside_rows_that_state_no_perspective_is_added(priced):
    key, (row, _out) = next(iter(priced.items()))
    cv = next(c for c in _registry_values() if c.key == key)
    out = _build([_candidate(cv, sorted(cv.genes)[0])], fwe=PGX_ROWS)
    silent = [d for d in out["decisions"] if d["decision"] != key and d["nmb"]]
    assert silent, "anti-vacuity: drug decisions price for the child"
    assert out["additivity"]["research"]["additive"], out["not_summed"]
    assert out["research_value"] == round(
        sum(float(d["nmb"]) for d in out["decisions"] if d["status"] in MT.RESEARCH), 2)
    assert out["additivity"]["research"]["disclosed"]["unstated"]["perspective"] >= 1


def test_the_payers_cost_is_beside_the_value_never_an_addend(priced):
    key, (row, out) = next(iter(priced.items()))
    assert row["payer_cost"] > 0 and row["nmb"] != row["payer_cost"]
    assert out["research_value"] == round(float(row["nmb"]), 2)
    assert [p for p in out["payer_view"] if p["decision"] == key]
    assert out["additivity"]["research"]["additive"]


# ── explicitly declared, incompatible perspectives are refused ──────────────

def _declared(monkeypatch, decision, setting):
    monkeypatch.setitem(MI.MODEL_CONTEXT, decision, MI._ctx(
        "p", "i", "c", setting, None, None, "USD", 2016, MI.STAGE_RETURN, "carrier"))


@pytest.mark.parametrize("setting,label", [
    ("US, payer perspective", "payer"),
    ("US, health care sector perspective", "health system"),
    ("Australia, government perspective", "government"),
])
def test_a_pediatric_consumer_row_beside_a_declared_health_system_or_payer_row_is_refused(
        priced, monkeypatch, setting, label):
    key, (row, _out) = next(iter(priced.items()))
    cv = next(c for c in _registry_values() if c.key == key)
    cands = [_candidate(cv, sorted(cv.genes)[0])]
    ok = _build(cands, fwe=PGX_ROWS)
    _declared(monkeypatch, "clopidogrel", setting)       # the drug rows now DECLARE it
    out = _build(cands, fwe=PGX_ROWS)
    # no combined total, in every published place; never 0.0
    for k in ("research_value", "nmb"):
        assert out[k] is None, (label, k)
    assert "Not summed (perspective)" in out["not_summed"]["research_value"]
    assert "consumer (the person's own costs)" in out["not_summed"]["research_value"]
    # the pediatric rows' value is unchanged and individually valid
    mine = next(d for d in out["decisions"] if d["decision"] == key)
    assert mine["nmb"] == next(d for d in ok["decisions"] if d["decision"] == key)["nmb"]
    v = out["additivity"]["research"]
    by = {g["perspective"]: g for g in v["groups"]}
    assert by[A.PERSPECTIVE_CONSUMER]["value"] == round(float(mine["nmb"]), 2)
    assert by[A.PERSPECTIVE_CONSUMER]["rows"] == [mine["label"]]
    assert by[A.PERSPECTIVE_HEALTH_SYSTEM]["value"] > 0
    assert by[None]["rows"], "the drug rows that state no perspective keep their own subtotal"
    assert v["barred_rows"] == []
    # the evidence tier never held a pediatric row: its total is untouched
    assert out["evidence_supported_value"] == ok["evidence_supported_value"]


def test_the_same_pediatric_row_beside_two_wordings_of_the_consumer_is_not_refused(
        priced, monkeypatch):
    """The control for the test above: declare the drug rows as the consumer's
    (the registry's other wording) and the very same rows add again."""
    key, (row, _out) = next(iter(priced.items()))
    cv = next(c for c in _registry_values() if c.key == key)
    cands = [_candidate(cv, sorted(cv.genes)[0])]
    ok = _build(cands, fwe=PGX_ROWS)
    _declared(monkeypatch, "clopidogrel", row["perspective"])
    out = _build(cands, fwe=PGX_ROWS)
    assert out["not_summed"] == {} and out["research_value"] == ok["research_value"]


@pytest.mark.parametrize("other_class,text", [
    (A.PERSPECTIVE_HEALTH_SYSTEM, "US health care sector; reference case 1 true actionable "
                                  "child per 100,000 births, incremental to state newborn screening"),
    (A.PERSPECTIVE_HEALTH_SYSTEM, "US, payer perspective"),
    (A.PERSPECTIVE_SOCIETAL, "US, societal perspective"),
])
def test_real_pediatric_rows_beside_explicit_counterparts_keep_each_sides_subtotal(
        priced, other_class, text):
    """Mixed-perspective scenarios on the producer's own rows (not hand-made
    ones): the registry's rows of both wordings against a row that declares the
    health-care sector, a payer, or a societal perspective."""
    (ka, ra), (kb, rb) = _two_priced(priced)
    synthetic = {"decision": "counterpart", "label": "counterpart", "nmb": 700.0,
                 "cost_price_year": 2019,
                 "identity": {"pathway_id": "t:c", "intervention_id": "iX",
                              "clinical_outcome_id": "oX", "construct": A.CONSTRUCT,
                              "role": "PRIMARY", "window": "", "source": "test"},
                 "model_context": {"setting": text, "source_discount_rate": None,
                                   "stage": None, "source_horizon": None}}
    rows = [dict(ra, identity=None), dict(rb, identity=None), synthetic]
    v = A.assess(rows, unverifiable=A.UNVERIFIABLE_DISCLOSE)
    assert not v["additive"] and [c["kind"] for c in v["conflicts"]] == ["perspective"]
    by = {g["perspective"]: g for g in v["groups"]}
    assert set(by) == {A.PERSPECTIVE_CONSUMER, other_class}
    assert by[A.PERSPECTIVE_CONSUMER]["value"] == round(float(ra["nmb"]) + float(rb["nmb"]), 2)
    assert by[other_class]["value"] == 700.0
    assert A.total(rows, v) is None


def test_a_pediatric_row_beside_the_pooled_engine_is_refused_by_the_engines_declaration(priced):
    """The engine's own pooled rows are the health-care sector's (declared once,
    `engine.REFERENCE_PERSPECTIVE`); a child total holding one beside a pediatric
    consumer row is not a sum."""
    key, (row, _out) = next(iter(priced.items()))
    engine_row = {"condition": "Pooled disease", "label": "pooled disease", "nmb": 55.5}
    v = A.assess([dict(row, identity=None), engine_row], engine_rate=0.03,
                 unverifiable=A.UNVERIFIABLE_DISCLOSE)
    assert not v["additive"] and [c["kind"] for c in v["conflicts"]] == ["perspective"]
    assert {g["perspective"]: g["value"] for g in v["groups"]} == {
        A.PERSPECTIVE_CONSUMER: round(float(row["nmb"]), 2),
        A.PERSPECTIVE_HEALTH_SYSTEM: 55.5}
