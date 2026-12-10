# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A25 (2026-11-25; E-061, the coordinator's ruling, items i and iii): the in-band CAD statin row says what the outcome ledger found about the engine's instrument, and shows a
labeled scenario beside its base value.

THE FACT. The row's value was measured on the top fifth of a genome-wide score (odds 1.9). On 2,504 public genomes, the engine's own published effects imply that the fifth its panel
flags carries LESS than that in four of five ancestry groups (ledger entry `cad14_implied_top_fifth_odds_locus_once`, A24). The row's caveat used to say only that "nothing shows" the
transfer holds. It now prints the measured odds, and a scenario multiplies the base value by (odds - 1) / (1.9 - 1) for the person's group: beside the base, never in a total, never an
uplift, and the row stays research.

THE ENTRY IS READ FOR THE PANEL THE ENGINE HAS: one figure when the panel counts the 9p21 locus three times, another when it counts it once, and nothing at all when the panel is
neither (a number measured on another panel is not a measurement of this one). The panels below are built from the entry's own frozen copy of the 14 published effects, so these tests
hold whichever of the two the engine has, and a revert of the panel change leaves them passing. Synthetic rows and the ledger only.
"""
from __future__ import annotations

import pytest

import risk.prs as prs
from econ.audit import outcome_targets as ot
from econ.parameters import instrument_check as ic
from econ.totals import modeled_total as MT

ENTRY = next(e for e in ot.load() if e["id"] == ic.ENTRY)
ARGS = ENTRY["quantity"]["args"]
FULL = [dict(v) for v in ARGS["variants"]]                                    # the 14 published effects the entry was computed on
DROPPED = set(ARGS["locus_snps"]) - {ARGS["locus_kept"]}                      # the 9p21 variants counted once leaves out
ONCE = [v for v in FULL if v["rsid"] not in DROPPED]
TARGET = float(ENTRY["target"]["value"])
LABS = {"ldl": 120.0, "hdl": 50.0, "total_cholesterol": 200.0, "systolic_bp": 125.0, "hba1c": 5.4, "fasting_glucose": 90.0,
        "smoker": False, "bp_treated": False, "race": "white"}


@pytest.fixture
def engine(monkeypatch):
    """Give the engine a CAD panel made of the given variants (the entry's own copy of the published effects)."""
    def put(variants):
        panel = dict(prs.PRS_PANELS[ic.PANEL])
        panel["variants"] = [dict(v, af=0.3, gene="x") for v in variants]
        monkeypatch.setitem(prs.PRS_PANELS, ic.PANEL, panel)
    return put


def _rsids():
    """The rsIDs of the CAD panel the engine has now: what `modeled_total` hands to the module, which is engine-side and imports nothing from the product (A33, A13)."""
    return frozenset(v["rsid"] for v in prs.PRS_PANELS[ic.PANEL]["variants"])


def _odds(field):
    return {g: o[field] for g, o in ENTRY["observed"].items()}


def _row(basis=None, age=55):
    row = {"kind": "prs", "condition": "Coronary Artery Disease", "finding": "CAD PRS high", "prs_percentile": 91.0}
    if basis:
        row["prs_percentile_basis"] = basis
    dec, exc, cond = [], [], []
    MT._prs_decisions([row], dec, exc, cond, labs=LABS, age=age, sex="male", current=(), wtp=118891.36)
    (d,) = dec
    return d


# ── which figure describes the engine ────────────────────────────────────────────────────────────────────────────────────────

def test_the_figure_read_is_the_one_for_the_panel_the_engine_has(engine):
    engine(FULL)
    odds, target, how = ic.measured(_rsids())
    assert how == "three" and target == TARGET and odds == pytest.approx(_odds(ic.FIELD_COUNTED_THREE_TIMES))
    engine(ONCE)
    odds, target, how = ic.measured(_rsids())
    assert how == "once" and odds == pytest.approx(_odds(ic.FIELD_COUNTED_ONCE))
    assert len(ONCE) == len(FULL) - 2 and ic.panel_size(_rsids()) == len(ONCE)


@pytest.mark.parametrize("variants", [
    pytest.param([v for v in FULL if v["rsid"] != "rs2383206"], id="only one of the two redundant 9p21 variants dropped"),
    pytest.param(ONCE[:-1], id="a variant missing beyond the 9p21 two"),
    pytest.param([*FULL, {"rsid": "rs0000001", "effect_allele": "A", "log_or": 0.05}], id="a variant added"),
])
def test_a_panel_the_entry_was_not_measured_on_gets_no_number(engine, variants):
    engine(variants)
    assert ic.measured(_rsids()) is None and ic.caveat(_rsids()) is None and ic.scenario(None, _rsids()) is None


def test_a_ledger_without_the_entry_gets_no_number(monkeypatch, engine):
    engine(ONCE)
    monkeypatch.setattr(ic, "_entry", lambda entry_id: None)
    assert ic.measured(_rsids()) is None and ic.caveat(_rsids()) is None and ic.scenario(None, _rsids()) is None


# ── the caveat ───────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("variants,field,phrase", [
    (FULL, ic.FIELD_COUNTED_THREE_TIMES, "although this panel counts it three times"),
    (ONCE, ic.FIELD_COUNTED_ONCE, "as the panel counts it"),
])
def test_the_caveat_prints_the_ledgers_figures_for_every_group_and_names_the_entry(engine, variants, field, phrase):
    engine(variants)
    text = ic.caveat(_rsids())
    odds = _odds(field)
    for g in ("EUR", "AFR", "EAS", "SAS", "AMR"):
        assert f"{odds[g]:.2f}" in text, g
    below = sum(1 for v in odds.values() if v < TARGET)
    assert f"below it in {below} of 5 groups" in text and f"against {TARGET:g}" in text
    assert phrase in text and ic.ENTRY in text and "no outcome is observed" in text and "favorable case" in text


def test_the_ruling_figures_hold_in_both_states(engine):
    """The coordinator's ruling: about 1.6 in Europeans and below 1.9 in four of five groups, as the panel stood; the panel that counts 9p21 once carries 1.7 in Europeans (1.8 until E-109 corrected the sign of MORF4L1's effect), below 1.9 in the same four."""
    engine(FULL)
    odds, _, _ = ic.measured(_rsids())
    assert round(odds["EUR"], 1) == 1.6 and sorted(g for g, v in odds.items() if v < TARGET) == ["AFR", "EAS", "EUR", "SAS"]
    engine(ONCE)
    odds, _, _ = ic.measured(_rsids())
    assert round(odds["EUR"], 1) == 1.7 and sorted(g for g, v in odds.items() if v < TARGET) == ["AFR", "EAS", "EUR", "SAS"]


def test_the_rows_first_assumption_carries_the_caveat_and_not_the_old_words(engine):
    engine(ONCE)
    first = MT._cad_transfer_assumptions({})[0]
    text = f"{first.name} {first.ref}"
    assert first.name.startswith("instrument transfer") and f"{len(ONCE)}-SNP score" in first.name
    assert "cannot be measured on public data" in text and ic.caveat(_rsids()) in text
    assert "nothing shows its top fifth carries that odds" not in text and "three at 9p21" not in text


def test_with_no_measurement_the_assumption_says_so_and_prints_no_number(engine):
    engine(ONCE[:-1])
    first = MT._cad_transfer_assumptions({})[0]
    assert "No measurement of it is recorded in the outcome ledger" in first.ref and "odds of " not in first.ref.split("public data.")[1]


# ── the percentile curve's fill, quoted beside it ───────────────────────────────────────────────────────────────────────────

#: (A30, after E-103) only the entry that FOLLOWS the engine is quoted. The one recorded on the 14-variant panel is a record of the normal curve the engine read before E-103, so a
#: panel that counts 9p21 three times is quoted no share (test_percentile_follows_the_engine_a30.py pins that).
@pytest.mark.parametrize("variants,entry_id", [(ONCE, "cad_prs_percentile_at_or_above_80_locus_once")])
def test_the_percentile_reference_quotes_the_shares_recorded_for_the_panel_the_engine_has(engine, variants, entry_id):
    engine(variants)
    obs = next(e for e in ot.load() if e["id"] == entry_id)["observed"]
    text = ic.percentile_fill(_rsids())
    assert f"{obs['EUR']['share']:.1%} of European-ancestry genomes" in text and f"{obs['AFR']['share']:.1%} of African-ancestry genomes" in text and entry_id in text
    ref = next(i.ref for i in MT._cad_transfer_assumptions({}) if i.name.startswith("percentile reference"))
    assert text in ref and "1.3 times over" not in ref


def test_the_percentile_reference_prints_no_share_for_a_panel_nothing_was_recorded_on(engine):
    engine(ONCE[:-1])
    assert ic.percentile_fill(_rsids()) is None
    ref = next(i.ref for i in MT._cad_transfer_assumptions({}) if i.name.startswith("percentile reference"))
    assert "not recorded in the outcome ledger for this panel" in ref and "%" not in ref


# ── the scenario ─────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("group", ["EUR", "AFR", "EAS", "SAS", "AMR"])
@pytest.mark.parametrize("variants,field", [(FULL, ic.FIELD_COUNTED_THREE_TIMES), (ONCE, ic.FIELD_COUNTED_ONCE)])
def test_the_factor_is_the_shortfall_in_the_persons_group_and_never_above_one(engine, variants, field, group):
    engine(variants)
    o = _odds(field)[group]
    sc = ic.scenario(f"within-ancestry: {group} among 503 1000 Genomes phase 3 samples", _rsids())
    if o >= TARGET:
        assert sc is None                                            # nothing to show beside the base: the instrument is not weaker there
    else:
        assert sc["factor"] == pytest.approx((o - 1.0) / (TARGET - 1.0)) and 0 < sc["factor"] < 1 and sc["group"] == group


def test_no_ancestry_call_reads_the_european_reference_and_says_so(engine):
    engine(ONCE)
    sc = ic.scenario("European-centered normal curve", _rsids())
    assert sc["group"] == "EUR" and "no ancestry call: the European group" in sc["assumption"]
    assert sc["factor"] == pytest.approx((_odds(ic.FIELD_COUNTED_ONCE)["EUR"] - 1) / (TARGET - 1))
    assert ic.scenario(None, _rsids())["factor"] == sc["factor"]
    assert ic.group_of("within-ancestry: AFR among 661 1000 Genomes phase 3 samples") == "AFR" and ic.group_of("European-centered curve") is None


def test_a_measurement_above_the_target_never_makes_an_uplift(monkeypatch):
    monkeypatch.setattr(ic, "measured", lambda engine_rsids: ({"EUR": 3.0, "AFR": 1.0}, TARGET, "once"))
    assert ic.scenario(None, _rsids()) is None                                 # 3.0 would scale up: refused
    assert ic.scenario("within-ancestry: AFR among 661 1000 Genomes phase 3 samples", _rsids()) is not None and ic.scenario("within-ancestry: AFR among 661 x", _rsids())["factor"] == 0.0


# ── the row ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_row_keeps_its_base_value_and_tier_and_carries_the_scenario_beside_it(engine):
    engine(ONCE)
    d = _row()
    base = round(MT.CAD_IN_BAND.dqaly * 118891.36 - MT.restated_dcost(MT.CAD_IN_BAND), 2)         # the source's saving restated once (E-102)
    assert d["nmb"] == base and d["value_if_exposed"] == base                              # the base, unchanged by the scenario
    assert d["if_exposed_status"] not in MT.EVIDENCE_SUPPORTED and d["basis"] == MT.BASIS_DEFAULT       # still research
    f = (_odds(ic.FIELD_COUNTED_ONCE)["EUR"] - 1) / (TARGET - 1)
    assert d["scenario_value"] == pytest.approx(round(base * f, 2), abs=0.02) and d["scenario_value"] < d["nmb"]      # a cent: the factor is applied before the one rounding
    assert "multiplied by" in d["scenario_assumption"] and "base case stands beside it" in d["scenario_assumption"]
    assert "never an uplift" in d["scenario_not_defensible"]


def test_a_group_with_no_shortfall_gets_no_scenario(engine):
    engine(ONCE)
    d = _row("within-ancestry: AMR among 347 1000 Genomes phase 3 samples")
    assert d["nmb"] == round(MT.CAD_IN_BAND.dqaly * 118891.36 - MT.restated_dcost(MT.CAD_IN_BAND), 2) and "scenario_value" not in d


def test_the_scenario_sits_in_the_selection_record_outside_every_total(engine, monkeypatch):
    """Beside the base in the decision's selection record, `in_total` false; the totals are what they are with no scenario at all."""
    rows = [{"kind": "prs", "condition": "Coronary Artery Disease", "finding": "CAD PRS high", "prs_percentile": 91.0, "econ_inert": False, "category": "polygenic"}]

    def build():
        return MT.build(disease_rows=[], fwe_rows=rows, pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=118891.36, test_cost=599.0, alt_wtp=None, sex="male", age=55, labs=LABS)
    engine(ONCE)
    with_scenario = build()
    rec = next(r for r in with_scenario["selection"] if any(c["decision"] == "prs_cad_statin" for c in r["considered"]))
    scen = [c for c in rec["considered"] if c["role"] == MT.ROLE_SCENARIO]
    base = [c for c in rec["considered"] if c["role"] == MT.ROLE_SELECTED]
    assert len(scen) == 1 and len(base) == 1 and scen[0]["in_total"] is False and base[0]["in_total"] is True and scen[0]["value"] < base[0]["nmb"]
    monkeypatch.setattr(ic, "scenario", lambda basis, engine_rsids: None)
    without = build()
    for k in ("value_net_of_test", "evidence_supported_value", "research_value"):
        assert with_scenario[k] == without[k], k
    assert not [c for r in without["selection"] for c in r["considered"] if c["role"] == MT.ROLE_SCENARIO and c["decision"] == "prs_cad_statin"]


# ── A33 (2026-11-26): the engine's panel is handed in, never imported ───────────────────────────────────────────────────────────────

def test_the_module_describes_the_panel_it_is_handed_and_never_reads_the_engines(monkeypatch):
    """`instrument_check` is engine-side and imports nothing from the product (A13): the rsIDs it is given decide which panel it describes, even when the engine has another."""
    monkeypatch.setitem(prs.PRS_PANELS, ic.PANEL, dict(prs.PRS_PANELS[ic.PANEL], variants=[]))          # an engine with no CAD panel at all
    full, once = frozenset(v["rsid"] for v in FULL), frozenset(v["rsid"] for v in ONCE)
    assert ic.measured(full)[2] == "three" and ic.measured(once)[2] == "once" and ic.measured(frozenset()) is None
    assert ic.panel_size(once) == len(ONCE) and ic.panel_size(list(once) + list(once)) == len(ONCE)        # a repeated rsID is not a second variant
    assert ic.caveat(once) and ic.scenario(None, once) and ic.caveat(frozenset({"rsNot"})) is None


def test_the_product_side_caller_hands_in_the_panel_the_engine_has(engine):
    engine(ONCE)
    assert MT._engine_cad_rsids() == frozenset(v["rsid"] for v in ONCE)
    engine(FULL)
    assert MT._engine_cad_rsids() == frozenset(v["rsid"] for v in FULL)


def test_no_function_that_needs_the_panel_has_a_default_for_it():
    """So a caller cannot forget to hand it in and silently describe no panel."""
    for fn, args in ((ic.measured, ()), (ic.caveat, ()), (ic.percentile_fill, ()), (ic.panel_size, ()), (ic.scenario, (None,))):
        with pytest.raises(TypeError):
            fn(*args)
