# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Do PSA and tornado overrides actually reach booked results?

The required test pattern for this tranche is `perturb parameter -> result
changes`, NOT `parameter exists in registry`. The distinction is the whole
point: a registered parameter that no booked figure reads is decorative, and
a sensitivity analysis over it reports false confidence.

MEASURED DEFECT this module exists for. `calculate_npv` was declared
`rate: float = DISCOUNT_RATE`. Python evaluates default arguments once, at
function-definition time, so 0.03 was baked into `__defaults__` and the
number was frozen twice over -- the module constant could not be patched and
`ep.overridden` could not reach it either. The `npv_3year` figure rendered at
`report/renderers.py:5881` did not move when `discount_rate` went up tenfold,
while passing `rate=0.30` explicitly moved it 63%. The arithmetic was
rate-sensitive; the PSA was blind to it.
"""
from __future__ import annotations

import importlib
import inspect
import pathlib
import re

import pytest

import econ.params as ep
from econ import health_economics as he

PM = {"phenotype": "Poor Metabolizer"}
NUMERIC_ROW_KEYS = ("npv_3year", "payback_months", "outcome_value", "roi",
                    "intervention_cost", "qaly_gain")


def _booked() -> dict[str, float]:
    """Totals of every numeric key on the live PGx economic rows."""
    r = he.analyze_health_economics(
        findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}},
        snps_df=None)
    rows = r.get("findings_with_economics", [])
    assert rows, "the fixture must actually book rows or every test below is vacuous"
    return {k: round(sum(float(f[k]) for f in rows
                         if isinstance(f.get(k), (int, float))), 4)
            for k in NUMERIC_ROW_KEYS}


# ── the perturbation reaches the booked number ───────────────────────────

def test_the_fixture_books_real_numbers() -> None:
    """Negative control. Without it, "the override moved nothing" and "there
    was nothing to move" are indistinguishable."""
    b = _booked()
    assert b["npv_3year"] != 0.0
    assert b["outcome_value"] > 0.0


def test_a_discount_rate_override_moves_the_booked_npv() -> None:
    """The exact check that failed before the default-arg freeze was found."""
    base = _booked()
    with ep.overridden({"discount_rate": ep.value("discount_rate") * 10}):
        after = _booked()
    assert after["npv_3year"] != base["npv_3year"], (
        "discount_rate does not reach npv_3year; PSA and tornado are blind "
        "to a discounted figure that is rendered to the user")
    # No payback is reported at any rate (review Q10, 2026-11-22): on the midpoint convention it was the constant 18 months or None.
    assert he.calculate_payback_months(100.0, 110.0) is None
    with ep.overridden({"discount_rate": ep.value("discount_rate") * 10}):
        assert he.calculate_payback_months(100.0, 110.0) is None


def _booked_personal_npv() -> float:
    r = he.analyze_health_economics(findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}}, snps_df=None)
    return round(sum(float(f["npv_personal_horizon"]) for f in r.get("findings_with_economics", [])
                     if isinstance(f.get("npv_personal_horizon"), int | float)), 4)


def test_a_horizon_override_moves_the_personal_horizon_npv() -> None:
    """`npv_personal_horizon` is on the personal sheet's horizon, read at call time (review Q10), so a horizon
    scenario reaches it; `npv_3year` stays the true 3-year figure and does not move."""
    base, base3 = _booked_personal_npv(), _booked()["npv_3year"]
    assert base != 0.0, "vacuous: no personal-horizon NPV was booked"
    with ep.overridden({"horizon_years_personal": 20.0}):
        after, after3 = _booked_personal_npv(), _booked()["npv_3year"]
        assert he._live_npv_horizon() == 20
    assert after != base
    assert after3 == base3


def test_a_larger_discount_lowers_the_present_value() -> None:
    """Direction, not just movement. A test that only asserts "changed"
    would pass on a sign error."""
    base = _booked()["npv_3year"]
    with ep.overridden({"discount_rate": 0.30}):
        high = _booked()["npv_3year"]
    assert high < base, (f"discounting harder must reduce NPV: "
                         f"{base} -> {high}")


def test_the_npv_arithmetic_is_rate_sensitive_at_all() -> None:
    """Separates "the override is not wired" from "the formula ignores the
    rate". Both produce an unmoving number and need different fixes."""
    a = he.calculate_npv(1750, 1244, rate=0.03)
    b = he.calculate_npv(1750, 1244, rate=0.30)
    assert a != b


def test_no_registered_parameter_is_bound_into_defaults() -> None:
    """`__defaults__` must not hold the registry's values."""
    for fn in (he.calculate_npv, he.calculate_payback_months):
        frozen = [d for d in (fn.__defaults__ or ())
                  if isinstance(d, float) and d not in (0.0, 1.0)]
        assert not frozen, (
            f"{fn.__name__}.__defaults__ holds {frozen}; a default argument "
            f"is evaluated once at definition time and cannot be overridden")


# ── the remaining population, recorded rather than silently tolerated ────

def _default_arg_freezes() -> list[tuple[str, str, str, float, str]]:
    """Every econ function whose default argument equals a registered value
    AND whose parameter name matches that concept.

    The first version of this scan built a `{value: key}` dict and reported
    2 hits. A value->key dict silently drops collisions, and 0.03 maps to
    both `discount_rate` and `penetrance_celiac_given_dq`, so 17 of 19 were
    lost. Collisions are kept as lists here, and
    `test_the_freeze_scan_is_not_undercounting` guards the regression.
    """
    reg: dict[float, list[str]] = {}
    for p in ep._REGISTRY:
        reg.setdefault(round(float(p.value), 8), []).append(p.key)

    def toks(s):
        return set(re.findall(r"[a-z0-9]+", s.lower()))

    out = []
    root = pathlib.Path(__file__).resolve().parent.parent.parent
    from tools.dev.econ_sources import econ_module_files, module_name
    for f in econ_module_files(include_init=False):
        mod_name = module_name(f)
        try:
            mod = importlib.import_module(mod_name)
        except Exception:
            continue
        for _, obj in vars(mod).items():
            if not (inspect.isfunction(obj) and obj.__module__ == mod_name):
                continue
            try:
                sig = inspect.signature(obj)
            except (ValueError, TypeError):
                continue
            for pname, prm in sig.parameters.items():
                d = prm.default
                if not isinstance(d, (int, float)) or isinstance(d, bool):
                    continue
                for key in reg.get(round(float(d), 8), []):
                    if (toks(pname) & toks(key)) - {"per", "years", "cost"}:
                        out.append((mod_name, obj.__name__, pname, d, key))
                        break
    return out


def test_the_freeze_scan_is_not_undercounting() -> None:
    """The scan must find the known population. A helper that silently
    finds nothing makes every count below vacuously clean -- the failure
    mode this repository keeps rediscovering."""
    found = _default_arg_freezes()
    assert len(found) >= 15, (
        f"only {len(found)} found; the value->key collision bug that hid 17 "
        f"of 19 has probably come back")
    names = {f"{m}.{fn}" for m, fn, *_ in found}
    assert "econ.methods.markov.run_markov" in names


def test_the_live_path_functions_are_no_longer_frozen() -> None:
    """The two on the rendered PGx row are fixed. The rest are recorded in
    docs/evidence/PSA-REACHABILITY.md and are NOT claimed to be fixed."""
    frozen = {f"{m}.{fn}" for m, fn, *_ in _default_arg_freezes()}
    assert "econ.totals.health_economics.calculate_npv" not in frozen
    assert "econ.totals.health_economics.calculate_payback_months" not in frozen


@pytest.mark.parametrize("key", ["discount_rate", "wtp_per_qaly"])
def test_the_override_mechanism_itself_works(key) -> None:
    """Guards the guard: if `ep.overridden` stopped working, every
    reachability test above would pass for the wrong reason."""
    base = ep.value(key)
    with ep.overridden({key: base * 2}):
        assert ep.value(key) == pytest.approx(base * 2)
    assert ep.value(key) == pytest.approx(base)


# ── the override must reach the RENDERED qualified result §27 ────────────

def _render_canonical():
    from econ.qualified_surface import collect
    from report.renderers import build_qualified_economics_html
    econ = he.analyze_health_economics(
        findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}},
        snps_df=None)
    q = collect(economics_result=econ)
    return build_qualified_economics_html(q), q


def test_an_override_changes_the_rendered_qualified_result() -> None:
    """The full chain §27 requires: registry override -> calculation
    changes -> RENDERED qualified result changes.

    This test exists because running it the first time failed. Overriding
    `discount_rate` moved `npv_3year` from -559.96 to -910.73 while the
    rendered HTML did not change one byte: the canonical converter carried
    only `outcome_value`, which is not discount-sensitive, so the PSA fix
    made to `calculate_npv` reached the row and stopped there.

    A sensitivity analysis over a number the reader never sees is not a
    sensitivity analysis.
    """
    html0, q0 = _render_canonical()
    with ep.overridden({"discount_rate": ep.value("discount_rate") * 10}):
        html1, q1 = _render_canonical()
    assert html1 != html0, (
        "the rendered qualified block did not respond to a discount_rate "
        "override")
    # LABEL CHANGED, INTENT UNCHANGED. The discounted figure used to be
    # published as "ΔCost", which collided with the incremental-cost
    # convention running the opposite way -- that path returns benefit
    # minus spend, so positive is a saving. It is now named for what it
    # is. What this test cares about is that the figure reaches the
    # canonical set and moves when a parameter is overridden.
    before = [r.value for r in q0.results
              if r.quantity == "NPV_BENEFIT_MINUS_SPEND"]
    after = [r.value for r in q1.results
             if r.quantity == "NPV_BENEFIT_MINUS_SPEND"]
    assert before and after and before != after


def test_the_discounted_figure_is_in_the_canonical_set() -> None:
    """Not just present somewhere — present in the set the renderer reads."""
    _, q = _render_canonical()
    dcost = [r for r in q.results
             if r.quantity == "NPV_BENEFIT_MINUS_SPEND"]
    assert dcost, "no discounted figure reaches the canonical set"
    assert any("discount_rate" in (r.uncertainty or "") for r in dcost), (
        "the discounted figure must say what it is discounted at")


def test_none_of_the_remaining_freezes_is_on_the_personal_path() -> None:
    """§26/§28: measured, so the 17 remaining freezes are recorded rather
    than treated as blockers.

    Traced by execution over the canonical collector. If a future change
    routes one of these onto the personal path, this test fails and the
    classification has to be redone.
    """
    import pathlib
    import sys
    from econ.qualified_surface import collect

    reached: set[str] = set()

    def tracer(frame, event, arg):
        if event == "call" and "/econ/" in frame.f_code.co_filename:
            stem = pathlib.Path(frame.f_code.co_filename).stem
            reached.add(f"econ.{stem}.{frame.f_code.co_name}")
        return None

    econ = he.analyze_health_economics(
        findings={"pgx_summary": {g: PM for g in he.PGX_ECONOMICS}},
        snps_df=None)
    sys.settrace(tracer)
    try:
        collect(economics_result=econ,
                voi_result={"pooled_economics": {"available": True, "cea": {
                    "inmb": -1.0, "incremental_qaly": 0.1,
                    "incremental_cost": 1.0}}},
                substitution_econ={"total_usd": 1.0, "basis": "x"},
                reproductive_econ={"display": {}}, personal_econ=econ)
    finally:
        sys.settrace(None)

    assert reached, "the tracer caught nothing, so nothing was measured"
    frozen_fns = {f"{m}.{fn}" for m, fn, *_ in _default_arg_freezes()}
    on_path = sorted(frozen_fns & reached)
    assert on_path == [], (
        f"a frozen-default function is now on the personal path: {on_path}")


# ── the pooled reference case is re-prepared at the rate in force ────────

#: A BRCA1 row as `value_of_information._collect` hands it to pool preparation: the field shape of the reference scenario's
#: pooled variant (tools/econ_reference_scenario.py, `POOLED_GENE`). Synthetic.
_BRCA1_ROW = {
    "kind": "coi", "gene": "BRCA1", "coi_key": "BreastOvarian", "condition": "BreastOvarian",
    "label": "BRCA1 pathogenic variant (heterozygous)", "economic_pathway_id": "monogenic:brca1:breastovarian",
    "econ_inert": False, "refusal_reason": "", "registry_basis": "registry",
    "p_event": 0.6, "penetrance_basis": "gene_specific", "rrr": 0.45, "rrr_basis": "gene_specific",
    "qaly": 2.5, "qaly_basis": "curated_finding_specific", "qaly_explicit": True,
    "intervention": 4508.53, "intervention_basis": "gene_specific", "horizon": 25,
    "wgs_only": False, "haircut": 1.0, "confidence": "high",
}


@pytest.mark.parametrize("rate", [0.0, 0.05])     # the registered low and high ends: the tornado's two arms, the HEMA scenarios
def test_a_discount_rate_override_reaches_the_window_cost_the_pooled_reference_case_charges(rate) -> None:
    """The tornado's discount arms and the HEMA discount scenarios rebuild the pooled reference case inside the override, and
    `_prep_for_reference` prices each row's protocol cost inside the window and discounts the events of a protocol that starts
    later in it. It read the module's DISCOUNT_RATE, fixed at import, so those analyses discounted the pooled engine at 0% or
    5% while the window cost stayed at 3% (2026-11-16). A woman of 25: her protocol (breast MRI from 30) starts inside the
    window, so both the window cost and the event discount turn on the rate."""
    from econ.methods.pool_inputs import prepare
    from econ.voi import value_of_information as voi

    def prepared() -> dict:
        (row,) = voi._prep_for_reference([dict(_BRCA1_ROW)], "female", 25)
        return row

    def prepared_at(r: float) -> dict:
        (row,), _, _ = prepare([dict(_BRCA1_ROW)], sex="female", age=25,
                               horizon=ep.value("horizon_years_personal"), rate=r)
        return row

    base_rate = ep.value("discount_rate")
    base = prepared()
    assert base == prepared_at(base_rate), "negative control: at the base case the row is prepared at the registry's rate"
    with ep.overridden({"discount_rate": rate}):
        varied = prepared()
    assert varied == prepared_at(rate), "the override did not reach the pooled row's window cost and event discount"
    # Direction, not just movement: discounting harder lowers both, not discounting raises both.
    sign = 1.0 if rate > base_rate else -1.0
    assert sign * (base["intervention"] - varied["intervention"]) > 0
    assert sign * (base["p_event"] - varied["p_event"]) > 0
    assert f"{rate * 100:g}% discounted" in varied["intervention_note"]
