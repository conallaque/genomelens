# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One price year and one willingness to pay: the threshold and every cost are stated in the same year's dollars.

Net monetary benefit is QALYs x threshold - cost, so the threshold and the cost must share a price year. The engine keeps
that year in one place (`econ.parameters.params.PRICE_YEAR`) and the threshold in one place (the registry's
`wtp_per_qaly`, stated in that year). This checks that no other module keeps its own copy of the threshold, and that every
cost year the engine restates from is one its index covers: `price_factor` returns 1.0 for a year it does not know, which
treats that cost as already being in the price year (decision D-038).
"""
import ast
import datetime
import re
import subprocess
from pathlib import Path

from econ.parameters import params
from econ.totals import modeled_total as mt

ROOT = Path(__file__).resolve().parents[2]
PRODUCT = ("econ/", "report/", "wellness/", "pgx/", "core/", "pipeline/", "risk/", "ancestry/")
#: names that hold the threshold; each must read the registry, not a number
THRESHOLD_NAMES = {"WTP", "LAMBDA", "DEFAULT_WTP", "WTP_PER_QALY", "DEFAULT_WTP_PER_QALY", "VALUE_PER_QALY", "WTP_BASE", "ALT_WTP"}
#: cost years the engine's index does not cover yet and treats as the price year. Empty since decision D-038 extended the index
#: to 2026 (2025 from 11 published months, 2026 from 9, preliminary). A year added here must name the costs that carry it.
KNOWN_GAPS: set[int] = set()


def _product_files() -> list[str]:
    out = subprocess.run(["git", "ls-files", "-z", "--", "*.py"], cwd=ROOT, capture_output=True, check=True).stdout.decode()
    return [f for f in out.split("\0") if f.startswith(PRODUCT) and f != "econ/parameters/params.py"]


def _is_threshold_literal(node: ast.AST | None) -> bool:
    return isinstance(node, ast.Constant) and isinstance(node.value, int | float) and not isinstance(node.value, bool) \
        and node.value in (100_000, 150_000)


def test_no_module_keeps_its_own_copy_of_the_threshold():
    found = []
    for rel in _product_files():
        tree = ast.parse((ROOT / rel).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef):
                args = node.args
                pos = args.posonlyargs + args.args
                pairs = list(zip(pos[len(pos) - len(args.defaults):], args.defaults, strict=True))
                pairs += [(a, d) for a, d in zip(args.kwonlyargs, args.kw_defaults, strict=True) if d is not None]
                found += [f"{rel}: parameter {a.arg}" for a, d in pairs if "wtp" in a.arg.lower() and _is_threshold_literal(d)]
            elif isinstance(node, ast.Assign | ast.AnnAssign):
                targets = node.targets if isinstance(node, ast.Assign) else [node.target]
                found += [f"{rel}: {t.id}" for t in targets if isinstance(t, ast.Name) and t.id in THRESHOLD_NAMES
                          and _is_threshold_literal(node.value)]
            elif isinstance(node, ast.AnnAssign) and "wtp" in ast.unparse(node.target).lower() and _is_threshold_literal(node.value):
                found.append(f"{rel}: field {ast.unparse(node.target)}")
    assert not found, f"these keep a literal threshold; read `params.value('wtp_per_qaly')` instead: {found}"


def test_the_threshold_helpers_agree_with_the_registry():
    lam = params.value("wtp_per_qaly")
    assert params.wtp_grid((1.0,))[0] == lam and params.wtp_text() == f"${lam:,.0f}"
    assert params.price_year_label() == f"{params.price_year()} USD" and mt.PRICE_YEAR == params.price_year()
    assert params.wtp_grid((0, 0.5, 1.0, 1.5))[0] == 0 and params.wtp_grid((0.5, 1.0), as_float=True) == (lam / 2, lam)


def test_the_index_covers_the_price_year_and_every_cost_year_the_engine_restates_from():
    from econ.research import pediatric_models as pm
    table = mt.CPI_MEDICAL_CARE
    assert mt.PRICE_YEAR in table, "the price year itself must be in the index"
    assert not hasattr(pm, "_CPI_PRE2006"), "one index (P2.0): the pediatric models read the shared table"
    assert min(table) <= 1990, "the shared index reaches back to the oldest cost year the pediatric models restate from"
    covered = set(table) | KNOWN_GAPS
    registered = {cv.cost_year for cv in mt.CARRIER_VALUES if cv.cost_year is not None}
    pediatric = {y for years in pm.PRICE_YEARS.values() for y in years.values()}
    missing = (registered | pediatric) - covered
    assert not missing, f"cost years with no price index (price_factor would treat them as {mt.PRICE_YEAR} dollars): {sorted(missing)}"


# ── registry dollar parameters: each restated once from its own price year (decision D-039) ─────────────────────────────
#: The registry entries the D-039 review settled: the price year each source states, or None where none was found (used as
#: typed). A change here is a value change: it needs its own decision.
D039_PRICE_YEARS: dict[str, int | None] = {
    "coi_mace": None, "coi_t2d": 2022, "coi_alzheimer": 2022, "coi_depression": 2020, "coi_substance_use": 2010,
    "coi_autoimmune": 2005, "coi_urologic": 2009, "coi_colorectal": 2019, "coi_breast_ovarian": 2019, "coi_parkinsons": 2017,
    "caregiver_replacement_wage": 2024,
    "coi_iron_overload": None, "coi_pathogenic_generic": None, "cost_dpp_program": None, "productivity_annual": None,
    "intervention_cost_standard": None, "intervention_cost_monogenic": None, "intervention_cost_pgx": None,
    "intervention_cost_predicted_variant": None,
    # a decision of its own (F-PCSK9, 2026-11-28): the 2025 list price of a PCSK9 inhibitor, in 2025 dollars as the price paper states (Methods)
    "pcsk9i_annual_price": 2025,
}


def _priced() -> dict[str, params.Param]:
    return {p.key: p for p in params._REGISTRY if p.price_year is not None}


def test_each_reviewed_parameter_carries_the_price_year_its_source_states():
    got = {k: params.get(k).price_year for k in D039_PRICE_YEARS}
    assert got == D039_PRICE_YEARS
    assert set(_priced()) == {k for k, y in D039_PRICE_YEARS.items() if y is not None}, \
        "a price year outside the D-039 review needs a decision of its own"
    for k in D039_PRICE_YEARS:      # a price year, or the reason there is none, is written down
        assert params.get(k).price_year_basis.strip(), k


def test_a_price_year_is_never_the_publication_year_by_default():
    # The field exists because the two differ: every source the review read states dollars older than its publication.
    for k, p in _priced().items():
        assert p.year is None or p.price_year <= p.year, k
    assert any(p.price_year != p.year for p in _priced().values())


def test_each_price_year_is_in_the_index_and_restated_once_by_it():
    from econ.parameters import currency
    for k, p in _priced().items():
        assert p.price_year in mt.CPI_MEDICAL_CARE, f"{k}: no index for {p.price_year}"
        assert params.restated(k) == currency.usd(p.value, p.price_year), k
        assert params.restated_base(k) == currency.usd(p.value, p.price_year), k
        assert abs(params.restatement_factor(k) - currency.inflate_usd(1.0, p.price_year)) < 1e-12, k
    for k, y in D039_PRICE_YEARS.items():
        if y is None:   # used as typed
            assert params.restated(k) == params.value(k) and params.restatement_factor(k) == 1.0, k


def test_an_override_and_a_bound_move_by_the_same_factor_as_the_point():
    from econ.parameters import currency
    k, p = "coi_colorectal", params.get("coi_colorectal")
    with params.overridden({k: 60_000.0}):      # a draw is in the source's dollars, restated like the point
        assert params.restated(k) == currency.usd(60_000.0, p.price_year)
        assert params.restated_base(k) == currency.usd(p.value, p.price_year)   # base ignores the override
    assert params.restate(p.low, k) == currency.usd(p.low, p.price_year)
    assert params.restate(p.high, k) == currency.usd(p.high, p.price_year)


_READERS = ("value", "base", "_param_value")


def test_no_reader_skips_the_restatement():
    """A registry dollar figure with a price year is read through `restated`, `restated_base` or `restate`: a plain `value`
    or `base` read would use the source's dollars as if they were the price year's."""
    priced = set(_priced())
    found = []
    for rel in _product_files():
        tree = ast.parse((ROOT / rel).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not (isinstance(node, ast.Call) and node.args and isinstance(node.args[0], ast.Constant)
                    and node.args[0].value in priced):
                continue
            fn = node.func
            name = fn.attr if isinstance(fn, ast.Attribute) else fn.id if isinstance(fn, ast.Name) else ""
            if name in _READERS:
                found.append(f"{rel}:{node.lineno} {name}({node.args[0].value!r})")
    assert not found, f"read these through params.restated / restated_base: {found}"


def test_the_engine_paths_that_read_an_anchor_by_variable_restate_it(monkeypatch):
    """The condition anchors are also read by key from `COI_KEY_TO_PARAM`, which no source scan sees. Run those paths with
    `value` and `base` refusing a priced key unless the registry's own restatement asks."""
    import sys

    from econ.methods import engine as ee
    from econ.voi import value_of_information as voi
    priced = set(_priced())
    real_value, real_base = params.value, params.base
    leaks = []

    def guard(real):
        def read(key, *a, **kw):
            if key in priced and not sys._getframe(1).f_code.co_filename.endswith("econ/parameters/params.py"):
                f = sys._getframe(1)
                leaks.append(f"{key} from {f.f_code.co_filename.rsplit('/', 3)[-3:]}:{f.f_lineno}")
            return real(key, *a, **kw)
        return read

    monkeypatch.setattr(params, "value", guard(real_value))
    monkeypatch.setattr(params, "base", guard(real_base))
    for coi_key, (cost_key, _q) in ee.COI_KEY_TO_PARAM.items():
        pool = ee.ConditionPool(coi_key, [ee.Finding(label=coi_key, coi_key=coi_key, p_event=0.1, rrr=0.3,
                                                     intervention_cost=100.0)])
        assert pool.coi_cost() == params.restated(cost_key), coi_key
        assert voi.COI[coi_key]["cost"] == params.restated(cost_key), coi_key
        ee.evaluate_pools({coi_key: pool}, test_cost=0.0)
        ee.incremental_analysis(coi_key=coi_key, start_age=45, annual_incidence=0.01, rrr=0.3)
    ee.dual_perspective(1000.0, 0.1, conditions=[{"condition": "Alzheimer", "cases_averted": 0.01}])
    assert not leaks, f"read without the restatement: {sorted(set(leaks))}"


# ── labels, stated years and test prices (HEOR-RWE review 2026-11-18: L4-03, L2-03, L2-05, L2-08) ────────────────────────
_STALE_LABEL = re.compile(r"2019 US dollars|2019 USD|100,000 USD per QALY|\$100,000 per QALY|\$100,000/QALY")
#: Rendered strings that state a SOURCE's printed price year or threshold, which stay as printed. Each names its source.
_PRINTED_SOURCE_LABELS = {
    ("report/economic_views.py", "adherence, in 2019 US dollars."),     # Kastrinos 2021 prints its Table 2 in 2019 USD
}


def _rendered_strings(tree: ast.AST):
    """(line, text) for every string a module can render: constants and the literal parts of f-strings, docstrings excluded."""
    docs = {id(n.body[0].value) for n in ast.walk(tree)
            if isinstance(n, ast.Module | ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef) and n.body
            and isinstance(n.body[0], ast.Expr) and isinstance(n.body[0].value, ast.Constant)
            and isinstance(n.body[0].value.value, str)}
    for n in ast.walk(tree):
        if isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in docs:
            yield n.lineno, n.value


def test_no_rendered_label_names_a_stale_price_year_or_threshold():
    """Every dollar is in the price year and every threshold is the registry's (D-038), so a page that says "2019 USD" or
    "$100,000 per QALY" beside one mislabels it. The numeric guard above never saw text: three payer-facing labels survived
    D-038 (the budget sketch, the population evidence line, the Lynch comparison). Labels come from `price_year_label()` and
    `wtp_text()`; a source's own printed figures keep their printed year, listed above."""
    found = []
    for rel in _product_files():
        if not rel.startswith(("report/", "pipeline/")):
            continue
        for line, text in _rendered_strings(ast.parse((ROOT / rel).read_text(encoding="utf-8"))):
            for m in _STALE_LABEL.finditer(text):
                if not any(rel == f and snippet in text for f, snippet in _PRINTED_SOURCE_LABELS):
                    found.append(f"{rel}:{line} ...{text[max(0, m.start() - 40):m.end() + 10]!r}")
    assert not found, f"labels that name another price year or threshold: {found}"


def test_every_reproductive_cost_is_restated_from_the_year_it_states():
    """`CostComponent.currency_year` was stored and never applied, and the averted-outcome table had no year at all."""
    from econ.parameters import currency
    from econ.pathways.reproductive import reproductive_canonical as rc
    from econ.pathways.reproductive import reproductive_value as rv
    n = 0
    for rec in rc.CANONICAL_RECORDS.values():
        for c in (*rec.costs, *rec.decision_costs, *rec.acting_costs):
            if not c.is_known or c.currency_year is None:
                continue
            assert c.currency_year in mt.CPI_MEDICAL_CARE, (rec.gene, c.label)
            assert c.restatement_factor == currency.inflate_usd(1.0, c.currency_year), (rec.gene, c.label)
            raw = c.one_time_usd if c.one_time_usd else c.annual_usd
            if c.one_time_usd and not c.annual_usd and not c.start_year and c.price_basis is not rc.PriceBasis.LIST:
                assert c.present_value() == round(raw * c.restatement_factor, 2), (rec.gene, c.label)
            n += 1
    assert n >= 10
    for gene, o in rv.AVERTED_OUTCOMES.items():
        if o.annual_therapy_usd or o.one_time_therapy_usd:
            assert o.price_year is not None or gene in rv.UNDATED_COST_REASON, f"{gene}: a cost with no year and no reason"
            if o.price_year is not None:
                assert rv.averted_value(gene)["restatement_factor"] == round(currency.inflate_usd(1.0, o.price_year), 6)


def test_the_reproductive_tables_convert_at_the_g5a_rates():
    """The project's exchange-rate rule (2026-10-15): one convention, `econ.parameters.currency`; no rate typed by hand."""
    from econ.parameters import currency
    from econ.pathways.reproductive import reproductive_canonical as rc
    from econ.pathways.reproductive import reproductive_value as rv
    assert currency.usd_per_unit("EUR", 2016) == rc._EUR_USD_2016
    assert round(595.0 * currency.usd_per_unit("AUD", 2023), 2) == rc._PARTNER_SCREEN_2023_USD
    assert currency.to_usd(595.0, "AUD", 2023).value == rv.COST_PARTNER_SCREEN_USD
    for f in ("reproductive_canonical.py", "reproductive_value.py", "reproductive_risk_costs.py"):
        tree = ast.parse((ROOT / "econ" / "pathways" / "reproductive" / f).read_text(encoding="utf-8"))
        floats = {n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)}
        assert not {1.107, 386.75} & floats, f                  # the fixed EUR rate and AUD 595 x 0.65, typed in
        assert not any(isinstance(n, ast.BinOp) and isinstance(n.op, ast.Mult)
                       and {getattr(n.left, "value", None), getattr(n.right, "value", None)} == {595.0, 0.65}
                       for n in ast.walk(tree)), f


#: Named test prices that are a source's own printed figure, not the engine's price for a test.
_SOURCE_TEST_PRICES = {"SCHACKMAN_TEST_COST"}      # Schackman 2008's HLA-B*57:01 test cost, as printed (econ/methods/hema.py)
_TEST_PRICE_NAME = re.compile(r"(test_cost|wgs_cost|chip_cost|genome_price|consolidated_price|consolidated_genome_price)$", re.I)


def test_no_module_types_its_own_test_price():
    """The registry's genome price is `cost_wgs` ($599; its note rejects the $300 promotional price). Two module constants and
    the budget model's default kept $300, and the cohort simulator's WGS arm $600, until 2026-11-19 (L2-05, L4-04)."""
    found = []
    for rel in _product_files():
        for node in ast.walk(ast.parse((ROOT / rel).read_text(encoding="utf-8"))):
            if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef):
                a = node.args
                pos = a.posonlyargs + a.args
                pairs = list(zip(pos[len(pos) - len(a.defaults):], a.defaults, strict=True))
                pairs += [(x, d) for x, d in zip(a.kwonlyargs, a.kw_defaults, strict=True) if d is not None]
                found += [f"{rel}:{node.lineno} parameter {x.arg}={d.value}" for x, d in pairs if _TEST_PRICE_NAME.search(x.arg)
                          and isinstance(d, ast.Constant) and isinstance(d.value, int | float) and not isinstance(d.value, bool)
                          and d.value > 0]
            elif isinstance(node, ast.Assign | ast.AnnAssign):
                for t in (node.targets if isinstance(node, ast.Assign) else [node.target]):
                    if (isinstance(t, ast.Name) and _TEST_PRICE_NAME.search(t.id) and t.id not in _SOURCE_TEST_PRICES
                            and isinstance(node.value, ast.Constant) and isinstance(node.value.value, int | float)
                            and node.value.value > 0):                  # a 0.0 field default is a placeholder, not a price
                        found.append(f"{rel}:{node.lineno} {t.id}={node.value.value}")
    assert not found, f"read the registry's cost_wgs / cost_chip instead: {found}"
    from econ.parameters import shared_test_cost as stc
    from econ.voi import value_of_information as voi
    assert voi.CONSOLIDATED_PRICE == stc.CONSOLIDATED_GENOME_PRICE == params.value("cost_wgs")
    assert voi._price_panel()["consolidated"] == params.value("cost_wgs")
    src = (ROOT / "econ" / "methods" / "cohort_simulator.py").read_text(encoding="utf-8")
    assert '"cost": 600.0' not in src and '"cost": 100.0' not in src


def test_the_preliminary_2026_index_is_re_recorded_once_the_annual_average_is_out():
    """D-038 restates every dollar by a 2026 index that is the mean of January to September (preliminary) and promises to
    re-record it when BLS publishes the 2026 annual average in January 2027. Nothing enforced the promise (L2-08)."""
    from econ.parameters import currency
    partial = currency._data()["us_medical_price_index"].get("partial", {})
    if datetime.date.today() > datetime.date(2027, 1, 31):
        assert "2026" not in partial, (
            "the 2026 CPI-U medical-care annual average (BLS CUUR0000SAM) is published: re-record it in "
            "data/econ/currency_conversion.json and re-record the willingness to pay and every restated figure (decision D-038)")
    else:
        assert "2026" in partial or "2026" in currency._data()["us_medical_price_index"]["annual_average"]
