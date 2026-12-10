# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The model-grade label under every research value (project, 2026-11-02): one reader, one vocabulary, one label per row.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. The registry rows are read from the generated pediatric registry; the Alport and Lynch rows
are built from hand-written candidate rows.

WHAT THIS PINS. `econ/qualification/grade_labels.py` reads `research_grade.json` (the generated grade of each pediatric model) and the
registry, and gives each priced or held pediatric row, and each other research-tier row, one line saying what its model rests on. The
tests hold: every row gets exactly one label; a row reaches its model by registry rank, one to one; the analyst-scenario label says
only what the registry records; the words never claim validation (`validation_record` reserves external validation for observed
outcomes, and no model has had it); every input a label names has a plain name; and a row that needs no label has none.
"""
from __future__ import annotations

import re

import pytest

from econ import modeled_total as MT
from econ.audit import research_grade as RG
from econ.parameters import pediatric_registry_values as prv
from econ.qualification import grade_labels as GL

LEVELS = {GL.RESEARCH_GRADE, GL.UNVALIDATED, GL.DEVELOPMENTAL, GL.SCENARIO}
#: "validated" is allowed only after "not externally", "not" or "against observed outcomes" says what was not done
CLAIMS_VALIDATION = re.compile(r"(?<!not )(?<!externally )(?<!not externally )\bvalidated\b(?! against observed)", re.I)


@pytest.fixture(scope="module")
def conditions():
    return prv.load()["conditions"]


def _held_or_priced(conditions):
    return [c for c in conditions if c["calculation"].get("status") in ("modeled", "modelled_not_wired")]


def test_the_levels_the_reader_names_are_the_levels_the_rule_writes():
    assert (GL.RESEARCH_GRADE, GL.UNVALIDATED, GL.DEVELOPMENTAL) == (RG.RESEARCH_GRADE, RG.UNVALIDATED, RG.DEVELOPMENTAL)


def test_every_priced_or_held_pediatric_row_gets_exactly_one_label(conditions):
    rows = GL.table()
    want = _held_or_priced(conditions)
    assert len(rows) == len(want) >= 79, "anti-vacuity: the registry's priced and held rows are all in the table"
    assert [r["registry_id"] for r in rows] == [c["id"] for c in sorted(want, key=lambda c: int(c["original_rank"]))]
    assert len({r["registry_id"] for r in rows}) == len(rows)
    for c in want:
        rec = GL.label(f"carrier_ped_{c['id']}")
        assert rec is not None and rec["level"] in LEVELS and rec["status"] == GL.NOT_VALIDATED, c["id"]
        assert rec["registry_id"] == c["id"]


def test_each_graded_model_reaches_exactly_one_registry_condition_by_rank(conditions):
    graded = GL._grades_by_rank()
    assert len(graded) == len(RG.grades()) == 29, "one grade per model, ranks distinct"
    by_rank = {}
    for c in conditions:
        by_rank.setdefault(int(c["original_rank"]), []).append(c["id"])
    for rank, g in graded.items():
        assert len(by_rank.get(rank, ())) == 1, (g["model"], rank, by_rank.get(rank))


def test_a_row_with_no_graded_model_is_an_analyst_scenario_and_the_registry_says_so(conditions):
    """The label says "analyst scenario", so the registry must; a row of any other origin cannot take that label by default."""
    graded = set(GL._grades_by_rank())
    n = 0
    for c in _held_or_priced(conditions):
        if int(c["original_rank"]) in graded:
            continue
        n += 1
        assert str(c["calculation"]["source"]).startswith("analyst scenario"), (c["id"], c["calculation"]["source"][:80])
        rec = GL.label(f"carrier_ped_{c['id']}")
        assert rec["level"] == GL.SCENARIO and rec["model"] is None
        params = c["calculation"]["parameters"]
        assert rec["assumed_inputs"] == sum(p["tier"] == "assumption" for p in params) and rec["inputs"] == len(params)
        assert rec["line"] == f"Analyst scenario, not externally validated: {rec['assumed_inputs']} of its {len(params)} inputs are assumptions."
    assert n >= 39, "anti-vacuity: the analyst-scenario rows are exercised"


def test_a_per_gene_row_takes_its_models_label(conditions):
    c = next(c for c in conditions if c["calculation"].get("by_gene") and c["calculation"]["status"] == "modeled")
    gene = sorted(c["calculation"]["by_gene"])[0]
    assert GL.label(f"carrier_ped_{c['id']}_{gene.lower()}") == GL.label(f"carrier_ped_{c['id']}")


def test_every_priced_row_the_engine_builds_has_a_label():
    keys = [cv.key for cv in MT.CARRIER_VALUES if cv.key.startswith("carrier_ped_")]
    assert len(keys) >= 58
    for k in keys:
        assert GL.label(k) is not None, k


def test_no_line_claims_validation_and_each_says_it_is_not_externally_validated():
    for r in GL.table():
        assert GL.NOT_VALIDATED in r["line"] or r["level"] == GL.RESEARCH_GRADE, r["registry_id"]
        assert not CLAIMS_VALIDATION.search(r["line"]), (r["registry_id"], r["line"])
    for _prefix, line in GL.RECORDED_CHECKS:
        assert GL.NOT_VALIDATED in line and not CLAIMS_VALIDATION.search(line)
    assert GL.GENERIC_LINE == "Research-tier model, not externally validated."


def test_the_short_form_is_the_level_and_the_validation_status_and_never_claims_validation():
    for r in GL.table():
        rec = GL.label(f"carrier_ped_{r['registry_id']}")
        assert rec["short"] == GL.SHORT[rec["level"]] + "." and len(rec["short"]) <= 60, r["registry_id"]
        assert GL.NOT_VALIDATED in rec["short"] and not CLAIMS_VALIDATION.search(rec["short"]), rec["short"]
    assert set(GL.SHORT) == {GL.RESEARCH_GRADE, GL.UNVALIDATED, GL.DEVELOPMENTAL, GL.SCENARIO, GL.RESEARCH_TIER}
    assert not CLAIMS_VALIDATION.search(GL.SHORT[GL.RESEARCH_GRADE])


def test_every_input_a_label_names_has_a_plain_name_and_the_line_never_prints_a_raw_key():
    for m, g in RG.grades().items():
        for k in list(g.unsourced_drivers) + list(g.sign_crossing):
            assert k in RG.PARAM_NAMES, f"{m}: input {k!r} has no plain name in research_grade.PARAM_NAMES"
            assert g.names[k] == RG.PARAM_NAMES[k] != k or k == "penetrance", (m, k)
    raw = set(RG.PARAM_NAMES) - {"penetrance"}
    for r in GL.table():
        words = set(re.findall(r"[A-Za-z_]+", r["line"]))
        assert not (words & raw), (r["registry_id"], words & raw)


def test_the_generated_grades_carry_the_rank_and_names_the_reader_needs():
    import json
    doc = json.loads(GL.GRADES.read_text(encoding="utf-8"))
    for m, g in doc["models"].items():
        assert isinstance(g["rank"], int) and g["rank"] > 0, m
        assert set(g["names"]) == set(g["unsourced_drivers"]) | set(g["sign_crossing"]), m


# ── the comparator ledger: what the search for a published model to reproduce found ─────────────────────────────

VERDICTS = {"NO_COMPARATOR", "CROSS_CHECK_ONLY", "RECOMPUTATION_ONLY", "REPRODUCTION_ATTEMPTED"}


def test_the_ledger_covers_exactly_the_graded_models_with_a_verdict_a_comparator_and_a_reason():
    ledger = GL._comparators()
    assert set(ledger) == {g["model"] for g in GL._grades_by_rank().values()} and len(ledger) == 29
    doc = __import__("json").loads(GL.COMPARATORS.read_text(encoding="utf-8"))
    assert set(doc["verdicts"]) == VERDICTS
    for m, e in ledger.items():
        assert e["verdict"] in VERDICTS and e["comparator"].strip() and e["why_not_a_validation"].strip(), m
        assert not CLAIMS_VALIDATION.search(e["comparator"] + " " + e["why_not_a_validation"]), m
        assert not re.search(r"\$\s?\d", e["comparator"] + " " + e["why_not_a_validation"]), f"{m}: a dollar amount on a page must trace to the payload; keep a source's figures in 'printed'"


def test_no_model_is_entered_as_validated_unless_its_reproduction_passes_and_the_ledger_agrees():
    """VALIDATIONS lists reproductions within 10% of a published figure. None qualified on 2026-11-02; a model that is ever entered
    cannot be one the ledger says has no comparator, and an entry cannot stand in for the check (research_grade.validation_gap)."""
    for m in RG.VALIDATIONS:
        assert GL._comparators()[m]["verdict"] != "NO_COMPARATOR", m
        assert RG.validation_gap(m) <= RG.VALIDATION_TOLERANCE, m
    assert not any(g.validated for g in RG.grades().values()) or RG.VALIDATIONS


def test_a_pmid_in_the_ledger_is_a_number_and_an_attempt_that_missed_says_by_how_much():
    for m, e in GL._comparators().items():
        for pmid in re.findall(r"PMIDs? ([^)\s;,]+)", e["comparator"] + " " + e["why_not_a_validation"]):
            assert pmid.isdigit(), (m, pmid)
    tp53 = GL._comparators()["tp53"]
    assert tp53["verdict"] == "REPRODUCTION_ATTEMPTED" and "+10.2%" in tp53["why_not_a_validation"] and "+12.7%" in tp53["why_not_a_validation"]


def test_the_table_carries_the_ledger_for_graded_models_and_none_for_scenarios():
    for r in GL.table():
        if r["level"] == GL.SCENARIO:
            assert r["comparator"] is None, r["registry_id"]
        else:
            assert r["comparator"] == GL._comparators()[r["model"]], r["registry_id"]


# ── formulas and the reviewer's sign-off ─────────────────────────────────────────────────────────────────────────

def test_every_graded_model_names_where_its_formulas_are_and_the_function_exists():
    import importlib
    for r in GL.table():
        if r["level"] == GL.SCENARIO:
            assert r["formulas"] is None
            continue
        mod, fn = r["formulas"].split("::")
        assert callable(getattr(importlib.import_module(mod), fn, None)), (r["model"], r["formulas"])


def test_the_review_file_has_one_entry_per_graded_model_and_a_half_filled_entry_is_refused():
    reviews = GL._reviews()
    assert set(reviews) == set(GL._comparators()) and len(reviews) == 29
    for m, e in reviews.items():
        assert set(e) == {"reviewed_by", "reviewed_on", "checks_passed", "notes"}, m
        if e["reviewed_by"]:
            assert e["reviewed_on"], f"{m}: a sign-off needs the date it was made"
        else:
            assert not any(e.values()), f"{m}: details without a reviewer's name"


def test_the_sign_off_line_says_who_when_and_what_and_never_calls_it_validation():
    assert GL._review_text(None) == "Formula review: not yet recorded."
    assert GL._review_text({"reviewed_by": None}) == "Formula review: not yet recorded."
    done = GL._review_text({"reviewed_by": "A. Reviewer", "reviewed_on": "2026-11-10", "checks_passed": True, "notes": "fixed the offset"})
    assert done == "Formulas reviewed by A. Reviewer on 2026-11-10; checks passed; fixed the offset."
    assert "a check failed" in GL._review_text({"reviewed_by": "A", "reviewed_on": "2026-11-10", "checks_passed": False})
    assert not CLAIMS_VALIDATION.search(done), "a code review is verification, not external validation"


# ── the words, from synthetic grades ──────────────────────────────────────

def _g(**kw):
    base = {"model": "x", "level": GL.UNVALIDATED, "drivers": [], "unsourced_drivers": [], "sign_crossing": [], "missing_price_year": [],
            "unrestated_2025_2026": 0, "psa": True, "validated": False, "reasons": [], "rank": 1, "names": {}}
    return {**base, **kw}


def test_an_unvalidated_research_grade_line_says_so_and_names_the_input_that_flips_the_sign():
    line = GL.graded_line(_g(sign_crossing=["a"], names={"a": "the thing"}))
    assert line == "Research-grade model, not externally validated. The result changes sign within the range of the thing."


def test_a_developmental_line_names_one_input_or_counts_several():
    one = GL.graded_line(_g(level=GL.DEVELOPMENTAL, unsourced_drivers=["a"], names={"a": "the thing"}))
    assert one == "Developmental model, not externally validated: it rests on an unsourced input (the thing)."
    many = GL.graded_line(_g(level=GL.DEVELOPMENTAL, unsourced_drivers=["a", "b", "c"], sign_crossing=["b", "c"],
                             names={"a": "alpha", "b": "beta", "c": "gamma"}))
    assert many == ("Developmental model, not externally validated: it rests on 3 unsourced inputs, including alpha. "
                    "The result changes sign within the range of 2 inputs, including beta.")


def test_a_developmental_line_also_names_a_missing_price_year_and_a_missing_sensitivity_analysis():
    line = GL.graded_line(_g(level=GL.DEVELOPMENTAL, missing_price_year=["c"], psa=False))
    assert line == ("Developmental model, not externally validated: it has costs with no stated price year; "
                    "it has no probabilistic sensitivity analysis.")


def test_a_validated_research_grade_model_is_not_called_externally_validated():
    """If a model ever reproduces a published model (rule 4), the line says that and keeps the observed-outcome claim apart."""
    line = GL.graded_line(_g(level=GL.RESEARCH_GRADE, validated=True))
    assert "reproduces a published model" in line and "not validated against observed outcomes" in line
    assert not CLAIMS_VALIDATION.search(line)


# ── rows outside the registry, through the producer ───────────────────────

def _built(sex, age, gene, zyg="hemizygous"):
    from econ import value_of_information as voi
    from risk import clinical_variants as cv
    f = {"chrom": "X", "pos": 100, "ref": "C", "alt": "T", "gene": gene, "condition": "Alport syndrome", "sig": "Pathogenic",
         "significance": "Pathogenic", "stars": 2, "vc": "snv", "is_vus": 0, "zygosity": zyg, "allele_fraction": None, "depth": None}
    r = cv._classify([f], 1, sex)
    r["available"] = True
    return MT.build(disease_rows=[], fwe_rows=[], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0, alt_wtp=None,
                    sex=sex, age=age, carrier_candidates=voi._xlinked_candidates(r), current_drugs=[])


def test_the_alport_row_is_labeled_research_tier_and_not_externally_validated():
    out = _built("male", 5, "COL4A5")
    row = next(d for d in out["decisions"] if d["decision"] == "carrier_xl_alport_early_raas")
    assert row["status"] in MT.RESEARCH
    assert row["model_grade"]["level"] == GL.RESEARCH_TIER and row["model_grade"]["line"] == GL.GENERIC_LINE


def test_a_row_that_is_not_research_tier_and_not_pediatric_takes_no_label():
    assert GL.label("carrier_xl_alport_early_raas", research=False) is None
    assert GL.label("some_evidence_supported_row", research=False) is None
    assert GL.label("carrier_ped_ped999") is None, "a key whose registry id does not exist is not labeled by guesswork"


def test_the_rows_the_validation_record_has_checked_say_so():
    lynch = GL.label("carrier_lynch_mlh1_male", research=True)["line"]
    assert "cross-checked against a model developed by others" in lynch.lower() and "Kastrinos" not in lynch, "page one never names it"
    assert "de Graaff 2017" in GL.label("carrier_hh_male", research=True)["line"]
    keys = {cv.key for cv in MT.CARRIER_VALUES}
    for prefix, _line in GL.RECORDED_CHECKS:
        assert any(k.startswith(prefix) for k in keys), f"no row starts with {prefix!r}: a renamed row would lose its statement"


def test_the_run_table_has_one_entry_per_model_and_one_per_other_research_row():
    out = _built("male", 5, "COL4A5")
    entries = GL.for_run(out)
    assert [e["level"] for e in entries] == [GL.RESEARCH_TIER] and entries[0]["decision"] == "carrier_xl_alport_early_raas"
    assert GL.for_run(None) == [] and GL.for_run({"decisions": [{"decision": "carrier_ped_ped048", "status": "x"}]}) == []
    k1, k2 = [cv.key for cv in MT.CARRIER_VALUES if cv.key.startswith("carrier_ped_ped018_")][:2]
    twice = {"decisions": [{"decision": k1, "model_grade": GL.label(k1)}], "conditional": [{"decision": k2, "model_grade": GL.label(k2)}]}
    got = GL.for_run(twice)
    assert [e["registry_id"] for e in got] == ["ped018"], "two gene rows of one model are one appendix entry"
    assert got[0]["unsourced_drivers"] is not None and got[0]["line"] == GL.label(k1)["line"]
