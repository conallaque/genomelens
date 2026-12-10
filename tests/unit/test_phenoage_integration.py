# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PhenoAge end to end: CLI age in, provenance-typed result out.

A production run supplied an explicit `--age` and a complete panel, and was told
"PhenoAge needs hs-CRP, Lymphocyte %, Chronological age". All three claims
were wrong in different ways:

  age            supplied on the CLI, used elsewhere in the same run, but
                 never placed in the dict the bloodwork path reads
  hs-CRP         present in the file at 0.7, declared a synthetic test
                 input, and therefore dropped rather than routed to the
                 test-mode result the architecture already defines
  Lymphocyte %   likewise, at 32.0

No personal genome is touched here. Every fixture below is synthetic.
"""
import json
import tempfile
from pathlib import Path

import pytest

from wellness.bloodwork import compare_bloodwork
from tools.dev.pipeline_source import run_source

#: Eight of the nine Levine markers, measured. CRP and lymphocyte % are
#: added per-test so their provenance is the variable under study.
_MEASURED_EIGHT = {
    "albumin": 4.0, "creatinine": 1.0, "fasting_glucose": 100.0,
    "mcv": 90.0, "rdw": 14.0, "alp": 80.0, "wbc": 6.0,
}


def _panel(path: Path, *, synthetic=(), age=None, **extra) -> str:
    body = dict(_MEASURED_EIGHT)
    body.update({"crp": 2.0, "lymphocyte_pct": 30.0})
    body.update(extra)
    if age is not None:
        body["age"] = age
    if synthetic:
        body["_synthetic_test_inputs"] = list(synthetic)
    p = path / "panel.json"
    p.write_text(json.dumps(body))
    return str(p)


def _bio(src, meta):
    r = compare_bloodwork(src, None, snps_df=None, meta=dict(meta))
    adv = (r.get("clinical") or {}).get("advanced") or {}
    return adv.get("biological_age"), adv.get("biological_age_unavailable")


# ── 1-3: the age contract ─────────────────────────────────────────────────
def test_cli_age_reaches_phenoage(tmp_path):
    """THE PRODUCTION DEFECT. An explicit --age plus a complete panel
    must compute. Fictional values throughout."""
    bio, gap = _bio(_panel(tmp_path), {"sex": "M", "age": 50.0})
    assert bio, f"PhenoAge still unavailable with a CLI age: {gap}"
    assert bio["chronological"] == 50.0


def test_age_need_not_be_duplicated_in_the_json(tmp_path):
    """The file carries no age. That must not be a failure when the operator
    typed one."""
    raw = json.loads(Path(_panel(tmp_path)).read_text())
    assert "age" not in raw, "fixture must not supply age"
    bio, _ = _bio(_panel(tmp_path), {"sex": "M", "age": 50.0})
    assert bio and bio["chronological"] == 50.0


def test_no_cli_age_and_no_file_age_is_unavailable(tmp_path):
    """Refusal is correct here -- there is genuinely no age."""
    bio, gap = _bio(_panel(tmp_path), {"sex": "M"})
    assert bio is None
    assert any("age" in m.lower() for m in (gap or {}).get("missing", []))


def test_a_conflicting_file_age_is_typed_not_silently_resolved(tmp_path):
    """CLI wins, but two sources disagreeing is a fact worth surfacing."""
    src = _panel(tmp_path, age=61.0)
    bio, _ = _bio(src, {"sex": "M", "age": 50.0})
    assert bio and bio["chronological"] == 50.0, "CLI age must win"
    c = bio.get("age_conflict")
    assert c and c["cli"] == 50.0 and c["file"] == 61.0
    assert c["resolved_to"] == "cli"


# ── 4-7: CRP and lymphocyte provenance ────────────────────────────────────
def test_crp_and_lymphocyte_are_recognised_not_missing(tmp_path):
    """They were reported missing while present in the file."""
    bio, gap = _bio(_panel(tmp_path), {"sex": "M", "age": 50.0})
    assert bio, gap
    missing = " ".join((gap or {}).get("missing", []))
    assert "CRP" not in missing and "Lymphocyte" not in missing


def test_declared_synthetic_inputs_stay_synthetic(tmp_path):
    """Present, used, and NOT promoted to measured."""
    src = _panel(tmp_path, synthetic=("crp", "lymphocyte_pct"))
    bio, _ = _bio(src, {"sex": "M", "age": 50.0})
    assert bio, "a test-mode result should still be produced"
    from wellness.phenoage_inputs import PHENOAGE_CONDITIONAL_TEST
    assert bio["provenance_status"] == PHENOAGE_CONDITIONAL_TEST, (
        "reference the canonical constant, not a literal -- this test "
        "pinned a locally-invented spelling and drifted from the contract")
    assert set(bio["synthetic_inputs"]) == {"crp", "lymphocyte_pct"}


def test_a_fully_measured_panel_is_not_labelled_conditional(tmp_path):
    """Vacuity guard for the test above."""
    bio, _ = _bio(_panel(tmp_path), {"sex": "M", "age": 50.0})
    from wellness.phenoage_inputs import PHENOAGE_MEASURED
    assert bio["provenance_status"] == PHENOAGE_MEASURED
    assert bio["synthetic_inputs"] == []


def test_both_entry_points_agree_on_provenance(tmp_path):
    """`compare_bloodwork` takes a path OR an ingest object. The same file
    gave PHENOAGE_MEASURED through one and TEST_CONDITIONAL through the
    other, which is the misrepresentation the provenance system exists to
    prevent, reachable by accident."""
    from core.bloodwork_ingest import ingest_bloodwork
    src = _panel(tmp_path, synthetic=("crp", "lymphocyte_pct"))
    by_path, _ = _bio(src, {"sex": "M", "age": 50.0})
    by_obj, _ = _bio(ingest_bloodwork(src), {"sex": "M", "age": 50.0})
    assert by_path["provenance_status"] == by_obj["provenance_status"]
    assert by_path["phenoage"] == by_obj["phenoage"]


# ── 8-11: the input set ───────────────────────────────────────────────────
def test_a_complete_ten_input_set_calculates(tmp_path):
    bio, _ = _bio(_panel(tmp_path), {"sex": "M", "age": 50.0})
    assert bio and isinstance(bio["phenoage"], float)
    assert len(bio["required_inputs"]) == 10


@pytest.mark.parametrize("drop", ["crp", "lymphocyte_pct"])
def test_a_genuinely_absent_required_input_refuses(tmp_path, drop):
    """Absent is not the same as synthetic. With no value at all there is
    nothing to compute from and nothing to disclose."""
    body = dict(_MEASURED_EIGHT)
    body.update({"crp": 2.0, "lymphocyte_pct": 30.0})
    body.pop(drop)
    p = tmp_path / "short.json"
    p.write_text(json.dumps(body))
    bio, gap = _bio(str(p), {"sex": "M", "age": 50.0})
    assert bio is None, f"{drop} absent but PhenoAge computed anyway"
    assert gap and gap["missing"]


# ── 12-14: the three models are not one model ─────────────────────────────
def test_clinical_phenoage_does_not_claim_to_need_methylation():
    from wellness.genetic_age import analyze_genetic_age  # noqa: F401
    import inspect

    import wellness.genetic_age as ga
    src = inspect.getsource(ga)
    assert "DNAm-based clocks (Horvath, GrimAge, PhenoAge)" not in src, (
        "the disclaimer again lists clinical PhenoAge among the DNAm clocks")
    assert "LEVINE PHENOTYPIC AGE" in src
    assert "no methylation data" in src or "not part of" in src


def test_the_three_models_are_named_distinctly():
    import inspect

    import wellness.genetic_age as ga
    src = inspect.getsource(ga)
    for token in ("GENETIC LONGEVITY PROPENSITY", "LEVINE PHENOTYPIC AGE",
                  "DNAm CLOCKS"):
        assert token in src, f"missing the {token!r} distinction"


def test_the_genetic_longevity_qc_row_is_not_called_biological_age():
    """"Biological age  100.0%  9/9" beside an unavailable PhenoAge said the
    clinical calculation had succeeded. Those 9 are longevity GENOTYPES."""
    src = Path("core/panel_callability.py").read_text()
    assert 'add("Biological age", _bioage)' not in src
    assert 'add("Genetic longevity proxy", _bioage)' in src


def test_the_qc_row_still_counts_longevity_variants():
    """Vacuity guard: the rename must not have changed what is counted."""
    import core.panel_callability as pc
    src = Path("core/panel_callability.py").read_text()
    i = src.index("def _bioage")
    assert "LONGEVITY_VARIANTS" in src[i:i + 300]
    del pc


# ── 15: renderer / model parity ───────────────────────────────────────────
def test_the_summary_line_names_the_model_and_the_caveat():
    from pipeline import _biological_age_summary_line as line
    ok = line({"clinical": {"advanced": {"biological_age": {
        "phenoage": 50.4, "chronological": 50, "accel": 0.4,
        "provenance_status": "PHENOAGE_CONDITIONAL_TEST",
        "synthetic_inputs": ["crp", "lymphocyte_pct"]}}}}, True)
    assert "Levine Phenotypic Age" in ok, "the model must be named"
    assert "CONDITIONAL TEST RESULT" in ok
    assert "crp" in ok and "lymphocyte_pct" in ok
    measured = line({"clinical": {"advanced": {"biological_age": {
        "phenoage": 41.2, "chronological": 44, "accel": -2.8,
        "provenance_status": "PHENOAGE_MEASURED"}}}}, True)
    assert "CONDITIONAL" not in measured, (
        "a measured result must not carry the synthetic caveat")


# ── the pipeline wiring itself ────────────────────────────────────────────
def test_the_pipeline_puts_cli_age_into_the_bloodwork_meta():
    """THE MUTANT THAT SURVIVED THE FIRST BATTERY.

    Every test above calls `compare_bloodwork` with its own meta, so
    deleting the pipeline's age wiring broke nothing. That is precisely the
    defect this whole file exists for -- the calculation was always correct
    and the value never reached it.
    """
    import argparse

    from pipeline import bloodwork_meta
    args = argparse.Namespace(age=50)
    assert bloodwork_meta(args, {"inferred_sex": "M"})["age"] == 50.0


def test_no_cli_age_leaves_the_key_absent_so_the_file_fallback_runs():
    """Writing None would satisfy `if "age" not in meta` and suppress the
    fallback -- a subtler version of the same bug."""
    import argparse

    from pipeline import bloodwork_meta
    meta = bloodwork_meta(argparse.Namespace(age=None), {"inferred_sex": "F"})
    assert "age" not in meta, "a None age must not occupy the key"
    assert meta["sex"] == "F"


def test_the_pipeline_actually_calls_the_builder():
    """A builder nothing calls wires nothing."""
    from pathlib import Path
    src = run_source()
    assert "_bw_meta = bloodwork_meta(args, qc_result)" in src
