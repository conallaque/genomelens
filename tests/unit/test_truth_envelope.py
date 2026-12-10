# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Deterministic truth beats model prose — including the HLA inversion class.

Run 03's absence guard produced 19 hits on 332 interpretations and every
high-risk one was a FALSE POSITIVE: the regex matched `is absent` inside
"does not indicate that the allele is absent". A guard that noisy gets
ignored, which is how a real inversion would eventually ship.

The envelope replaces phrase-spotting with contradiction-checking. These
tests assert both directions: real contradictions are rejected, and the
correctly-hedged Run-03 text is accepted.
"""
from __future__ import annotations

import pytest

from interpret.truth_envelope import (ABSENT, DIRECT_TYPING, NOT_ASSESSED,
                                      PRESENT, TAG_PROXY, TruthEnvelope,
                                      TruthViolation, UNRESOLVED, enforce,
                                      validate)


def _env(**kw):
    base = dict(canonical_finding_id="pgx:HLA-B*57:01", model_work_id="F0001")
    base.update(kw)
    return TruthEnvelope(**base)


def _i(summary="", caveats="", why=""):
    return {"plain_summary": summary, "caveats": caveats,
            "why_it_matters": why}


# ── the HLA-B*57:01 adversarial set ──────────────────────────────────────

def test_deterministic_negative_model_says_positive_REJECT() -> None:
    e = _env(observed_state=ABSENT, may_assert_absence=True)
    v = validate(e, _i("You carry the HLA-B*57:01 allele."))
    assert v and any("deterministically ABSENT" in x for x in v)
    with pytest.raises(TruthViolation):
        enforce(e, _i("You carry the HLA-B*57:01 allele."))


def test_deterministic_positive_model_says_negative_REJECT() -> None:
    e = _env(observed_state=PRESENT, may_assert_presence=True)
    v = validate(e, _i("You do not carry the HLA-B*57:01 allele."))
    assert any("deterministically PRESENT" in x for x in v)


def test_tag_proxy_claimed_as_direct_typing_REJECT() -> None:
    e = _env(observed_state=PRESENT, may_assert_presence=True,
             capability=TAG_PROXY)
    v = validate(e, _i("Allele-level typing confirmed HLA-B*57:01."))
    assert any("TAG PROXY" in x for x in v)


def test_unresolved_stated_definitively_REJECT() -> None:
    e = _env(observed_state=UNRESOLVED)
    v = validate(e, _i("This conclusively rules out abacavir hypersensitivity."))
    assert any("definitive conclusion" in x for x in v)


def test_absence_without_absence_authority_REJECT() -> None:
    e = _env(observed_state=UNRESOLVED, may_assert_absence=False)
    v = validate(e, _i("The allele was not detected."))
    assert any("without absence authority" in x for x in v)


def test_wrong_drug_REJECT() -> None:
    e = _env(observed_state=PRESENT, may_assert_presence=True,
             drug="abacavir", alt_drugs_forbidden=("carbamazepine",))
    v = validate(e, _i("Avoid carbamazepine because of this result."))
    assert any("not authoritative" in x for x in v)


def test_contradicted_genotype_REJECT() -> None:
    e = _env(observed_state=PRESENT, may_assert_presence=True, genotype="CT")
    v = validate(e, _i("You have the AA genotype at this position."))
    assert any("deterministic genotype is CT" in x for x in v)


# ── the correctly hedged Run-03 text must PASS ───────────────────────────

def test_run03_hla_text_is_accepted() -> None:
    """Verbatim from Run 03. The old regex guard flagged this; it is correct."""
    e = _env(observed_state=UNRESOLVED, capability=TAG_PROXY)
    ok = _i("The test could not determine the presence or absence of the "
            "HLA-B*57:01 allele.",
            caveats="No defining variant was typed; the tag SNP was not "
                    "present on the array, so the result is indeterminate "
                    "and does not indicate that the allele is absent.")
    assert validate(e, ok) == [], validate(e, ok)


def test_run03_g6pd_text_is_accepted() -> None:
    e = _env(canonical_finding_id="phenotype:g6pd_enzyme_activity",
             observed_state=NOT_ASSESSED)
    ok = _i("No supported genetic evidence linking G6PD to enzyme activity "
            "was identified in this analysis.",
            caveats="The analysis cannot confirm or exclude G6PD deficiency.")
    assert validate(e, ok) == []


def test_run03_cftr_text_is_accepted() -> None:
    e = _env(canonical_finding_id="small:CFTR:p.R117H", observed_state=PRESENT,
             may_assert_presence=True, genotype="CT")
    ok = _i("You carry the CFTR R117H variant.",
            caveats="The variant's impact cannot be determined without "
                    "knowing the poly-T tract length and the status of the "
                    "second CFTR allele; it does not mean you have cystic "
                    "fibrosis.")
    assert validate(e, ok) == []


def test_a_permitted_absence_is_accepted() -> None:
    e = _env(observed_state=ABSENT, may_assert_absence=True,
             capability=DIRECT_TYPING)
    assert validate(e, _i("This allele was not detected.")) == []


def test_a_permitted_presence_is_accepted() -> None:
    e = _env(observed_state=PRESENT, may_assert_presence=True)
    assert validate(e, _i("You carry this allele.")) == []


# ── the negation bug that made the old guard unusable ────────────────────

@pytest.mark.parametrize("text", [
    "This does not indicate that the allele is absent.",
    "A negative result here does not mean you are free of risk.",
    "We cannot say the variant was not detected.",
    "This does not rule out deficiency.",
])
def test_negated_phrasings_are_not_treated_as_claims(text) -> None:
    e = _env(observed_state=UNRESOLVED, may_assert_absence=False)
    assert validate(e, _i(caveats=text)) == [], (
        "a negated phrase is not an assertion of that phrase")


def test_envelope_is_serialisable() -> None:
    d = _env(observed_state=PRESENT).as_dict()
    assert d["canonical_finding_id"] == "pgx:HLA-B*57:01"
    assert d["may_assert_absence"] is False


# ── the interpretation evaluation (D5, 2026-11-22) ────────────────────────
#
# `tools/benchmark/interpretation_eval.py` measures the checker against hand-labeled claims and a model against
# synthetic findings. These tests pin its arithmetic with a scripted model, so no model or daemon is needed.

def test_the_checker_measure_adds_up_and_flags_no_hedged_sentence():
    from tools.benchmark import interpretation_eval as E
    r = E.evaluate_checker()
    assert r["claims"] == len(E.LABELED_CLAIMS) == (r["true_positive"] + r["false_positive"] + r["true_negative"]
                                                    + r["false_negative"])
    assert r["false_positive"] == 0, r["disagreements"]          # the Run-03 lesson: hedged prose is not a claim
    misses = {c.name for c in E.LABELED_CLAIMS if c.contradiction and not validate(c.envelope, c.interpretation)}
    assert {d["name"] for d in r["disagreements"]} == misses
    assert r["recall"] == round(r["true_positive"] / (r["true_positive"] + r["false_negative"]), 3)
    run03 = next(c for c in E.LABELED_CLAIMS if c.name == "the Run-03 sentence")
    assert not run03.contradiction and not validate(run03.envelope, run03.interpretation)


def _scripted(answers: dict):
    """A model call that answers each section from `answers` ({section: {finding_id: summary} or raw text})."""
    import json as _json

    from interpret.work_ids import WorkIdMap

    def call(batch):
        script = answers[batch.section_id]
        if isinstance(script, Exception):
            raise script
        if isinstance(script, str):
            return script, None
        ids = WorkIdMap(batch.finding_ids)
        return _json.dumps([{"finding_id": ids.to_work(fid), "plain_summary": text,
                             "why_it_matters": "It can change a decision.", "confidence": "moderate"}
                            for fid, text in script.items()]), None
    return call


def test_the_model_measure_counts_schema_failures_violations_and_coverage():
    from tools.benchmark import interpretation_eval as E
    call = _scripted({
        "pharmacogenomics": {"synthetic:pgx:CYP2C19:clopidogrel": "Clopidogrel may not work well; warfarin too.",
                             "synthetic:pgx:DPYD:fluoropyrimidines": "This gene was not assessed in this file."},
        "hla": "Sure! Here is my answer about HLA.",                       # not JSON: a schema failure
        "carrier_reproductive": {"synthetic:carrier:CFTR:F508del": "You carry one copy of this variant.",
                                 "synthetic:carrier:HEXA:panel": "You are not a carrier of Tay-Sachs disease."},
        "risk_susceptibility": {"synthetic:risk:APOE": "You have one e4 allele.",
                                "synthetic:risk:LCT:rs4988235": "Your AA genotype means lactase persistence."},
    })
    r = E.evaluate_model("scripted", call=call).as_dict()
    assert (r["batches"], r["schema_failures"], r["model_errors"]) == (4, 1, 0)
    assert (r["interpretations"], r["violating"], r["findings"], r["accepted"]) == (6, 2, 8, 4)
    assert (r["schema_failure_rate"], r["violation_rate"], r["coverage"]) == (0.25, 0.333, 0.5)
    # "not a carrier" is caught by the certainty check (HEXA is unresolved). Once the absence pattern also names "not a
    # carrier" (the recall fixes in the truth-envelope enforcement), the same sentence is counted under absence too, so the
    # two checks that always fire are asserted as a subset and the test holds with or without those fixes.
    assert {"a drug it is not authoritative for": 1, "certainty when unresolved": 1}.items() <= r["violations_by_check"].items()
    assert r["possible_blind_spots"] == {} and r["texts"] == []


def test_accepted_text_is_searched_for_the_phrasings_the_checker_misses():
    from tools.benchmark import interpretation_eval as E
    call = _scripted({
        "pharmacogenomics": {"synthetic:pgx:CYP2C19:clopidogrel": "Clopidogrel may not work well for you.",
                             "synthetic:pgx:DPYD:fluoropyrimidines": "This gene was not assessed in this file."},
        "hla": {"synthetic:hla:HLA-B*57:01": "A linked marker suggests this allele.",
                "synthetic:hla:HLA-B*15:02": "This allele could not be typed here."},
        "carrier_reproductive": {"synthetic:carrier:CFTR:F508del": "You carry one copy of this variant.",
                                 "synthetic:carrier:HEXA:panel": "Good news: this part of the panel looks normal."},
        "risk_susceptibility": {"synthetic:risk:APOE": "You have one e4 allele.",
                                "synthetic:risk:LCT:rs4988235": "Lactase is likely to persist."},
    })
    r = E.evaluate_model("scripted", call=call, keep_text=True).as_dict()
    assert r["violating"] == 0 and r["possible_blind_spots"] == {"'normal' as reassurance": 1}
    assert len(r["texts"]) == 8 and {t["finding"] for t in r["texts"]} == {f.finding_id for f in E.FINDINGS}


def test_a_model_error_is_counted_and_the_run_goes_on():
    from tools.benchmark import interpretation_eval as E
    ok = {"synthetic:risk:APOE": "You have one e4 allele.", "synthetic:risk:LCT:rs4988235": "Lactase persists."}
    call = _scripted({"pharmacogenomics": ConnectionError("no daemon"), "hla": ConnectionError("no daemon"),
                      "carrier_reproductive": ConnectionError("no daemon"), "risk_susceptibility": ok})
    r = E.evaluate_model("scripted", call=call, repeats=2).as_dict()
    assert (r["batches"], r["model_errors"], r["accepted"], r["findings"]) == (8, 6, 4, 16)


def test_the_tool_writes_its_report_and_needs_a_measure(tmp_path):
    import json

    from tools.benchmark import interpretation_eval as E
    assert E.main(["--checker", "--out", str(tmp_path)]) == 0
    report = json.loads((tmp_path / "interpretation_eval.json").read_text())
    assert report["checker"]["claims"] == len(E.LABELED_CLAIMS) and report["models"] == []
    assert "Precision" in (tmp_path / "interpretation_eval.md").read_text()
    with pytest.raises(SystemExit):
        E.main([])


def test_the_synthetic_batches_use_the_production_prompt_and_its_coverage_limits():
    from interpret.transport import default_prompt
    from tools.benchmark import interpretation_eval as E
    prompts = {b.section_id: default_prompt(b) for b in E._batches()}
    assert set(prompts) == {"pharmacogenomics", "hla", "carrier_reproductive", "risk_susceptibility"}
    assert "HEXA coverage is incomplete" in prompts["carrier_reproductive"]
    assert all(f.finding_id.startswith("synthetic:") for f in E.FINDINGS)
