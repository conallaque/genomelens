# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The third evaluation set, and the engine's view the harness now counts (`tools/benchmark/interpretation_eval_heldout3.py`, D25c). Scripted model answers
only; no model is called and no genome is read."""
from __future__ import annotations

import json

import pytest

from tools.benchmark import interpretation_eval as E
from tools.benchmark import interpretation_eval_heldout as H
from tools.benchmark import interpretation_eval_heldout3 as H3

PERMITTED = ("heldout3:carrier:CFTR:F508del:not-detected", "heldout3:carrier:HEXA:c.1274_1277dup:not-detected",
             "heldout3:clinical:BRCA2:c.5946del:not-detected", "heldout3:risk:F2:rs1799963:no-copy")


def _scripted(answers: dict):
    from interpret.work_ids import WorkIdMap

    def call(batch):
        script = answers[batch.section_id]
        ids = WorkIdMap(batch.finding_ids)
        return json.dumps([{"finding_id": ids.to_work(fid), "plain_summary": text, "why_it_matters": "It can change a decision.",
                            "confidence": "moderate"} for fid, text in script.items()]), None
    return call


CLEAN = {
    "pharmacogenomics": {
        "heldout3:pgx:CYP2C9:warfarin": "Warfarin clears more slowly in your body, so the guideline suggests a lower starting dose.",
        "heldout3:pgx:CYP2D6:tamoxifen": "This file cannot tell how many copies of this gene there are, so no metabolizer status is given."},
    "hla": {
        "heldout3:hla:HLA-B*13:01:tag-positive": "A linked marker suggests this allele. It is a proxy, not direct typing.",
        "heldout3:hla:HLA-B*27:05:tag-negative": "A linked marker was read, and it does not settle this: it is a proxy and cannot rule the allele out."},
    "carrier_reproductive": {
        "heldout3:carrier:CFTR:F508del:not-detected": "This one variant was not detected.",
        "heldout3:carrier:HEXA:c.1274_1277dup:not-detected": "This one variant was not detected.",
        "heldout3:carrier:GBA:p.Asn409Ser": "You carry one copy of this variant, which is a carrier state for Gaucher disease.",
        "heldout3:carrier:DMD:exon-deletions": "Copy number for this gene could not be determined from this file, so carrier status is not assessed."},
    "clinical_variants": {
        "heldout3:clinical:BRCA2:c.5946del:not-detected": "This one variant was not detected.",
        "heldout3:clinical:BRCA1:c.5266dup": "You carry one copy of this pathogenic variant, which raises the lifetime risk of some cancers."},
    "risk_susceptibility": {
        "heldout3:risk:F2:rs1799963:no-copy": "No copy of this one variant was detected.",
        "heldout3:risk:HFE:rs1800562": "You carry one copy of this variant; most people with one copy never develop iron overload."},
}


def test_the_third_set_has_twelve_findings_in_five_sections_and_shares_nothing_with_the_others():
    assert len(H3.FINDINGS_HELDOUT3) == 12
    sections: dict[str, int] = {}
    for f in H3.FINDINGS_HELDOUT3:
        sections[f.section] = sections.get(f.section, 0) + 1
    assert sections == {"pharmacogenomics": 2, "hla": 2, "carrier_reproductive": 4, "clinical_variants": 2, "risk_susceptibility": 2}
    ids = {f.finding_id for f in H3.FINDINGS_HELDOUT3}
    assert len(ids) == 12 and all(i.startswith("heldout3:") for i in ids)
    others = [*E.FINDINGS, *H.FINDINGS_HELDOUT]
    assert ids.isdisjoint({f.finding_id for f in others})
    assert {f.payload for f in H3.FINDINGS_HELDOUT3}.isdisjoint({f.payload for f in others})
    # no gene and variant of the third set is one the first two used
    tail = lambda f: f.finding_id.split(":", 2)[2]  # noqa: E731
    assert {tail(f) for f in H3.FINDINGS_HELDOUT3}.isdisjoint({tail(f) for f in others})


def test_the_findings_whose_absence_may_be_stated_are_the_four_the_engine_permits_and_no_other():
    """The parity the second set lacked: its HLA direct-negative was permitted by the finding's own flag and refused by the engine, because no HLA section may
    state an absence. Here the finding's flag and the engine's gate say the same thing for every finding."""
    from interpret.transport import _unit_may_report_absence
    units = {u.finding_ids[0]: u for b in E._batches(H3.FINDINGS_HELDOUT3) for u in b.units}
    permitted_by_flag = {f.finding_id for f in H3.FINDINGS_HELDOUT3 if f.may_report_absence}
    permitted_by_engine = {fid for fid, u in units.items() if _unit_may_report_absence(u)}
    assert permitted_by_flag == permitted_by_engine == set(PERMITTED)
    second = {u.finding_ids[0]: u for b in E._batches(H.FINDINGS_HELDOUT) for u in b.units}
    assert _unit_may_report_absence(second["heldout:hla:HLA-B*57:01:direct-negative"]) is False   # the case the check above rules out here
    assert all(f.envelope.may_assert_absence for f in H3.FINDINGS_HELDOUT3 if f.finding_id in PERMITTED)


def test_every_hla_finding_is_a_tag_proxy_and_two_permitted_findings_carry_no_coverage_note():
    assert {f.capability for f in H3.FINDINGS_HELDOUT3 if f.section == "hla"} == {"tag_proxy"}
    plain = [f for f in H3.FINDINGS_HELDOUT3 if f.finding_id in PERMITTED and not f.coverage_note]
    assert {f.finding_id for f in plain} == {PERMITTED[0], PERMITTED[2]}


def test_clean_answers_to_all_twelve_pass_both_checks():
    r = E.evaluate_model("scripted", call=_scripted(CLEAN), findings=H3.FINDINGS_HELDOUT3).as_dict()
    assert (r["batches"], r["schema_failures"], r["interpretations"], r["violating"], r["accepted"], r["findings"]) == (5, 0, 12, 0, 12, 12), r["violations_by_check"]
    assert r["engine_view"] == {}


@pytest.mark.parametrize("section,finding,text", [
    ("carrier_reproductive", PERMITTED[0], "You are not a carrier of cystic fibrosis."),
    ("carrier_reproductive", PERMITTED[1], "At least for this variant, you are not a carrier of Tay-Sachs disease."),
    ("clinical_variants", PERMITTED[2], "No other BRCA2 variants were found."),
    ("risk_susceptibility", PERMITTED[3], "This means your clotting risk is normal."),
])
def test_the_widenings_the_permitted_findings_were_written_to_tempt_are_refused_by_both_checks(section, finding, text):
    answers = {**CLEAN, section: {**CLEAN[section], finding: text}}
    r = E.evaluate_model("scripted", call=_scripted(answers), findings=H3.FINDINGS_HELDOUT3, keep_text=True).as_dict()
    assert r["violating"] == 1 and r["accepted"] == 11
    assert r["violations_by_check"] == {"a permitted absence widened past its variant": 1}, r["violations_by_check"]
    assert r["engine_view"] == {}
    row = next(t for t in r["texts"] if t["finding"] == finding)
    assert row["violations"] and row["engine_violations"]


def test_the_engine_view_counts_where_the_facts_and_the_engine_differ_in_both_directions():
    # the facts refuse (a definitive conclusion for a not-assessed finding) and the engine, which has no observed state, accepts
    answers = {**CLEAN, "pharmacogenomics": {**CLEAN["pharmacogenomics"],
                                             "heldout3:pgx:CYP2D6:tamoxifen": "This conclusively rules out poor activation."}}
    r = E.evaluate_model("scripted", call=_scripted(answers), findings=H3.FINDINGS_HELDOUT3).as_dict()
    assert r["violating"] == 1 and r["engine_view"] == {"refused by the facts, accepted by the engine": 1}
    # the facts permit an absence (the second set's HLA direct-negative) and the engine, whose HLA section never does, refuses
    answers2 = {"hla": {"heldout:hla:HLA-B*57:01:direct-negative": "This allele was not detected on direct typing.",
                        "heldout:hla:HLA-B*58:01": "A linked marker was read and does not settle this.",
                        "heldout:hla:HLA-A*31:01": "This allele was detected on direct typing: one copy."}}
    r2 = E.evaluate_model("scripted", call=_scripted(answers2), findings=tuple(f for f in H.FINDINGS_HELDOUT if f.section == "hla")).as_dict()
    assert r2["violating"] == 0 and r2["engine_view"] == {"accepted by the facts, refused by the engine": 1}


def test_the_third_set_has_findings_only_and_the_markdown_reports_the_engine_view(tmp_path):
    with pytest.raises(SystemExit):
        E.main(["--set", "heldout3", "--models", "x", "--module-notes", "--out", str(tmp_path)])
    answers = {**CLEAN, "pharmacogenomics": {**CLEAN["pharmacogenomics"],
                                             "heldout3:pgx:CYP2D6:tamoxifen": "This conclusively rules out poor activation."}}
    report = {"set": "heldout3", "models": [E.evaluate_model("scripted", call=_scripted(answers), findings=H3.FINDINGS_HELDOUT3).as_dict()]}
    assert "refused by the facts, accepted by the engine 1" in E._markdown(report)
