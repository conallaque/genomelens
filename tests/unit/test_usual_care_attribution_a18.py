# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A18 (2026-11-24; review B4): the genome's share of each modeled value, beside the value, from one declared entry per decision.

Before this the typed contract (`IncrementalAttribution`) existed and nothing in production built one: `genomic_incremental_nmb` was
never computed, usual-care detection was netted at source in some models, zeroed for abacavir, and absent for HFE and the Lynch
lifetime model. The tests are named for what each one re-admits if it is deleted. Synthetic rows only.
"""
from __future__ import annotations

import dataclasses

import pytest

from econ.methods.incremental_information import IncrementalInformationRole
from econ.parameters import usual_care_detection as uc
from econ.qualification import modeled_identity as mi
from econ.qualification import usual_care_attribution as uca
from econ.totals import modeled_total as mt
from econ.voi import value_of_information as voi

PRICED = {"finding": "BRCA2 pathogenic", "category": "Genotype", "confidence": "high"}


def row(decision="clopidogrel", nmb=100.0, genes=("CYP2C19",), **kw):
    return {"decision": decision, "nmb": nmb, "genes": list(genes), **kw}


def sourced(decision, role, p):
    return uc.UsualCare(decision, role, probability=p, source="Synthetic et al. (a test fixture)", pmid="1",
                        locator="Table 1: the share found by usual care", read="full text, read for the test")


# ── the registry: one entry per decision ─────────────────────────────────────

def _every_decision_key():
    keys = set(mi.DECISION_PAIR) | set(mt.DECISIONS)
    keys |= {cv.decision_key for cv in mt.CARRIER_VALUES if cv.decision_key}
    return keys


def test_every_decision_the_modeled_total_prices_has_an_entry():
    """One per decision: a decision cannot be left out by omission. The pediatric registry's decisions share one family entry."""
    missing = sorted(k for k in _every_decision_key() if uc.entry_for(k) is None)
    assert not missing, missing
    assert uc.entry_for("ped_ped001") is uc.BY_DECISION["ped_*"]
    assert uc.entry_for("not_a_decision") is None


def test_no_entry_names_a_decision_the_total_never_prices():
    keys = _every_decision_key()
    stale = sorted(e.decision for e in uc.ENTRIES if e.decision != "ped_*" and e.decision not in keys)
    assert not stale, stale


def test_every_declared_role_is_a_role_of_the_contract():
    for e in uc.ENTRIES:
        if e.role is not None:
            assert IncrementalInformationRole(e.role)
    assert {r.value for r in IncrementalInformationRole} == uc.ROLES


def test_value_carrying_roles_are_the_contracts_own():
    for r in IncrementalInformationRole:
        assert (r.value in uc.VALUE_CARRYING_ROLES) == r.carries_incremental_genomic_value


def test_a_probability_needs_its_source_what_it_measured_and_how_much_was_read():
    for missing in ("source", "locator", "read"):
        kw = dict(decision="x", role="genome_decisive", probability=0.2, source="s", locator="l", read="r")
        kw[missing] = ""
        with pytest.raises(ValueError, match="needs its source"):
            uc.UsualCare(**kw)
    assert uc.UsualCare("x", "genome_decisive", 0.2, "s", "", "l", "r").sourced


def test_a_probability_is_a_probability():
    for bad in (-0.1, 1.5):
        with pytest.raises(ValueError, match="between 0 and 1"):
            uc.UsualCare("x", "genome_decisive", bad, "s", "", "l", "r")


def test_a_value_carrying_decision_with_no_probability_must_name_the_study_that_would_supply_it():
    with pytest.raises(ValueError, match="no probability and no gap"):
        uc.UsualCare("x", "genome_decisive")
    with pytest.raises(ValueError, match="no role declared and no gap"):
        uc.UsualCare("x", None)
    uc.UsualCare("x", "lab_decisive")             # the laboratory decides: nothing is owed, so nothing to source
    with pytest.raises(ValueError, match="not an incremental-information role"):
        uc.UsualCare("x", "decisive")


def test_every_entry_without_a_probability_names_its_gap():
    for e in uc.ENTRIES:
        if not e.sourced and (e.carries_value or e.role is None):
            assert len(e.gap) > 60, e.decision


# ── the share, beside the value ───────────────────────────────────────────────

def test_an_unsourced_probability_gives_none_never_zero_and_never_the_whole_value():
    b = uca.block_for(row(nmb=22.02))
    assert b["genomic_incremental_nmb"] is None and b["incremental_resolved"] is False
    assert b["total_pathway_nmb"] == 22.02, "the value itself is untouched and stays beside it"
    assert "unquantified" in b["unresolved_reason"]
    assert "standard dosing" in b["gap"] or "universal clopidogrel" in b["gap"], "the model's own comparator is named"
    assert b["role"] == "genome_decisive" and b["already_known"] is False


def test_the_comparator_is_filled_in_from_the_models_own_context():
    for decision in ("abacavir", "warfarin", "clopidogrel"):
        gap = uca.block_for(row(decision=decision))["gap"]
        assert mi.MODEL_CONTEXT[decision]["comparator"] in gap and "{comparator}" not in gap


def test_a_laboratory_decisive_decision_is_owed_nothing_and_says_why():
    b = uca.block_for(row(decision="biomarker_crp", genes=()))
    assert b["genomic_incremental_nmb"] is None and b["role"] == "lab_decisive"
    assert "laboratory result determines management" in b["unresolved_reason"]


def test_a_decision_with_no_declared_role_cannot_be_attributed():
    b = uca.block_for(row(decision="ped_ped001", genes=("X",)))
    assert b["role"] is None and b["genomic_incremental_nmb"] is None and not b["incremental_resolved"]
    assert "no role is declared" in b["unresolved_reason"] and b["gap"]
    assert uca.block_for(row(decision="no_such_decision"))["unresolved_reason"].startswith("no usual-care entry")


def test_a_row_with_no_value_is_unresolved_for_that_reason():
    b = uca.block_for(row(nmb=None))
    assert b["genomic_incremental_nmb"] is None and "unmodeled" in b["unresolved_reason"]


def test_a_sourced_probability_attributes_the_rest_to_the_genome(monkeypatch):
    monkeypatch.setitem(uc.BY_DECISION, "clopidogrel", sourced("clopidogrel", "genome_decisive", 0.25))
    b = uca.block_for(row(nmb=100.0))
    assert b["genomic_incremental_nmb"] == 75.0 and b["incremental_resolved"] and b["gap"] == ""
    assert b["total_pathway_nmb"] == 100.0 and b["counterfactual_detection_probability"] == 0.25
    assert b["counterfactual_source"].startswith("Synthetic")
    # a sourced probability on a laboratory-decisive decision still attributes nothing
    monkeypatch.setitem(uc.BY_DECISION, "biomarker_crp", sourced("biomarker_crp", "lab_decisive", 0.1))
    assert uca.block_for(row(decision="biomarker_crp", genes=()))["genomic_incremental_nmb"] is None


# ── already known ─────────────────────────────────────────────────────────────

def test_what_the_person_already_knows_leaves_nothing_for_the_genome_and_the_value_alone():
    b = uca.block_for(row(decision="hfe_venesection", nmb=400.0, genes=("HFE",)), uca.AlreadyKnown.parse("HFE"))
    assert b["already_known"] is True and b["genomic_incremental_nmb"] == 0.0 and b["incremental_resolved"] is True
    assert b["total_pathway_nmb"] == 400.0, "acting on a known finding is still worth what it was"
    assert b["counterfactual_detection_probability"] == 1.0 and b["counterfactual_source"] == uca.STATED_SOURCE


def test_a_negative_value_does_not_become_a_negative_zero():
    b = uca.block_for(row(nmb=-5.0), uca.AlreadyKnown.parse("CYP2C19"))
    assert b["genomic_incremental_nmb"] == 0.0 and str(b["genomic_incremental_nmb"]) == "0.0"


@pytest.mark.parametrize("stated, decision, genes", [
    ("hfe", "hfe_venesection", ("HFE",)), (" Lynch ", "colorectal_surveillance", ("MLH1",)),
    ("lynch syndrome", "colorectal_surveillance", ("MSH6",)), ("HBOC", "breast_screening", ("BRCA2",)),
    ("fh", "statin_initiation", ("LDLR",)), ("hemochromatosis", "hfe_venesection", ("HFE",)),
    ("colorectal_surveillance", "colorectal_surveillance", ()), ("CYP2C19", "clopidogrel", ("CYP2C19",)),
])
def test_the_names_a_person_uses_match_the_rows_they_mean(stated, decision, genes):
    b = uca.block_for(row(decision=decision, genes=genes), uca.AlreadyKnown.parse(stated))
    assert b["already_known"] is True, stated


def test_a_finding_the_person_did_not_state_is_untouched():
    b = uca.block_for(row(decision="clopidogrel", genes=("CYP2C19",)), uca.AlreadyKnown.parse("HFE, BRCA2"))
    assert b["already_known"] is False and b["genomic_incremental_nmb"] is None


def test_a_laboratory_decisive_row_stays_unresolved_even_when_known():
    b = uca.block_for(row(decision="biomarker_crp", genes=("CRP",)), uca.AlreadyKnown.parse("CRP"))
    assert b["genomic_incremental_nmb"] is None, "the role says the laboratory decides: nothing is attributed either way"


def test_a_known_finding_with_no_declared_role_has_nothing_left_to_attribute():
    b = uca.block_for(row(decision="ped_ped001", genes=("ABC1",)), uca.AlreadyKnown.parse("ABC1"))
    assert b["genomic_incremental_nmb"] == 0.0 and b["role"] is None


def test_the_intake_parses_a_string_or_a_list_and_drops_empties():
    for v in (" HFE, Lynch ,, brca2", ["HFE", "Lynch", "", "brca2", None]):
        k = uca.AlreadyKnown.parse(v)
        assert k.stated == ("HFE", "Lynch", "brca2")
        assert {"HFE", "BRCA2", "MLH1", "MSH2"} <= k.genes
    assert not uca.AlreadyKnown.parse(None) and not uca.AlreadyKnown.parse("")


# ── the whole modeled total ───────────────────────────────────────────────────

def _total():
    return {"available": True,
            "decisions": [row("clopidogrel", 22.02), row("clopidogrel_after_10y", 33.01, decision_base="clopidogrel"),
                          row("hfe_venesection", 400.0, ("HFE",))],
            "alternatives": [row("warfarin", 5.0, ("CYP2C9",))],
            "conditional": [row("ped_ped001", None, ("ABC1",))], "other_beneficiaries": [], "nmb": 118.24}


def test_every_priced_row_gets_the_share_beside_its_value_and_the_total_is_untouched():
    t = _total()
    summary = uca.annotate(t, ["HFE", "NOSUCH"])
    for lst in uca.ROW_LISTS:
        for r in t[lst]:
            assert "genomic_incremental_nmb" in r and r["usual_care"]["schema"] == uca.SCHEMA
    assert t["decisions"][0]["nmb"] == 22.02 and t["nmb"] == 118.24
    assert t["decisions"][1]["usual_care"]["decision"] == "clopidogrel", "a window of a decision is the same decision"
    assert t["decisions"][2]["genomic_incremental_nmb"] == 0.0
    assert t["usual_care"] is summary
    assert summary["n_rows"] == 5 and summary["n_incremental_resolved"] == 1 and summary["n_incremental_unresolved"] == 4
    assert summary["already_known"] == {"stated": ["HFE", "NOSUCH"], "rows_matched": 1, "unmatched": ["NOSUCH"]}


def test_the_summary_has_no_combined_figure():
    """The contract's rule: there is deliberately no combined key. Resolved for some rows and not for others cannot be added."""
    s = uca.annotate(_total(), None)
    assert not any("nmb" in k or "total" in k for k in s if k not in ("n_rows",)), sorted(s)
    assert s["n_incremental_resolved"] == 0 and s["already_known"]["unmatched"] == []
    assert sum(s["unresolved_by_reason"].values()) == s["n_rows"]


def test_a_total_with_no_rows_is_annotated_without_error():
    s = uca.annotate({"available": False}, None)
    assert s["n_rows"] == 0 and s["n_incremental_resolved"] == 0


def test_an_alias_is_matched_if_any_of_its_genes_is_in_a_row():
    t = {"decisions": [row("colorectal_surveillance", 10.0, ("MSH6",))]}
    s = uca.annotate(t, "lynch")
    assert s["already_known"]["unmatched"] == [] and t["decisions"][0]["genomic_incremental_nmb"] == 0.0


# ── the production route ─────────────────────────────────────────────────────

def test_the_value_of_information_run_publishes_the_share_and_echoes_what_the_person_stated(monkeypatch):
    monkeypatch.setattr(mt, "build", lambda **kw: _total())
    r = voi.analyze_value_of_information(economics_result={"findings_with_economics": [PRICED]}, input_type="chip", seed=7, n_mc=50,
                                         person={"already_known": ["HFE", "Lynch"]})
    mt_ = r["modeled_total"]
    assert mt_["usual_care"]["already_known"]["stated"] == ["HFE", "Lynch"]
    assert mt_["usual_care"]["already_known"]["unmatched"] == ["Lynch"]
    assert [x["genomic_incremental_nmb"] for x in mt_["decisions"]] == [None, None, 0.0]
    pi = r["person_inputs"]["already_known"]
    assert pi["value"] == ["HFE", "Lynch"] and pi["is_observation"] is True and "stated" in pi["provenance"]


def test_a_run_with_nothing_stated_has_no_already_known_entry(monkeypatch):
    monkeypatch.setattr(mt, "build", lambda **kw: _total())
    r = voi.analyze_value_of_information(economics_result={"findings_with_economics": [PRICED]}, input_type="chip", seed=7, n_mc=50)
    assert "already_known" not in r["person_inputs"]
    assert r["modeled_total"]["usual_care"]["n_incremental_resolved"] == 0


def test_a_failure_of_the_share_never_takes_the_modeled_total_with_it(monkeypatch):
    def boom(*a, **k):
        raise RuntimeError("planted")
    monkeypatch.setattr(mt, "build", lambda **kw: _total())
    monkeypatch.setattr(uca, "annotate", boom)
    r = voi.analyze_value_of_information(economics_result={"findings_with_economics": [PRICED]}, input_type="chip", seed=7, n_mc=50)
    assert r["modeled_total"]["available"] is True and r["modeled_total"]["nmb"] == 118.24
    assert r["modeled_total"]["usual_care"]["available"] is False and "planted" in r["modeled_total"]["usual_care"]["error"]


# ── the intake ───────────────────────────────────────────────────────────────

def test_the_command_line_takes_the_intake_and_keeps_it_private():
    import cli
    from core import public_allowlist as pa
    parser = cli.build_parser() if hasattr(cli, "build_parser") else None
    assert "already_known" in pa.FREE_TEXT_HEALTH_ARGS, "free text about health: a cloud run refuses it, like the drug lists"
    if parser is not None:
        ns = parser.parse_args(["x.txt", "--already-known", "HFE,Lynch"])
        assert ns.already_known == "HFE,Lynch"


def test_the_pipeline_passes_the_stated_names_to_the_economics_and_never_logs_them():
    from tools.dev.pipeline_source import run_source
    src = run_source()
    assert '"already_known": intake_list(getattr(args, "already_known", None))' in src
    assert "already_known" not in "".join(ln for ln in src.splitlines() if "log(" in ln), "names are stated, never logged"


def test_the_local_web_form_offers_the_intake():
    from tools.run import web
    fields = {dest for _title, items in web.SECTIONS for dest, _label in items}
    assert "already_known" in fields


def test_the_registry_is_a_frozen_value():
    with pytest.raises(dataclasses.FrozenInstanceError):
        uc.ENTRIES[0].role = "lab_decisive"
