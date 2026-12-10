# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A3 (2026-11-22): `enforce_no_overclaim` installed on the report path.

The gate was built and tested with no production caller, while the six-page report and the summary pages said
every input carried its source. Now:

- each of those sentences prints only when the gate passes on what it speaks for, the itemized inputs of the
  modeled values: every input states an evidence tier, none is left unresolved, and every input that is not an
  assumption cites its source; otherwise the page says how many fall short;
- a page with nothing to speak for makes no claim;
- found while installing it: the parametric table carried no tier, so 3 of the 7 findings on the synthetic
  golden genome reached the payload with an empty one. Each parametric row now carries the tier
  `resolve_tier` gives it, and a default on any of its bases makes it an assumption, never `derived`.

SYNTHETIC INPUTS ONLY, plus the public presentation fixtures.
"""
from __future__ import annotations

import contextlib
import copy
import gzip
import io
import json
from pathlib import Path

import pytest

import econ.health_economics as he
import econ.value_of_information as voi
from econ.qualification.finding_provenance import (
    ASSUMPTION,
    DERIVED,
    FINDING_TIERS,
    UNRESOLVED,
    ProvenanceClaimError,
    audit,
    enforce_no_overclaim,
    gated_claim,
    resolve_tier,
)
from report import economic_opportunity as eo
from report import economic_report as er
from report.payload import FindingEconomics, build_report_payload
from report.public_export import payload_from_json

CLAIM = "Each input carries its source and evidence tier; each assumption is named."
FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"


def _fixture(name: str):
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


def _gate(rows):
    return gated_claim(rows, CLAIM, noun="inputs", require_sources=True)


# ── the gate ─────────────────────────────────────────────────────────────
def test_the_claim_passes_when_every_input_shows_its_tier_and_source():
    rows = [{"provenance_tier": "published", "source": "PMID 1"}, {"provenance_tier": "derived", "source": "Table 2"},
            {"provenance_tier": "assumption"}]
    assert _gate(rows) == CLAIM


def test_an_input_with_no_tier_withholds_the_claim_and_says_how_many():
    rows = [{"provenance_tier": "derived", "source": "x"}, {"provenance_tier": "", "display_name": "a"},
            {"display_name": "b"}]
    out = _gate(rows)
    assert out != CLAIM
    assert out.startswith("2 of 3 inputs in this report carry no evidence tier")


def test_an_unresolved_or_uncited_input_withholds_a_claim_that_names_sources():
    """The tier half alone lets `unresolved` through; a sentence that says "its source" may not."""
    unresolved = [{"provenance_tier": "published", "source": "x"}, {"provenance_tier": "unresolved"}]
    uncited = [{"provenance_tier": "published", "source": "x"}, {"provenance_tier": "derived", "source": ""}]
    for rows in (unresolved, uncited):
        out = _gate(rows)
        assert out.startswith("1 of 2 inputs in this report are unresolved or cite no source"), out
    # without `require_sources`, the gate is enforce_no_overclaim's: every record states a tier
    assert gated_claim(unresolved, CLAIM) == CLAIM


def test_nothing_to_speak_for_makes_no_claim():
    assert _gate([]) == "" and _gate(None) == ""
    with pytest.raises(ProvenanceClaimError):
        enforce_no_overclaim([], claims_complete=True)    # the gate never calls an empty set complete


def test_the_gate_reads_payload_records_as_well_as_dicts():
    recs = [FindingEconomics(display_name="a", provenance_tier="derived"),
            FindingEconomics(display_name="b", provenance_tier="")]
    a = audit(recs)
    assert a["total"] == 2 and a["unset"] == 1 and a["unset_examples"] == ["b"]
    assert gated_claim(recs[:1], CLAIM) == CLAIM


# ── the producer: parametric rows carry the rule's tier ──────────────────
_OWN = {"penetrance_basis": "gene_specific", "rrr_basis": "gene_specific", "qaly_basis": "curated_finding_specific",
        "intervention_basis": "protocol_schedule_in_window"}


@pytest.mark.parametrize("row,tier", [
    ({**_OWN, "econ_inert": True, "refusal_reason": "duplicate of a priced route"}, UNRESOLVED),
    ({**_OWN, "pgx_basis": "generic_fallback"}, ASSUMPTION),
    ({**_OWN, "intervention_basis": "registry_default_no_gene_specific_cost"}, ASSUMPTION),
    ({**_OWN, "rrr_basis": "model_default_no_measured_effect"}, ASSUMPTION),
    ({**_OWN, "penetrance_basis": "model_default_uncited_assumption"}, ASSUMPTION),
    (_OWN, DERIVED),
])
def test_a_parametric_row_takes_the_tier_its_bases_support(row, tier):
    out = voi._row_provenance(row)
    assert out["provenance_tier"] == tier and out["provenance_basis"]


def test_other_bases_leave_existing_callers_unchanged():
    assert resolve_tier(pricing_path="voi_parametric") == resolve_tier(pricing_path="voi_parametric", other_bases=())
    assert resolve_tier(pricing_path="voi_parametric",
                        other_bases=("model_default_no_measured_effect",))[0] == ASSUMPTION


def _clinvar_run():
    """One synthetic ClinVar BRCA2 row through the production chain (as test_audit_regressions_round7 does)."""
    from risk.clinical_variants import _classify
    v = {"chrom": "1", "pos": 100, "ref": "C", "alt": "T", "gene": "BRCA2", "condition": "", "significance": "Pathogenic",
         "stars": 2, "vc": "SNV", "is_vus": False, "zygosity": "heterozygous"}
    person = {"sex": "female", "age": 45.0}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify([v], 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)
    return econ, r


def test_every_parametric_row_and_payload_finding_carries_a_tier():
    econ, r = _clinvar_run()
    rows = r.get("nmb_rows") or []
    assert rows, "vacuous: the parametric table is empty"
    assert all(x.get("provenance_tier") in FINDING_TIERS for x in rows), [x.get("provenance_tier") for x in rows]
    p = build_report_payload(econ, r, None)
    assert p.findings, "vacuous: the payload has no findings"
    a = audit(p.findings)
    assert a["unset"] == 0, a["unset_examples"]


# ── the pages ────────────────────────────────────────────────────────────
def test_summary_page_five_gates_its_provenance_line():
    good = eo._page5(False, [{"provenance_tier": "published", "source": "PMID 1"}])
    assert "Each input carries its source; each assumption is named on its row." in good
    bad = eo._page5(False, [{"provenance_tier": "published", "source": "PMID 1"}, {"provenance_tier": ""}])
    assert "Each input carries its source" not in bad
    assert "1 of 2 inputs in this report carry no evidence tier" in bad
    assert "<li></li>" not in eo._page5(False, [])


def test_the_six_page_report_keeps_the_claim_where_every_input_shows_it():
    p = _fixture("hu4AE0F2")
    assert CLAIM in er.render_economic_report(p, "hu4AE0F2")


def _first_input(payload) -> dict:
    m = eo.opportunity_items(payload)
    for i in er._valued(m):
        ins = er._decision_record(m, i).get("inputs")
        if ins:
            return ins[0]     # the payload's own object: an edit reaches the renderer
    raise AssertionError("vacuous: no valued item with itemized inputs")


@pytest.mark.parametrize("edit,shortfall", [
    ({"tier": ""}, "carry no evidence tier"),
    ({"tier": "derived", "citation": ""}, "are unresolved or cite no source"),
])
def test_the_six_page_report_withholds_the_claim_when_an_input_cannot_show_it(edit, shortfall):
    p = copy.deepcopy(_fixture("hu4AE0F2"))
    _first_input(p).update(edit)
    h = er.render_economic_report(p, "hu4AE0F2")
    assert CLAIM not in h
    assert shortfall in h


def test_a_report_with_nothing_itemized_makes_no_claim():
    p = _fixture("huB74692")
    h = er.render_economic_report(p, "huB74692")
    assert h, "vacuous: the report was not rendered"
    assert CLAIM not in h and "carry no evidence tier" not in h
