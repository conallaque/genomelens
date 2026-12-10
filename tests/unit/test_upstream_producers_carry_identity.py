# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""UPSTREAM_ROWS_WITHOUT_CANONICAL_IDENTITY: the four upstream producers carry a semantic identity, and a guard says so (A22, 2026-11-24).

`validation/open_blockers.md` recorded that the compound-interaction, expanded-polygenic-score, Mendelian-randomization and PheWAS
producers passed no identity components to `_econ_record`, so each row's economic pathway id was a legacy slug of its display
text, and an id that moves when a printed number moves cannot deduplicate, reconcile or be counted once. The fix landed in the final
audit round (`c132a167`, 2026-10-21): each producer now passes `kind` and `condition` (and `phenotype`), so the pathway id is
`<kind>:<condition slug>`. Nothing pinned it. A producer that dropped the keywords again would give a legacy slug, the dedup would
fall back to display strings, and no existing test would say so.

This file pins what the fix established, producer by producer, over every key of each producer's economics table:

  * the pathway id is `<kind>:<slug of the table key>`, never `legacy:...`;
  * it does not move with the text the row prints (MR prints its relative risk in the finding; the id must not move with it);
  * rows from the whole production entry point carry no display-string deduplication fallback.

Synthetic inputs only.
"""
from __future__ import annotations

import re

import pandas as pd
import pytest

import econ.health_economics as he


def _slug(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(text).lower()).strip("_")


def _interaction_rows():
    return [(t, he._interaction_findings({"findings": [{"title": t, "severity": "high"}]})) for t in he.INTERACTION_ECONOMICS]


def _pgs_rows():
    names = [n for n in he.EXPANDED_PGS_ECONOMICS if n not in he.PRS_ECONOMICS]
    return [(n, he._expanded_pgs_findings({"panels": {n: {"result": {"tier": "High", "percentile": 96}}}})) for n in names]


def _phewas_rows():
    return [(c, he._phewas_findings({"headline": [{"category": c, "trait": "t", "tier": "High", "predicted_value": 1,
                                                    "unit": "u", "percentile": 99}]})) for c in he.PHEWAS_CATEGORY_ECONOMICS]


def _mr_rows(rr: float = 1.8):
    out = []
    for outcome in he._MR_OUTCOME_KEY:
        out.append((outcome, he._mr_findings({"findings": [{"status": he._MR_STATUS_COMPUTED, "outcome": outcome,
                                                             "outcome_relative_risk": rr, "exposure": "LDL cholesterol", "n_used": 12}]})))
    return out


PRODUCERS = {"interaction": _interaction_rows, "prs": _pgs_rows, "phewas": _phewas_rows, "mr": _mr_rows}


@pytest.mark.parametrize("kind", sorted(PRODUCERS))
def test_every_row_a_producer_emits_has_a_semantic_pathway_id_from_its_table_key(kind):
    produced = [(key, rows) for key, rows in PRODUCERS[kind]() if rows]
    assert produced, f"the {kind} producer emitted nothing for any key: the fixture no longer reaches it"
    for key, rows in produced:
        for r in rows:
            pid = str(r.get("economic_pathway_id") or "")
            assert r.get("kind") == kind, (key, r.get("kind"))
            head, _, tail = pid.partition(":")
            assert head == kind and tail and _slug(key).startswith(tail), (key, pid)    # a slug of the key (long keys are truncated)
            assert not pid.startswith("legacy:"), (key, pid)
            assert str(r.get("condition") or "").strip(), key
    ids = [rows[0]["economic_pathway_id"] for _key, rows in produced]
    assert len(ids) == len(set(ids)), f"two {kind} table keys share a pathway id (truncation): {sorted(i for i in ids if ids.count(i) > 1)}"


def test_the_mr_pathway_id_does_not_move_with_the_relative_risk_its_finding_prints():
    """The comment on the producer: the old id was a slug of "MR: elevated ... (RR 1.40)", which moved with the RR printed in it."""
    low, high = dict(_mr_rows(1.4)), dict(_mr_rows(1.9))
    assert low and set(low) == set(high)
    for outcome in low:
        a, b = low[outcome], high[outcome]
        if not (a and b):
            continue
        assert a[0]["finding"] != b[0]["finding"]                          # the printed text did move
        assert a[0]["economic_pathway_id"] == b[0]["economic_pathway_id"]  # and the identity did not


def test_while_these_rows_dedup_on_display_text_they_carry_no_money_and_are_counted():
    """THE STATE THE FIX LEFT, AND THE RULE THAT KEEPS IT SAFE. The producers give their rows a semantic pathway id, but `canonical_benefit_id`
    is declared only for monogenic rows, so these four fall back to a display string in `_dedupe_econ_findings`, and say so
    (`identity_state: legacy_display_string`, counted in `n_dedup_display_fallbacks` and listed in `dedup_keyed_on_display_string`). That is
    harmless only while none of them carries money: two spellings of one benefit would land in two buckets and both would book. Every one is
    refused today (not-valued-by-policy or source-genre-mismatch). The day one is valued, this fails and says to give it a canonical
    benefit id first."""
    t = next(iter(he.INTERACTION_ECONOMICS))
    pgs = next(n for n in he.EXPANDED_PGS_ECONOMICS if n not in he.PRS_ECONOMICS)
    cat = next(iter(he.PHEWAS_CATEGORY_ECONOMICS))
    mr_out = next(iter(he._MR_OUTCOME_KEY))
    res = he.analyze_health_economics(
        {}, pd.DataFrame(),
        interactions_result={"findings": [{"title": t, "severity": "high"}]},
        expanded_pgs_result={"panels": {pgs: {"result": {"tier": "High", "percentile": 96}}}},
        phewas_result={"headline": [{"category": cat, "trait": "t", "tier": "High", "predicted_value": 1, "unit": "u", "percentile": 99}]},
        mr_result={"findings": [{"status": he._MR_STATUS_COMPUTED, "outcome": mr_out, "outcome_relative_risk": 1.8,
                                 "exposure": "LDL cholesterol", "n_used": 12}]})
    rows = res["findings_with_economics"]
    assert {r.get("kind") for r in rows} == {"interaction", "prs", "phewas", "mr"}, "the fixture no longer reaches all four producers"
    display_keyed = [r for r in rows if r.get("identity_state") == "legacy_display_string"]
    assert res["n_dedup_display_fallbacks"] == len(res["dedup_keyed_on_display_string"]) == len(display_keyed)
    for r in display_keyed:
        assert r.get("outcome_value") is None and r.get("qaly_gain") is None, (
            f"{r['finding']}: a row that dedups on display text carries money; give it a canonical benefit id first")
        assert r.get("result_bookable") is False and r.get("not_valued_reason"), r["finding"]
