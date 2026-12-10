# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Findings move between ACMG buckets to follow v3.3, and no value moves (route 02, lane B, B7b, 2026-11-23).

The screen used to place a P/LP finding by an older 48-gene map. It now places it by ACMG SF v3.3: 38 genes of the list enter the
actionable bucket or the recessive ones, CDH1 and EPCAM leave the actionable bucket. The coordinator's condition was that no price moves.

HOW THIS TEST SETTLES IT. `tests/fixtures/acmg_sf_placement_b7.json` records where the screen put every finding of a synthetic panel BEFORE
the move (the classifier at 92a40e4f, run once). The test builds each panel's findings, classifies them with today's code, and rebuilds the
same findings placed as they were; it then runs both through the value layers as the value-of-information engine calls them (`_collect`,
`_triage_findings`, `_add_carrier_handovers`, the modeled total, the per-finding table, the registry hand-overs) and requires the same
economics. The pinned placement is data, not values, so a registry number that changes for its own reasons cannot break the test, and a
value that moves because a finding changed bucket always does.

Allowed to differ: the statements about the genes that moved (an exclusion row, a reproductive-information row, the monetization queue, the
genes a decision names). Never allowed: any figure, any priced row, any statement about a gene that did not move, or anything about CDH1 and
EPCAM, whose economics are unchanged by design.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path

import pytest

from econ.totals import modeled_total as MT
from econ.totals.health_economics import _clinical_variant_findings
from econ.voi import value_of_information as V
from risk import acmg_sf as S
from risk import clinical_variants as CV

FIXTURE = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "acmg_sf_placement_b7.json").read_text())
PIN = {(g, case, sex, pos): (cat, inh, xl) for g, case, sex, pos, cat, inh, xl in FIXTURE["rows"]}
GENES = sorted({row[0] for row in FIXTURE["rows"]})
XL = sorted({row[0] for row in FIXTURE["rows"] if row[1] == "hemi"})                     # ABCD1, GLA, OTC
ENTERING = frozenset(S.genes()) - S.COVERED_BEFORE_V33                                       # the 38 genes new to the buckets
LEAVING = S.COVERED_BEFORE_V33 - frozenset(S.genes())                                        # CDH1, EPCAM
MOVED = ENTERING | LEAVING
AGES = (0.05, 40)                       # an infant (a registry value's window can close in the first weeks) and an adult


def _finding(gene, pos, alt, zygosity, mc="frameshift_variant"):
    return {"chrom": "1", "pos": pos, "ref": "C", "alt": alt, "gene": gene, "condition": "synthetic condition",
            "significance": "Pathogenic", "stars": 2, "vc": "single_nucleotide_variant", "is_vus": False, "mc": mc,
            "zygosity": zygosity, "allele_fraction": 0.5, "depth": 30}


def _case(gene, case):
    return {"het": [_finding(gene, 1000, "T", "heterozygous")],
            "hom": [_finding(gene, 1000, "T", "homozygous")],
            "two_het": [_finding(gene, 1000, "T", "heterozygous"), _finding(gene, 2000, "G", "heterozygous")],
            "hemi": [_finding(gene, 1000, "T", "hemizygous")]}.get(case, [])


def _panel(genes, case):
    return [dict(f) for g in genes for f in _case(g, case)]


def _placed_before(new, case, sex):
    """The same result with every finding placed as the classifier at 92a40e4f placed it (the fixture), the buckets rebuilt."""
    old = copy.deepcopy(new)
    for f in old["findings"]:
        cat, inh, xl = PIN[(f["gene"], case, sex if f["gene"] in XL else None, f["pos"])]
        f["category"], f["inheritance"] = cat, inh
        if xl is None:
            f.pop("xl_state", None)
        else:
            f["xl_state"] = xl
    buckets = {k: [] for k in ("actionable", "affected", "possible_compound_het", "carrier", "dominant_risk", "xlinked",
                               "uncertain_inheritance")}
    for f in old["findings"]:
        buckets[f["category"]].append(f)
    for rows in buckets.values():
        rows.sort(key=lambda r: -r["stars"])
    old["buckets"] = buckets
    return old


def _price(cvr, age):
    """The value layers, in the order the engine calls them (value_of_information.analyze_value_of_information)."""
    person = {"age": age, "sex": "female"}
    cvr = dict(cvr, available=True)
    unvalued: list[dict] = []
    rows = V._collect(None, cvr, None, unvalued=unvalued)
    raw, handed = V._triage_findings(rows, unvalued)
    V._add_carrier_handovers(handed, cvr, person)
    result: dict = {}
    wtp, test_cost = float(V.WTP["base"]), V.test_cost_for("wgs")
    V._modeled_total_block(result, raw, handed, None, cvr, person, wtp, test_cost)
    assert result["modeled_total"].get("available") is not False, result["modeled_total"]   # an error on both sides would pass vacuously
    prepped = V._prep_for_reference([dict(r) for r in raw], person["sex"], age, report=[])
    return {"mt": json.loads(json.dumps(result["modeled_total"], default=str, sort_keys=True)),
            "nmb": json.loads(json.dumps(V._nmb_table(prepped, wtp, V._discount_rate()), default=str, sort_keys=True)),
            "handed": sorted({str(h.get("gene")) for h in handed}),
            "unvalued": json.loads(json.dumps(unvalued, default=str, sort_keys=True)),
            "held": sorted((c["gene"], c["clinical_state"]) for c in V._registry_candidates(cvr, age=age, values=MT.HELD_VALUES)),
            "clinical": json.loads(json.dumps(_clinical_variant_findings(cvr, observed_age=age, sex="female"), default=str, sort_keys=True))}


# parts of the modeled total that are statements, compared by their own rules below; every other part must be exactly equal
# `row_estimates` (RC2) lists the labeled shown-beside figures of the rows the build was given: it holds no value, and which rows it sees follows
# the bucket the finding sits in, so it is a statement part, not a value
STATEMENT_PARTS = ("assessment", "excluded", "monetization", "reproductive_information", "reproductive_unresolved",
                   "decisions", "conditional", "row_estimates")


def _decision_rows(rows):
    """A decision's figures and its status, not the genes it lists: a gene that entered the list may join a decision it already had."""
    return sorted(json.dumps({k: v for k, v in r.items() if k not in ("genes", "label")}, sort_keys=True, default=str) for r in rows or ())


def _genes_of(rows):
    return {(r.get("decision")): set(r.get("genes") or ()) for r in rows or ()}


def _assert_same_economics(old, new, where):
    a, b = old["mt"], new["mt"]
    for key in sorted((set(a) | set(b)) - set(STATEMENT_PARTS)):
        assert a.get(key) == b.get(key), f"{where}: modeled_total[{key!r}] moved"
    assert old["nmb"] == new["nmb"], f"{where}: the per-finding table moved"
    assert old["clinical"] == new["clinical"], f"{where}: the clinical-variant findings moved"
    assert old["held"] == new["held"], f"{where}: the held registry candidates moved"
    for part in ("decisions", "conditional"):
        assert _decision_rows(a.get(part)) == _decision_rows(b.get(part)), f"{where}: a {part} figure moved"
        ga, gb = _genes_of(a.get(part)), _genes_of(b.get(part))
        for decision, genes in ga.items():
            assert genes <= gb[decision], f"{where}: {part} {decision} lost a gene"
            assert (gb[decision] - genes) <= ENTERING, f"{where}: {part} {decision} took a gene that did not move"
    # what is said about a gene that did not move, or about CDH1 and EPCAM, is exactly what was said
    ex_a = {e["label"]: (e.get("method"), e.get("reason")) for e in a["excluded"]}
    ex_b = {e["label"]: (e.get("method"), e.get("reason")) for e in b["excluded"]}
    stays = lambda label: label.split()[0] not in ENTERING                                   # noqa: E731
    assert {k: v for k, v in ex_a.items() if stays(k)} == {k: v for k, v in ex_b.items() if stays(k)}, \
        f"{where}: an exclusion about a gene that did not enter the buckets changed"
    # the unvalued rows of the value-of-information engine: the same for every gene that did not enter the buckets
    key = lambda r: str(r.get("label") or r.get("finding") or r.get("gene") or "").split(" ")[0]   # noqa: E731
    uv = lambda side: sorted(json.dumps(r, sort_keys=True) for r in side["unvalued"] if key(r) not in ENTERING)   # noqa: E731
    assert uv(old) == uv(new), f"{where}: an unvalued row about a gene that did not enter the buckets changed"
    # reproductive information is informational (nothing in it enters a total): rows may be added for the genes that became carriers
    ra, rb = {r["gene"] for r in a["reproductive_information"]}, {r["gene"] for r in b["reproductive_information"]}
    assert ra <= rb and (rb - ra) <= ENTERING, f"{where}: reproductive information changed beyond the genes that moved"
    # what reaches the modeled total for a gene that did not move is what reached it
    assert {g for g in old["handed"] if g not in ENTERING} == {g for g in new["handed"] if g not in ENTERING}, \
        f"{where}: the genes handed to the modeled total changed for a gene that did not enter the buckets"


def _both(case, sex, age, genes=None):
    new = CV._classify(_panel(genes or GENES, case), 1, sex)
    return _price(_placed_before(new, case, sex), age), _price(new, age)


# ── the value test ──────────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("case", ["het", "hom", "two_het"])
@pytest.mark.parametrize("age", AGES)
def test_moving_findings_between_buckets_moves_no_value(case, age):
    old, new = _both(case, None, age)
    _assert_same_economics(old, new, f"{case} at {age}")


@pytest.mark.parametrize("case", ["het", "hom", "hemi", "two_het"])
@pytest.mark.parametrize("sex", ["male", "female", None])
@pytest.mark.parametrize("age", AGES)
def test_x_linked_findings_price_the_same_for_each_sex(case, sex, age):
    old, new = _both(case, sex, age, genes=XL)
    _assert_same_economics(old, new, f"X-linked {case}, sex {sex}, age {age}")


def test_the_panel_really_moves_findings():
    """The comparison is not trivial: the new placement differs from the pinned one for exactly the genes the move was about."""
    new = CV._classify(_panel(GENES, "het"), 1, None)
    old = _placed_before(new, "het", None)
    moved = {f["gene"] for f, g in zip(new["findings"], old["findings"], strict=True) if f["category"] != g["category"]}
    assert moved <= MOVED and {"RB1", "MEN1", "TTN", "HFE", "CDH1", "EPCAM", "BTD"} <= moved
    assert {f["gene"] for f in new["buckets"]["dominant_risk"]} == {"CDH1", "EPCAM"}


def test_a_lost_handover_would_be_caught(monkeypatch):
    """Fails before the economics follow the move: without the hand-over for CDH1 and EPCAM their researched statement (CDH1's searched-queue
    note) disappears from the economics, which this test must notice."""
    monkeypatch.setattr(V, "_left_the_list", lambda: frozenset())
    old, new = _both("het", None, 40)
    with pytest.raises(AssertionError, match="exclusion about a gene that did not enter"):
        _assert_same_economics(old, new, "het at 40, hand-over removed")


def test_a_lost_registry_price_would_be_caught(monkeypatch):
    """Fails before the economics follow the move, in the other direction: if the actionable rows stopped reaching a registry value (the
    review's worry about RB1), the price would go missing, which this test must notice."""
    real = V._append_clinvar_actionable

    def without_registry_genes(out, buckets, valued):
        real(out, {"actionable": [f for f in buckets.get("actionable") or () if f["gene"] not in V._registry_value_genes()],
                   "dominant_risk": buckets.get("dominant_risk")}, valued)
    monkeypatch.setattr(V, "_append_clinvar_actionable", without_registry_genes)
    old, new = _both("het", None, 0.05)
    with pytest.raises(AssertionError, match="moved"):
        _assert_same_economics(old, new, "het at 0.05, registry rows dropped")


def test_the_registry_prices_of_the_moved_genes_are_really_in_the_comparison():
    """RB1 (an infant's retinoblastoma value), ENG and ACVRL1 are priced in the infant panel under both placements."""
    old, new = _both("het", None, 0.05)
    for side in (old, new):
        priced = {g for d in side["mt"]["decisions"] for g in d.get("genes") or ()}
        assert {"RB1", "ENG", "ACVRL1"} <= priced, priced


def test_the_researched_note_on_cdh1_is_still_stated():
    old, new = _both("het", None, 40)
    for side in (old, new):
        cdh1 = [e for e in side["mt"]["excluded"] if e["label"].startswith("CDH1 ")]
        assert cdh1 and cdh1[0]["reason"].startswith("evidence insufficient after a search"), cdh1
    assert {g for g in new["handed"]} >= {"CDH1", "EPCAM"}
