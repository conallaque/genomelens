# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Baseline offers (D9b): a supplement rule that suggests its product to nearly everyone says so on every card, beside the product's
evidence tier, and the set of such rules follows the measured firing rates in `docs/evidence/SUPPLEMENT-RULE-FIRING-RATES.json`
(D9's table of 2,590 public 1000 Genomes founders). Synthetic genotypes only."""
from __future__ import annotations

import itertools
import json
from pathlib import Path

import pytest

from tools.benchmark import validate_supplement_rules as V
from wellness import supplement_dashboard as D
from wellness import supplements as S

ROOT = Path(__file__).resolve().parents[2]
TABLE = json.loads((ROOT / "docs" / "evidence" / "SUPPLEMENT-RULE-FIRING-RATES.json").read_text(encoding="utf-8"))
BASELINE = {"b12", "creatine", "curcumin", "vitamin_d"}


def rate(rule: str) -> float | None:
    return TABLE["rules"][rule]["by_superpopulation"]["ALL"]["rate"]


# ── the table the label follows ──────────────────────────────────────────────

def test_the_table_covers_exactly_the_engines_rules_at_the_loci_the_code_reads():
    rules = V.rules()
    assert set(TABLE["rules"]) == set(rules), "a rule was added or removed: measure it, then regenerate the table"
    for name, (_fn, loci, context) in rules.items():
        row = TABLE["rules"][name]
        assert tuple(row["loci"]) == loci and tuple(row["takes_context"]) == context, name


def test_the_table_is_what_the_tool_computes_from_its_own_counts():
    assert TABLE["founders_counted"] == 2590 and "not an accuracy" in TABLE["what"]
    for name, row in TABLE["rules"].items():
        for group, v in row["by_superpopulation"].items():
            assert v["fired"] <= v["assessable"] <= v["founders"], (name, group)
            assert v["rate"] == (round(v["fired"] / v["assessable"], 4) if v["assessable"] else None), (name, group)
        a = row["by_superpopulation"]["ALL"]
        assert sum(v["fired"] for g, v in row["by_superpopulation"].items() if g != "ALL") == a["fired"], name


def test_the_baseline_rules_are_exactly_those_measured_above_the_threshold():
    assert S.BASELINE_OFFER_THRESHOLD == 0.80
    derived = {name for name in TABLE["rules"] if (rate(name) or 0.0) > S.BASELINE_OFFER_THRESHOLD}
    assert derived == set(S.BASELINE_OFFER_RULES) == BASELINE
    # the margin on each side, so a small change in the table is seen: the lowest baseline rule and the highest other rule
    assert min(rate(r) for r in BASELINE) > 0.90 and max(rate(r) for r in TABLE["rules"] if r not in BASELINE) < 0.70


# ── the label on the cards ───────────────────────────────────────────────────

GENOTYPES = ("AA", "AC", "AG", "AT", "CC", "CG", "CT", "GG", "GT", "TT")


def _firing(fn, loci, context) -> dict[str, str] | None:
    for combo in itertools.islice(itertools.product(GENOTYPES, repeat=len(loci)), 400):
        gts = dict(zip(loci, combo, strict=True))
        if V.fires(fn, loci, context, gts):
            return gts
    return None


def test_every_rule_that_suggests_a_product_carries_the_label_if_and_only_if_it_is_measured_above_the_threshold():
    checked = 0
    for name, (fn, loci, context) in V.rules().items():
        gts = _firing(fn, loci, context)
        if gts is None:
            assert name in ("mthfr", "mthfr_a1298c") and not loci, f"{name} never fired on any genotype tried"
            continue
        out = S._baseline_offer(name, fn(V.genotype_table(gts), *[None] * len(context)))
        products = [i for i in out if i.get("decision") == "genotype_suggested"]
        assert products, name
        for item in products:
            assert bool(item.get("baseline_offer")) is (name in S.BASELINE_OFFER_RULES), name
            if name in BASELINE:
                tier = str(item["evidence_tier"]).replace("_", " ")
                assert item["baseline_offer_label"] == f"{S.BASELINE_OFFER_LABEL}. Evidence tier: {tier}.", name
            else:
                assert "baseline_offer_label" not in item and "baseline_offer" not in item, name
        checked += 1
    assert checked == 10, "ten rules suggest a product; the two MTHFR rules never do"


def test_a_note_or_a_withheld_card_from_a_baseline_rule_is_not_labeled_and_the_engines_own_basis_label_is_untouched():
    note = {"decision": "informational", "evidence_tier": "association_only", "name": "a note"}
    assert S._baseline_offer("vitamin_d", [note]) == [note]
    assert S._baseline_offer("comt", [{"decision": "genotype_suggested", "evidence_tier": "x"}]) == [
        {"decision": "genotype_suggested", "evidence_tier": "x"}]
    assert S.NONCARRIER_BASIS_LABEL == ("Studied variant NOT carried: catalog default product, no genotype basis and no "
                                        "genotype-guided trial")
    # the label is added beside the basis label, never in its place
    gts = {"rs1815739": "TT"}                                       # an ACTN3 non-carrier: creatine at the optional tier, noncarrier basis
    fn, loci, context = V.rules()["creatine"]
    (item,) = [i for i in S._baseline_offer("creatine", fn(V.genotype_table(gts), None)) if i["decision"] == "genotype_suggested"]
    assert item["basis_label"] == S.NONCARRIER_BASIS_LABEL and item["baseline_offer"] is True


def _stack():
    gts = {"rs1815739": "CC", "rs10741657": "GG", "rs2282679": "GG", "rs731236": "AA", "rs2228570": "AA", "rs602662": "GG",
           "rs1801198": "GG", "rs1800795": "GG", "rs4680": "AA", "rs174547": "CC", "rs1695": "GG", "rs6721961": "AA",
           "rs762551": "AA"}
    return S.build_supplement_stack(snps_df=V.genotype_table(gts))


def test_through_the_whole_stack_the_four_products_carry_the_label_and_no_other_does():
    result = _stack()
    seen = {}
    for items in result["tiers"].values():
        for r in items:
            if r.get("basis") == S.BASIS_GENOTYPE:
                seen[r["rule_id"]] = bool(r.get("baseline_offer"))
    assert {k for k, v in seen.items() if v} == {"vitamin_d", "il6", "b12", "actn3"}, seen
    assert not any(v for k, v in seen.items() if k in ("comt", "fads1", "glutathione", "shbg", "caffeine", "tmprss6"))


@pytest.mark.parametrize("render", [S.render_supplements_html, S.render_classic_html, D.render_dashboard_html])
def test_each_page_that_shows_a_cards_basis_shows_the_label_and_the_tier_beside_it(render):
    page = render(_stack(), "")
    assert page.count("Baseline offer: suggested to nearly everyone, not specific to your genotype") >= 4
    assert "Evidence tier: association only." in page
    assert S.GENOTYPE_BASIS_LABEL in page, "the engine's own basis label is still shown"


def test_the_label_never_appears_on_a_card_that_is_not_a_baseline_offer():
    page = S.render_supplements_html(S.build_supplement_stack(snps_df=V.genotype_table({"rs4680": "AA", "rs174547": "CC"})), "")
    assert "Baseline offer" not in page


@pytest.mark.parametrize("render", [D.render_report_section, S.render_classic_report_section])
def test_the_compact_section_in_the_main_report_carries_the_label_too(render):
    """The section the author reads inside report.html lists each product with its basis, so it must carry the label as well."""
    section = render(_stack())
    assert section.count("Baseline offer: suggested to nearly everyone, not specific to your genotype") == 4
    assert section.count("Evidence tier: association only.") == 4
    # the rows of the four products carry it, and nothing else does: a page with only non-baseline products carries none
    only_others = S.build_supplement_stack(snps_df=V.genotype_table({"rs4680": "AA", "rs174547": "CC"}))
    assert "Baseline offer" not in render(only_others)
