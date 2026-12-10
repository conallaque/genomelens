# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A person-perspective value never renders without the insurer's cost (review 2026-10-09, F1).

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Each genome below is one hand-made
ClinVar row for a gene the pediatric registry names; no real genome is involved.

WHAT THIS PINS. The pediatric registry values a child from the consumer's side:
QALYs at $100,000 each less the household's own costs, full insurance coverage
assumed, so the person's ΔCost is $0 and the insurer's cost (`payer_cost`) is
carried beside the value, never netted. For a gene therapy that turns a strongly
negative full-cost NMB (AADC, RPE65, CTX) into a positive figure. The review found
the shared economics surface printing "ΔCost $0" and that positive figure under a
definition of NMB "less the change in healthcare cost", with the insurer's cost
on one section only.

THE RATCHET, BY ENTITY, NOT BY SURFACE NAME. Every figure a renderer prints is
anchored to its canonical entity (report/econ_anchor.py). For every entity that
carries a `PAYER_COST_2019_USD` component, every place its value is anchored, in
every artifact rendered from the payload, must sit in a row that also anchors that
entity's insurer cost and its NMB at full cost, and must never say "ΔCost $0" for
the person's cost alone. A new surface that prints the value without them fails
here without anyone having to list it. The parity audit runs over the same output,
so the new figures are checked against the payload, not just present.

Numbers are unchanged: the person's value is the row's own NMB; the full-cost figure
is that value less the insurer's cost, both 2019 USD.
"""
from __future__ import annotations

import contextlib
import copy
import io
import re
import types

import pytest

import econ.health_economics as he
import econ.value_of_information as voi
from econ import modeled_total as MT
from report import econ_anchor as ea
from report.payload import build_report_payload
from risk import pediatric_registry as pr
from risk.clinical_variants import _classify
from tools import econ_parity as ep

PAYER, FULL = "PAYER_COST_2019_USD", "NMB_FULL_COST"
#: the three rows the review named, each priced on its own synthetic genome
NAMED = ("carrier_ped_ped048", "carrier_ped_ped069", "carrier_ped_ped093")


def _genome(cv):
    """(gene, ClinVar condition, age, zygosity) meeting THIS row's own gates."""
    doc = pr.load()
    rid = cv.key[len("carrier_ped_"):].split("_")[0]
    c = next(c for c in doc["conditions"] if c["id"] == rid)
    k = c["calculation"]
    cond = (k["require_tokens"][0].title() if k.get("require_tokens") else c["condition"]).replace(" ", "_")
    age = 0.0                    # the age a registry value is built for (final audit R2 F1)
    zyg = "homozygous" if "recessive_affected" in cv.states else "heterozygous"
    return sorted(cv.genes)[0], cond, age, zyg, ("nonsense" if (cv.lof_only or cv.null_genotype_only) else "")


def _run(gene, cond, age, zyg, mc=""):
    ch, pos, ref, alt = "1", 100, "C", "T"
    for c in pr.load()["conditions"]:          # a row gated on an allowlist (allele_include: MEN2) fires on a listed allele only
        k = c["calculation"]
        if gene in (k.get("genes") or ()) and k.get("allele_include"):
            ch, pos, ref, alt = sorted(k["allele_include"])[0].split("-")
            pos = int(pos)
            break
    v = {"chrom": ch, "pos": pos, "ref": ref, "alt": alt, "gene": gene, "condition": cond,
         "significance": "Pathogenic", "stars": 3, "vc": "SNV", "is_vus": False, "zygosity": zyg, "mc": mc}
    person = {"sex": "female", "age": age}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify([v], 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1,
                                             person=person)
        pers = he.analyze_personal_economics(econ, clinical_variants_result=cvr)
        p = build_report_payload(econ, r, pers, {}, metadata={"is_synthetic": True,
                                                              "input_label": "F1"})
    return econ, r, p


def _as_primary(p):
    """The same payload with each person-perspective result given a PRIMARY role.
    Today these rows carry no economic identity, so the category lists and the
    opportunity pages leave them out; the day one is given an identity, those
    surfaces print it, and this copy renders them now so that path is covered."""
    q = copy.deepcopy(p.qualified_economics)
    for x in q["results"]:
        if any(c.get("quantity") == PAYER for c in x.get("components") or ()):
            x["identity"] = {"aggregation_role": "PRIMARY", "pathway_id": "f1_test"}
    p2 = copy.copy(p)
    p2.qualified_economics = q
    return p2


def _artifacts(econ, p) -> dict:
    """Every artifact built from the payload that shows modeled values."""
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    from report.economic_opportunity import render_economic_opportunity
    from report.findings_first import render_findings_first, render_page_categories
    from report.renderers import (render_canonical_economic_summary, render_economic_categories,
                                  render_modeled_total_section)
    with contextlib.redirect_stdout(io.StringIO()):
        return {
            "categories": render_economic_categories(p),
            "categories_compact": render_economic_categories(p, compact=True),
            "modeled_total": render_modeled_total_section(p),
            "canonical_summary": render_canonical_economic_summary(p),
            "opportunity": render_economic_opportunity(p),
            "economic_analysis": render_economic_analysis_html(econ, "F1", payload=p),
            "findings_first": render_findings_first(p),
            "findings_first_categories": render_page_categories(p),
        }


def _person_keys(p) -> set:
    """Keys of every canonical entity valued from the person's side."""
    ents = [ea.result_entity(r) for r in p.qualified_economics.get("results") or ()]
    ents += ea.derived_entities(p)
    return {e.key for e in ents if PAYER in dict(e.components)}


def _in(node, row) -> bool:
    while node is not None:
        if node is row:
            return True
        node = node.parent
    return False


def _violations(name, html, keys) -> tuple[list, int]:
    """(each anchored person value without its insurer cost and full-cost NMB, count checked)."""
    doc = ep._Doc(html)
    bad, n = [], 0
    for a in doc.nodes:
        k = a.attrs.get("data-econ-key")
        if k not in keys or a.attrs.get("data-econ-c"):
            continue
        n += 1
        row = a
        while row is not None and k not in row.attrs.get("data-econ-row", "").split():
            row = row.parent
        if row is None:
            bad.append((name, k, "no row declares the entity"))
            continue
        got = {d.attrs.get("data-econ-c") for d in doc.nodes
               if d.attrs.get("data-econ-key") == k and _in(d, row)}
        text = doc.text[row.start:row.end]
        if not {PAYER, FULL} <= got:
            bad.append((name, k, f"missing {sorted({PAYER, FULL} - got)}", text[:300]))
        if re.search(r"ΔCost (?!to the person)\S*\s*\$0(?![\d.,])", text):
            bad.append((name, k, "ΔCost $0 for the person's cost alone", text[:300]))
    return bad, n


def _priced_registry_values():
    """(cv, econ, r, p) for every registry value with an insurer cost that prices on its own genome."""
    out = []
    for cv in MT.CARRIER_VALUES:
        if not cv.key.startswith("carrier_ped_") or cv.payer_cost is None:
            continue
        econ, r, p = _run(*_genome(cv))
        mt = r["modeled_total"]
        row = next((d for d in list(mt.get("decisions") or ()) + list(mt.get("conditional") or ())
                    if d["decision"] == cv.key), None)
        if row is not None:
            out.append((cv, row, econ, r, p))
    return out


@pytest.fixture(scope="module")
def priced():
    return _priced_registry_values()


# ── the producer carries both figures, unchanged numbers ──────────────────

def test_every_priced_person_row_carries_its_insurer_cost_and_full_cost_nmb(priced):
    assert len(priced) >= 40, "anti-vacuity: the registry's rows price on their own genomes"
    assert set(NAMED) <= {cv.key for cv, *_ in priced}, "the review's three rows are exercised"
    assert "carrier_ped_ped022_col2a1" in {cv.key for cv, *_ in priced}, "the lof_only Stickler row prices on its own genome (a loss-of-function allele)"
    for cv, row, _e, r, _p in priced:
        pc = round(cv.payer_cost * MT.price_factor(cv.cost_year), 2)
        value = row["nmb"] if "nmb" in row else row["value_if_context"]
        assert row["payer_cost"] == pc, cv.key
        assert row["nmb_full_cost"] == pytest.approx(value - pc, abs=0.01), cv.key
        view = next(v for v in r["modeled_total"]["payer_view"] if v["decision"] == cv.key)
        assert view["nmb_full_cost"] == row["nmb_full_cost"], cv.key


def test_the_full_cost_figures_the_review_named(priced):
    """AADC and RPE65 read positive for the person and negative at full cost; CTX's
    context-conditional value likewise. 2019 USD: the review's -$593,078 and
    -$101,268 subtracted a 2024-dollar insurer cost from a 2019-dollar value."""
    by = {cv.key: row for cv, row, *_ in priced}
    for key in NAMED:
        row = by[key]
        value = row["nmb"] if "nmb" in row else row["value_if_context"]
        assert value > 0 > row["nmb_full_cost"], (key, value, row["nmb_full_cost"])
    # moved by the 2026-10-12 parameter research (batch 1: AADC c_ae and ae_qaly_loss, RPE65 c_admin); were -463,716.24 and -85,376.13.
    # AADC moved again with the 2026-10-15 cost research (c_workup $6,000 -> $871.09, a CY2024 Medicare floor): was -461,815.43
    # and with the round-2 cost research (c_odyssey $15,000 -> $4,200, a 2013 figure restated): was -457,281.68
    # D-038 (2026 dollars): the value x 1.18891 and the insurer cost restated once to 2026 (its CY2024 Medicare prices x 1.05095);
    # was -460,642.54 in 2019 dollars
    assert by["carrier_ped_ped093"]["nmb_full_cost"] == pytest.approx(-547_664.18, abs=0.01)
    # RPE65 moved with the round-2 cost research (c_ae $10,000 -> $1,753.47): was -83,340.52
    # D-038 (2026 dollars), as above: was -83,075.64 in 2019 dollars
    assert by["carrier_ped_ped069"]["nmb_full_cost"] == pytest.approx(-91_757.23, abs=0.01)


# ── the ratchet: every surface, every anchored person value ───────────────

@pytest.mark.parametrize("primary", [False, True], ids=["as_produced", "with_primary_role"])
def test_no_surface_renders_a_person_value_without_the_insurer_cost(priced, primary):
    checked, bad = 0, []
    for cv, _row, econ, _r, p in priced:
        p_ = _as_primary(p) if primary else p
        keys = _person_keys(p_)
        assert keys, (cv.key, "the person's value carries its insurer cost as a component")
        for name, html in _artifacts(econ, p_).items():
            b, n = _violations(name, html, keys)
            bad += b
            checked += n
    assert not bad, bad[:5]
    assert checked >= 2 * len(priced), "anti-vacuity: the person values were rendered and checked"


def test_the_named_rows_reach_every_shared_surface_with_both_figures(priced):
    """Anti-vacuity by surface: with the role a PRIMARY row would carry, AADC and
    RPE65 reach the category list, the opportunity pages and the findings-first
    sheets, each with its insurer cost and full-cost NMB anchored."""
    for cv, row, econ, _r, p in priced:
        if cv.key not in ("carrier_ped_ped069", "carrier_ped_ped093"):
            continue
        p_ = _as_primary(p)
        keys = _person_keys(p_)
        arts = _artifacts(econ, p_)
        for name in ("categories", "categories_compact", "opportunity", "economic_analysis",
                     "findings_first_categories", "modeled_total"):
            b, n = _violations(name, arts[name], keys)
            assert n >= 1 and not b, (cv.key, name, n, b[:2])
        txt = ep._Doc(arts["modeled_total"]).text
        assert "child registry row" in txt and "not netted" in txt, cv.key


def test_the_rendered_figures_pass_the_parity_audit(priced):
    """The new figures are anchored components, checked against the payload: no
    failure and no unanchored dollar figure on any surface."""
    for cv, _row, econ, _r, p in priced:
        if cv.key not in NAMED:
            continue
        for p_ in (p, _as_primary(p)):
            arts = _artifacts(econ, p_)
            built = {"qualified": types.SimpleNamespace(results=p_.qualified_economics["results"]),
                     "payload": p_}
            a = ep.audit(built, {"economics.html": "<html><body>" + arts["categories"]
                                 + arts["opportunity"] + arts["modeled_total"] + "</body></html>"},
                         detail={"ff.html": arts["findings_first_categories"]})
            assert a["failures"] == [], (cv.key, a["failures"][:3])
            assert a["unmatched"] == [], (cv.key, [(u["kind"], u["context"][:160]) for u in a["unmatched"]][:3])


def test_the_nmb_definition_names_the_exception_only_when_a_person_row_is_shown(priced):
    from report.renderers import PERSON_NMB_NOTE, economic_category_parts
    cv, _row, _e, _r, p = next(x for x in priced if x[0].key == "carrier_ped_ped093")
    assert PERSON_NMB_NOTE in economic_category_parts(p)["intro"]
    _econ, _r2, p0 = _run("TTN", "", 40.0, "heterozygous")      # no registry row
    parts = economic_category_parts(p0)
    assert not parts or PERSON_NMB_NOTE not in parts["intro"]


def test_the_research_value_names_the_person_rows_it_holds(priced):
    """Kept in the research value (the project's additivity rule; F2 is the project's
    scoping decision), never hidden in it: named, with the insurer's cost on the row."""
    for cv, row, _e, r, _p in priced:
        mt = r["modeled_total"]
        pp = mt.get("research_value_person_perspective")
        if "nmb" in row and row["nmb"] and mt.get("research_value") is not None:
            assert pp and cv.key in pp["decisions"], cv.key
        else:
            assert not pp or cv.key not in pp["decisions"], cv.key


def test_every_row_with_an_insurer_cost_reaches_its_entities_with_both_components(priced):
    """The ratchet above is keyed by the entities that carry the component; this pins the
    other side. Every modeled-total row with `payer_cost`, on any list, must reach both its
    qualified result and its modeled-total entity with both components, so a new path that
    copies the cost onto a row but builds its entity without it cannot escape the check."""
    for cv, _row, _e, r, p in priced:
        mt = r["modeled_total"]
        results = {x["benefit_id"]: x for x in p.qualified_economics["results"]}
        ments = {e.key: e for e in ea.modeled_total_entities(p)}
        for lst, tag in (("decisions", "DECISION"), ("conditional", "COND"), ("alternatives", None)):
            for i, d in enumerate(mt.get(lst) or ()):
                if d.get("payer_cost") is None:
                    continue
                res = results.get(f"benefit:modeled:{d['decision']}")
                assert res is not None, (cv.key, lst, d["decision"])
                assert {PAYER, FULL} <= {c["quantity"] for c in res.get("components") or ()}, (cv.key, lst)
                if tag and d.get("nmb"):   # a zero row is stated in words, never as a $0 entity (report.econ_anchor), so it has none
                    e = ments.get(ea.modeled_row_key(tag, i))
                    assert e is not None and {PAYER, FULL} <= set(dict(e.components)), (cv.key, lst)


# ── never a headline (project, 2026-10-09) ───────────────────────────────────

def test_aadc_and_rpe65_are_never_the_headline_even_as_a_primary_row(priced):
    """His decision: AADC and RPE65 stay in the research value, and are never the figure a
    page leads with. With the PRIMARY role they would otherwise carry the page-1 hero (the
    largest positive value); they are shown, classed and refused the headline by name."""
    from report.economic_opportunity import opportunity_items, render_economic_opportunity
    assert set(MT.NOT_HEADLINED) == {"carrier_ped_ped069", "carrier_ped_ped093", "carrier_ped_ped074"}   # MLD added in the final audit (R2 F2)
    seen = set()
    for cv, row, econ, _r, p in priced:
        if cv.key not in MT.NOT_HEADLINED:
            continue
        seen.add(cv.key)
        assert row.get("headline_refused") == MT.NOT_HEADLINED_REASON, cv.key
        for p_ in (p, _as_primary(p)):
            m = opportunity_items(p_)
            if not m:
                continue
            mine = [i for i in m["items"] if i.get("headline_refused")]
            assert all(not i["headline_ok"] for i in mine), cv.key
            h = m["headline"]
            assert h is None or not h.get("headline_refused"), cv.key
        # with the role, the row is shown and the page says why it is not the headline
        txt = ep._Doc(render_economic_opportunity(_as_primary(p))).text
        assert "No headline value in this genome" in txt and "never headlined" in txt, cv.key
        assert "Quantified economic opportunity" not in txt, cv.key
    assert seen == set(MT.NOT_HEADLINED), "anti-vacuity: both rows priced and were checked"


def test_aadc_and_rpe65_cannot_reach_the_canonical_headline(priced):
    """The canonical headline admits evidence-qualified results only, and these rows are a
    first-pass economist model (assumption-driven), so the block holds there by
    construction. Pinned: if their qualification ever changes, this fails and the project's
    no-headline rule must be carried into the canonical path before it ships."""
    for cv, _row, _e, _r, p in priced:
        if cv.key not in MT.NOT_HEADLINED:
            continue
        res = next(x for x in p.qualified_economics["results"]
                   if x["benefit_id"] == f"benefit:modeled:{cv.key}")
        assert res["headline_eligible"] is False, cv.key
        assert res["qualification"] != "evidence_qualified", cv.key
        rec = p.qualified_economics.get("reconciliation") or {}
        assert all(c.get("benefit_id") != res["benefit_id"]
                   for c in rec.get("contributions") or ()), cv.key


def test_other_registry_rows_keep_their_headline_eligibility(priced):
    """The block is the two rows he named, not every person-perspective row."""
    from report.economic_opportunity import opportunity_items
    others = [x for x in priced if x[0].key not in MT.NOT_HEADLINED and "nmb" in x[1] and x[1]["nmb"] > 0]
    assert others, "anti-vacuity"
    cv, _row, _e, _r, p = others[0]
    m = opportunity_items(_as_primary(p))
    assert m["headline"] is not None and not m["headline"].get("headline_refused"), cv.key


def test_mld_gene_therapy_is_refused_the_headline_by_the_same_rule():
    """Final audit R2 F2: MLD meets the project's rule (a gene therapy, positive for the person, negative at full cost) but was not on
    the list, and it is the registry's largest person value."""
    cvs = {cv.key: cv for cv in MT.CARRIER_VALUES}
    cv = cvs["carrier_ped_ped074"]
    assert cv.key in MT.NOT_HEADLINED and cv.payer_cost is not None      # the refusal is emitted on rows that carry a payer cost


def test_a_priced_zero_is_stated_in_words_with_its_reason():
    """Classic MSUD (decision D-015) is priced at $0 value and $0 cost: the modeled-total section states it in words with its reason,
    and no figure is anchored for it."""
    cv = next(c for c in MT.CARRIER_VALUES if c.key == "carrier_ped_ped107")
    econ, r, p = _run(*_genome(cv))
    decisions = r["modeled_total"]["decisions"]
    i = next(n for n, x in enumerate(decisions) if x["decision"] == cv.key)
    assert decisions[i]["nmb"] == 0.0 and decisions[i]["payer_cost"] == 0.0
    assert ea.modeled_row_key("DECISION", i) not in {e.key for e in ea.modeled_total_entities(p)}
    assert "valued at zero: classic MSUD is diagnosed by newborn screening" in _artifacts(econ, p)["modeled_total"]


def test_a_zero_value_with_an_insurer_cost_states_both():
    """Usher (decision D-028) is valued at $0 for the person, but the care the report starts still costs the insurer: the modeled-total
    section states the zero in words with its reason and keeps the insurer's cost beside it, and no figure is anchored for it."""
    cv = next(c for c in MT.CARRIER_VALUES if c.key == "carrier_ped_ped057")
    econ, r, p = _run(*_genome(cv))
    decisions = r["modeled_total"]["decisions"]
    i = next(n for n, x in enumerate(decisions) if x["decision"] == cv.key)
    # $2,078.72 in the registry's 2024 dollars, restated to the engine's price year like every row's insurer cost
    assert round(cv.payer_cost) == 2_079 and decisions[i]["nmb"] == 0.0
    assert decisions[i]["payer_cost"] == round(cv.payer_cost * MT.price_factor(cv.cost_year), 2) > 0
    assert ea.modeled_row_key("DECISION", i) not in {e.key for e in ea.modeled_total_entities(p)}
    html = _artifacts(econ, p)["modeled_total"]
    assert "valued at zero: newborn hearing screening already finds the deafness" in html
    assert f"${decisions[i]['payer_cost']:,.0f}" in html
