# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A18 (2026-11-24; review B4): one penetrance basis per gene, in every consumer.

Before this, a carrier's penetrance entered the economics four ways. A constant (odds / 2.0 x 0.8, no source, applied to every gene)
corrected the ClinVar findings; the curated findings read the anchor raw; the pooled engines took a per-gene quote and corrected it
again except for one gene; the representative headline figure carried a registered multiplier of its own. The tests are named for
what each one re-admits if it is deleted. Synthetic fixtures only; the figures are the published ones the table records.
"""
from __future__ import annotations

import dataclasses

import pytest

from econ.methods import penetrance_horizon as ph
from econ.methods import pool_inputs
from econ.parameters import gene_anchors as ga
from econ.parameters import params
from econ.parameters import penetrance_table as pt
from econ.voi import value_of_information as voi

MULT = float(params.value("ascertainment_shrinkage"))


# ── the table ───────────────────────────────────────────────────────────────

def test_every_anchored_gene_is_tabled_or_named_as_untabled():
    """A gene cannot be left out by omission: it has an estimate, or it is listed here with the reason."""
    anchored = set(ga.GENE_ANCHORS)
    tabled, untabled = set(pt.tabled_genes()), set(pt.UNTABLED_ANCHOR_GENES)
    assert tabled | untabled == anchored
    assert not (tabled & untabled)
    assert set(pt.UNTABLED_REASON) == untabled


def test_each_tabled_gene_has_exactly_one_chosen_estimate():
    for g in pt.tabled_genes():
        assert sum(e.chosen for e in pt.estimates_for(g)) == 1, g
        assert pt.chosen(g) is not None
    # a second choice for a gene is refused rather than silently resolved
    two = tuple(dataclasses.replace(e, chosen=True) for e in pt.estimates_for("BRCA1"))
    assert len(two) >= 2
    saved = pt.ESTIMATES
    try:
        pt.ESTIMATES = two
        with pytest.raises(ValueError, match="one basis"):
            pt.chosen("BRCA1")
    finally:
        pt.ESTIMATES = saved


def test_no_unchosen_estimate_is_on_a_better_basis_than_the_chosen_one():
    """The rule for choosing: the best basis available. A reason would have to be written beside an exception."""
    for g in pt.tabled_genes():
        best = pt.chosen(g).basis.quality
        for e in pt.estimates_for(g):
            assert e.basis.quality >= best, (g, e.citation)


def test_the_chosen_estimates_are_on_a_basis_that_allows_for_how_carriers_were_found():
    for g in pt.tabled_genes():
        assert pt.chosen(g).basis.needs_no_further_correction, g


def test_every_estimate_states_its_source_its_pmid_and_how_much_was_read():
    for e in pt.ESTIMATES:
        assert e.pmid.isdigit() and e.citation and e.how_carriers_were_found and e.read and e.why, e
        assert e.read.startswith(("abstract only", "full text")), e.read
        assert e.to_age is None or 0 < e.to_age <= 100      # the FH estimate prints no age window


def test_the_basis_strings_are_the_carrier_value_layers_own():
    """One language: a table entry and a carrier row (`modeled_total._PENETRANCE_RANK`) name a basis the same way."""
    from econ.totals import modeled_total as mt
    for b in (pt.Basis.GENOTYPE_FIRST, pt.Basis.ASCERTAINMENT_ADJUSTED, pt.Basis.CLINIC_ASCERTAINED):
        assert b.value in mt._PENETRANCE_RANK, b


def test_the_published_figures_are_the_ones_the_sources_print():
    """Pinned to the abstracts and the one paper read in full (Table 1 of the Prospective Lynch Syndrome Database)."""
    figs = {(e.gene, e.citation.split()[0], e.outcome): dict(e.by_sex) for e in pt.ESTIMATES}
    assert figs[("BRCA1", "Gabai-Kapara", "breast or ovarian cancer")] == {"f": 0.83}
    assert figs[("BRCA2", "Gabai-Kapara", "breast or ovarian cancer")] == {"f": 0.76}
    assert figs[("BRCA1", "Kuchenbaecker", "breast cancer")] == {"f": 0.72}
    assert figs[("BRCA2", "Kuchenbaecker", "ovarian cancer")] == {"f": 0.17}
    assert figs[("MLH1", "Bonadona", "colorectal cancer")] == {"both": 0.41}
    assert figs[("MSH2", "Bonadona", "colorectal cancer")] == {"both": 0.48}
    assert figs[("MSH6", "Bonadona", "colorectal cancer")] == {"both": 0.12}
    assert figs[("PMS2", "ten", "colorectal cancer")] == {"f": 0.12, "m": 0.13}
    assert figs[("PALB2", "Antoniou", "breast cancer")] == {"f": 0.33}
    assert figs[("PALB2", "Yang", "breast cancer")] == {"f": 0.53}
    plsd = {g: dict(e.by_sex) for e in pt.ESTIMATES for g in [e.gene] if e.citation.startswith("Dominguez-Valentin")}
    assert plsd["MLH1"] == {"f": 0.441, "m": 0.528} and plsd["MSH2"] == {"f": 0.419, "m": 0.463}
    assert plsd["MSH6"] == {"f": 0.203, "m": 0.117} and plsd["PMS2"] == {"both": 0.034}


def test_the_quotes_the_repository_used_before_are_not_the_cited_papers_table():
    """Recorded in the table's reasons, not silently replaced: five of the eight sex-specific figures typed before A18 as the
    Prospective Lynch Syndrome Database's differ from its Table 1 (the paper the code cited), which was read in full."""
    old = {"MLH1": {"m": 0.52, "f": 0.41}, "MSH2": {"m": 0.50, "f": 0.39}, "MSH6": {"m": 0.13, "f": 0.17}, "PMS2": {"m": 0.11, "f": 0.08}}
    plsd = {e.gene: dict(e.by_sex) for e in pt.ESTIMATES if e.citation.startswith("Dominguez-Valentin")}
    differing = [(g, s) for g in old for s in ("m", "f") if abs(old[g][s] - plsd[g].get(s, plsd[g].get("both", 0))) > 0.01]
    assert len(differing) >= 5, differing
    for g in old:
        why = next(e.why for e in pt.estimates_for(g) if e.citation.startswith("Dominguez-Valentin"))
        assert "before A18" in why or "Table 1" in why, g


# ── resolve ──────────────────────────────────────────────────────────────────

def test_a_tabled_gene_is_used_as_published_and_not_corrected_again():
    for gene, sex, value in (("BRCA1", "f", 0.83), ("BRCA2", None, 0.76), ("MLH1", "m", 0.41), ("PMS2", "m", 0.13), ("PMS2", "f", 0.12),
                             ("PMS2", None, 0.12), ("PALB2", "f", 0.33)):
        r = pt.resolve(gene, sex, literature=0.6)
        assert r.value == value and r.tabled and r.multiplier is None, (gene, sex)
        assert r.literature == 0.6, "the consumer's own figure is kept beside the answer, for display"
        assert r.basis.needs_no_further_correction


def test_a_gene_with_no_tabled_estimate_gets_the_registered_multiplier_and_says_so():
    for gene in ("TP53", "RB1"):
        r = pt.resolve(gene, None, literature=0.5)
        assert r.basis is pt.Basis.DEFAULT and not r.tabled and r.multiplier == MULT
        assert r.value == round(0.5 * MULT, 4)
        assert "registered ascertainment multiplier" in r.note


def test_the_default_follows_the_registry_and_a_tabled_gene_does_not(monkeypatch):
    monkeypatch.setattr(pt, "ascertainment_multiplier", lambda: 0.5)
    assert pt.resolve("TP53", None, 0.5).value == 0.25
    assert pt.resolve("BRCA1", "f", 0.6).value == 0.83


def test_a_sex_the_source_gives_no_figure_for_falls_to_the_default_and_says_so():
    r = pt.resolve("BRCA1", "m", literature=0.6)
    assert r.basis is pt.Basis.DEFAULT and not r.tabled and r.value == round(0.6 * MULT, 4)
    assert "no figure for this sex" in r.note
    assert pt.resolve("BRCA1", "m", literature=None) is None, "nothing to fall back to is None, never a guess"


def test_a_chosen_clinic_ascertained_estimate_gets_the_multiplier(monkeypatch):
    """No gene is on that basis today. If one were, the figure is biased upward in a known direction and the registered multiplier
    stands in for the correction, labeled."""
    e = dataclasses.replace(pt.chosen("MLH1"), basis=pt.Basis.CLINIC_ASCERTAINED)
    monkeypatch.setattr(pt, "ESTIMATES", tuple(e if x.chosen and x.gene == "MLH1" else x for x in pt.ESTIMATES))
    r = pt.resolve("MLH1", None, literature=0.5)
    assert r.tabled and r.multiplier == MULT and r.value == round(0.41 * MULT, 4)
    assert r.basis is pt.Basis.CLINIC_ASCERTAINED


def test_a_default_basis_cannot_be_tabled():
    with pytest.raises(ValueError, match="default basis"):
        dataclasses.replace(pt.ESTIMATES[0], basis=pt.Basis.DEFAULT)


def test_an_estimate_with_no_usable_figure_is_refused():
    with pytest.raises(ValueError, match="by_sex"):
        dataclasses.replace(pt.ESTIMATES[0], by_sex=(("f", 1.2),))
    with pytest.raises(ValueError, match="by_sex"):
        dataclasses.replace(pt.ESTIMATES[0], by_sex=())


# ── one basis in every consumer ───────────────────────────────────────────────

GENES = list(pt.tabled_genes()) + sorted(pt.UNTABLED_ANCHOR_GENES)


@pytest.mark.parametrize("gene", GENES)
def test_the_curated_path_and_the_clinvar_path_agree_for_a_gene(gene):
    """This was the inconsistency: the same gene was one number as a curated finding (the anchor raw) and another as a ClinVar
    finding (the constant)."""
    anchor = ga.anchor_for(gene)
    resolved = pt.resolve(gene, None, anchor["penetrance"])
    assert voi._gene_penetrance(gene) == resolved.value
    rows = voi._collect(None, {"available": True, "buckets": {"actionable": [{"gene": gene}]}}, None)
    row = next(r for r in rows if gene in r["label"])
    assert row["p_event"] == resolved.value
    assert row["penetrance_literature"] == round(anchor["penetrance"], 4)
    assert row["penetrance_ascertainment"] == resolved.basis.value


@pytest.mark.parametrize("gene", ["BRCA1", "LDLR"])
def test_a_predicted_variant_resolves_its_gene_exactly_as_a_confirmed_one_does(gene):
    """Path B (a sequence model's call) and Path A (a ClinVar assertion) read one penetrance for the gene; the prediction is
    down-weighted by the registered PPV and never by a different, or no, ascertainment treatment."""
    f = {"chrom": "17", "pos": 43045711, "am_score": 0.95, "confidence": "higher", "gene": gene}
    rows = voi._collect(None, None, {"available": True, "buckets": {"damaging_confirmed_rare": [f]}})
    row = next(r for r in rows if gene in r["label"])
    res = pt.resolve(gene, None, ga.anchor_for(gene)["penetrance"])
    assert row["penetrance_corrected"] == round(res.value, 4)
    assert row["penetrance_ascertainment"] == res.basis.value
    assert row["penetrance_literature"] == round(ga.anchor_for(gene)["penetrance"], 4)


def _pool_row(gene):
    anchor = ga.anchor_for(gene)
    return {"kind": "coi", "label": gene, "gene": gene, "coi_key": anchor["coi_key"], "p_event": anchor["penetrance"]}


@pytest.mark.parametrize("gene", ["BRCA1", "BRCA2"])
def test_the_pooled_engines_start_from_the_resolved_figure_and_label_its_basis(gene):
    """The note names the cumulative risk the conversion started from: the table's figure, with no second correction. (BRCA1 and
    BRCA2 are the tabled genes the pool prices; the others are priced by their own pathways, below.)"""
    kept, _x, _u = pool_inputs.prepare([_pool_row(gene)], sex="female", age=30, horizon=10.0)
    start = pt.resolve(gene, "f", ga.anchor_for(gene)["penetrance"])
    assert kept[0]["penetrance_ascertainment"] == start.basis.value == "genotype-first"
    assert f"cumulative risk {start.value:.3f} to the quoted age" in kept[0]["penetrance_note"], kept[0].get("penetrance_note")


def test_the_pool_does_not_price_the_genes_that_have_their_own_pathway_or_no_window():
    """So their penetrance is read by those pathways, which label their own basis (the inventory test below), and the pool refuses
    the FH genes for want of a verified window rather than pricing a lifetime figure over ten years."""
    for gene in ("MLH1", "MSH2", "MSH6", "PMS2", "PALB2", "LDLR", "APOB", "PCSK9"):
        kept, excluded, _u = pool_inputs.prepare([_pool_row(gene)], sex="female", age=40, horizon=10.0)
        assert not kept and excluded, gene


def test_a_clinvar_row_is_not_corrected_a_second_time_in_the_pool():
    """`p_event` on a ClinVar row is already the resolved figure; the pool starts from the row's literature figure instead.
    Correcting the corrected figure is the double correction the economics page's card showed."""
    row = next(r for r in voi._collect(None, {"available": True, "buckets": {"actionable": [{"gene": "BRCA2"}]}}, None)
               if "BRCA2" in r["label"])
    assert row["penetrance_literature"] == 0.55 and row["p_event"] == 0.76
    kept, _x, _u = pool_inputs.prepare([row], sex="female", age=30, horizon=10.0)
    assert "cumulative risk 0.760 to the quoted age" in kept[0]["penetrance_note"]


def test_a_gene_with_no_anchor_passes_the_pool_untouched_and_is_named_unconverted():
    """A figure that is not a gene's penetrance is neither converted nor corrected here (audit round 7, A4 latent)."""
    kept, excluded, unconverted = pool_inputs.prepare(
        [{"kind": "coi", "label": "TP53", "gene": "TP53", "coi_key": "Pathogenic", "p_event": 0.5}], sex="female", age=40)
    assert kept[0]["p_event"] == 0.5 and "penetrance_ascertainment" not in kept[0] and unconverted == ["TP53"]


# ── the other consumers: published models keep the basis their own source states ──────────────────────────────────────

#: Carrier values for a tabled gene whose label is NOT the table's chosen basis, each a published model reproduced with its own
#: inputs (so its basis is the source's own statement, or none stated), pinned so a new one must be matched or named here.
PUBLISHED_MODEL_BASIS_NOT_THE_TABLES = {
    "carrier_hboc": "", "carrier_msh6_gyn": "", "carrier_pms2_gyn": "", "carrier_palb2_surveillance": "",
    # familial hypercholesterolemia: Spencer 2022's screening model and the pediatric ped101 scenario, each with its own inputs
    "carrier_fh": "", "carrier_ped_ped101": "",
    "carrier_lynch_b45": "family-based, not corrected", "carrier_hboc_b45": "family-based, not corrected",
}


def test_every_carrier_value_for_a_tabled_gene_matches_its_basis_or_is_a_named_published_model():
    from econ.totals import modeled_total as mt
    tabled = set(pt.tabled_genes())
    seen = {}
    for cv in mt.CARRIER_VALUES:
        genes = set(cv.genes) & tabled
        if not genes:
            continue
        table_basis = {pt.chosen(g).basis.value for g in genes}
        if cv.key.startswith("carrier_brca2_prostate_"):
            continue            # a prostate screening comparison for BRCA2 carriers, not the breast/ovarian penetrance
        if cv.penetrance_basis in table_basis:
            continue
        seen[cv.key] = cv.penetrance_basis
    assert seen == PUBLISHED_MODEL_BASIS_NOT_THE_TABLES, (
        "a carrier value for a tabled gene carries a basis the table does not choose; either label it from the table or "
        f"name it as a published model with its own inputs: {seen}")


def test_the_lynch_lifetime_models_already_stand_on_the_basis_the_table_now_chooses():
    """The carrier layer's Lynch models say their no-surveillance risk is Bonadona 2011's ascertainment-adjusted one; the engine's
    pooled path used to correct a different (clinic ascertained) quote on top. Both now read one basis."""
    from econ.totals import modeled_total as mt
    lynch = [cv for cv in mt.CARRIER_VALUES if cv.key.startswith("carrier_lynch_") and not cv.key.endswith("_b45")]
    assert lynch
    for cv in lynch:
        assert cv.penetrance_basis == pt.Basis.ASCERTAINMENT_ADJUSTED.value
        assert "Bonadona 2011" in cv.penetrance_ref
    assert {pt.chosen(g).citation.split()[0] for g in ("MLH1", "MSH2", "MSH6")} == {"Bonadona"}


def test_the_horizon_module_reads_the_table():
    for g in pt.tabled_genes():
        e = pt.chosen(g)
        assert ph.PENETRANCE_WINDOWS[g].to_age == e.to_age and ph.PENETRANCE_WINDOWS[g].verified == (e.to_age is not None)
        assert ph.QUOTED[g] == dict(e.by_sex)
        assert g in ph.QUOTE_IS_UNASCERTAINED
        assert ph.quoted_penetrance(g, None) == e.value_for(None)
    for g in pt.UNTABLED_ANCHOR_GENES:
        assert ph.PENETRANCE_WINDOWS[g].to_age is None and not ph.PENETRANCE_WINDOWS[g].verified
        assert g not in ph.QUOTED
        assert ph.quoted_penetrance(g, "f") is None


def test_a_converted_window_never_exceeds_the_tabled_figure():
    for g in pt.tabled_genes():
        if pt.chosen(g).to_age is None:
            continue            # the FH genes print no window and are never converted
        q = pt.chosen(g).value_for(None)
        for age in range(20, pt.chosen(g).to_age, 7):
            for horizon in (5, 10, 30):
                p, _ = ph.to_horizon(g, q, horizon, age)
                assert p is not None and p <= q + 1e-12, (g, age, horizon)


# ── the card, and the headline's label ─────────────────────────────────────────

def test_the_penetrance_card_starts_from_the_literature_figure_not_the_resolved_one():
    card = voi._penetrance_card(pt.resolve("BRCA1", None, 0.6))
    assert card["prior_literature_penetrance"] == 0.6 and card["posterior_penetrance"] == 0.83
    assert card["ascertainment_basis"] == "genotype-first" and "Gabai-Kapara" in card["src"]
    default = voi._penetrance_card(pt.resolve("TP53", None, 0.5))
    assert default["prior_literature_penetrance"] == 0.5 and default["posterior_penetrance"] == round(0.5 * MULT, 4)
    assert voi._penetrance_card(None) == {"available": False}


def test_the_card_in_a_whole_analysis_is_built_from_the_literature_figure():
    econ = {"findings_with_economics": [{"finding": "CYP2C19 intermediate", "category": "pgx", "confidence": "high"}]}
    clin = {"available": True, "buckets": {"actionable": [{"gene": "BRCA2", "condition": "Breast-ovarian cancer"}]}}
    r = voi.analyze_value_of_information(econ, clin, None, input_type="wgs", n_mc=50, person={"sex": "female", "age": 40})
    card = r.get("penetrance_correction")
    assert card and card["available"] and card["gene"] == "BRCA2"
    assert card["prior_literature_penetrance"] == round(float(ga.anchor_for("BRCA2")["penetrance"]), 4), (
        "the card must start from the anchor's literature figure; starting from the row's resolved `p_event` corrects it twice")
    assert card["posterior_penetrance"] == 0.76 and card["ascertainment_basis"] == "genotype-first"


def test_the_decision_headline_keeps_its_value_and_gains_a_basis():
    """Review B4: the headline keeps its value and gains a basis label. The label is additive; the value is the registered figure
    times the registered multiplier, as before."""
    from econ.methods import decision
    used = decision.wgs_marginal_value()["penetrance_used"]
    assert used["value"] == round(params.value("brca2_penetrance_population") * MULT, 4)
    assert used["basis"] == pt.Basis.CLINIC_ASCERTAINED.value
    assert used["ascertainment_multiplier"] == MULT
    assert used["registered_figure"] == params.value("brca2_penetrance_population")
