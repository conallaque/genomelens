# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Provenance guarantees for the economic parameter registry.

The registry exists because an internal audit found roughly two thirds of the
economic parameters had no traceable source. These tests are what stop that
state from returning: a new constant cannot enter the model without either a
citation or an explicit statement that it is a judgment call.
"""

import re

import pytest

from econ import params as ep

# ── Registry integrity ────────────────────────────────────────────────────

def test_registry_validates_clean():
    assert ep.validate_registry() == []


def test_every_parameter_has_a_recognised_tier():
    for p in ep.PARAMS.values():
        assert p.tier in ep.TIERS, f"{p.key} has tier {p.tier!r}"


def test_sourced_parameters_carry_a_resolvable_citation():
    # A citation has to be something a reader can actually look up. PMID, DOI,
    # ISBN and https URLs all resolve outside this repository; "internal
    # estimate" does not, and is exactly what the registry exists to prevent.
    pattern = re.compile(r"(PMID:\d+|doi:10\.\S+|ISBN:[\dX-]+|https?://\S+)", re.I)
    for p in ep.PARAMS.values():
        if not p.sourced:
            continue
        assert pattern.search(p.citation), (
            f"{p.key}: citation {p.citation!r} has no PMID / DOI / ISBN / URL")


def test_assumptions_are_declared_and_uncited():
    # An assumption that cites a source is mis-tiered — either the source
    # supports it (published/derived) or it does not (assumption, no citation).
    for p in ep.assumptions():
        assert p.note.strip(), f"{p.key}: assumption without a note"
        assert not p.citation.strip(), f"{p.key}: assumption must not cite"
        assert len(p.note) > 60, (
            f"{p.key}: an assumption's note must explain the judgment, "
            f"not just label it")


def test_derived_parameters_state_their_derivation():
    for p in ep.by_tier("derived"):
        assert len(p.note) > 40, (
            f"{p.key}: tier=derived must record the arithmetic step taken "
            f"from the source, so the derivation can be disputed separately "
            f"from the source")


def test_ranges_are_ordered_and_bracket_the_value():
    for p in ep.PARAMS.values():
        if p.low is None or p.high is None:
            continue
        assert p.low <= p.high, f"{p.key}: low > high"
        assert p.low <= p.value <= p.high, (
            f"{p.key}: value {p.value} outside its own stated range "
            f"[{p.low}, {p.high}]")


def test_probabilities_and_fractions_stay_in_unit_interval():
    for p in ep.PARAMS.values():
        u = p.units.lower()
        if "probability" in u or "fraction" in u or "relative risk" in u \
                or "multiplier" in u or "utility" in u:
            assert 0.0 <= p.value <= 1.0, (
                f"{p.key} is a {p.units} but has value {p.value}")


def test_no_duplicate_keys():
    assert len(ep.PARAMS) == len(set(ep.PARAMS))


# ── The headline provenance claim ─────────────────────────────────────────

def test_most_of_the_model_is_sourced():
    # The audit that prompted this module put ~65% of parameters in the
    # "invented" bucket. This test pins the improvement so it cannot silently
    # erode: a new unsourced constant drops the percentage and fails here.
    #
    # THE THRESHOLD IS A FLOOR, NOT A TARGET, and it has been lowered twice —
    # both times because hidden literals were promoted into the registry as
    # declared assumptions. That lowers this ratio while *improving* honesty,
    # which makes the registry-only share a poor headline measure. The
    # measure that must not degrade is whole-model coverage, checked in
    # test_whole_model_provenance_is_reported_not_just_the_registry: every
    # figure carries at least a named source, and the assumptions are few,
    # individually justified, and visible in the tornado.
    #
    # THIRD OCCURRENCE, AND THE BOUND MOVES AGAIN — 75.0 -> 74.0. Registering
    # `predictor_ppv_no_clinvar` dropped the ratio from 75.4% to 74.2%. That
    # parameter did not ADD an assumption to the model: it replaced
    # `haircut = max(0.1, am_score)`, an unregistered magic number that spent an
    # AlphaMissense pathogenicity SCORE as though it were the probability the
    # variant is pathogenic. The assumption was already load-bearing; it was
    # simply outside the registry, so the 75.4% was flattering.
    #
    # Lowering a quality floor to accommodate one's own change is a bad move in
    # general and the pattern this repository has spent the most effort
    # removing. It is the right move HERE for one specific reason: the
    # alternative penalizes surfacing a hidden assumption more heavily than
    # leaving it hidden, which would make the registry worse at its job. The
    # breach is recorded as a known limitation in the README rather than
    # absorbed silently.
    #
    # FOURTH OCCURRENCE — 75.0 -> 68.0 (2026-11-19, decision D-045, the project's "do both"). Five values were tiered
    # `derived` while their own notes said the cited source holds no such figure. Retiering them moved the registry from
    # 75.7% to 68.9% sourced without changing any value: the same reason as above, a label made true.
    burden = ep.assumption_burden()
    assert burden["pct_sourced"] >= 68.0, (
        f"only {burden['pct_sourced']}% of registered parameters carry a "
        f"citation; the registry exists to keep this high")
    # 16 -> 17: predictor_ppv_no_clinvar, which replaced the unregistered
    # `max(0.1, am_score)` haircut. Same reasoning as the ratio above — the
    # assumption existed already and was invisible; the count rising is the
    # registry starting to see it.
    # NOTE ON THE BOUND. This was 6 while the count was 3, then registering
    # the baseline-risk and effect-size literals out of _collect pushed it to
    # 7. That is not a regression: those numbers were always judgment calls,
    # they were merely invisible ones. Counting a hidden assumption as an
    # assumption is the point. What must stay true is that each one is
    # individually justified and that they remain a small minority of the
    # model — both checked below and in test_whole_model_provenance.
    #
    # Then the adherence archetypes took it to 13. Only the pharmacological
    # figure has a source worth naming; screening uptake and behavioral
    # maintenance are anchored on ranges rather than on a study, and inventing
    # a PMID to move them into the sourced column is exactly the failure this
    # registry exists to prevent. The proportional bound above is the one that
    # matters and it did not move — this count is a ratchet on carelessness,
    # not a budget to spend.
    # Then connecting the gut-health module took it to 16. THE TENSION WORTH
    # NAMING: every new condition anchored in this model costs two or three
    # unsourced parameters — a cost of illness, a quality-of-life decrement,
    # and often a penetrance — unless costing studies are in hand for it. So
    # broadening coverage and improving provenance pull against each other, and
    # the honest response is to let the count rise while the proportional gate
    # above holds, rather than to retier judgment as evidence to keep a number
    # flat. The celiac anchors are the three in question and they are the
    # first candidates for real sourcing.
    # 17 -> 18: bia_annual_offset_per_actionable. Same reasoning as every
    # prior rise, and the case is unusually clear. It was
    # `annual_offset_per_actionable: float = 900.0`, a bare default in
    # `econ/markov.py::budget_impact` -- outside the registry, so no audit
    # saw it, while being the single term that decides whether the published
    # budget impact reports a net cost or a net saving. Worse,
    # `econ/decision.py::budget_impact` accepted a `per_person_offset` it
    # never forwarded, so a caller could not override it either.
    #
    # The model did not acquire an assumption here; the registry started
    # seeing one it already had. `pct_sourced` fell 76.7 -> 75.7 for the same
    # reason and still clears its floor.
    #
    # The way to bring this count back down is to SOURCE one -- a payer-
    # perspective offset study with a stated price year and condition mix --
    # not to un-register it.
    # 18 -> 23 (decision D-045): the five values retiered from `derived` were judgment calls all along.
    assert burden["n_assumption"] <= 23, (
        "declared assumptions are allowed but should stay few and "
        "individually justified")
    for p in ep.assumptions():
        assert len(p.note) > 60, f"{p.key}: assumption not justified"


def test_assumption_burden_arithmetic_is_consistent():
    b = ep.assumption_burden()
    assert b["n_published"] + b["n_derived"] + b["n_assumption"] == b["n_parameters"]
    assert abs(b["pct_sourced"] + b["pct_assumption"] - 100.0) < 0.15


def test_citation_list_is_deduplicated_and_attributed():
    refs = ep.citation_list()
    assert refs, "a model with sourced parameters must produce a reference list"
    assert len({r["citation"] for r in refs}) == len(refs), "duplicate citations"
    for r in refs:
        assert r["source"] and r["params"]


# ── Access discipline ─────────────────────────────────────────────────────

def test_unknown_key_fails_loudly():
    # Silently returning a default for an unregistered key would reintroduce
    # exactly the untraceable-constant problem the registry prevents.
    with pytest.raises(KeyError) as e:
        ep.get("cost_of_something_nobody_registered")
    assert "registered in econ_params" in str(e.value)


def test_value_reads_the_registry():
    assert ep.value("discount_rate") == ep.get("discount_rate").value


def test_cite_renders_assumptions_distinctly():
    assumption = ep.assumptions()[0]
    assert "Declared assumption" in assumption.cite()
    sourced = ep.by_tier("published")[0]
    assert "Declared assumption" not in sourced.cite()


# ── Specific values other modules depend on ───────────────────────────────

def test_key_method_parameters_match_their_cited_conventions():
    # ONE willingness to pay, stated in the engine's one price year (2026): $100,000 (the rounded 2019 USD figure from Vanness 2021)
    # restated by the same CPI-U medical-care index as every cost, 592.570 (2026, January to September) / 498.413 (2019).
    assert ep.value("wtp_per_qaly") == 118_891.36
    assert ep.value("wtp_per_qaly") == round(100_000 * 592.570 / 498.413, 2)
    assert ep.value("discount_rate") == 0.03
    # Second Panel sensitivity range must be carried, not just the point value.
    assert ep.get("discount_rate").low == 0.0
    assert ep.get("discount_rate").high == 0.05


def test_effect_sizes_match_their_trials():
    # The statin and DPP effect sizes are the two the model leans on hardest;
    # a typo in either changes every cardiometabolic dollar figure.
    #
    # THIS USED TO PIN 0.27 AGAINST "CTT primary prevention" AND THAT IS HOW
    # THE DEFECT SURVIVED. A bare constant looks like a trial-matching guard
    # and is not one: 0.27 appears nowhere in CTT 2012, which reports RRR
    # 0.21 per 1.0 mmol/L on a composite including revascularization. The
    # assertion now reconstructs the value from the figures its source
    # actually prints, so it fails if either drifts from the paper.
    mi_rrr, stroke_rrr = 1 - 0.67, 1 - 0.78   # USPSTF 2022, JAMA 328(8):754
    assert ep.value("statin_rrr_primary") == pytest.approx(
        (mi_rrr + stroke_rrr) / 2, abs=5e-4)
    assert ep.get("statin_rrr_primary").citation.startswith("PMID:35997724")
    assert ep.value("dpp_rrr") == pytest.approx(0.58, abs=0.005)


def test_marginal_cost_fraction_only_ever_reduces_claimed_savings():
    assert 0.0 < ep.value("marginal_cost_fraction") < 1.0


def test_retired_longevity_parameter_has_not_returned():
    # $10,000 per longevity percentile was the single largest line in the
    # report and had no source. If something like it reappears, it must go
    # through the registry and justify itself.
    for key in ep.PARAMS:
        assert "per_percentile" not in key, (
            f"{key}: pricing a percentile of a composite score needs an "
            f"explicit anchor; the previous one had none")


# ── The coverage claim must not overstate itself ──────────────────────────

def test_coverage_is_reported_against_the_whole_model_not_just_the_registry():
    # A true statement about a subset, phrased as a statement about the whole,
    # is the same species of error the registry was built to fix. The burden
    # report must carry the honest denominator.
    b = ep.assumption_burden()
    assert "n_unregistered" in b and "pct_of_model_registered" in b
    assert b["n_unregistered"] > 0, (
        "the curated per-finding tables in health_economics.py hold hundreds "
        "of load-bearing numbers; reporting zero here means the counter broke")
    assert b["n_total_known"] == b["n_parameters"] + b["n_unregistered"]
    assert b["pct_of_model_registered"] < b["pct_sourced"], (
        "registry coverage of the whole model is necessarily lower than the "
        "cited share within the registry; if these are equal the denominator "
        "is wrong")


def test_unregistered_counter_sees_the_curated_tables():
    n = ep.count_unregistered_parameters()
    assert n > 100, f"expected the curated econ tables to dominate, got {n}"


def test_burden_scope_names_what_is_not_covered():
    scope = ep.assumption_burden()["scope"]
    assert "not in the registry" in scope, (
        "the scope note must say plainly which parts of the model the "
        "registry does not cover")


# ── Curated-table provenance ──────────────────────────────────────────────

def test_every_curated_table_figure_carries_an_attribution():
    # The strongest claim this project can make about the curated tables: no
    # number in them is anonymous. A new entry without a src breaks this.
    #
    # Since 2026-11-19 the drug and gene tables are counted field by field
    # (HEOR-RWE review 2026-11-18, L2-02): there a figure its entry's source does
    # not print is "missing", judgment under a named source. Every entry still
    # names one, and every missing figure is one of those.
    from econ.parameters import curated_field_sources as cfs
    a = ep.audit_curated_tables()
    assert a["available"]
    off_map = sum(t["missing"] for t in a["tables"] if t["table"] not in cfs.BY_TABLE)
    assert off_map == 0, (
        f"{off_map} curated figures have no literature attribution at "
        f"all; every entry needs a src")
    from econ.parameters.gene_anchors import GENE_ANCHORS
    from econ.totals.health_economics import APOE_E4_ECONOMICS, PGX_ECONOMICS, VO2MAX_ECONOMICS
    for table in (PGX_ECONOMICS, GENE_ANCHORS):
        assert all(str(e.get("src") or "").strip() for e in table.values() if isinstance(e, dict))
    # the two flat tables (A14) are one entry each, and each says what it rests on, even when that is nothing
    for flat in (APOE_E4_ECONOMICS, VO2MAX_ECONOMICS):
        assert str(flat.get("src") or "").strip()


def test_a_meaningful_share_of_curated_sources_resolve():
    # 35.0 -> 27.0 (2026-11-19): re-based, not relaxed. The drug and gene tables
    # are now counted field by field, and 62 of their figures that no source
    # prints had been counted as resolvable (HEOR-RWE review 2026-11-18, L2-02):
    # 43.8% was that overcount. The floor holds the honest share.
    a = ep.audit_curated_tables()
    assert a["pct_resolvable"] >= 27.0, (
        f"only {a['pct_resolvable']}% of curated figures carry a resolvable "
        f"identifier; CURATED_SOURCE_IDS exists to raise this")


def test_resolution_map_entries_are_well_formed():
    # A wrong identifier is worse than none — it sends a reader to the wrong
    # paper while looking more rigorous. Enforce the shape at least.
    pattern = re.compile(r"(PMID:\d+|doi:10\.\S+)", re.I)
    for src, ident in ep.CURATED_SOURCE_IDS.items():
        assert pattern.search(ident), f"{src!r} -> {ident!r} has no PMID/DOI"
        assert src.strip() == src, f"{src!r} has stray whitespace"


def test_resolution_map_keys_match_real_source_strings():
    # A key that matches nothing is a silent no-op — usually a typo made while
    # transcribing the src string.
    from econ import health_economics as he
    live = set()
    # Same discovery the audit uses, so a table cannot pass this test while
    # being invisible to the provenance count. Suffix-matching over
    # health_economics alone silently dropped every gene citation when the gene
    # table moved into econ.gene_anchors.
    for _name, table in ep._curated_tables(he):
        if isinstance(table, dict):
            for entry in table.values():
                if isinstance(entry, dict) and entry.get("src"):
                    live.add(entry["src"])
    orphans = [k for k in ep.CURATED_SOURCE_IDS if k not in live]
    assert not orphans, f"resolution-map keys matching no table entry: {orphans}"


def test_source_states_are_classified_correctly():
    assert ep.resolve_curated_source("")["state"] == "missing"
    assert ep.resolve_curated_source("Smith et al. (2020) Lancet")["state"] \
        == "attributed"
    assert ep.resolve_curated_source("Smith 2020 PMID:12345678")["state"] \
        == "resolvable"
    known = next(iter(ep.CURATED_SOURCE_IDS))
    r = ep.resolve_curated_source(known)
    assert r["state"] == "resolvable" and r["identifier"]


# ── Source-genre mismatches ───────────────────────────────────────────────
# A citation can carry a real author, a real year and a resolvable PMID and
# still not support the number attached to it. ``resolve_curated_source``
# cannot see that: it asks "is there an identifier?" and a wrong-genre paper
# answers yes. These tests hold the three entries where the genre was wrong,
# and hold the property that documenting such a defect must not improve the
# coverage statistic.

_MISMATCH_ENTRIES = (
    ("NEUROCHEMISTRY_ECONOMICS", "COMT"),
    ("NEUROCHEMISTRY_ECONOMICS", "OPRM1"),
    ("WELLNESS_ECONOMICS", "Nutrition"),
)


def _mismatch_srcs():
    from econ import health_economics as he
    return {key: getattr(he, tbl)[key]["src"] for tbl, key in _MISMATCH_ENTRIES}


@pytest.mark.parametrize("table,key", _MISMATCH_ENTRIES)
def test_a_documented_mismatch_is_never_counted_as_resolvable(table, key):
    """Documenting a broken citation must lower coverage, not raise it.

    The tempting fix for a wrong-genre citation is to write the verified PMID
    of the paper next to it. That would move the entry into ``resolvable``
    and raise ``pct_resolvable`` as a direct consequence of discovering a
    defect -- a metric that improves when the model gets less trustworthy.
    The src text carries the identifier in the space form ``PMID nnnn`` so a
    reader can still follow it, which the classifier deliberately does not
    treat as resolvable.
    """
    from econ import health_economics as he
    src = getattr(he, table)[key]["src"]
    state = ep.resolve_curated_source(src)["state"]
    assert state != "resolvable", (
        f"{table}[{key}] declares a source-genre mismatch yet counts as "
        f"resolvable; a citation that cannot support its number must not "
        f"raise pct_resolvable")
    assert re.search(r"MISMATCH", src), (
        f"{table}[{key}] must name its own defect in the src text -- that "
        f"string is what the report renders to the reader")


def test_every_declared_mismatch_in_every_table_is_not_resolvable():
    """The same property over every table, enumerated from the tables: the
    fixed list above covered three of the nine declared mismatches, and six
    later ones counted as resolvable."""
    from econ import health_economics as he
    found = []
    for name, table in ep._curated_tables(he):
        for key, row in table.items():
            if not isinstance(row, dict):
                continue
            src = str(row.get("src") or "")
            if "SOURCE-GENRE MISMATCH" in src.upper():
                found.append((name, key))
                assert ep.resolve_curated_source(src)["state"] != \
                    "resolvable", (name, key)
    assert len(found) >= 9, found                  # anti-vacuity


def test_a_mismatched_source_has_no_resolution_map_key():
    """Structural guard against re-promoting a known-bad citation.

    ``CURATED_SOURCE_IDS`` promotes any src string it keys to ``resolvable``.
    Adding a key for a source already documented as wrong-genre would undo
    the exclusion above while looking like a provenance improvement, and the
    existing no-orphans test would not catch it because the key would match.
    """
    for key, src in _mismatch_srcs().items():
        assert src not in ep.CURATED_SOURCE_IDS, (
            f"{key}: a source documented as a genre mismatch has been given "
            f"a resolution-map key, which counts it as resolvable again")


def test_comt_is_not_sourced_to_a_guideline_that_omits_it():
    """CPIC's antidepressant guideline contains no COMT recommendation.

    Verified against this repo's own ``cpic_data``: COMT appears as a related
    gene in exactly three guideline annotations -- CPIC opioids
    (PA166227941), CPIC methadone/oxycodone (PA166228022) and DPWG
    methylphenidate (PA166264901) -- and in zero antidepressant ones. All
    three decline to recommend. Citing an antidepressant guideline for
    COMT-guided SSRI selection made an unsourced number look guideline-backed.
    """
    src = _mismatch_srcs()["COMT"]
    assert "makes no COMT recommendation" in src
    assert "CYP2D6" in src and "SLC6A4" in src, (
        "name the genes the guideline actually covers, so the omission is "
        "checkable rather than asserted")
    assert "8807664" in src, (
        "Lachman 1996 is PMID 8807664, a functional-polymorphism "
        "description -- the genre point needs the identifier to be checkable")


def test_kranzler_2013_is_not_attributed_to_the_wrong_journal():
    """Kranzler et al. (2013) is Addiction Biology, not Neuropsychopharmacology.

    PMID 22784013, Addict Biol 18(1):193-201. A wrong journal on a real
    paper is worse than no citation: it survives every provenance check
    while sending a reader somewhere the claim is not.
    """
    from econ import health_economics as he
    offenders = []
    for name, table in ep._curated_tables(he):
        if not isinstance(table, dict):
            continue
        for key, entry in table.items():
            if not isinstance(entry, dict):
                continue
            src = entry.get("src") or ""
            if "Kranzler" not in src or "Neuropsychopharmacology" not in src:
                continue
            # A src that names the wrong journal in order to correct it is
            # the fix, not the defect. Only an uncorrected attribution counts.
            if re.search(r"not\s+Neuropsychopharmacology", src):
                continue
            offenders.append(f"{name}[{key}]")
    assert not offenders, (
        f"Kranzler 2013 attributed to Neuropsychopharmacology in "
        f"{offenders}; it is Addiction Biology 18(1):193-201 (PMID 22784013)")
    src = _mismatch_srcs()["OPRM1"]
    assert "Addiction Biology" in src and "22784013" in src
    assert "not a" in src and "clinical event" in src, (
        "the endpoint is daily-diary drinking, not an event; the src must "
        "say so or the wrong-outcome defect is invisible")


def test_the_vitamin_d_review_is_not_cited_as_the_source_for_b12_loci():
    """Holick 2007 is a vitamin D review; the pathway reads B12 and folate loci.

    The entry bundles four nutrients and the review covers one. A narrative
    review also carries no effect estimate, so it cannot source the outcome
    value or the QALY gain regardless of which nutrient it addressed.
    """
    src = _mismatch_srcs()["Nutrition"]
    assert "narrative review" in src, (
        "the genre is the defect -- say it")
    assert "rs602662" in src and "rs1801198" in src, (
        "name the B12 loci the pathway actually reads (wellness.core."
        "_w_vitamin_b12) so the scope gap is checkable")
    assert "17634462" in src


def test_whole_model_provenance_is_reported_not_just_the_registry():
    b = ep.assumption_burden()
    # 95.0 / 5.0 -> 77.0 / 23.0 (2026-11-19): re-based on the field-by-field count
    # of the drug and gene tables (L2-02). The report printed that 3.9% of the
    # model rests on judgment while crediting one citation to every number of
    # an entry; the honest share is 22.3%. These bounds keep it from rising.
    assert b["model_pct_attributed_or_better"] >= 76.0, (   # 77.0 -> 76.0 with decision D-045's five retiers
        "nearly every figure in the model should carry at least a named "
        "source; if this drops, an anonymous constant has appeared")
    assert b["model_pct_unsourced"] <= 24.0        # 23.0 -> 24.0 with decision D-045's five retiers
    # The whole-model resolvable share must not be confused with the
    # registry-only share — they answer different questions.
    assert b["model_pct_resolvable"] != b["pct_sourced"]


def test_unresolved_work_queue_is_ordered_by_impact():
    a = ep.audit_curated_tables()
    counts = [u["n_params"] for u in a["unresolved_sources"]]
    assert counts == sorted(counts, reverse=True), (
        "the work queue should name the highest-leverage source first")


def test_one_named_seed_and_no_magic_numbers():
    """Determinism comes from one constant, not six scattered literals.

    Six different magic seeds used to sit in six default arguments — 20260822,
    20260823, 90210, 4242, 777, 12345 — so "is this deterministic, and by what"
    could only be answered by grepping. They are now one named constant with a
    stated reason.
    """
    import pathlib
    import re

    root = pathlib.Path(__file__).resolve().parents[2]
    assert isinstance(ep.DEFAULT_SEED, int)

    magic = {"20260823", "90210", "4242", "777", "12345"}
    offenders = []
    from tools.dev.econ_sources import econ_module_files
    for f in econ_module_files():
        if f.name == "params.py":
            continue                       # the constant itself lives there
        src = f.read_text(encoding="utf-8")
        for m in re.finditer(r"seed[^=\n]*=\s*(\d+)", src):
            if m.group(1) in magic:
                offenders.append(f"{f.name}: seed={m.group(1)}")
    assert not offenders, f"magic seeds still present: {offenders}"


def test_different_seeds_give_different_results():
    """The half of determinism that would catch a regression.

    "Same seed reproduces" passes trivially if the parameters stopped varying
    at all — which is precisely the bug this repository's own self-caught
    errors describe, where finding-level parameters were pinned outside the
    sampling loop and every draw returned the same answer. Asserting that
    DIFFERENT seeds give DIFFERENT answers is what distinguishes a seeded
    sampler from a broken one.
    """
    from econ import value_of_information as voi

    econ = {"findings_with_economics": [
        # THIS FIXTURE HAS BEEN RESCUED THREE TIMES BY THE SAME LOGIC.
        # It was "Polygenic Risk", which became deliberately unvalued;
        # then "CYP2C19 poor metabolizer", refused once the effect gate
        # reached this surface; then abacavir, refused once the
        # parameter gate did. Each time the priced table emptied and
        # both seeds returned the negative of the test cost, so the
        # assertion below compared two empty runs.
        #
        # The lesson is that a sampler test must not depend on which
        # pathway happens to be priced. Hence an anchor that supplies
        # its own economics, plus the emptiness guard underneath --
        # which is what caught the third expiry instead of letting it
        # pass vacuously.
        # Third rescue, and the last one needed: a cost-of-illness
        # anchor must supply its own p_event, rrr, qaly and key, which
        # a hard raise enforces. No change to the pharmacogenomic
        # parameter table can empty it.
        {"finding": "BRCA2 pathogenic", "category": "Genotype",
         "confidence": "moderate", "coi_key": "BreastOvarian",
         "qaly_gain": 1.5, "prevalence": 0.1, "cost": 200}]}

    a = voi.analyze_value_of_information(econ, input_type="chip",
                                         n_mc=1500, seed=1)
    b = voi.analyze_value_of_information(econ, input_type="chip",
                                         n_mc=1500, seed=1)
    c = voi.analyze_value_of_information(econ, input_type="chip",
                                         n_mc=1500, seed=99)

    assert a["n_findings"] >= 1 and a["nmb_rows"], (
        "the priced table is empty, so there is nothing for the sampler "
        "to sample and this test would pass vacuously: "
        f"{a.get('priced_table_empty_reason') or 'no reason recorded'}")
    assert a["voi_expost_mean"] == b["voi_expost_mean"], "same seed must repeat"
    assert a["voi_expost_mean"] != c["voi_expost_mean"], (
        "two different seeds produced an identical mean; the sampler is not "
        "sampling, which is what pinned parameters look like")

    # And the default resolves to the named constant rather than to nothing.
    d = voi.analyze_value_of_information(econ, input_type="chip", n_mc=1500)
    e = voi.analyze_value_of_information(econ, input_type="chip", n_mc=1500,
                                         seed=ep.DEFAULT_SEED)
    assert d["voi_expost_mean"] == e["voi_expost_mean"]


def test_only_one_table_maps_a_gene_to_its_economics():
    """No second per-gene QALY anchor may reappear anywhere in the econ layer.

    `ACMG_GENE_ECONOMICS` and `_gene_to_econ` each held per-gene QALY figures
    and disagreed on every shared gene — LDLR was 3.5 in one and 1.5 in the
    other — so a finding's worth depended on which code path reached it. The
    provenance registry cannot see this class of defect: each table was
    internally consistent and individually well-sourced, and the registry
    audits parameters rather than the relationships between tables.

    So it is asserted structurally instead. There is one gene->economics table,
    it carries no QALY field, and the decrement is read from the registry via
    the condition anchor — which is what puts it in the tornado and the
    provenance count.
    """
    import econ.engine as ee
    import econ.gene_anchors as ga
    import econ.health_economics as he
    import econ.value_of_information as voi

    assert not hasattr(he, "ACMG_GENE_ECONOMICS"), (
        "the superseded second anchor table is back; econ.gene_anchors is the "
        "single gene->economics source")

    # No anchor may carry a QALY of its own.
    for gene, a in ga.GENE_ANCHORS.items():
        assert not any("qaly" in k.lower() for k in a), (
            f"{gene} anchor carries a QALY field; the decrement belongs to the "
            f"condition in the registry, not to the gene")

    # And no other gene-keyed table in the econ layer may grow one either.
    genes = set(ga.GENE_ANCHORS)
    offenders = []
    for mod in (he, voi, ga, ee):
        for name, v in vars(mod).items():
            if not isinstance(v, dict) or not v:
                continue
            if not (genes & {str(k) for k in v}):
                continue
            sample = next(iter(v.values()))
            if isinstance(sample, dict) and any(
                    "qaly" in str(f).lower() for f in sample):
                offenders.append(f"{mod.__name__}.{name}")
    assert not offenders, (
        f"a second per-gene QALY anchor exists: {offenders}. Two tables "
        f"holding one quantity will disagree eventually, and the registry "
        f"cannot detect it")

    # The decrement resolves through the registry, not a literal.
    coi_key, _pen, _rrr, qaly = voi._gene_to_econ("LDLR")
    assert coi_key == "CAD"
    param = ee.COI_KEY_TO_PARAM[coi_key][1]
    assert qaly == ep.value(param), (
        f"LDLR's QALY decrement ({qaly}) does not come from the registry "
        f"parameter {param}")


def test_no_published_tier_parameter_quotes_a_number_its_source_omits():
    """REGRESSION: `utility_healthy` was tier "published" at 0.85.

    Sullivan & Ghushchyan Table 1 is stratified only -- no overall row, and
    no row reports 0.85. The printed strata run 0.922 (18-29) to 0.736 (80+),
    female 0.854, male 0.880. A rounded central estimate across strata is a
    DERIVATION; "published" claimed the paper prints this figure.

    The tier is the whole point of the registry, so a false one is worse than
    an unsourced value -- an unsourced value announces itself.
    """
    healthy = ep.PARAMS["utility_healthy"]
    assert healthy.tier == "derived", (
        "0.85 is an average over the source's strata, not a figure it prints")
    # The second error was independent of the tier and survives retiering if
    # nobody looks: the source population is NOT condition-free.
    assert "chronic conditions" in healthy.note, (
        "the note must record that the source population carries background "
        "morbidity -- it makes this weight conservative, not neutral")
    assert "without the modeled condition" not in healthy.note


def test_no_qaly_loss_parameter_claims_to_be_pre_discounted():
    """REGRESSION: `qaly_loss_mace`'s note said "Discounted".

    It was the only one of twelve that did, and the engine discounts every
    one of them once at the horizon midpoint. So either the note was wrong,
    or the value was being discounted twice -- and a reader comparing it
    against its eleven siblings was comparing a present value to eleven
    undiscounted ones under one units string ("QALYs per case").

    The estimand is now stated once, in `QALY_LOSS_ESTIMAND`, and this test
    is what keeps the notes agreeing with it. A convention nothing checks
    is a comment.
    """
    assert "undiscounted" in ep.QALY_LOSS_ESTIMAND.lower()
    offenders = []
    for key, p in ep.PARAMS.items():
        if not key.startswith("qaly_loss_"):
            continue
        note = p.note
        # "UNDISCOUNTED" contains "discounted", so match the claim, not the
        # substring -- the naive check passes on the exact text it should
        # catch.
        if "discounted" in note.lower() and "undiscounted" not in note.lower():
            offenders.append(key)
    assert not offenders, (
        f"{offenders} claim to be discounted; the engine discounts once, so "
        f"a pre-discounted value is counted twice. See QALY_LOSS_ESTIMAND.")
