# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The two PGx values the program used to withhold (coordinator's batch-15 order, the project's rule of 2026-11-29: a calculated value with its
label, never a bare refusal).

1. Beside a normal call on a partial panel: the chance that an allele the panel cannot test is present, from the CPIC allele frequency tables.
2. For a gene withheld as Indeterminate because a defining site was not typed: the expected activity score, weighted by how common the untyped
   alleles are.
"""
from __future__ import annotations

import contextlib
import io
import json
from pathlib import Path

import pytest

from core.provenance_labels import CALCULATED_FROM_PUBLISHED, ESTIMATED
from pgx.frequencies import UNTESTED_CPIC_NAMES, expected_activity, untested_chance

ROOT = Path(__file__).resolve().parents[2]
TABLE = json.loads((ROOT / "data" / "cpic_cc0" / "allele_frequencies.json").read_text())


@pytest.fixture(scope="module")
def pgx():
    """The production PGx result on the committed synthetic chip (an existing fixture, not a person)."""
    with contextlib.redirect_stdout(io.StringIO()):
        from analyze import parse_dna_file
        from pgx.core import analyze_pgx
        return analyze_pgx(parse_dna_file(str(ROOT / "data" / "test_genome.txt")))


# ── the committed table ──────────────────────────────────────────────────

def test_the_table_names_its_source_and_covers_every_untested_set():
    p = TABLE["provenance"]
    assert "cpicpgx.org" in p["source"] and p["license"].startswith("CC0") and p["retrieved"]
    for gene, names in UNTESTED_CPIC_NAMES.items():
        listed = TABLE["genes"][gene]
        assert [n for n in names if n in listed], gene          # at least one untested allele has a published frequency
        for n in names:
            assert n not in listed or listed[n]["frequency"], (gene, n)


def test_every_frequency_is_a_proportion():
    for gene, alleles in TABLE["genes"].items():
        for name, a in alleles.items():
            for group, f in a["frequency"].items():
                assert 0.0 <= f <= 1.0, (gene, name, group, f)


# ── the chance an untested allele is present ─────────────────────────────

def test_the_chance_is_hardy_weinberg_on_the_summed_frequencies():
    out = untested_chance("CYP2C19")
    q = sum(TABLE["genes"]["CYP2C19"][n]["frequency"].get("East Asian", 0.0) for n in UNTESTED_CPIC_NAMES["CYP2C19"])
    assert out["untested_chance"]["East Asian"] == pytest.approx(1 - (1 - q) ** 2, abs=1e-6)
    assert out["untested_chance_label"] == CALCULATED_FROM_PUBLISHED
    assert "CPIC allele frequencies" in out["untested_chance_basis"] and "Hardy-Weinberg" in out["untested_chance_basis"]
    assert out["untested_chance_line"].startswith("Chance an allele this panel cannot test is present")


def test_a_gene_with_no_untested_set_gets_no_chance():
    assert untested_chance("VKORC1") == {} and untested_chance("DPYD") == {}


def test_each_gene_with_untested_alleles_carries_the_chance_in_every_edition(pgx):
    from report.pages.pgx import build_pgx_html
    from report.pages.pgx_compact import _phenotype_cell
    from report.pgx_cards import frequency_text, list_body
    shown = [g for g, r in pgx["per_gene"].items() if r.get("untested_chance_line")]
    from pgx.definition_calls import (
        ENABLED,  # a gene read at every CPIC defining position lists only what this input did not read, so it may have nothing left to chance
    )
    assert len(shown) + len(ENABLED) >= 7 and ("CYP2C19" in shown or "CYP2C19" in ENABLED)
    html_, body = build_pgx_html(pgx), list_body(pgx, table={})
    for gene in shown:
        r = pgx["per_gene"][gene]
        assert r["untested_alleles"], gene                      # a chance only where the panel declares untested alleles
        assert r["untested_chance_line"] in html_ and r["untested_chance_line"] in body
        assert CALCULATED_FROM_PUBLISHED in _phenotype_cell(r)
        assert frequency_text(r).startswith(CALCULATED_FROM_PUBLISHED)


# ── the expected activity of a gene whose defining site was not typed ────

def _cyp2d6_def():
    from pgx.core import GENES
    return GENES["CYP2D6"]


def test_expected_activity_weights_each_untyped_allele_by_its_frequency():
    out = expected_activity("CYP2D6", _cyp2d6_def(), 2.0, ["rs1065852", "rs28371725"])
    f10 = TABLE["genes"]["CYP2D6"]["*10"]["frequency"]["East Asian"]
    f41 = TABLE["genes"]["CYP2D6"]["*41"]["frequency"]["East Asian"]
    assert out["expected_activity"]["East Asian"] == pytest.approx(2.0 - 2 * f10 * 0.75 - 2 * f41 * 0.75, abs=1e-3)
    assert out["expected_activity_label"] == ESTIMATED
    assert "*10 at rs1065852" in out["expected_activity_basis"] and "not this person's call" in out["expected_activity_basis"]


def test_no_expected_activity_without_a_typed_score_or_an_untyped_allele():
    assert expected_activity("CYP2D6", _cyp2d6_def(), None, ["rs1065852"]) == {}
    assert expected_activity("CYP2D6", _cyp2d6_def(), 2.0, []) == {}
    assert expected_activity("VKORC1", {"variants": []}, 2.0, ["rs9923231"]) == {}


def test_the_unread_gene_shows_its_expected_activity_beside_the_typed_score(pgx):
    from report.pages.pgx import build_pgx_html
    r = pgx["per_gene"]["CYP2D6"]
    assert r["indeterminate"] and r["activity_score"] is None   # the call itself is unchanged
    assert r["expected_activity_line"] in build_pgx_html(pgx)
    assert r["typed_sites_activity"] == 2 and max(r["expected_activity"].values()) <= 2
