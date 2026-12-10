# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E16 (ledger E-317): a provisional finding's identity is said in words at the write boundary, like a benefit identity.

E6's closed table put `benefit:pgx:clopidogrel` in words ("pharmacogenomic decision: clopidogrel") but had nothing for the other identity family of the economics tables, `provisional:gene:monogenic:apoe`
and `provisional:trait:wellness_trait:nutrition`, so the APOE row of every report printed its engine identity in the row's key cell (two occurrences on the synthetic run; found by the parity
check of the rebased stack). The boundary now says "provisional finding: APOE (monogenic gene)" (the symbol was lower case until E26, ledger E-366). The attributes the parity tools read are untouched. Each test fails on the boundary at E15.
Synthetic inputs only."""
from __future__ import annotations

import contextlib
import html as htmllib
import io
import re

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from report import reader_text as rt
    from tools.demo.econ_reference_scenario import artifacts, build

ENGINE_ID = re.compile(r"\b(?:benefit|provisional):[A-Za-z0-9_]+(?::[A-Za-z0-9_.*+\-]+)+")


def _visible(html: str) -> str:
    return htmllib.unescape(re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>|<script.*?</script>", "", html, flags=re.S)))


@pytest.mark.parametrize("identity, words", [
    ("provisional:gene:monogenic:apoe", "provisional finding: APOE (monogenic gene)"),
    ("provisional:trait:wellness_trait:nutrition", "provisional finding: nutrition (wellness trait)"),
    ("provisional:trait:pgx_trait:caffeine_metabolism", "provisional finding: caffeine metabolism (pgx trait)"),
])
def test_a_provisional_identity_is_said_in_words(identity, words):
    assert rt.identifiers_in_words(f"<td>{identity}</td>") == f"<td>{words}</td>"
    assert rt.reader_text(f"<td>{identity}</td>").count(words) == 1


def test_the_attribute_the_parity_tools_read_keeps_the_identity():
    row = '<tr data-econ-key="provisional:gene:monogenic:apoe"><td>provisional:gene:monogenic:apoe</td></tr>'
    out = rt.identifiers_in_words(row)
    assert 'data-econ-key="provisional:gene:monogenic:apoe"' in out and "<td>provisional finding: APOE (monogenic gene)</td>" in out


@pytest.fixture(scope="module")
def pages():
    with contextlib.redirect_stdout(io.StringIO()):
        return artifacts(build())


def test_no_page_of_the_reference_scenario_shows_an_engine_identity_after_the_boundary(pages):
    left = {name: ENGINE_ID.findall(_visible(rt.reader_text(html))) for name, html in pages.items()}
    assert not any(left.values()), left


def test_the_sweep_sees_them_without_the_provisional_words(monkeypatch):
    """Non-vacuity: with the provisional words off, the sweep still finds an engine identity in a cell that carries one. (The reference scenario's pages no longer print any: the economics ledger shows plain names and keeps
    the raw ids in an attribute, so the premise is a synthetic cell, not the pages.)"""
    cell = "<td>provisional:gene:monogenic:apoe</td><td>benefit:pgx:clopidogrel</td>"
    assert len(ENGINE_ID.findall(_visible(rt.reader_text(cell)))) == 0
    monkeypatch.setattr(rt, "_PROVISIONAL_ID", re.compile(r"(?!x)x"))
    monkeypatch.setattr(rt, "_BENEFIT_ID", re.compile(r"(?!x)x"))
    assert len(ENGINE_ID.findall(_visible(rt.reader_text(cell)))) > 0
