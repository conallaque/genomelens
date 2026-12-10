# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Owner, 2026-11-08: "Other modeled values" must always come before "no headline value" in the program's results for every run.

Every surface that can say a genome has no headline value is rendered for the seven PUBLIC fixture genomes (tests/fixtures/presentation),
and on every page that says it, the "Other modeled values" block comes first: the values the genome has, or a line saying it has none.
"""
from __future__ import annotations

import contextlib
import gzip
import html
import io
import json
import re
from pathlib import Path

import pytest

from report import economic_editions as ED
from report import economic_opportunity as eo
from report import economic_report as er
from report.findings_first import render_findings_first
from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"
NAMES = ("hu4AE0F2", "hu9B70F8", "huB74692", "HG003", "huFE0257", "huC8266A", "NA12878")
NO_HEAD = re.compile(r"no headline value", re.I)
OTHERS = "Other modeled values"


def _payload(name: str):
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


def _text(h: str) -> str:
    h = re.sub(r"<style.*?</style>", " ", h, flags=re.S)
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", h))).strip()


def _pages(h: str) -> list:
    """Each sheet of a paged document, or the whole document when it is not paged."""
    return re.findall(r'<section class="sheet[^"]*".*?</section>', h, re.S) or [h]


SURFACES = {
    "economic page": lambda p, n: eo.render_economic_opportunity(p),
    "findings-first report": lambda p, n: render_findings_first(p),
    "six-page economic report": lambda p, n: er.render_economic_report(p, f"{n}.vcf.gz"),
    "payer brief": lambda p, n: ED.render_payer_brief(p, f"{n}.vcf.gz"),
    "HEOR dossier": lambda p, n: ED.render_heor_dossier(p, f"{n}.vcf.gz"),
    "genomics summary": lambda p, n: ED.render_genomics_summary(p, f"{n}.vcf.gz"),
}


@pytest.fixture(scope="module")
def rendered():
    out = {}
    with contextlib.redirect_stdout(io.StringIO()):
        for n in NAMES:
            p = _payload(n)
            for s, fn in SURFACES.items():
                out[(s, n)] = fn(p, n)
    return out


def test_other_modeled_values_come_before_no_headline_value_on_every_page(rendered):
    checked = set()
    for (surface, n), doc in rendered.items():
        for i, page in enumerate(_pages(doc)):
            t = _text(page)
            m = NO_HEAD.search(t)
            if not m:
                continue
            checked.add((surface, n))
            assert OTHERS in t[:m.start()], f"{surface}, {n}, page {i + 1}: 'No headline value' comes before '{OTHERS}'"
    # anti-vacuity: the genomes without a headline reached every surface that can say so
    no_lead = {n for n in NAMES if not (eo.opportunity_items(_payload(n)) or {}).get("headline")}
    assert {"HG003", "huFE0257"} <= no_lead
    assert {s for s, n in checked if n in no_lead} == set(SURFACES), checked


def test_a_genome_with_no_modeled_value_still_gets_the_block_first_saying_so():
    """The block is shown even when it is empty, so the order holds for every run; its line says there is nothing to show."""
    m = {"headline": None, "items": [], "sc": {}}
    t = _text(eo._page1(m, "empty.vcf.gz", public=False))
    assert t.index(OTHERS) < NO_HEAD.search(t).start() and eo.NO_OTHER_VALUES in t
    card = _text(ED._other_values_card(m, cap=3))
    assert card.startswith(OTHERS) and eo.NO_OTHER_VALUES in card
