# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): no id appears twice on the report page.

The review reported "duplicate HTML ids". Checked with an HTML parser on the synthetic chip's report, exactly one was real:
`id="detoxification"` sat on the Detoxification category's <details> and on the detox section's <section>; the other repeats the
review's regular expression found are `data-econ-id` attributes (the economic anchors, which repeat on purpose). The category's id now takes
a suffix when its slug is also a section's anchor, and the contents link follows. Fails on batch 1 (0f5603ad)."""
from __future__ import annotations

import contextlib
import io
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


class _Ids(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids: list[str] = []
        self.hrefs: list[str] = []

    def handle_starttag(self, tag, attrs):
        for k, v in attrs:
            if k == "id" and v:
                self.ids.append(v)
            if k == "href" and v and v.startswith("#"):
                self.hrefs.append(v[1:])


def _ids(html: str) -> _Ids:
    p = _Ids()
    p.feed(html)
    return p


@pytest.fixture(scope="module")
def report() -> str:
    with contextlib.redirect_stdout(io.StringIO()):
        from pgx.core import analyze_pgx
        from pipeline.common import load_snp_database, parse_dna_file, tier1_lookup
        from report.assemble import build_html_report
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        tier1, apoe = tier1_lookup(df, load_snp_database())
        return build_html_report(tier1_results=tier1, apoe_genotype=apoe.genotype, ai_results={}, exec_summary=None,
                                 dna_filepath=str(ROOT / "data" / "test_genome.txt"), no_ai=True, model="none",
                                 pgx_result=analyze_pgx(df))


def test_no_id_appears_twice_on_the_report(report):
    dup = {k: n for k, n in Counter(_ids(report).ids).items() if n > 1}
    assert not dup, dup


def test_no_curated_category_has_the_id_of_a_section():
    """The curated table's categories against the anchors of the report's own sections: the old slug of "Detoxification" was
    `detoxification`, the detox section's anchor, so the id was on a <details> and on a <section>."""
    import json
    with contextlib.redirect_stdout(io.StringIO()):
        from report.assemble import _SECTION_LINKS
        from report.components.html import _cat_id
    anchors = {a[1:] for a, _ in _SECTION_LINKS.values()}
    cats = {v["category"] for v in json.loads((ROOT / "data" / "snp_database.json").read_text()).values()}
    assert "Detoxification" in cats
    old = lambda c: c.lower().replace(" ", "-").replace("/", "-").replace("'", "").replace("&", "").replace(".", "")   # noqa: E731
    colliding = sorted(c for c in cats if old(c) in anchors)
    assert "Detoxification" in colliding, "the collision the review found is real"
    assert "Wellness" in colliding, "and so is the same collision of the Wellness category with the wellness section"
    for c in cats:
        assert _cat_id(c) not in anchors, c
        assert _cat_id(c) == (old(c) + "-category" if c in colliding else old(c)), c          # only a colliding id moves
    assert _cat_id("Detoxification") == "detoxification-category" and _cat_id("Diet & Nutrition") == "diet--nutrition"


def test_every_in_page_link_of_the_report_lands_on_an_id(report):
    p = _ids(report)
    ids = set(p.ids)
    # the supplement section and the canonical economics block are written in by later stages; their links are checked there
    later = {"supplements", "canonical-economics", "key-findings"}
    missing = sorted({h for h in p.hrefs if h and h not in ids and h not in later})
    assert not missing, missing
