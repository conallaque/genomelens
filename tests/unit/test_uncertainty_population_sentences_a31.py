# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A31 (E-412, 2026-11-25): the opening paragraph of "Who the evidence comes from" (report/uncertainty_report.py) reads as whole sentences.

It printed "Of 74 registered parameters: assumption: 23; method or scope reference: 3; ...: 31. 29 name a US setting.": a count, a colon and fragments inside a
sentence that already had a colon, "1 registered parameters" for one, and a printed zero for none (the Opus check of the Neurodevelopment section found the same
class of sentence elsewhere, E-402 and E-405).

This renders the section for counts of 0, 1, 2 and 3, the cases the wording has to survive. Two kinds of check: hand-written expected sentences for each branch of the
wording (so the text can be read here), and rules over EVERY way of splitting 0 to 3 parameters among the four kinds the register assigns (no colon, no zero, every
sentence whole, the numbers add up, one and many agree). The section reads a static register, so the real report always prints the 74-parameter shape; synthetic dicts
are used so that nothing here depends on the register's contents, and one test reads the real register for the rules only. Public data, no genomes.
"""
from __future__ import annotations

import html
import itertools
import re

import pytest

from report import uncertainty_report as U

STATED, NOT_STATED, ASSUMPTION, METHOD = ("stated in the citation", "not stated in the citation", "assumption", "method or scope reference")
KINDS = (STATED, NOT_STATED, ASSUMPTION, METHOD)
HEAD = "<h3>Who the evidence comes from (HEMA 3.2)</h3><p>"


def ev(counts: dict, us: int = 0, other: int = 0, n: int | None = None) -> dict:
    return {"n_registered": sum(counts.values()) if n is None else n, "counts": dict(counts),
            "us_setting": [f"us_{i}" for i in range(us)], "other_stated": {f"other_{i}": "in Korea" for i in range(other)},
            "not_stated": [f"unstated_{i}" for i in range(counts.get(NOT_STATED, 0))], "curated": {"available": False}}


def render(e: dict) -> str:
    return U._populations_html({"register": [{"auto": "evidence_populations", "populations": e}]})


def paragraph(out: str) -> str:
    m = re.search(r"<p>(.*?)</p>", out, re.DOTALL)
    assert m, out
    return html.unescape(m.group(1))


STATED_US = "The one parameter whose citation names a population or setting names a US setting."
LIST_ONE = "The population or setting other than the US that a citation names is listed below."
LIST_MANY = "The populations and settings other than the US that a citation names are listed below."

EXPECTED = [
    ("none", ev({}, n=0), "No parameters are registered.", 0),
    ("one assumption", ev({ASSUMPTION: 1}), "The registry holds 1 parameter. It is recorded as an assumption.", 0),
    ("one method", ev({METHOD: 1}), "The registry holds 1 parameter. It cites only a method or scope reference.", 0),
    ("one with none stated", ev({NOT_STATED: 1}), "The registry holds 1 parameter. It has a citation that names none.", 0),
    ("one stated, US", ev({STATED: 1}, us=1), "The registry holds 1 parameter. It has a citation that names a population or setting. " + STATED_US, 0),
    ("one stated, other", ev({STATED: 1}, other=1),
     "The registry holds 1 parameter. It has a citation that names a population or setting. The one parameter whose citation names a population or setting does "
     "not name a US setting. " + LIST_ONE, 1),
    ("two assumptions", ev({ASSUMPTION: 2}), "The registry holds 2 parameters. Both are recorded as assumptions.", 0),
    ("two, stated and assumption", ev({STATED: 1, ASSUMPTION: 1}, us=1),
     "The registry holds 2 parameters. Of the 2, 1 has a citation that names a population or setting and 1 is recorded as an assumption. " + STATED_US, 0),
    ("two stated, both US", ev({STATED: 2}, us=2),
     "The registry holds 2 parameters. Both have a citation that names a population or setting. Both parameters whose citation names a population or setting "
     "name a US setting.", 0),
    ("two stated, neither US", ev({STATED: 2}, other=2),
     "The registry holds 2 parameters. Both have a citation that names a population or setting. Neither of the 2 parameters whose citation names a population or "
     "setting names a US setting. " + LIST_MANY, 2),
    ("three, two kinds", ev({STATED: 2, NOT_STATED: 1}, us=1, other=1),
     "The registry holds 3 parameters. Of the 3, 2 have a citation that names a population or setting and 1 has a citation that names none. Of the 2 parameters "
     "whose citation names a population or setting, one names a US setting. " + LIST_ONE, 1),
    ("three, three kinds", ev({STATED: 1, NOT_STATED: 1, ASSUMPTION: 1}, us=1),
     "The registry holds 3 parameters. Of the 3, 1 has a citation that names a population or setting, 1 has a citation that names none and 1 is recorded as an "
     "assumption. " + STATED_US, 0),
    ("three methods", ev({METHOD: 3}), "The registry holds 3 parameters. All 3 cite only a method or scope reference.", 0),
    ("three stated, two US", ev({STATED: 3}, us=2, other=1),
     "The registry holds 3 parameters. All 3 have a citation that names a population or setting. Of the 3 parameters whose citation names a population or setting, "
     "2 name a US setting. " + LIST_ONE, 1),
    ("three stated, none US", ev({STATED: 3}, other=3),
     "The registry holds 3 parameters. All 3 have a citation that names a population or setting. None of the 3 parameters whose citation names a population or "
     "setting names a US setting. " + LIST_MANY, 3),
    ("a kind with a zero count is left out", ev({ASSUMPTION: 2, STATED: 0}), "The registry holds 2 parameters. Both are recorded as assumptions.", 0),
    ("a kind the register does not know", ev({"mystery": 2}), "The registry holds 2 parameters. Both are recorded as 'mystery'.", 0),
    ("counts that do not add up to the total", ev({ASSUMPTION: 2}, n=3), "The registry holds 3 parameters. Of the 3, 2 are recorded as assumptions.", 0),
    ("the shape the real report prints", ev({STATED: 31, NOT_STATED: 17, ASSUMPTION: 23, METHOD: 3}, us=29, other=2),
     "The registry holds 74 parameters. Of the 74, 31 have a citation that names a population or setting, 17 have a citation that names none, 23 are recorded as "
     "assumptions and 3 cite only a method or scope reference. Of the 31 parameters whose citation names a population or setting, 29 name a US setting. " + LIST_MANY, 2),
]


@pytest.mark.parametrize("name,e,expected,n_items", EXPECTED, ids=[c[0] for c in EXPECTED])
def test_the_paragraph_reads_as_these_sentences(name, e, expected, n_items):
    out = render(e)
    assert out.startswith(HEAD)
    assert paragraph(out) == expected
    assert out.count("<li>") == n_items and out.count("<ul>") == (1 if n_items else 0)         # a list only when there is something to list
    assert "<ul></ul>" not in out and out.count("<p") == out.count("</p>")


def compositions(n: int):
    """Every way to split n parameters among the four kinds the register assigns."""
    for c in itertools.product(range(n + 1), repeat=len(KINDS)):
        if sum(c) == n:
            yield dict(zip(KINDS, c, strict=True))


CASES = [(n, c, us) for n in range(4) for c in compositions(n) for us in range(c[STATED] + 1)]


def sentences(text: str) -> list[str]:
    return re.split(r"(?<=\.)\s+", text)


@pytest.mark.parametrize("n,counts,us", CASES, ids=[f"n{n}-{'-'.join(str(c[k]) for k in KINDS)}-us{us}" for n, c, us in CASES])
def test_every_split_of_zero_to_three_parameters_reads_as_whole_sentences(n, counts, us):
    other = counts[STATED] - us
    out = render(ev(counts, us=us, other=other, n=n))
    text = paragraph(out)
    assert ":" not in text                                                       # a colon is for introducing a list, and no list is introduced here
    assert not re.search(r"\b0\b", text)                                        # none is said in words, never printed as a zero
    for s in sentences(text):
        assert s.endswith(".") and s[0].isupper(), (s, text)                     # whole sentences: no fragment, none starting with a digit
    assert "  " not in text
    assert not re.search(r"\b1 (parameters|have|are|cite)\b", text) and not re.search(r"\b([2-9]|\d\d+) (parameter|has|is|cites)\b", text), text
    assert out.count("<li>") == other and ("<ul>" in out) == (other > 0)         # the list is there exactly when something is listed
    # every kind with a count is named, and no kind without one is
    assert ("names a population or setting" in text) == (counts[STATED] > 0)
    assert ("names none" in text) == (counts[NOT_STATED] > 0)
    assert ("assumption" in text) == (counts[ASSUMPTION] > 0)
    assert ("method or scope reference" in text) == (counts[METHOD] > 0)
    # the numbers add up to the total
    if n == 0:
        assert text == "No parameters are registered."
        return
    assert text.startswith(f"The registry holds {n} parameter{'' if n == 1 else 's'}. ")
    body = sentences(text)[1]
    if (m := re.match(r"Of the (\d+), (.*)\.$", body)):
        assert int(m.group(1)) == n
        assert sum(int(x) for x in re.findall(r"(?:^|, | and )(\d+) (?:has|have|is|are|cites|cite)\b", m.group(2))) == n, body
    else:
        assert body.split(" ")[0] in ("It", "Both", "All") and {1: "It", 2: "Both"}.get(n, "All") == body.split(" ")[0], body
        assert (n < 3) or body.startswith(f"All {n} ")
    # the US sentence agrees with the counts
    named = counts[STATED]
    us_sentence = next((s for s in sentences(text) if "a US setting" in s), None)
    assert (us_sentence is not None) == (named > 0)
    if us_sentence:
        if named == 1:
            assert us_sentence == STATED_US if us else "does not name a US setting" in us_sentence
        elif us == named:
            assert us_sentence.startswith("Both " if named == 2 else f"All {named} ")
        elif us == 0:
            assert us_sentence.startswith("Neither of the 2 " if named == 2 else f"None of the {named} ")
        else:
            assert us_sentence.startswith(f"Of the {named} parameters") and us_sentence.endswith(", one names a US setting." if us == 1 else f", {us} name a US setting.")


def test_the_other_paragraphs_of_the_section_are_as_they_were():
    """Only the opening paragraph changed: the list of parameters whose citation names no population and the curated-tables sentence are untouched (listed as same-class follow-ups)."""
    e = ev({NOT_STATED: 2, STATED: 1}, us=0, other=1)
    e["curated"] = {"available": True, "n_with_a_named_population": 17, "n_numeric_fields": 384}
    out = render(e)
    assert ("<p class='dim'>Parameters whose citation names no population: unstated_0, unstated_1. Nothing is inferred where a citation is silent, and no direction of "
            "difference is assumed.</p>") in out
    assert out.endswith("<p>The curated per-finding tables: 17 of 384 numeric fields carry an attribution that names a population or setting; the rest name an author, "
                        "a journal and a topic only.</p>")


def test_nothing_is_printed_when_the_register_has_no_populations_entry():
    assert U._populations_html({}) == "" and U._populations_html({"register": [{"auto": "sampleable_count"}]}) == ""


def test_the_real_register_reads_as_whole_sentences():
    """The rules above on the register the report actually prints (static: 74 parameters today); the counts come from it, not from this file."""
    from econ.methods import uncertainty_register as R
    real = R.evidence_populations()
    out = render(real)
    text = paragraph(out)
    assert ":" not in text and not re.search(r"\b0\b", text) and all(s.endswith(".") and s[0].isupper() for s in sentences(text)), text
    assert text.startswith(f"The registry holds {real['n_registered']} parameters. ")
    assert out.count("<li>") == len(real["other_stated"])
