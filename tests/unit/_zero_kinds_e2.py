# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Shared helpers of the zero-kind tests (external review, 2026-11-24, Lane E, P0-2). SYNTHETIC inputs only."""
from __future__ import annotations

import re

from _drug_keyed_e1 import WTP, build, rows_for

import econ.health_economics as he
from econ import modeled_total as MT

#: (gene, phenotype) -> the kind of zero its evidence-supported value is, found by running the engine over the synthetic scenarios
NONE_SUPPORTED = ("CYP2C19", "Ultrarapid Metabolizer")       # the finding changes no decision: no evidence-supported row at all
MEASURED_NULL = ("CYP2D6", "Poor Metabolizer")              # opioid analgesia: a randomized trial measured no effect
NO_CHANGE = ("HLA-B*57:01", "Positive")                     # abacavir: current care already tests, so the genome changes nothing
POSITIVE = ("CYP2C19", "Poor Metabolizer")                  # clopidogrel: a positive evidence-supported value

#: figure-position zeros: "$0", "$0.00", "-$0" not inside a larger number. A decimal that continues the figure is part of it: "$0.73" is seventy-three cents, not a zero
#: (the scan used to read the "$0" of it, because its lookahead let ".73" through), so only a figure whose digits after the point are all zeros is one.
BARE_ZERO = re.compile(r"(?<![\d.,])-?\$0(?:\.0+)?(?![\d,]|\.\d)")
#: what makes a zero a stated kind of zero, in the same sentence
KIND_WORDS = re.compile(r"measured zero|modeled zero|valued at zero|measured null|no change in care|not \$0|is not \$0|"
                        r"a zero is an answer|true zero|none supported", re.I)


def mt_of(scenario, sex="female", age=50.0):
    return build(rows_for(*scenario), sex, age)


def visible(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", re.sub(r"(?s)<(script|style).*?</\1>", " ", html)))


def bare_zeros_without_a_kind(html: str, *, window: int = 260) -> list[str]:
    """Every figure-position dollar zero in a page's visible text whose sentence names no kind of zero, with its context."""
    txt = visible(html)
    out = []
    for m in BARE_ZERO.finditer(txt):
        near = txt[max(0, m.start() - window):m.end() + window]
        if not KIND_WORDS.search(near):
            out.append(txt[max(0, m.start() - 90):m.end() + 90])
    return out


BRCA2 = {"kind": "coi", "gene": "BRCA2", "label": "BRCA2 pathogenic", "coi_key": "BreastOvarian", "condition": "BreastOvarian",
         "econ_inert": False, "clinical_state": ""}


def sex_unresolved_mt():
    """A genome whose sex the input does not resolve and a finding that depends on it: both sex branches are built."""
    return MT.build(disease_rows=[dict(BRCA2)], fwe_rows=[], pgx_table=he.PGX_ECONOMICS, evidence_haircut=lambda c: 1.0, wtp=WTP,
                    test_cost=100.0, alt_wtp=None, sex=None, age=50.0)
