# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A display label must never be enough to activate a priced anchor.

GenomeLens carries far more disease strings than it has defensible priced
anchors, so the dangerous direction is a finding acquiring economics because
its wording happens to resemble something valuable. The breast/ovarian anchor
is the most valuable in the table, which makes it the one worth guarding.
"""

import pytest

from econ.gene_anchors import GENE_ANCHORS, anchor_for, known_gene
from econ.value_of_information import (CANONICAL_CONDITION_TO_COI,
                                       NON_MONOGENIC_CONSTRUCTS,
                                       _classify_category,
                                       _coi_for_condition)

_BREAST = "BreastOvarian"


# ── no display-string activation ─────────────────────────────────────────

@pytest.mark.parametrize("label", [
    "breast cyst", "benign breast disease", "fibrocystic breast change",
    "breastfeeding difficulty", "male breast enlargement",
    "ovarian torsion", "breast cancer", "hereditary breast cancer",
])
def test_ordinary_breast_language_activates_no_anchor(label):
    """Substring matching resolved every one of these to the monogenic
    breast/ovarian cancer anchor."""
    assert _coi_for_condition(label) == ""


def test_a_polygenic_score_cannot_take_the_monogenic_anchor():
    """The live case. "Elevated breast-cancer polygenic risk" matched "breast"
    and took an anchor whose penetrance and action model describe a
    pathogenic-variant carrier. A polygenic score is a different construct."""
    assert _coi_for_condition("Elevated breast-cancer polygenic risk") == ""
    for other in ("Elevated late-onset Alzheimer's polygenic risk",
                  "Elevated major-depression polygenic risk"):
        assert _coi_for_condition(other) == ""


def test_the_construct_guard_outranks_the_canonical_vocabulary():
    """A canonical name must not be smuggled in by a polygenic finding."""
    canonical = "hereditary breast and ovarian cancer syndrome"
    assert _coi_for_condition(canonical) == _BREAST
    assert _coi_for_condition(f"polygenic {canonical}") == ""


# ── no cross-gene inheritance ────────────────────────────────────────────

def test_an_unknown_breast_gene_does_not_inherit_brca_economics():
    """RAD51C is a real breast-cancer gene with no entry in GENE_ANCHORS.
    `_classify_category` returns early only for a gene that is anchored or
    explicitly not-valued, so an unknown one fell through to the label."""
    assert not known_gene("RAD51C")
    kind, key = _classify_category("Clinical Variant (ClinVar)",
                                   "breast cancer susceptibility", "RAD51C",
                                   "breast cancer susceptibility")
    assert key != _BREAST


@pytest.mark.parametrize("gene", ["BRCA2", "PALB2"])
def test_no_gene_silently_reuses_another_genes_anchor_object(gene):
    """Sharing a coi_key is legitimate -- these genes really do share a
    condition. Sharing the whole anchor would mean sharing penetrance and
    outcome value, which the sources do not support."""
    a, brca1 = anchor_for(gene), anchor_for("BRCA1")
    assert a is not None and a["coi_key"] == brca1["coi_key"] == _BREAST
    assert a is not brca1
    assert a["penetrance"] != brca1["penetrance"], (
        f"{gene} carries BRCA1's penetrance verbatim")


def test_a_known_gene_still_routes_on_structured_identity():
    kind, key = _classify_category(
        "Clinical Variant (ClinVar)", "BRCA1 pathogenic variant", "BRCA1",
        "Hereditary breast and ovarian cancer syndrome")
    assert (kind, key) == ("coi", _BREAST)


def test_a_deliberately_unpriced_gene_stays_unpriced():
    """A gene in NOT_VALUED_GENES must not reach the label path at all."""
    from econ.gene_anchors import NOT_VALUED_GENES

    gene = next(iter(NOT_VALUED_GENES))
    assert anchor_for(gene) is None
    kind, key = _classify_category("Clinical Variant (ClinVar)",
                                   "breast cancer", gene, "breast cancer")
    assert (kind, key) == ("", "")


# ── the rule cannot go vacuous ───────────────────────────────────────────

def test_the_canonical_vocabulary_is_matched_exactly_not_loosely():
    """Mutation control for the routing rule: if matching reverted to
    substring, a bare fragment of a canonical name would resolve."""
    for canonical in CANONICAL_CONDITION_TO_COI:
        assert _coi_for_condition(canonical) != ""
        head = canonical.split()[0]
        if head not in CANONICAL_CONDITION_TO_COI:
            assert _coi_for_condition(head) == "", (
                f"{head!r} resolved, so matching is not exact")


def test_every_canonical_target_is_a_real_registered_anchor():
    from econ.engine import COI_KEY_TO_PARAM

    for condition, key in CANONICAL_CONDITION_TO_COI.items():
        assert key in COI_KEY_TO_PARAM, (condition, key)


def test_the_construct_markers_are_not_empty():
    """An empty marker tuple would make the polygenic guard pass vacuously."""
    assert NON_MONOGENIC_CONSTRUCTS
    assert all(m.strip() for m in NON_MONOGENIC_CONSTRUCTS)
