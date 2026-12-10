# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The G6PD negative branch must state COVERAGE, not a phenotype.

``wellness/metal_oxidative.py::_g6pd_oxidative`` used to answer a
``dose == 0`` call with "normal red-cell oxidative protection" plus "No
G6PD-specific precautions indicated", at ``confidence: high``. That is
unsupportable three ways:

  * ``rs1050828`` (the A- site) is the only G6PD position in
    ``core/snp_registry.py`` — no Mediterranean (rs5030868), no Canton.
    A Mediterranean-ancestry reader with class-II deficiency was told
    their oxidative protection was normal, at high confidence.
  * G6PD is X-linked; ``core/clinical_state.py:223`` notes skewed
    X-inactivation can leave a heterozygous female functionally deficient.
  * ``core/reads.py:180,568`` documents a real alignment that miscalled
    6 of 6 X-linked genes, G6PD among them.

The absence guard could not catch it: ``metal_oxidative_result`` is
rendered straight to HTML and has zero references in ``interpret/``, so
``interpret.reconcile._ABSENCE`` never saw those strings even though it
matches them.
"""

from __future__ import annotations

import ast
import pathlib

import pandas as pd

from interpret.reconcile import _ABSENCE, _REASSURANCE
from wellness.metal_oxidative import _g6pd_oxidative, analyze_metal_oxidative


def _frame(genotype: str) -> pd.DataFrame:
    return pd.DataFrame({"genotype": [genotype]}, index=["rs1050828"])


def _negative():
    return _g6pd_oxidative(_frame("CC"))


# ── item 6: the negative branch states coverage ──────────────────────────

def test_negative_branch_states_what_was_assessed() -> None:
    """It must name the one site typed and scope the claim to it."""
    result = _negative()["result"].lower()
    assert "rs1050828" in result
    assert "single g6pd variant site" in result


def test_negative_branch_says_deficiency_is_not_excluded() -> None:
    """The load-bearing sentence: one site cannot clear G6PD deficiency."""
    result = _negative()["result"].lower()
    assert "cannot exclude" in result
    assert "did not comprehensively assess" in result


def test_negative_branch_names_the_uncovered_variants() -> None:
    """Mediterranean/Canton are the alleles this pipeline cannot see, and
    the ancestries most harmed by a false clear."""
    result = _negative()["result"].lower()
    assert "mediterranean" in result and "canton" in result


def test_negative_branch_makes_no_phenotype_claim() -> None:
    """No assertion of normal function or normal oxidative protection."""
    blob = f"{_negative()['result']} {_negative()['action']}".lower()
    for banned in ("normal red-cell", "normal oxidative", "normal g6pd",
                   "normal function", "typical g6pd"):
        assert banned not in blob, f"phenotype claim re-introduced: {banned!r}"


def test_negative_branch_does_not_wave_off_precautions() -> None:
    """The old action was prescribing-adjacent (primaquine, rasburicase,
    nitrofurantoin, fava beans). It must not tell a reader they are clear."""
    action = _negative()["action"].lower()
    for banned in ("no g6pd-specific precautions",
                   "no precautions", "no specific precautions"):
        assert banned not in action, f"reassurance re-introduced: {banned!r}"


def test_negative_branch_points_at_the_diagnostic_test() -> None:
    """Recommending the enzyme assay is the supportable action here."""
    action = _negative()["action"].lower()
    assert "enzyme-activity assay" in action


def test_negative_branch_is_not_high_confidence() -> None:
    """One typed site out of the many known G6PD deficiency variants
    cannot support a confident exclusion. ``low`` keeps it inside
    ``report.payload._CONFIDENCE_VOCABULARY`` so it still renders a grade."""
    assert _negative()["confidence"] == "low"


# ── item 4: the positive branch is deliberately untouched ────────────────

def test_positive_branch_still_calls_the_deficiency() -> None:
    """A positive call from a tag is supportable; that text stays as-is."""
    for genotype in ("CT", "TT"):
        row = _g6pd_oxidative(_frame(genotype))
        assert "deficiency allele present" in row["result"]
        assert "primaquine" in row["action"]
        assert row["confidence"] == "high"


# ── item 5 (scoped): the G6PD row clears the absence guard ───────────────

def test_g6pd_rows_clear_the_absence_guard() -> None:
    """``metal_oxidative_result`` never reaches ``interpret/``, so this
    asserts directly what the guard would have asserted if it could see
    the row. Runs the real analyzer, not the private helper."""
    for genotype in ("CC", "CT", "TT"):
        rows = [p for p in analyze_metal_oxidative(_frame(genotype))["predictions"]
                if "G6PD" in p["trait"]]
        assert rows, f"G6PD row missing for {genotype}"
        for row in rows:
            for field in ("result", "action"):
                text = row[field]
                for name, pattern in (("_ABSENCE", _ABSENCE),
                                      ("_REASSURANCE", _REASSURANCE)):
                    hit = pattern.search(text)
                    assert hit is None, (
                        f"{genotype} G6PD {field} matches {name} "
                        f"({hit.group()!r}): {text!r}"
                    )


# ── item 5 (structural ratchet): the wellness hit set must not grow ──────

#: Every ``interpret.reconcile`` trigger currently present in a
#: ``wellness/`` string literal, frozen so new ones cannot be added
#: unnoticed. This is a RATCHET, not an endorsement: these 46 are
#: pre-existing and several are false positives (module docstrings, the
#: ``"Wine (red, if no contraindication)"`` food row). Clearing them means
#: rewriting consumer clinical text across eight modules, which is the
#: user's call, not this test's. Deleting entries as they are fixed is
#: correct; adding entries requires justifying a new absence claim on a
#: report path the guard cannot see.
FROZEN_WELLNESS_ABSENCE_TRIGGERS: dict[str, list[str]] = {
    'addiction_genetics.py': ['no crhr1 stress-drinking risk allele', 'no fkbp5 trauma-interaction allele', 'no gabra2 dependence-risk allele', 'no risk variant', 'no strong risk variant', 'wild-type'],
    'detox.py': ['no evidence', 'nothing here'],
    'environmental_optimization.py': ['no vitamin-d variant'],
    'exercise.py': ['no bias snps type', 'no clear chronotype signal from type', 'no fto risk allele', 'no inflammation snps type', 'no risk-elevating tissue-genetics variant', 'no stress-fracture risk variant'],
    'genetic_age.py': ['no smoking) has 5-10× the impact of these variant', 'not present'],
    'gut_health.py': ['does not carry', 'no action needed', 'no nod2 r702w risk allele', 'no nod2-specific action indicated from this variant', 'no persistence allele', 'no reduced-dao allele', 'ruled out'],
    'holistic_synthesis.py': ['not detected'],
    'immunogenetics.py': ['free of', 'peace of mind', 'wild-type'],
    'metal_oxidative.py': ['no abcg1 −204a>c allele', 'no gba n370s allele', 'no gba-specific action indicated from this variant', 'no hfe c282y or h63d variant', 'no lrrk2 g2019s risk allele', 'no reduced-transport slc39a8 a391t allele'],
    'neurochemistry.py': ['wild-type'],
    'nutrition.py': ['no action needed', 'no alcohol-related snps type', 'no alcohol-risk variant', 'no dq2/dq8 risk haplotype type', 'no hemochromatosis risk variant', 'no macro-relevant snps type', 'no salt-sensitivity snps type', 'wild-type'],
    'nutrition_protocols.py': ['no contraindication'],
    'urologic.py': ['no 8q24 prostate-cancer risk allele', 'not detected'],
}


def _scan_wellness_triggers() -> dict[str, set[str]]:
    root = pathlib.Path(__file__).resolve().parents[2] / "wellness"
    found: dict[str, set[str]] = {}
    for path in sorted(root.glob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) \
                    and len(node.value) > 25:
                hit = _ABSENCE.search(node.value) or _REASSURANCE.search(node.value)
                if hit:
                    found.setdefault(path.name, set()).add(hit.group().lower())
    return found


def test_no_new_wellness_absence_claims() -> None:
    """Ratchet. A new absence claim in ``wellness/`` is a new false
    reassurance on a report path ``interpret/`` cannot police."""
    found = _scan_wellness_triggers()
    new: list[str] = []
    for module, triggers in sorted(found.items()):
        allowed = set(FROZEN_WELLNESS_ABSENCE_TRIGGERS.get(module, []))
        for trigger in sorted(triggers - allowed):
            new.append(f"{module}: {trigger!r}")
    assert not new, (
        "New absence/reassurance claim(s) in wellness/, which is rendered "
        "straight to HTML without passing interpret.reconcile:\n  "
        + "\n  ".join(new)
    )


def test_g6pd_absence_claims_stay_fixed() -> None:
    """Lock this specific fix: the two strings this file exists to remove
    must not come back, and metal_oxidative must not regain a G6PD hit."""
    found = _scan_wellness_triggers().get("metal_oxidative.py", set())
    assert not [t for t in found if "g6pd" in t], (
        f"G6PD absence claim is back in metal_oxidative.py: {sorted(found)}"
    )
