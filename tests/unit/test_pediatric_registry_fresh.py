# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pediatric registry files the program reads match what the pediatric models compute now.

The program never imports `econ/research/pediatric_models.py`. It reads `data/pediatric_registry/economist_models.json`,
the calculation slots in `registry.json` and `research_grade.json`, which `tools/builders/build_pediatric_models.py`
writes from the models. A model edited without a rebuild would leave the program on the old values without a word;
these tests fail instead. They compute what the builder would write and compare it with the committed files, writing
nothing (about 30 seconds, most of it running every model and its PSA). After a model change, rebuild:

    python3 -m tools.builders.build_pediatric_models
"""
import json

import pytest

from tools.builders import build_pediatric_models as build

REBUILD = "the committed file is stale: rebuild with `python3 -m tools.builders.build_pediatric_models`"


@pytest.fixture(scope="module")
def models_text() -> str:
    return build.models_text()


def test_economist_models_hold_the_models_current_results(models_text):
    assert models_text == build.pm.OUT.read_text(encoding="utf-8"), REBUILD


def test_registry_calculation_slots_match_the_models():
    committed = build.REGISTRY.read_text(encoding="utf-8")
    assert build.registry_text(json.loads(committed)) == committed, REBUILD


def test_research_grades_match_the_built_models(models_text):
    # The grades read economist_models.json from disk, so they are only meaningful when that file is current.
    assert models_text == build.pm.OUT.read_text(encoding="utf-8"), REBUILD
    assert build.research_grade_text() == build.GRADES.read_text(encoding="utf-8"), REBUILD
