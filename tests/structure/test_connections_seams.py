# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The hand-declared connections in `tools/dev/connections_seams.py` still point at real code and data.

A report text edit's anchor must appear exactly once in its stage module; a generated data path must exist and every
tool declared to write it must exist and name it. When one fails, update the declaration (and the code it describes).
"""
from pathlib import Path

import pytest

from tools.dev import connections_seams

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("edit", connections_seams.REPORT_TEXT_EDITS, ids=lambda e: f"{Path(e['stage']).stem}")
def test_report_text_edit_anchor_is_in_its_stage(edit):
    text = (ROOT / edit["stage"]).read_text(encoding="utf-8")
    assert text.count(edit["anchor"]) == 1, f"{edit['stage']}: anchor not found once: {edit['anchor']}"


@pytest.mark.parametrize("entry", connections_seams.GENERATED_DATA, ids=lambda e: e["data"])
def test_generated_data_and_its_writers_exist(entry):
    data = ROOT / entry["data"]
    assert data.exists(), f"{entry['data']} does not exist"
    # A builder names the data's path, or (for a folder) one of the files it writes there.
    names = {entry["token"]} | ({p.name for p in data.iterdir()} if data.is_dir() else set())
    for tool in entry["built_by"]:
        text = (ROOT / tool).read_text(encoding="utf-8")
        assert any(n in text for n in names), f"{tool} no longer names {entry['data']} or a file in it"
