# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How old the ClinVar release is, and an ask-first way to refresh it, on the local page (C10, 2026-11-24).

ClinVar publishes about once a week, and a desktop app has no weekly job, so a person who installed it a month ago would read findings against a stale release without
knowing it. What is pinned here: the setup status reports the release the reference data holds (the date NCBI gave its file) and its age, from the metadata file beside the
table, with no network and nothing written, and nothing when there is no file; the page says so in one line when everything is on the Mac (in the warning color past 35
days) and offers **Check for a newer ClinVar...**, which only asks: it says what it does (asks NCBI's public server for the date of its latest release, downloads about
380 MB only when that is newer than the person's), and `--clinvar-refresh` starts only from the yes button of the same question that starts any download; and while
the data is linked from a folder of the person's own, no refresh is started.
"""
from __future__ import annotations

import datetime as dt
import json
import re

import pytest

from serve import data_setup
from tools.run import web_page

TODAY = dt.date(2026, 11, 24)


@pytest.fixture
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    (tmp_path / "reference" / "clinvar").mkdir(parents=True)
    return tmp_path / "reference" / "clinvar"


def _meta(folder, build="grch38", **fields):
    (folder / f"clinvar_plp_{build}.meta.json").write_text(json.dumps({"source_last_modified": "Mon, 16 Nov 2026 21:45:32 GMT", "rows": 460098, **fields}))


def test_the_release_and_its_age_come_from_the_metadata_file_and_nothing_else(home):
    _meta(home)
    assert data_setup.clinvar_release(TODAY) == {"release": "2026-11-16", "age_days": 8, "rows": 460098}
    assert data_setup.clinvar_release(dt.date(2026, 11, 16))["age_days"] == 0
    assert data_setup.clinvar_release(dt.date(2026, 11, 10))["age_days"] == 0                  # a clock behind the release never gives a negative age
    before = sorted(p.name for p in home.parent.rglob("*"))
    data_setup.clinvar_release(TODAY)
    assert sorted(p.name for p in home.parent.rglob("*")) == before                            # nothing written


def test_grch37_is_used_when_there_is_no_grch38_file_and_a_bad_or_missing_file_gives_nothing(home):
    nothing = {"release": None, "age_days": None, "rows": None}
    assert data_setup.clinvar_release(TODAY) == nothing                                          # no file at all
    _meta(home, build="grch37", source_last_modified="Mon, 09 Nov 2026 10:00:00 GMT", rows="many")
    assert data_setup.clinvar_release(TODAY) == {"release": "2026-11-09", "age_days": 15, "rows": None}
    (home / "clinvar_plp_grch38.meta.json").write_text("not json")
    assert data_setup.clinvar_release(TODAY)["release"] == "2026-11-09"                          # an unreadable GRCh38 file falls through to GRCh37
    (home / "clinvar_plp_grch37.meta.json").write_text(json.dumps({"source_last_modified": "yesterday-ish"}))
    assert data_setup.clinvar_release(TODAY) == nothing                                          # a date that cannot be read is no date
    (home / "clinvar_plp_grch37.meta.json").write_text(json.dumps({"rows": 5}))
    assert data_setup.clinvar_release(TODAY) == nothing


def test_the_status_carries_it_and_the_api_shape_keeps_everything_it_had(home, monkeypatch):
    _meta(home)
    import setup as reference_setup
    ref = home.parent
    monkeypatch.setattr(reference_setup, "REF_DIR", ref)
    monkeypatch.setattr(reference_setup, "PGS_DIR", ref / "pgs_scores")
    monkeypatch.setattr(reference_setup, "GENOME_FASTA", ref / "genome" / "GRCh38.fa")
    found = data_setup.status()
    assert {"home", "reference_dir", "complete", "missing", "assets", "linked_folder", "clinvar"} <= set(found)
    assert found["clinvar"]["release"] == "2026-11-16" and isinstance(found["clinvar"]["age_days"], int)


def test_no_refresh_starts_while_the_data_is_linked_from_the_persons_own_folder(home, tmp_path, monkeypatch):
    theirs = tmp_path.parent / (tmp_path.name + "-theirs")
    (theirs / "clinvar").mkdir(parents=True)
    _meta(theirs / "clinvar")
    (theirs / "alphamissense").mkdir()
    (theirs / "alphamissense" / "AlphaMissense_hg38.tsv.gz.tbi").write_bytes(b"x")
    import shutil

    import setup as reference_setup
    shutil.rmtree(home.parent)                                                                  # the app's own place is empty: now it can become a link
    ref = tmp_path / "reference"
    monkeypatch.setattr(reference_setup, "REF_DIR", ref)
    monkeypatch.setattr(reference_setup, "PGS_DIR", ref / "pgs_scores")
    monkeypatch.setattr(reference_setup, "GENOME_FASTA", ref / "genome" / "GRCh38.fa")
    data_setup.link_existing(str(theirs), True)
    assert data_setup.status()["clinvar"]["release"] == "2026-11-16"                            # read through the link
    monkeypatch.setattr(data_setup.subprocess, "Popen", lambda *a, **k: pytest.fail("a refresh was started"))
    with pytest.raises(data_setup.SetupError, match="only reads and never writes to"):
        data_setup.SetupJob().start(["--clinvar-refresh"], True)


# ── the page ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def _function(script: str, name: str) -> str:
    start = re.search(rf"(?:async )?function {name}\(", script)
    assert start, name
    rest = script[start.end():]
    end = re.search(r"\n(?:async function |function |/\* )", rest)
    return script[start.start():start.end() + (end.start() if end else len(rest))]


def test_the_page_says_how_old_clinvar_is_and_asks_before_it_checks_for_a_newer_one():
    html = web_page.render_page(nonce="n", token="k")
    script = html[html.index("<script"):]
    assert re.search(r'<p class="data-fresh hidden" id="data-fresh"', html) and 'id="data-fresh-check"' in html and "Check for a newer ClinVar" in html
    assert html.index('id="data-fresh"') < html.index('id="data-card"')
    ask = _function(script, "askRefresh")
    assert "api(" not in ask and "fetch(" not in ask and '"--clinvar-refresh"' in ask                          # asking shows what it does and calls nothing
    for said in ("public server (NCBI)", "nothing is downloaded when yours is current", "about 380 MB", "You can stop it at any time"):
        assert said in ask, said
    assert script.count("/api/setup/start") == 1 and "/api/setup/start" in _function(script, "confirmDownload")      # still the one call, behind the yes button
    assert "D.pending" in _function(script, "confirmDownload") and "D.pending = null" in _function(script, "closeAsk")
    assert '$("data-fresh-check").addEventListener("click", askRefresh)' in script
    for other in ("renderData", "clinvarText", "askRefresh", "askDownload", "closeAsk"):
        assert "/api/setup/start" not in _function(script, other), other
    text = _function(script, "clinvarText")
    assert "ClinVar release of" in text and "return \"\"" in text                                             # no date, no sentence
    render = _function(script, "renderData")
    assert "cv.age_days > 35" in render and "cardHidden" in render and "linked" in render
