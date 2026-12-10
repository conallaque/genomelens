# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reference data the person already has (C10, 2026-11-24): `serve/data_setup.link_existing`, `unlink_existing`, and the page's routes and control.

A person who already has the reference data (the user's own project folder, for one) should not have to download tens of gigabytes again to use the
app. What is pinned here: GenomeLens makes ONE link, in the place it keeps its own reference data, to the folder the person names, and writes nothing
into their folder (its files, names and times are the same afterwards); it asks for `confirm: true`, an absolute path to a folder that exists and at
least one piece the analysis reads (a folder with none is refused and no link is left; the folder that contains a `reference` folder is accepted);
a folder that holds files in the app's own place is never replaced (an empty one, and a link, are); the app's own folder cannot be chosen; stopping
removes only the link; no download starts while the data is linked, because a download would write into the person's folder; and no link changes
while a download runs. The page asks first, and its one call to the link route is inside the yes button's function. Nothing here uses the network or
a real reference folder.
"""
from __future__ import annotations

import re
import threading

import pytest
from test_local_web import as_json, call

import setup as reference_setup
from serve import data_setup, runs
from tools.run import web, web_page


@pytest.fixture
def places(tmp_path, monkeypatch):
    """The app's own home (empty), and a folder of the person's with one reference piece in it. `setup.py`'s folders follow the home."""
    home = tmp_path / "app-home"
    home.mkdir()
    monkeypatch.setenv("GENOMELENS_HOME", str(home))
    ref = home / "reference"
    monkeypatch.setattr(reference_setup, "REF_DIR", ref)
    monkeypatch.setattr(reference_setup, "PGS_DIR", ref / "pgs_scores")
    monkeypatch.setattr(reference_setup, "GENOME_FASTA", ref / "genome" / "GRCh38.fa")
    theirs = tmp_path / "theirs" / "reference"
    (theirs / "alphamissense").mkdir(parents=True)
    (theirs / "alphamissense" / "AlphaMissense_hg38.tsv.gz.tbi").write_bytes(b"index")
    return {"home": home, "ref": ref, "theirs": theirs, "top": theirs.parent, "tmp": tmp_path}


def _tree(folder):
    return sorted((str(p.relative_to(folder)), p.stat().st_size, p.stat().st_mtime_ns) for p in folder.rglob("*"))


class _Running:
    """A stand-in for a download that is running."""

    @staticmethod
    def running() -> bool:
        return True


def test_a_confirmed_folder_is_linked_the_pieces_in_it_are_found_and_nothing_is_written_into_it(places):
    before = _tree(places["theirs"].parent)
    result = data_setup.link_existing(str(places["theirs"]), True)
    assert places["ref"].is_symlink() and places["ref"].resolve() == places["theirs"].resolve()
    assert result["linked"] == str(places["theirs"].resolve()) and result["linked_folder"] == result["linked"]
    assert {a["option"]: a["present"] for a in result["assets"]}["--alphamissense"] is True and result["complete"] is False
    assert _tree(places["theirs"].parent) == before                                    # their folder: same files, sizes and times
    assert sorted(p.name for p in places["home"].iterdir()) == ["reference"]            # the one link is the only thing made
    assert data_setup.status()["linked_folder"] == result["linked"]


def test_the_folder_that_holds_the_reference_folder_is_accepted_too_and_a_folder_with_nothing_is_refused(places):
    data_setup.link_existing(str(places["top"]), True)                                  # ~/project, not ~/project/reference
    assert places["ref"].resolve() == places["theirs"].resolve()
    data_setup.unlink_existing()
    empty = places["tmp"] / "nothing-here"
    empty.mkdir()
    with pytest.raises(data_setup.SetupError, match="No reference data"):
        data_setup.link_existing(str(empty), True)
    assert not places["ref"].exists() and not places["ref"].is_symlink()                # no link is left behind
    data_setup.link_existing(str(places["theirs"]), True)
    with pytest.raises(data_setup.SetupError, match="No reference data"):
        data_setup.link_existing(str(empty), True)
    assert places["ref"].is_symlink() and places["ref"].resolve() == places["theirs"].resolve()       # the old choice is kept


def test_a_request_that_does_not_name_an_existing_absolute_folder_with_confirm_true_is_refused(places, tmp_path):
    a_file = tmp_path / "file.txt"
    a_file.write_text("x")
    for folder, confirm, why in ((str(places["theirs"]), None, "confirm"), (str(places["theirs"]), "yes", "confirm"), (str(places["theirs"]), 1, "confirm"),
                                 (None, True, "full path"), ("", True, "full path"), (["a"], True, "full path"),
                                 ("theirs/reference", True, "full path of the folder"), (str(tmp_path / "missing"), True, "not a folder that exists"),
                                 (str(a_file), True, "not a folder that exists")):
        with pytest.raises(data_setup.SetupError, match=why):
            data_setup.link_existing(folder, confirm)
    assert not places["ref"].exists() and not places["ref"].is_symlink()


def test_a_folder_that_holds_files_in_the_apps_place_is_never_replaced_but_an_empty_one_and_a_link_are(places):
    (places["ref"] / "pgs_scores").mkdir(parents=True)
    (places["ref"] / "pgs_scores" / "PGS000001.txt.gz").write_bytes(b"mine")
    with pytest.raises(data_setup.SetupError, match="already holds files"):
        data_setup.link_existing(str(places["theirs"]), True)
    assert (places["ref"] / "pgs_scores" / "PGS000001.txt.gz").read_bytes() == b"mine" and not places["ref"].is_symlink()
    (places["ref"] / "pgs_scores" / "PGS000001.txt.gz").unlink()
    (places["ref"] / "pgs_scores").rmdir()                                               # now an empty folder
    data_setup.link_existing(str(places["theirs"]), True)
    assert places["ref"].is_symlink()
    other = places["tmp"] / "other" / "reference"
    (other / "gnomad").mkdir(parents=True)
    (other / "gnomad" / "gnomad.af_only.hg38.vcf.gz.tbi").write_bytes(b"i")
    data_setup.link_existing(str(other), True)                                           # a link is replaced by another
    assert places["ref"].resolve() == other.resolve()


def test_a_file_in_the_apps_place_is_refused_and_a_check_that_fails_leaves_things_as_they_were(places, monkeypatch):
    places["ref"].write_text("not a folder")
    with pytest.raises(data_setup.SetupError, match="already holds files"):
        data_setup.link_existing(str(places["theirs"]), True)
    assert places["ref"].read_text() == "not a folder"
    places["ref"].unlink()
    data_setup.link_existing(str(places["theirs"]), True)
    other = places["tmp"] / "other"
    other.mkdir()

    def broken():
        raise RuntimeError("the check failed")
    monkeypatch.setattr(data_setup, "status", broken)
    with pytest.raises(RuntimeError, match="the check failed"):
        data_setup.link_existing(str(other), True)
    assert places["ref"].is_symlink() and places["ref"].resolve() == places["theirs"].resolve()       # the earlier choice is back


def test_the_apps_own_folders_cannot_be_chosen(places):
    inside = places["ref"] / "pgs_scores"
    inside.mkdir(parents=True)
    for folder in (places["home"], inside, places["ref"]):
        with pytest.raises(data_setup.SetupError, match="keeps its own data"):
            data_setup.link_existing(str(folder), True)
    assert inside.is_dir() and not places["ref"].is_symlink()


def test_stopping_removes_only_the_link_and_never_a_real_folder(places):
    data_setup.link_existing(str(places["theirs"]), True)
    before = _tree(places["theirs"].parent)
    result = data_setup.unlink_existing()
    assert not places["ref"].is_symlink() and not places["ref"].exists() and result["linked_folder"] is None
    assert _tree(places["theirs"].parent) == before                                      # their folder is as it was
    places["ref"].mkdir()
    (places["ref"] / "keep.txt").write_text("a real folder")
    with pytest.raises(data_setup.SetupError, match="not linked"):
        data_setup.unlink_existing()
    assert (places["ref"] / "keep.txt").read_text() == "a real folder"


def test_no_download_starts_while_the_data_is_linked_and_no_link_changes_while_one_runs(places, monkeypatch):
    data_setup.link_existing(str(places["theirs"]), True)
    started = []
    monkeypatch.setattr(data_setup.subprocess, "Popen", lambda *a, **k: started.append(a) or pytest.fail("a download was started"))
    with pytest.raises(data_setup.SetupError, match="only reads and never writes to"):
        data_setup.SetupJob().start(["--pgs"], True)
    assert not started
    monkeypatch.undo()
    with pytest.raises(data_setup.SetupError, match="download is running"):
        data_setup.link_existing(str(places["theirs"]), True, _Running())
    with pytest.raises(data_setup.SetupError, match="download is running"):
        data_setup.unlink_existing(_Running())
    assert places["ref"].is_symlink()


# ── the page's routes ────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.fixture
def server(places):
    srv = web.make_server(runs.RunStore(places["tmp"] / "runs"), port=0)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    yield srv
    srv.runner.stop()
    srv.setup_job.stop()
    srv.shutdown()
    srv.server_close()


def test_the_routes_link_and_unlink_need_the_key_and_the_confirmation_and_refuse_another_site(server, places):
    body = {"folder": str(places["theirs"]), "confirm": True}
    assert call(server, "POST", "/api/setup/link", body, key=False)[0] == 401
    assert call(server, "POST", "/api/setup/link", body, headers={"Origin": "http://evil.example"})[0] == 403
    assert call(server, "POST", "/api/setup/link", body, host="example.com")[0] == 403
    status, _, raw = call(server, "POST", "/api/setup/link", {"folder": str(places["theirs"])})
    assert status == 400 and "confirm" in as_json(raw)["error"] and not places["ref"].is_symlink()
    status, _, raw = call(server, "POST", "/api/setup/link", body)
    assert status == 200 and as_json(raw)["linked"] == str(places["theirs"].resolve())
    shown = as_json(call(server, "GET", "/api/setup")[2])
    assert shown["linked_folder"] == str(places["theirs"].resolve()) and shown["job"]["state"] == "idle"
    status, _, raw = call(server, "POST", "/api/setup/start", {"options": ["--pgs"], "confirm": True})
    assert status == 400 and "only reads" in as_json(raw)["error"]                         # no download into their folder
    assert call(server, "POST", "/api/setup/unlink", {}, key=False)[0] == 401
    status, _, raw = call(server, "POST", "/api/setup/unlink", {})
    assert status == 200 and as_json(raw)["linked_folder"] is None and not places["ref"].is_symlink()
    assert call(server, "POST", "/api/setup/unlink", {})[0] == 400                          # nothing to stop using


# ── the page ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def _function(script: str, name: str) -> str:
    start = re.search(rf"(?:async )?function {name}\(", script)
    assert start, name
    rest = script[start.end():]
    end = re.search(r"\n(?:async function |function |/\* )", rest)
    return script[start.start():start.end() + (end.start() if end else len(rest))]


def test_the_page_asks_before_it_links_and_the_one_call_is_inside_the_yes_buttons_function():
    html = web_page.render_page(nonce="n", token="k")
    script = html[html.index("<script"):]
    for element in ("data-have", "data-folder", "data-link", "data-link-ask", "data-link-where", "data-link-yes", "data-link-no", "data-unlink"):
        assert f'id="{element}"' in html, element
    assert script.count("/api/setup/link") == 1 and script.count("/api/setup/unlink") == 1
    assert "/api/setup/link" in _function(script, "confirmLink") and "confirm: true" in _function(script, "confirmLink")
    ask = _function(script, "askLink")
    assert "api(" not in ask and "fetch(" not in ask and "data-link-where" in ask            # asking shows the folder and calls nothing
    assert '$("data-link-yes").addEventListener("click", confirmLink)' in script and '$("data-link").addEventListener("click", askLink)' in script
    for other in ("loadData", "renderData", "askLink", "closeLinkAsk", "unlinkFolder", "dataMsg"):
        assert "/api/setup/link" not in _function(script, other), other
    for words in ("I already have this data on this Mac", "only reads from", "Nothing is copied, moved or changed", "Yes, use this folder",
                  "Stop using this folder", "not in that folder", "downloads nothing there"):
        assert words in html, words
