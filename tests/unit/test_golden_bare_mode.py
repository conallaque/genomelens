# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The golden check's two records (2026-10-30): with reference data, and without it (`--bare`, a fresh clone).

Each mode refuses a checkout that does not match it before running anything, so the full record is never compared
with, or overwritten by, a run that had no reference data; a checkout whose reference links point at nothing is
refused in both modes. The program itself is never run here.
"""
import pytest

from tools.dev import golden


@pytest.fixture
def reference(tmp_path, monkeypatch):
    """A `reference/` holding only what git tracks there, with both records redirected into the same folder."""
    for name, value in (("REFERENCE", tmp_path), ("ROOT", tmp_path), ("RECORD", tmp_path / "full.sha256"),
                        ("BARE_RECORD", tmp_path / "bare.sha256")):
        monkeypatch.setattr(golden, name, value)
    (tmp_path / "PREDICTOR_LICENSES.md").write_text("tracked")
    (tmp_path / "setup_manifest.json").write_text("{}")
    return tmp_path


def test_a_fresh_clone_has_no_reference_data_and_a_data_folder_or_link_counts(reference, tmp_path_factory):
    assert not golden.reference_data_present()
    (reference / "pgs_scores").symlink_to(tmp_path_factory.mktemp("store"), target_is_directory=True)
    assert golden.reference_data_present()


def test_each_mode_refuses_the_other_kind_of_checkout_before_running(reference, monkeypatch, capsys):
    monkeypatch.setattr(golden, "fresh_run", lambda: pytest.fail("the program ran"))
    for cmd in ("check", "record"):
        assert golden.main([cmd]) == 2 and f"{cmd} --bare" in capsys.readouterr().out
    (reference / "clinvar").mkdir()
    for cmd in ("check", "record"):
        assert golden.main([cmd, "--bare"]) == 2 and "without --bare" in capsys.readouterr().out
    assert not (reference / "full.sha256").exists() and not (reference / "bare.sha256").exists()


def test_a_link_that_points_at_nothing_is_refused_in_both_modes(reference, monkeypatch, capsys):
    monkeypatch.setattr(golden, "fresh_run", lambda: pytest.fail("the program ran"))
    (reference / "revel").symlink_to(reference / "moved_away", target_is_directory=True)
    assert golden.broken_reference_links() == ["revel"]
    for args in (["check"], ["check", "--bare"], ["record"], ["record", "--bare"]):
        assert golden.main(args) == 2 and "revel" in capsys.readouterr().out


def test_the_bare_check_compares_with_the_bare_record_only(reference, monkeypatch):
    files = {"report.html": "<p>synthetic</p>"}
    monkeypatch.setattr(golden, "fresh_run", lambda: dict(files))
    assert golden.main(["record", "--bare"]) == 0
    assert golden.read_record(reference / "bare.sha256") == golden.checksums(files)
    assert "with no reference data" in (reference / "bare.sha256").read_text().splitlines()[0]
    assert not (reference / "full.sha256").exists()
    assert golden.main(["check", "--bare"]) == 0
    files["report.html"] = "<p>changed</p>"
    assert golden.main(["check", "--bare"]) == 1
