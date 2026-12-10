# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`genomelens.py`, the one entry point with subcommands, hands each command to the entry point that already existed."""
import pytest

import genomelens


def test_help_names_every_command(capsys):
    assert genomelens.main([]) == 0
    out = capsys.readouterr().out
    for command in genomelens.COMMANDS:
        assert f"genomelens.py {command}" in out


def test_an_installed_copy_without_a_home_stops_before_any_command_that_touches_data(monkeypatch, capsys):
    """C5 (2026-11-22): an installed copy keeps nothing in its install folder. `analyze` checks after parsing its options;
    the others before they run. Help and the tool list still work."""
    import core.paths
    monkeypatch.setattr(core.paths, "is_installed_copy", lambda: True)
    monkeypatch.delenv("GENOMELENS_HOME", raising=False)
    refused = [c for c in genomelens.COMMANDS if c not in genomelens.NEEDS_NO_HOME]
    assert {"analyze", "setup", "web", "tool"} <= set(refused) and genomelens.NEEDS_NO_HOME == ("tools",)
    for command in refused:                     # every command but the allowlisted ones, including any added later
        with pytest.raises(SystemExit) as stopped:
            genomelens.main([command, "x"])
        assert "GENOMELENS_HOME" in str(stopped.value), command
    with pytest.raises(SystemExit) as helped:                      # help is never refused: argparse prints it, exits 0
        genomelens.main(["setup", "--help"])
    assert helped.value.code == 0
    assert genomelens.main([]) == 0

def test_analyze_is_the_dna_analyze_parser(capsys):
    with pytest.raises(SystemExit) as stop:
        genomelens.main(["analyze", "--help"])
    assert stop.value.code == 0
    assert "usage: dna-analyze" in capsys.readouterr().out


def test_setup_is_the_reference_downloader(capsys):
    with pytest.raises(SystemExit) as stop:
        genomelens.main(["setup", "--help"])
    assert stop.value.code == 0
    assert "--clinvar" in capsys.readouterr().out


@pytest.mark.filterwarnings("ignore:'tools.run.web' found in sys.modules:RuntimeWarning")   # imported by another test first
def test_web_is_the_local_page_server(capsys):
    with pytest.raises(SystemExit) as stop:
        genomelens.main(["web", "--help"])
    assert stop.value.code == 0
    assert "--runs-dir" in capsys.readouterr().out


def test_tools_lists_real_modules_not_aliases(capsys):
    assert genomelens.main(["tools"]) == 0
    out = capsys.readouterr().out
    assert "production_reachability" in out
    assert "  compare " not in out          # tools/compare.py is an alias of report.compare


def test_batch_is_the_partner_batch_command(capsys):
    """`genomelens batch` (C8, 2026-11-23): a manifest of genomes, run one at a time, their partner records collected."""
    with pytest.raises(SystemExit) as stop:
        genomelens.main(["batch", "--help"])
    assert stop.value.code == 0
    out = capsys.readouterr().out
    assert "MANIFEST" in out and "--options" in out and "--runs-dir" in out


def test_an_unknown_command_fails(capsys):
    assert genomelens.main(["no-such-command"]) == 2



def test_reanalyze_hands_its_arguments_to_the_reanalysis_and_returns_its_code(monkeypatch, tmp_path):
    """`genomelens reanalyze` is `python -m risk.reanalysis` (route 04, lane B's B1), wired 2026-11-22."""
    from risk import reanalysis
    seen = []
    monkeypatch.setattr(reanalysis, "main", lambda argv: seen.append(argv) or 2)
    assert genomelens.main(["reanalyze", str(tmp_path), "--no-write"]) == 2
    assert seen == [[str(tmp_path), "--no-write"]]
