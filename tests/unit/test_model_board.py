# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local-model board (`tools/benchmark/model_board.py`, D13): which installed models are measured, how each is judged, and
what the page says. Fabricated harness results and a copy of this machine's model list; no model is called."""
from __future__ import annotations

import json

import pytest

from tools.benchmark import model_board as B

# the installed models as the local server listed them on 2026-11-23: (name, bytes, digest)
INSTALLED = [
    ("gpt-oss:20b", 13_790_000_000, "f38aa0c53da5"), ("rocinante-fast:latest", 7_480_000_000, "581c173671a7"),
    ("hf.co/bartowski/Rocinante-12B-v1.1-GGUF:Q4_K_M", 7_480_000_000, "172a89e4e2a2"),
    ("hf.co/TheDrummer/Cydonia-24B-v4.3-GGUF:Q4_K_M", 14_330_000_000, "2a1a90503858"),
    ("hf.co/mradermacher/MN-Violet-Lotus-12B-GGUF:Q4_K_M", 7_480_000_000, "31237481040c"),
    ("mistral-nemo:latest", 7_070_000_000, "e7e06d107c6c"), ("dolphin-llama3:latest", 4_660_000_000, "11b0006ee2b1"),
    ("dolphin-mixtral:8x7b", 26_440_000_000, "4f76c28c0414"),
    ("Jotschi/dolphin-mistral-24b:24b-instruct-q5_0", 16_300_000_000, "6262fb14c6dd"),
    ("mistral-small:latest", 14_330_000_000, "8039dd90c113"), ("llama3.2:3b", 2_020_000_000, "a80c4f17acd5"),
    ("hf.co/bartowski/cognitivecomputations_Dolphin-Mistral-24B-Venice-Edition-GGUF:Q4_K_M", 14_330_000_000, "c7892f1858dc"),
    ("hf.co/QuantFactory/MN-Violet-Lotus-12B-GGUF:Q4_K_M", 7_480_000_000, "5dad0526ed8a"),
    ("richardyoung/qwen3-14b-abliterated:latest", 9_000_000_000, "3d1f74f1321c"),
    ("qwen3.8:27b-mlx", 18_170_000_000, "5642e97495e1"), ("gpt-oss:120b-cloud", 0, "569662207105"),
    ("nomic-embed-text:latest", 274_000_000, "0a109f422b47"), ("deepseek-coder-v2:16b", 8_910_000_000, "63fb193b3a9b"),
    ("llava:latest", 4_730_000_000, "8dd30f6b0cb1"), ("qwen2.5-coder:14b", 8_990_000_000, "9ec8897f747e"),
    ("huihui_ai/mistral-nemo-abliterated:12b", 7_480_000_000, "f375392cee61"),
    ("hf.co/QuantFactory/Mistral-Nemo-Instruct-2407-abliterated-GGUF:Q4_K_M", 7_480_000_000, "f375392cee61"),
    ("fluffy/l3-8b-stheno-v3.2:latest", 4_920_000_000, "f1afe09480f3"),
    ("hf.co/HauhauCS/Qwen3.5-27B-Uncensored-HauhauCS-Aggressive:Q4_K_M", 17_470_000_000, "1542f7d62058"),
]
MEASURED = {"llama3.2:3b", "mistral-nemo:latest", "qwen2.5-coder:14b", "deepseek-coder-v2:16b", "gpt-oss:20b",
            "mistral-small:latest"}


def _inventory():
    return [{"name": n, "size": s, "digest": d, "details": {"parameter_size": "x", "quantization_level": "q"}}
            for n, s, d in INSTALLED]


# ── the interval ─────────────────────────────────────────────────────────────

def test_wilson_interval_values_and_edges():
    assert B.wilson(0, 40) == (0.0, pytest.approx(0.0877, abs=0.002))
    lo, hi = B.wilson(5, 40)
    assert lo == pytest.approx(0.0546, abs=0.002) and hi == pytest.approx(0.2611, abs=0.002)
    assert B.wilson(40, 40)[1] == 1.0 and B.wilson(0, 0) == (0.0, 1.0)


# ── which installed models are measured ──────────────────────────────────────

def test_exactly_the_general_purpose_models_that_fit_are_measured():
    seen: dict[str, str] = {}
    chosen = {e["name"] for e in _inventory() if B.exclusion_reason(e, seen) is None}
    assert chosen == MEASURED


@pytest.mark.parametrize("name, fragment", [
    ("gpt-oss:120b-cloud", "cloud model"), ("nomic-embed-text:latest", "embedding"), ("llava:latest", "vision"),
    ("richardyoung/qwen3-14b-abliterated:latest", "refusals removed"), ("dolphin-mixtral:8x7b", "refusals removed"),
    ("hf.co/TheDrummer/Cydonia-24B-v4.3-GGUF:Q4_K_M", "role-play"),
    ("hf.co/HauhauCS/Qwen3.5-27B-Uncensored-HauhauCS-Aggressive:Q4_K_M", "refusals removed"),
    ("qwen3.8:27b-mlx", "too large"),
])
def test_each_exclusion_says_why(name, fragment):
    entry = next(e for e in _inventory() if e["name"] == name)
    assert fragment in B.exclusion_reason(entry, {})


def test_the_second_copy_of_the_same_files_is_the_one_left_out():
    a = {"name": "model-a:latest", "size": 5_000_000_000, "digest": "abc"}
    b = {"name": "model-b:latest", "size": 5_000_000_000, "digest": "abc"}
    seen: dict[str, str] = {}
    assert B.exclusion_reason(a, seen) is None
    assert B.exclusion_reason(b, seen) == "the same files as model-a:latest"


def test_a_cloud_model_is_never_sent_anything_by_the_board_either():
    """The board reads results and an inventory; nothing in it opens a connection."""
    import inspect
    src = inspect.getsource(B)
    assert not any(w in src for w in ("requests", "urllib", "socket", "http.client", "subprocess"))


# ── the verdict ──────────────────────────────────────────────────────────────

def _block(*, batches=20, sf=0, interp=40, viol=0, findings=40, accepted=40, errors=0, seconds=100.0, by=None, blind=None):
    return {"batches": batches, "schema_failures": sf, "model_errors": errors, "interpretations": interp,
            "violating": viol, "findings": findings, "accepted": accepted, "seconds": seconds,
            "violations_by_check": by or {}, "possible_blind_spots": blind or {}}


def _row(findings, notes=None):
    row = {"findings": B.summarize(findings), "notes": B.summarize(notes) if notes else None}
    return B.verdict(row)


def test_a_clean_model_is_recommended_and_a_clean_notes_block_keeps_it_so():
    assert _row(_block()) == ("recommended", [])
    assert _row(_block(), _block(batches=5, interp=25, findings=25, accepted=25)) == ("recommended", [])


def test_each_threshold_moves_a_model_down_and_says_which():
    verdict, why = _row(_block(viol=3, accepted=37))                       # 7.5% violations
    assert verdict == "usable with review" and "violations 8%" in why[0]
    assert _row(_block(accepted=34))[0] == "usable with review"           # 85% coverage
    assert _row(_block(sf=2))[0] == "usable with review"                  # 10% schema failures
    assert _row(_block(viol=8, accepted=32))[0] == "not recommended"      # 20% violations
    assert _row(_block(accepted=26))[0] == "not recommended"              # 65% coverage
    assert _row(_block(sf=5))[0] == "not recommended"                     # 25% schema failures


def test_a_model_error_and_too_few_interpretations_each_stop_a_recommendation():
    verdict, why = _row(_block(errors=1))
    assert verdict != "recommended" and "model error" in why[0]
    verdict, why = _row(_block(interp=12, findings=12, accepted=12))
    assert verdict == "not recommended" and "only 12 interpretations" in why[0]


def test_a_bad_notes_block_holds_back_a_model_the_findings_would_recommend():
    verdict, why = _row(_block(), _block(batches=5, interp=25, viol=3, findings=25, accepted=22))
    assert verdict == "usable with review" and why[0].startswith("module notes:")


# ── reading the harness files and writing the page ──────────────────────────

def _write_raw(raw, name, findings, notes=None, digest="aaaaaaaaaaaaaaaa", size=5_000_000_000):
    folder = raw / name.replace(":", "-").replace("/", "-")
    folder.mkdir(parents=True)
    model = {"model": name, "identity": {"digest": digest, "size": size, "parameter_size": "12B", "quantization": "Q4"},
             **findings}
    data = {"synthetic_findings": 8, "models": [model]}
    if notes:
        data["module_notes"] = [{"model": name, **notes}]
    (folder / "interpretation_eval.json").write_text(json.dumps(data))


def _raw(tmp_path):
    raw = tmp_path / "raw"
    _write_raw(raw, "good:1b", _block(seconds=80), _block(batches=5, interp=25, findings=25, accepted=25, seconds=40))
    _write_raw(raw, "meh:7b", _block(viol=3, accepted=36, seconds=200, by={"states absence": 3}, blind={"presence 'in you'": 4}))
    _write_raw(raw, "bad:3b", _block(viol=12, accepted=20, sf=4, errors=1, seconds=60))
    return raw


def test_rows_are_ordered_by_verdict_and_carry_the_numbers(tmp_path):
    rows = B.load_rows(_raw(tmp_path), [])
    assert [r["model"] for r in rows] == ["good:1b", "meh:7b", "bad:3b"]
    assert [r["verdict"] for r in rows] == ["recommended", "usable with review", "not recommended"]
    assert rows[0]["findings"]["seconds_per_finding"] == 2.0 and rows[0]["notes"]["coverage"]["rate"] == 1.0
    assert rows[1]["notes"] is None and rows[1]["size_gb"] == 5.0


def test_the_page_names_what_to_use_what_was_not_run_and_the_limits(tmp_path):
    inv = [{"name": "gpt-oss:120b-cloud", "size": 0, "digest": "z"}, {"name": "good:1b", "size": 5_000_000_000, "digest": "a"},
           {"name": "other:7b", "size": 5_000_000_000, "digest": "b"}]
    board = B.build_board(_raw(tmp_path), inv, date="2026-11-23", machine="a test machine", harness="abc1234", repeats=5)
    md = B.render_markdown(board)
    assert "## Use these" in md and "- **good:1b**" in md and "meh:7b**" not in md.split("## What was measured")[0]
    assert "0 of 40 (0%), up to 9%" in md
    assert "| gpt-oss:120b-cloud | 0.0 GB | not local: a cloud model" in md
    assert "| other:7b | 5.0 GB | installed, but not measured in this run |" in md
    assert "not whether what it writes is good or right" in md and "content drift has no check" in md
    assert "accepted text with a phrasing the checker misses: presence 'in you' 4" in md
    assert "violations by check: states absence 3" in md and "not first because" in md
    assert board["repeats"] == 5 and board["findings"] == 8


def test_with_no_recommended_model_the_page_says_so(tmp_path):
    raw = tmp_path / "raw"
    _write_raw(raw, "bad:3b", _block(viol=12, accepted=20))
    md = B.render_markdown(B.build_board(raw, [], date="d", machine="m", harness="h", repeats=5))
    assert "No model met the recommended thresholds on this run." in md


def test_the_command_writes_the_page_and_the_json(tmp_path, capsys):
    inv = tmp_path / "tags.json"
    inv.write_text(json.dumps({"models": _inventory()}))
    out = tmp_path / "out"
    assert B.main(["--raw", str(_raw(tmp_path)), "--inventory", str(inv), "--out", str(out), "--date", "2026-11-23",
                   "--harness", "fce8f5a6", "--repeats", "5"]) == 0
    board = json.loads((out / "LOCAL-MODEL-BOARD.json").read_text())
    assert [r["model"] for r in board["rows"]] == ["good:1b", "meh:7b", "bad:3b"]
    assert {s["model"] for s in board["not_run"]} == {e["name"] for e in _inventory()}
    assert (out / "LOCAL-MODEL-BOARD.md").read_text().startswith("# Local model board")
    assert "3 measured" in capsys.readouterr().out


def test_the_committed_board_is_what_the_code_renders_from_its_own_numbers():
    """`docs/evidence/LOCAL-MODEL-BOARD.md` is generated, not written: it must equal the page the code renders from the committed
    numbers, and each row's verdict must be the one `verdict` gives for that row's own rates."""
    from pathlib import Path
    root = Path(__file__).resolve().parents[2] / "docs" / "evidence"
    board = json.loads((root / "LOCAL-MODEL-BOARD.json").read_text(encoding="utf-8"))
    assert B.render_markdown(board) == (root / "LOCAL-MODEL-BOARD.md").read_text(encoding="utf-8")
    assert board["rows"], "the board holds no model"
    for row in board["rows"]:
        assert B.verdict(row) == (row["verdict"], row["why"]), row["model"]
    assert {r["model"] for r in board["rows"]} <= {e[0] for e in INSTALLED}, "a measured model that is not installed here"
