# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The golden check blanks only what changes from run to run, so a record made one day still matches the next.

Until 9c17cf92 (2026-10-29) the run's date without a time (the emergency card's "Generated" line, the findings-first
cover) was not blanked, so an untouched checkout failed `python -m tools.dev.golden check` on any day after the record
was made. Only the opt-in end-to-end test (GENOMELENS_GOLDEN=1) could notice. These tests pin the patterns in the
normal suite, with the stamps written in the formats the product writes them (`core/emergency_card.py`,
`report/findings_first.py`, `report/assemble.py`). The program itself is never run here.
"""
import datetime as dt
import re

from tools.dev import golden


def _outputs(day: dt.datetime) -> dict[str, str]:
    """A miniature run folder: every kind of stamp the outputs carry, written for one moment."""
    stamp = f"GENOMELENS-BUILD: 7cc6f7e7 {day.isoformat(timespec='seconds')}-05:00"
    return {
        "emergency_card.html": f'<div class="ec-sub">Generated {day:%B %d, %Y} · v1.11</div><!-- {stamp} -->',
        "economics-findings-first.html": f"<p class=\"cover-date\">{day:%B %d, %Y}</p><!-- {stamp} -->",
        "report.html": (f"<p>Report date: {day:%B %d, %Y at %H:%M}</p>"
                        "<p>ClinVar release 2026-10-26; Patterson et al. (2022), Nature 2022;601:588-594.</p>"
                        "<div class=\"ftr-cite\"><strong>Suggested citation:</strong> Aque, C.&nbsp;R. "
                        f"({day:%Y}).</div><div class=\"ftr-copy\">&copy; {day:%Y} Conall&nbsp;R.&nbsp;Aque.</div>"),
        "tier1_results.json": f'{{"generated_at": "{day.isoformat()}", "lactase": 0.57}}',
    }


def _normalized(tmp_path, name: str, files: dict[str, str]) -> dict[str, str]:
    run = tmp_path / name
    run.mkdir()
    for fname, text in files.items():
        (run / fname).write_text(text.replace("<run>", str(run)))
    return golden.normalize(run)


def test_a_run_on_another_day_normalizes_to_the_same_checksums(tmp_path):
    """New Year's Eve against New Year's Day, so the footer's year changes too."""
    before = _normalized(tmp_path, "before", _outputs(dt.datetime(2026, 12, 31, 23, 59, 58)))
    after = _normalized(tmp_path, "after", _outputs(dt.datetime(2027, 1, 1, 0, 0, 3)))
    assert golden.checksums(before) == golden.checksums(after)


def test_each_run_stamp_becomes_its_placeholder(tmp_path):
    out = _normalized(tmp_path, "run", _outputs(dt.datetime(2026, 11, 2, 9, 5, 7)))
    assert out["emergency_card.html"].startswith('<div class="ec-sub">Generated <date> · v1.11</div>')
    assert "GENOMELENS-BUILD: <commit> <time>" in out["emergency_card.html"]
    assert '<p class="cover-date"><date></p>' in out["economics-findings-first.html"]
    report = out["report.html"]
    assert "Report date: <date-time>" in report            # the date with a time is blanked whole, not as a date
    assert "Aque, C.&nbsp;R. (<year>)." in report and "&copy; <year> Conall" in report
    assert out["tier1_results.json"] == '{"generated_at": "<timestamp>", "lactase": 0.57}'


def test_dates_and_years_that_are_content_stay(tmp_path):
    """Only the run's own stamps are volatile: a source's release date and a publication year are data."""
    report = _normalized(tmp_path, "run", _outputs(dt.datetime(2026, 11, 2, 9, 5, 7)))["report.html"]
    assert "ClinVar release 2026-10-26" in report
    assert "Patterson et al. (2022), Nature 2022;601:588-594." in report


def test_the_output_folder_path_is_blanked(tmp_path):
    out = _normalized(tmp_path, "run", {"report.html": "<p>Saved to <run>/report.html</p>"})
    assert out["report.html"] == "<p>Saved to <outdir>/report.html</p>"


def test_a_real_change_still_shows(tmp_path):
    """Blanking the stamps must not hide content: the same day with one number changed gives another checksum."""
    day = dt.datetime(2026, 11, 2, 9, 5, 7)
    files = _outputs(day)
    changed = dict(files, **{"tier1_results.json": files["tier1_results.json"].replace("0.57", "0.58")})
    a = golden.checksums(_normalized(tmp_path, "a", files))
    b = golden.checksums(_normalized(tmp_path, "b", changed))
    assert a["tier1_results.json"] != b["tier1_results.json"]
    assert {k: v for k, v in a.items() if k != "tier1_results.json"} == \
           {k: v for k, v in b.items() if k != "tier1_results.json"}


# ── the ClinVar release (C11, 2026-11-23) ──────────────────────────────────────────────────────────────────────────────────
#
# The weekly refresh (`com.genomelens.clinvar`, Mondays 09:00) replaces the ClinVar tables, and the release's date and row
# count are written into `economics-payload.json`'s `reference_versions` (`econ/parameters/reference_versions.py`). Nothing
# else in the synthetic chip run's 23 outputs depends on the release (checked 2026-11-23 by running main on the 9 and 16
# November releases: exactly those four lines, two per build, differed), so until the stamps were blanked every refresh made
# `golden check` fail for every lane against a record nobody had changed.

def _payload(meta37: dict | None, meta38: dict | None, tail: object = "") -> str:
    """The payload text as the product writes it: `reference_versions.snapshot()`'s clinvar block, json.dumps(indent=2)."""
    import json
    block = {"clinvar": {"grch37": meta37, "grch38": meta38}, "clinpgx_cpic": {"snapshot_date": "2026-09-05", "n_drugs": 222}}
    return json.dumps({"reference_versions": block, "tail": tail}, indent=2)


def _meta(date: str, rows: int, distilled: str = "2026-11-23T09:03:13") -> dict:
    return {"source_last_modified": date, "distilled": distilled, "rows": rows}


def test_the_clinvar_release_stamps_are_blanked_so_a_weekly_refresh_changes_nothing(tmp_path):
    before = _payload(_meta("Mon, 09 Nov 2026 15:02:07 GMT", 459967, "2026-11-16T09:01:40"),
                      _meta("Mon, 09 Nov 2026 15:02:14 GMT", 459987, "2026-11-16T09:04:03"))
    after = _payload(_meta("Mon, 16 Nov 2026 21:45:31 GMT", 460077), _meta("Mon, 16 Nov 2026 21:45:32 GMT", 460098))
    one = _normalized(tmp_path, "nov9", {"economics-payload.json": before})
    two = _normalized(tmp_path, "nov16", {"economics-payload.json": after})
    assert golden.checksums(one) == golden.checksums(two)
    text = two["economics-payload.json"]
    assert text.count('"source_last_modified": "<release date>"') == 2
    assert len(re.findall(r'"distilled": "<timestamp>",\s*"rows": <release rows>', text)) == 2


def test_only_the_release_block_is_blanked_never_a_value_of_the_same_name_elsewhere(tmp_path):
    """The check must still fail when something else moves: another `rows`, a `source_last_modified` that is not
    followed by `distilled`, and the other reference versions are content."""
    meta = _meta("Mon, 16 Nov 2026 21:45:31 GMT", 460077)
    other = {"table": {"rows": 12, "source_last_modified": "Mon, 02 Nov 2026 12:26:57 GMT", "n": 3}}
    out = _normalized(tmp_path, "run", {"economics-payload.json": _payload(meta, meta, tail=other)})["economics-payload.json"]
    assert '"rows": 12,' in out and '"source_last_modified": "Mon, 02 Nov 2026 12:26:57 GMT"' in out
    assert '"snapshot_date": "2026-09-05"' in out and '"n_drugs": 222' in out
    moved = {"table": {**other["table"], "rows": 13}}
    other_move = _normalized(tmp_path, "moved", {"economics-payload.json": _payload(meta, meta, tail=moved)})
    assert golden.checksums({"x": out}) != golden.checksums({"x": other_move["economics-payload.json"]})


def test_a_run_with_no_clinvar_tables_is_left_exactly_as_it_was(tmp_path):
    """The bare record's block is `null` for both builds: the masks must not touch it (so the bare record needs no change)."""
    text = _payload(None, None)
    assert '"grch37": null' in text
    assert _normalized(tmp_path, "bare", {"economics-payload.json": text})["economics-payload.json"] == text


def test_the_mask_matches_what_the_product_writes_not_only_this_test_s_copy(tmp_path, monkeypatch):
    """Tie the mask to the producer: `reference_versions.snapshot()` reading two different releases' metadata must normalize
    to one text. A change to that block's key order or names breaks this test instead of silently unmasking the stamps."""
    import json

    from econ.parameters import reference_versions as rv
    texts = []
    for n, (date, rows) in enumerate((("Mon, 09 Nov 2026 15:02:14 GMT", 459987), ("Mon, 16 Nov 2026 21:45:32 GMT", 460098))):
        root = tmp_path / f"root{n}"
        (root / "reference" / "clinvar").mkdir(parents=True)
        for build in ("grch37", "grch38"):
            (root / "reference" / "clinvar" / f"clinvar_plp_{build}.meta.json").write_text(
                json.dumps(_meta(date, rows, f"2026-11-{16 + 7 * n}T09:04:03")))
        monkeypatch.setattr(rv, "ROOT", root)
        rv.snapshot.cache_clear()
        texts.append(json.dumps({"reference_versions": rv.snapshot()}, indent=2))
    rv.snapshot.cache_clear()
    assert texts[0] != texts[1]
    one = _normalized(tmp_path, "a", {"economics-payload.json": texts[0]})
    two = _normalized(tmp_path, "b", {"economics-payload.json": texts[1]})
    assert golden.checksums(one) == golden.checksums(two)
