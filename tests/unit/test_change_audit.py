# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The change-audit tool (Lane C, phase 3, 2026-11-24): `tools/dev/change_audit.py`, tested on SYNTHETIC pairs of output folders (no genome, nothing real).

What is pinned: the comparison is field by field on the JSON records; a list is matched by an identity key (so a reordering is no difference and an added or removed finding is ONE
difference, at its item); numbers are equal within a relative 1e-9; fields that change on every run of the same code (timestamps) are ignored, and a stamp that changes only with the code (the build id) is not; a file in one run only is a difference;
a sample in one run only, or an input that differs, is an error and nothing else is said about it; a cause (written in a Markdown catalog) explains a difference by file, by path with
list items as `[*]`, by kind and, for a number, by the ratio after / before or the delta after - before; a difference with no cause is reported, and makes the exit code 1; a cause that explained nothing is
reported as stale; and the report and the table are written.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from tools.dev import change_audit as ca


def _sample(root: Path, sample: str, payload: dict | None = None, tier1: dict | None = None, **files) -> Path:
    folder = root / sample
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "tier1_results.json").write_text(json.dumps({"file_hash": "abc123", "generated": "t", "qc_grade": "Fair", **(tier1 or {})}))
    (folder / "economics-payload.json").write_text(json.dumps(payload if payload is not None else {"reference_case": {"nmb": 100.0}, "findings": []}))
    for name, content in files.items():
        (folder / name).write_text(json.dumps(content))
    return folder


FINDINGS = [{"finding_id": "F-1", "gene": "BRCA1", "intervention_cost": 200.0, "action": "screen"}, {"finding_id": "F-2", "gene": "APOE", "intervention_cost": 50.0, "action": "advise"}]


@pytest.fixture
def pair(tmp_path):
    return tmp_path / "before", tmp_path / "after"


def test_identical_runs_have_no_difference_and_volatile_fields_are_ignored(pair):
    a, b = pair
    for root, stamp in ((a, "2026-11-01T10:00"), (b, "2026-11-24T10:00")):
        _sample(root, "individuals/hu1", {"metadata": {"build_id": "GENOMELENS-BUILD: c05abc44", "generated_at": stamp, "currency": "USD"}, "reference_case": {"nmb": 100.0}, "findings": FINDINGS},
                tier1={"generated": stamp})
    audit = ca.compare(a, b)
    assert audit.samples == ["individuals/hu1"] and audit.diffs == [] and audit.errors == [] and audit.compared_files == 2
    _sample(b, "individuals/hu1", {"metadata": {"build_id": "GENOMELENS-BUILD: d9940651", "generated_at": "later", "currency": "USD"}, "reference_case": {"nmb": 100.0}, "findings": FINDINGS})
    (diff,) = ca.compare(a, b).diffs                                                                                          # the build id moves with the code: a difference, to be explained
    assert (diff.path, diff.kind) == ("metadata.build_id", "changed")


def test_a_changed_number_is_a_difference_with_its_ratio_and_floating_noise_is_not(pair):
    a, b = pair
    _sample(a, "g/s1", {"reference_case": {"nmb": 100.0, "icer": 5000.0}, "findings": []})
    _sample(b, "g/s1", {"reference_case": {"nmb": 112.5, "icer": 5000.0 * (1 + 1e-12)}, "findings": []})
    (diff,) = ca.compare(a, b).diffs
    assert (diff.file, diff.path, diff.pattern, diff.kind, diff.before, diff.after) == ("economics-payload.json", "reference_case.nmb", "reference_case.nmb", "changed", 100.0, 112.5)
    assert diff.ratio == pytest.approx(1.125)


def test_lists_are_matched_by_identity_so_a_reordering_is_nothing_and_an_added_or_removed_item_is_one_difference(pair):
    a, b = pair
    _sample(a, "g/s1", {"findings": FINDINGS})
    reordered = [FINDINGS[1], FINDINGS[0]]
    _sample(b, "g/s1", {"findings": reordered})
    assert ca.compare(a, b).diffs == []
    added = [*FINDINGS, {"finding_id": "F-3", "gene": "HFE", "intervention_cost": 10.0, "action": "test"}]
    _sample(b, "g/s1", {"findings": added})
    (diff,) = ca.compare(a, b).diffs
    assert (diff.path, diff.kind, diff.pattern) == ("findings[F-3]", "added", "findings[*]") and diff.after["gene"] == "HFE"        # one difference, not one per field
    _sample(b, "g/s1", {"findings": FINDINGS[:1]})
    (diff,) = ca.compare(a, b).diffs
    assert (diff.path, diff.kind) == ("findings[F-2]", "removed")
    changed = [dict(FINDINGS[0], intervention_cost=210.0), FINDINGS[1]]
    _sample(b, "g/s1", {"findings": changed})
    (diff,) = ca.compare(a, b).diffs
    assert diff.path == "findings[F-1].intervention_cost" and diff.pattern == "findings[*].intervention_cost"


def test_a_list_without_a_unique_identity_is_matched_by_position(pair):
    a, b = pair
    _sample(a, "g/s1", {"rows": [{"gene": "A", "v": 1}, {"gene": "A", "v": 2}], "tags": ["x", "y"]})
    _sample(b, "g/s1", {"rows": [{"gene": "A", "v": 1}, {"gene": "A", "v": 3}], "tags": ["x", "y", "z"]})
    got = sorted((d.path, d.kind) for d in ca.compare(a, b).diffs)
    assert got == [("rows[1].v", "changed"), ("tags[2]", "added")]


def test_decisions_and_labeled_rows_are_matched_by_their_own_key_so_a_swap_does_not_pair_different_rows(pair):
    a, b = pair
    before = {"decisions": [{"decision": "lynch_mlh1", "basis": "p", "horizon": 10, "nmb": 100.0}, {"decision": "lynch_msh2", "basis": "q", "horizon": 20, "nmb": 50.0},
                            {"decision": "dpyd", "basis": "r", "horizon": 5, "nmb": 10.0}],
              "rows": [{"label": "HFE carrier", "value": 1.0}, {"label": "RPE65 carrier", "value": 2.0}]}
    after = {"decisions": [{"decision": "dpyd_after_10y", "basis": "s", "horizon": 10, "nmb": 49.0}, {"decision": "lynch_msh2", "basis": "p", "horizon": 10, "nmb": 55.0},      # the two Lynch rows
                           {"decision": "lynch_mlh1", "basis": "q", "horizon": 20, "nmb": 100.0}, {"decision": "dpyd", "basis": "r", "horizon": 5, "nmb": 10.0}],              # exchanged their basis and horizon
             "rows": [{"label": "RPE65 carrier", "value": 2.2}, {"label": "HFE carrier", "value": 1.0}]}
    _sample(a, "g/s1", before)
    _sample(b, "g/s1", after)
    got = {(d.path, d.kind): d for d in ca.compare(a, b).diffs}
    assert sorted(got) == [("decisions[dpyd_after_10y]", "added"), ("decisions[lynch_mlh1].basis", "changed"), ("decisions[lynch_mlh1].horizon", "changed"),
                           ("decisions[lynch_msh2].basis", "changed"), ("decisions[lynch_msh2].horizon", "changed"), ("decisions[lynch_msh2].nmb", "changed"),
                           ("rows[RPE65 carrier].value", "changed")]                                                                                   # each pair followed its row
    assert round(got[("decisions[lynch_msh2].nmb", "changed")].ratio, 2) == 1.1 and round(got[("rows[RPE65 carrier].value", "changed")].ratio, 2) == 1.1     # not 0.55: nmb 100 -> 55 would be two rows


def test_rows_written_as_lists_are_matched_by_their_first_element(pair):
    a, b = pair
    _sample(a, "g/s1", {"decisions": [["lynch", 100.0, "x"], ["dpyd", 10.0, "y"]]})
    _sample(b, "g/s1", {"decisions": [["dpyd_after_10y", 49.0, "z"], ["dpyd", 10.0, "y"], ["lynch", 110.0, "x"]]})
    got = {(d.path, d.kind): d for d in ca.compare(a, b).diffs}
    assert sorted(got) == [("decisions[dpyd_after_10y]", "added"), ("decisions[lynch][1]", "changed")]                         # by position, lynch (100) would have met dpyd_after_10y (49)
    assert round(got[("decisions[lynch][1]", "changed")].ratio, 2) == 1.1
    _sample(b, "g/s1", {"decisions": [["lynch", 100.0, "x"], ["lynch", 5.0, "x"]]})                                               # a first element that repeats is no identity: by content, as before
    assert ca.compare(a, b).errors == []


def test_an_item_inserted_or_removed_in_a_list_with_no_identity_is_one_difference_and_not_a_shift_of_the_rest(pair):
    a, b = pair
    checks = [{"check": "alpha", "pass": True}, {"check": "beta", "pass": True}, {"check": "gamma", "pass": False}]       # no key of IDENTITY_KEYS
    _sample(a, "g/s1", {"checks": checks})
    _sample(b, "g/s1", {"checks": [checks[0], {"check": "new", "pass": True}, *checks[1:]]})
    (diff,) = ca.compare(a, b).diffs
    assert (diff.path, diff.kind, diff.after["check"]) == ("checks[1]", "added", "new")                                      # matched by content: nothing after it moved
    _sample(b, "g/s1", {"checks": [checks[0], checks[2]]})
    (diff,) = ca.compare(a, b).diffs
    assert (diff.path, diff.kind, diff.before["check"]) == ("checks[1]", "removed", "beta")
    _sample(b, "g/s1", {"checks": [{"check": "new", "pass": True}, checks[0], dict(checks[1], detail="now says why"), checks[2]]})      # an insertion and a change together
    assert sorted((d.path, d.kind) for d in ca.compare(a, b).diffs) == [("checks[0]", "added"), ("checks[1].detail", "added")]
    _sample(a, "g/s1", {"rows": [{"cost": 100.0}, {"cost": 200.0}]})
    _sample(b, "g/s1", {"rows": [{"cost": 107.0}, {"cost": 214.0}]})                                                           # every field moved: nothing to pair on but the position
    assert sorted((d.path, d.kind, round(d.ratio, 2)) for d in ca.compare(a, b).diffs) == [("rows[0].cost", "changed", 1.07), ("rows[1].cost", "changed", 1.07)]


def test_the_items_of_a_list_with_no_identity_are_the_same_when_only_volatile_fields_or_floating_noise_differ(pair):
    a, b = pair
    _sample(a, "g/s1", {"rows": [{"v": 1.0, "generated": "t1"}, {"v": 2.0, "built_at": "x"}], "plain": [1.0, 2.0]})
    _sample(b, "g/s1", {"rows": [{"v": 1.0 + 1e-12, "generated": "t2"}, {"v": 2.0, "built_at": "y"}], "plain": [1.0, 2.0 + 1e-13]})
    assert ca.compare(a, b).diffs == []                                                                                        # the same item; the same within the tolerance


def test_a_list_that_gains_an_identity_the_other_lacks_is_matched_by_the_key_they_share(pair):
    a, b = pair
    _sample(a, "g/s1", {"rows": [{"id": 1, "name": "x", "v": 1}, {"id": 2, "name": "y", "v": 2}]})
    _sample(b, "g/s1", {"rows": [{"finding_id": "f1", "id": 1, "name": "x", "v": 1}, {"finding_id": "f2", "id": 2, "name": "y", "v": 5}]})
    got = sorted((d.path, d.kind) for d in ca.compare(a, b).diffs)
    assert got == [("rows[1].finding_id", "added"), ("rows[2].finding_id", "added"), ("rows[2].v", "changed")]                # not four removed or added items


def test_a_reordering_is_reported_only_when_asked_as_one_difference_at_the_list_and_an_insertion_is_not_one(pair):
    a, b = pair
    rows = [{"v": 1}, {"v": 2}, {"v": 3}]
    _sample(a, "g/s1", {"findings": FINDINGS, "tags": ["x", "y", "z"], "rows": rows})
    _sample(b, "g/s1", {"findings": [FINDINGS[1], FINDINGS[0]], "tags": ["y", "x", "z"], "rows": [rows[1], rows[0], rows[2]]})
    assert ca.compare(a, b).diffs == []                                                                                        # by default a reordering is nothing
    got = {d.path: (d.kind, d.before, d.after) for d in ca.compare(a, b, order=True).diffs}
    assert got == {"findings": ("reordered", ["F-1", "F-2"], ["F-2", "F-1"]), "tags": ("reordered", [0, 1, 2], [1, 0, 2]), "rows": ("reordered", [0, 1, 2], [1, 0, 2])}
    _sample(b, "g/s1", {"findings": [*FINDINGS, dict(FINDINGS[0], finding_id="F-0")], "tags": ["x", "new", "y", "z"], "rows": [rows[0], {"v": 9}, *rows[1:]]})
    assert sorted((d.path, d.kind) for d in ca.compare(a, b, order=True).diffs) == [("findings[F-0]", "added"), ("rows[1]", "added"), ("tags[1]", "added")]   # added, not reordered
    _sample(b, "g/s1", {"findings": FINDINGS, "tags": ["x", "y", "z"], "rows": rows})
    assert ca.compare(a, b, order=True).diffs == []


def test_a_reordering_needs_a_cause_that_names_its_kind():
    diff = ca.Diff("g/s1", "economics-payload.json", "findings", "reordered", ["F-1", "F-2"], ["F-2", "F-1"])
    block = "```cause\nid: {id}\nfiles: economics-payload.json\npaths: findings\n{kinds}```\n"
    (default,) = ca.parse_causes(block.format(id="A-1", kinds=""), "c.md")
    (named,) = ca.parse_causes(block.format(id="A-2", kinds="kinds: reordered\n"), "c.md")
    assert default.kinds == ("changed", "added", "removed") and not default.matches(diff)                                       # a cause for the values does not excuse a new ranking
    assert named.matches(diff)


def test_a_field_added_removed_or_changed_in_type_is_a_difference_and_so_is_a_file_in_one_run_only(pair):
    a, b = pair
    _sample(a, "g/s1", {"x": {"keep": 1, "gone": 2}, "t": 1}, **{"partner_export.json": {"v": 1}})
    _sample(b, "g/s1", {"x": {"keep": 1, "new": {"deep": 1}}, "t": "1"}, **{"partner_export_v2.json": {"v": 2}})
    got = sorted((d.file, d.path, d.kind) for d in ca.compare(a, b).diffs)
    assert got == [("economics-payload.json", "t", "changed"), ("economics-payload.json", "x.gone", "removed"), ("economics-payload.json", "x.new", "added"),
                   ("partner_export.json", "", "removed"), ("partner_export_v2.json", "", "added")]


def test_a_sample_in_one_run_only_or_an_input_that_differs_is_an_error_and_is_not_compared(pair):
    a, b = pair
    _sample(a, "g/only_before", {"x": 1})
    _sample(b, "g/only_after", {"x": 1})
    _sample(a, "g/same", {"x": 1})
    _sample(b, "g/same", {"x": 1})
    _sample(a, "g/other_input", {"x": 1}, tier1={"file_hash": "aaa"})
    _sample(b, "g/other_input", {"x": 2}, tier1={"file_hash": "bbb"})
    audit = ca.compare(a, b)
    assert audit.samples == ["g/same"] and audit.diffs == []                                         # the genome with another input is not compared at all
    assert any("g/only_before: in the first run only" in e for e in audit.errors) and any("g/only_after: in the second run only" in e for e in audit.errors)
    assert any("g/other_input" in e and "different inputs" in e for e in audit.errors)
    for root, sha in ((a, "1"), (b, "2")):
        _sample(root, "g/by_summary", {"x": 1}, **{"summary.json": {"input_sha256": sha * 64, "commit": f"c{sha}"}})
    audit = ca.compare(a, b)
    assert "g/by_summary" not in audit.samples and any("g/by_summary" in e and "input_sha256" in e for e in audit.errors)           # the runner's own record of the input
    for root in (a, b):
        _sample(root, "g/by_summary", {"x": 1}, **{"summary.json": {"input_sha256": "7" * 64, "commit": "differs by nature"}})
    audit = ca.compare(a, b)
    assert "g/by_summary" in audit.samples and not any("g/by_summary" in d.sample for d in audit.diffs)                          # summary.json is read for the input, never compared
    (a / "inputs.tsv").write_text("g/same\t" + "1" * 64 + "\n")
    (b / "inputs.tsv").write_text("g/same\t" + "2" * 64 + "\n")
    assert any("g/same" in e and "inputs.tsv" in e for e in ca.compare(a, b).errors)


def test_a_comparison_can_be_limited_to_named_samples_or_to_those_finished_in_both_runs(pair, tmp_path, capsys):
    a, b = pair
    ok = {"status": "ok", "exit": 0, "hash": "hash_ok", "input_sha256": "f" * 64}
    for root, names in ((a, ("s1", "s2", "s3", "s4")), (b, ("s1", "s3", "s4"))):
        for name in names:
            _sample(root, f"individuals/{name}")
            (root / "individuals" / name / "summary.json").write_text(json.dumps(ok if (root, name) != (b, "s3") else {"status": "failed", "exit": 1}))
    assert any("individuals/s2" in e and "first run only" in e for e in ca.compare(a, b).errors)          # strict by default: a sample one run lacks is an error
    audit = ca.compare(a, b, ids={"s1"})                                                                  # a run of one genome against a root of fifty
    assert audit.errors == [] and audit.samples == ["individuals/s1"]
    out = tmp_path / "out"
    assert ca.main(["compare", str(a), str(b), "--out", str(out), "--common"]) == 0
    assert "2 samples are finished in both runs; 2 are not and are not compared (s2 s3)" in capsys.readouterr().out
    assert (out / "samples.txt").read_text().split() == ["individuals/s1", "individuals/s4"]
    ids = tmp_path / "ids.txt"
    ids.write_text("individuals: s1 s3   # not s2\n")
    assert ca.main(["compare", str(a), str(b), "--out", str(out), "--ids", str(ids)]) == 0
    assert (out / "samples.txt").read_text().split() == ["individuals/s1", "individuals/s3"]              # the named ones, finished or not
    assert ca.main(["compare", str(a), str(b), "--out", str(out), "--ids", str(ids), "--common"]) == 0
    assert (out / "samples.txt").read_text().split() == ["individuals/s1"]                                # both: only what is in the file AND finished in both (not s4, not s3)


def test_the_default_files_are_compared_and_the_others_only_when_asked(pair):
    a, b = pair
    _sample(a, "g/s1", {"x": 1}, **{"gene_detection.json": {"n": 1}, "other.json": {"n": 1}})
    _sample(b, "g/s1", {"x": 1}, **{"gene_detection.json": {"n": 2}, "other.json": {"n": 2}})
    assert ca.compare(a, b).diffs == []
    assert sorted(d.file for d in ca.compare(a, b, all_json=True).diffs) == ["gene_detection.json", "other.json"]
    assert [d.file for d in ca.compare(a, b, files=("other.json",)).diffs] == ["other.json"]


CATALOG = """# Causes (Lane A)

Some prose that is not a block.

```cause
id: A-DOLLARS-2026
title: Dollar figures restated to 2026 US dollars
files: economics-payload.json
paths: findings[*].intervention_cost, reference_case.*cost*
ratio: 1.00..1.30        # the restatement factor is 1.12
detail: D-038, D-039
```

```cause
id: A-NEW-FINDINGS
title: New findings from the new scans
files: economics-payload.json
paths: findings[*]
kinds: added
```

```cause
id: A-STALE
title: A cause for something that did not happen
files: *.json
paths: nothing.here
```
"""


def test_causes_are_read_from_a_catalog_and_a_bad_block_is_named():
    causes = ca.parse_causes(CATALOG, "causes-economics.md")
    assert [c.id for c in causes] == ["A-DOLLARS-2026", "A-NEW-FINDINGS", "A-STALE"]
    assert causes[0].ratio == (1.0, 1.3) and causes[0].paths == ("findings[*].intervention_cost", "reference_case.*cost*") and causes[1].kinds == ("added",)
    for bad, words in (("```cause\nid: X\nfiles: a.json\n```\n", "missing paths"), ("```cause\nid: X\nfiles: a\npaths: b\nkinds: moved\n```\n", "unknown kind"),
                       ("```cause\nid: X\nfiles: a\npaths: b\nratio: 2..1\n```\n", "low <= high"), ("```cause\nid: X\nfiles: a\npaths: b\nratio: lots\n```\n", "low..high"),
                       ("```cause\nid: X\nthis is not a pair\n```\n", "not `key: value`"),
                       ("```cause\nid: X\nfiles: a\npaths: b\n```\n```cause\nid: X\nfiles: a\npaths: b\n```\n", "used twice")):
        with pytest.raises(ValueError, match=words):
            ca.parse_causes(bad, "c.md")


def test_a_cause_explains_by_file_path_kind_and_ratio_and_a_difference_with_no_cause_is_reported(pair, tmp_path):
    a, b = pair
    _sample(a, "g/s1", {"findings": FINDINGS, "reference_case": {"nmb": 100.0, "test_cost": 100.0}})
    after = [dict(FINDINGS[0], intervention_cost=224.0), dict(FINDINGS[1], intervention_cost=500.0),                      # 1.12 times: explained; 10 times: not
             {"finding_id": "F-9", "gene": "HFE", "intervention_cost": 1.0, "action": "x"}]
    _sample(b, "g/s1", {"findings": after, "reference_case": {"nmb": 130.0, "test_cost": 112.0}})
    (tmp_path / "causes-economics.md").write_text(CATALOG)
    causes = ca.load_causes([str(tmp_path / "causes-*.md")])
    audit = ca.compare(a, b)
    explained, unexplained = ca.explain(audit, causes)
    by_path = {d.path: ids for d, ids in explained.items()}
    assert by_path == {"findings[F-1].intervention_cost": ["A-DOLLARS-2026"], "reference_case.test_cost": ["A-DOLLARS-2026"], "findings[F-9]": ["A-NEW-FINDINGS"]}
    assert sorted(d.path for d in unexplained) == ["findings[F-2].intervention_cost", "reference_case.nmb"]                  # a 10-fold move, and a field no cause names
    stale = [c.id for c in causes if c.explained == 0]
    assert stale == ["A-STALE"]


def test_a_cause_can_name_one_list_item_by_its_key_and_the_marker_still_means_any_item(pair):
    a, b = pair
    _sample(a, "g/s1", {"findings": FINDINGS})
    _sample(b, "g/s1", {"findings": [dict(FINDINGS[0], intervention_cost=220.0), dict(FINDINGS[1], intervention_cost=55.0)]})
    audit = ca.compare(a, b)

    def explained(paths: str) -> list[str]:
        (cause,) = ca.parse_causes(f"```cause\nid: X\nfiles: economics-payload.json\npaths: {paths}\n```\n", "c.md")
        return sorted(d.path for d in ca.explain(audit, [cause])[0])

    assert explained("findings[F-1].intervention_cost") == ["findings[F-1].intervention_cost"]                            # the raw path, literally: one row
    assert explained("findings[*F-2*].*") == ["findings[F-2].intervention_cost"]                                          # a wildcard inside the brackets: the rows whose key matches
    assert explained("findings[*].intervention_cost") == ["findings[F-1].intervention_cost", "findings[F-2].intervention_cost"]   # the marker: any item
    assert explained("findings[F-3].*") == [] and explained("findings[*F-9*].*") == []                                    # a row that is not there explains nothing


def test_a_glob_can_mix_the_any_item_marker_with_a_named_item(pair):
    a, b = pair
    entry = {"id": "e32", "heor": {"external_cea": [{"name": "allopurinol_jutkowitz", "caveat": "old"}, {"name": "other", "caveat": "same"}]}}
    _sample(a, "g/s1", {"entries": [entry, {"id": "e33", "heor": {"external_cea": [{"name": "allopurinol_jutkowitz", "caveat": "old"}]}}]})
    _sample(b, "g/s1", {"entries": [{"id": "e32", "heor": {"external_cea": [{"name": "allopurinol_jutkowitz", "caveat": "new"}, {"name": "other", "caveat": "same"}]}},
                                    {"id": "e33", "heor": {"external_cea": [{"name": "allopurinol_jutkowitz", "caveat": "new"}]}}]})
    audit = ca.compare(a, b)

    def explained(paths: str) -> list[str]:
        (cause,) = ca.parse_causes(f"```cause\nid: X\nfiles: economics-payload.json\npaths: {paths}\n```\n", "c.md")
        return sorted(d.path for d in ca.explain(audit, [cause])[0])

    both = ["entries[e32].heor.external_cea[allopurinol_jutkowitz].caveat", "entries[e33].heor.external_cea[allopurinol_jutkowitz].caveat"]
    assert explained("entries[*].heor.external_cea[allopurinol_jutkowitz].caveat") == both                                  # the marker beside a named item
    assert explained("entries[e32].heor.external_cea[*].caveat") == both[:1]                                                # a named item beside the marker
    assert explained("entries[*].heor.external_cea[other].caveat") == []                                                    # that item did not change
    assert explained("entries[*].heor.external_cea[*].caveat") == both                                                      # the marker alone, as before


def test_the_lint_lists_the_causes_whose_ratio_band_is_wider_than_an_exact_factor(tmp_path, capsys):
    block = "```cause\nid: {id}\nfiles: economics-payload.json\npaths: findings[*].cost\n{ratio}```\n"
    (tmp_path / "causes-x.md").write_text(block.format(id="X-EXACT", ratio="ratio: 1.1885..1.1895\n") + block.format(id="X-WIDE", ratio="ratio: 1.00..1.30\n") + block.format(id="X-NONE", ratio=""))
    assert ca.main(["causes", str(tmp_path / "causes-*.md")]) == 0
    assert "LINT" not in capsys.readouterr().out                                                                           # not asked for
    assert ca.main(["causes", str(tmp_path / "causes-*.md"), "--lint"]) == 0
    lint = [line for line in capsys.readouterr().out.splitlines() if line.startswith("LINT")]
    assert len(lint) == 1 and "X-WIDE" in lint[0] and "30.0% wide" in lint[0]                                             # the exact band and the cause with no ratio are not flagged
    assert [c.id for c in ca.wide_bands(ca.load_causes([str(tmp_path / "causes-*.md")]))] == ["X-WIDE"]


def test_a_cause_can_name_the_exact_change_of_a_count_whatever_the_count_was(pair):
    """Lane A, rc3 (2026-11-26): a count that falls by one has a different ratio at every n (6/7, 10/11, 5/6), so only `delta` (after - before) can say "falls by exactly one" for all of them."""
    a, b = pair
    for sample, (before, after) in {"g/s1": (7, 6), "g/s2": (11, 10), "g/s3": (6, 5), "g/s4": (11, 9), "g/s5": (5, 6)}.items():
        _sample(a, sample, {"monetization": {"n_zero": before}})
        _sample(b, sample, {"monetization": {"n_zero": after}})
    audit = ca.compare(a, b)

    def explained(*bands: str) -> list[str]:
        text = "".join(f"{band}\n" for band in bands)
        (cause,) = ca.parse_causes(f"```cause\nid: X\nfiles: economics-payload.json\npaths: monetization.n_zero\nkinds: changed\n{text}```\n", "c.md")
        return sorted(d.sample for d in ca.explain(audit, [cause])[0])

    assert explained("delta: -1..-1") == ["g/s1", "g/s2", "g/s3"]                      # a fall of exactly one at any n; not the fall of two (11 -> 9), not the rise (5 -> 6)
    assert explained("ratio: 0.857..0.858") == ["g/s1"]                                 # the same fall as an exact ratio fits one n only
    assert explained("delta: -2..-1") == ["g/s1", "g/s2", "g/s3", "g/s4"]
    assert explained() == ["g/s1", "g/s2", "g/s3", "g/s4", "g/s5"]                      # no band: any change of the count, as before
    assert explained("ratio: 0.8..0.9", "delta: -1..-1") == ["g/s1", "g/s3"]            # both must hold: s2's ratio is 0.909, s4's delta is -2
    assert explained("delta: 1..1") == ["g/s5"]


def test_a_delta_never_explains_a_value_that_is_not_a_changed_number(pair):
    a, b = pair
    _sample(a, "g/s1", {"monetization": {"n_zero": "7", "flag": True, "gone": 1}})
    _sample(b, "g/s1", {"monetization": {"n_zero": "6", "flag": False, "new": 2}})
    audit = ca.compare(a, b)
    assert len(audit.diffs) == 4                                                          # a string, a boolean, a removed key and an added key
    (cause,) = ca.parse_causes("```cause\nid: X\nfiles: economics-payload.json\npaths: monetization.*\ndelta: -9..9\n```\n", "c.md")
    explained, unexplained = ca.explain(audit, [cause])
    assert not explained and len(unexplained) == 4


def test_a_delta_band_is_read_like_a_ratio_band_and_a_bad_one_is_named():
    (cause,) = ca.parse_causes("```cause\nid: X\nfiles: a\npaths: b\ndelta: -1..-1\n```\n", "c.md")
    assert cause.delta == (-1.0, -1.0) and cause.ratio is None
    (cause,) = ca.parse_causes("```cause\nid: X\nfiles: a\npaths: b\nratio: 0.5..0.9\ndelta: -3.5..0\n```\n", "c.md")
    assert cause.ratio == (0.5, 0.9) and cause.delta == (-3.5, 0.0)
    assert ca.parse_causes("```cause\nid: X\nfiles: a\npaths: b\n```\n", "c.md")[0].delta is None
    for typo in ("deltas: -1..-1", "ratios: 1..2", "sample: g/s1"):                      # an unknown field is an error: ignored, it would leave the cause explaining every change on its paths
        with pytest.raises(ValueError, match="unknown field"):
            ca.parse_causes(f"```cause\nid: X\nfiles: a\npaths: b\n{typo}\n```\n", "c.md")
    for bad, words in (("delta: 2..1", "delta must be `low..high` with low <= high"), ("delta: lots", "delta must be `low..high`, not 'lots'"), ("delta: 3", "delta must be `low..high`, not '3'")):
        with pytest.raises(ValueError, match=words):
            ca.parse_causes(f"```cause\nid: X\nfiles: a\npaths: b\n{bad}\n```\n", "c.md")


def test_a_cause_can_be_limited_to_named_genomes(pair):
    """Lane A, rc3 (2026-11-26): a cause that names list positions or one genome's decision also matches other genomes' items at those positions; `samples` limits it to the genomes it was written for."""
    a, b = pair
    for sample in ("g/s1", "g/s2", "h/s3"):
        _sample(a, sample, {"monetization": {"n_zero": 7}})
        _sample(b, sample, {"monetization": {"n_zero": 6}})
    audit = ca.compare(a, b)

    def explained(*extra: str) -> list[str]:
        text = "".join(f"{line}\n" for line in extra)
        (cause,) = ca.parse_causes(f"```cause\nid: X\nfiles: economics-payload.json\npaths: monetization.n_zero\n{text}```\n", "c.md")
        return sorted(d.sample for d in ca.explain(audit, [cause])[0])

    assert explained() == ["g/s1", "g/s2", "h/s3"]                                       # no samples: every genome, as before
    assert explained("samples: g/s1") == ["g/s1"]                                         # the full id
    assert explained("samples: s2") == ["g/s2"]                                           # the last part of the id alone
    assert explained("samples: g/*") == ["g/s1", "g/s2"]                                  # a glob
    assert explained("samples: g/s1, h/s3") == ["g/s1", "h/s3"]
    assert explained("samples: nobody") == []
    assert explained("samples: g/s1", "delta: -1..-1") == ["g/s1"] and explained("samples: g/s1", "delta: -2..-2") == []     # every band given must hold


def test_the_samples_of_a_cause_are_read_as_a_list_of_globs():
    (cause,) = ca.parse_causes("```cause\nid: X\nfiles: a\npaths: b\nsamples: couple_parents/HG006, HG0*\n```\n", "c.md")
    assert cause.samples == ("couple_parents/HG006", "HG0*")
    assert ca.parse_causes("```cause\nid: X\nfiles: a\npaths: b\n```\n", "c.md")[0].samples == ()


def test_the_lint_also_lists_a_delta_band_wider_than_an_exact_change(tmp_path, capsys):
    block = "```cause\nid: {id}\nfiles: economics-payload.json\npaths: monetization.n\n{band}```\n"
    (tmp_path / "causes-d.md").write_text(block.format(id="D-EXACT", band="delta: -1..-1\n") + block.format(id="D-WIDE", band="delta: -5..5\n") + block.format(id="D-BOTH", band="ratio: 1.0..1.5\ndelta: -9..9\n"))
    assert ca.main(["causes", str(tmp_path / "causes-*.md"), "--lint"]) == 0
    lint = [line for line in capsys.readouterr().out.splitlines() if line.startswith("LINT")]
    assert [line.split("\t")[1] for line in lint] == ["D-WIDE", "D-BOTH"]                  # the exact delta is not flagged
    assert "delta -5.0..5.0 is 10 wide" in lint[0] and "ratio 1.0..1.5" in lint[1] and "delta -9.0..9.0 is 18 wide" in lint[1]


def test_the_report_and_the_tables_are_written_and_the_exit_code_gates(pair, tmp_path, capsys):
    a, b = pair
    for name in ("s1", "s2"):
        _sample(a, f"g/{name}", {"findings": FINDINGS, "reference_case": {"nmb": 100.0}})
        _sample(b, f"g/{name}", {"findings": [dict(FINDINGS[0], intervention_cost=224.0), FINDINGS[1]], "reference_case": {"nmb": 100.0 if name == "s1" else 90.0}})
    (tmp_path / "causes-economics.md").write_text(CATALOG)
    out = tmp_path / "report"
    code = ca.main(["compare", str(a), str(b), "--causes", str(tmp_path / "causes-*.md"), "--out", str(out)])
    assert code == 1                                                                                           # one difference has no cause
    text = (out / "report.md").read_text()
    assert "2 genomes compared" in text and "3 explained" not in text and "1 with no cause" in text
    assert "`reference_case.nmb`" in text and "A-DOLLARS-2026" in text and "Causes that explained nothing (stale, or the change did not happen): A-NEW-FINDINGS, A-STALE" in text
    rows = [line.split("\t") for line in (out / "differences.tsv").read_text().splitlines()[1:]]
    assert sorted((r[0], r[2], r[4]) for r in rows) == [("g/s1", "findings[F-1].intervention_cost", "A-DOLLARS-2026"), ("g/s2", "findings[F-1].intervention_cost", "A-DOLLARS-2026"),
                                                        ("g/s2", "reference_case.nmb", "UNEXPLAINED")]
    assert (out / "samples.txt").read_text().split() == ["g/s1", "g/s2"]
    (tmp_path / "causes-more.md").write_text("```cause\nid: B-NMB\ntitle: x\nfiles: economics-payload.json\npaths: reference_case.nmb\n```\n")
    assert ca.main(["compare", str(a), str(b), "--causes", str(tmp_path / "causes-*.md"), "--out", str(tmp_path / "r2")]) == 0     # everything explained: exit 0
    assert ca.main(["causes", str(tmp_path / "causes-*.md")]) == 0 and "B-NMB" in capsys.readouterr().out
    (tmp_path / "causes-broken.md").write_text("```cause\nid: C\n```\n")
    assert ca.main(["compare", str(a), str(b), "--causes", str(tmp_path / "causes-*.md"), "--out", str(tmp_path / "r3")]) == 2          # a catalog that does not parse stops the audit


def test_the_same_cause_id_in_two_catalogs_is_refused(tmp_path):
    (tmp_path / "causes-a.md").write_text("```cause\nid: X\nfiles: a\npaths: b\n```\n")
    (tmp_path / "causes-b.md").write_text("```cause\nid: X\nfiles: a\npaths: b\n```\n")
    with pytest.raises(ValueError, match="X is in causes-a.md and in causes-b.md"):
        ca.load_causes([str(tmp_path / "causes-*.md")])


def test_a_glob_writes_a_list_item_as_the_literal_marker_and_star_crosses_dots_and_brackets():
    """`fnmatch` reads `[*]` as a character class; the audit's globs do not."""
    glob = ca._glob
    assert glob("findings[*].intervention_cost").fullmatch("findings[*].intervention_cost")
    assert not glob("findings[*].intervention_cost").fullmatch("findings*.intervention_cost") and not glob("findings[*]").fullmatch("findings[*].x")
    assert glob("findings[*]*").fullmatch("findings[*].a.b[*].c") and glob("*cost*").fullmatch("reference_case.test_cost.x")
    assert glob("a.b").fullmatch("a.b") and not glob("a.b").fullmatch("axb")                      # a dot is a dot
    assert glob("*.json").fullmatch("economics-payload.json") and not glob("*.json").fullmatch("economics-payload.jsonl")


def test_the_paths_command_lists_the_field_patterns_a_cause_is_written_against(tmp_path, capsys):
    record = {"reference_case": {"nmb": 100.0, "label": "x", "flag": True, "none": None}, "findings": [{"finding_id": "F-1", "cost": 5, "tags": ["a", "b"]}, {"finding_id": "F-2", "cost": None, "tags": []}],
              "genes": {"MLH1": {"strategies": [{"cost_2019": 3.5}]}}, "empty": {}, "generated": "now"}
    found = ca.field_paths(record)
    assert found["reference_case.nmb"] == {"number": 1} and found["findings[*].cost"] == {"number": 1, "null": 1} and found["findings[*].tags[*]"] == {"text": 2}
    assert found["findings[*].tags"] == {"empty list": 1} and found["empty"] == {"empty object": 1} and found["genes.MLH1.strategies[*].cost_2019"] == {"number": 1}
    assert "generated" not in found and found["reference_case.flag"] == {"bool": 1}                                          # a volatile field is not a path to write a cause for
    path = tmp_path / "payload.json"
    path.write_text(json.dumps(record))
    assert ca.main(["paths", str(path), "--grep", "FINDINGS"]) == 0
    printed = capsys.readouterr().out
    assert "findings[*].cost" in printed and "null/number" in printed and "reference_case" not in printed
    (tmp_path / "bad.json").write_text("{not json")
    assert ca.main(["paths", str(tmp_path / "bad.json")]) == 2


def test_the_ids_file_and_the_status_of_a_cohort_run(tmp_path, capsys):
    ids = tmp_path / "ids.txt"
    ids.write_text("# a comment\nindividuals: hu1 hu2   # two\ncouple_parents: HG003\n")
    assert ca.parse_ids(ids.read_text()) == ["hu1", "hu2", "HG003"]
    root = tmp_path / "run"
    ok = {"status": "ok", "exit": 0, "hash": "hash_ok", "seconds": 813, "input_sha256": "d3" * 32}
    for group, sample, summary in (("individuals", "hu1", ok), ("individuals", "hu2", {**ok, "exit": 1, "status": "failed"}), ("couple_parents", "HG004", ok)):
        folder = root / group / sample
        folder.mkdir(parents=True)
        (folder / "summary.json").write_text(json.dumps(summary))
    (root / "individuals" / "hu9").mkdir()
    (root / "individuals" / "hu9" / "run.log").write_text("started")                                # a run that never wrote its summary
    rows, missing = ca.run_status(root, ca.parse_ids(ids.read_text()))
    assert rows == [("HG004", "ok", "813", "d3d3d3d3d3d3"), ("hu1", "ok", "813", "d3d3d3d3d3d3"), ("hu2", "failed", "813", "d3d3d3d3d3d3"), ("hu9", "unfinished", "", "")]
    assert missing == ["HG003"]
    assert ca.main(["status", str(root), "--ids", str(ids)]) == 1                                  # failed, unfinished and missing samples: not clean
    out = capsys.readouterr().out
    assert "2 ok, 1 failed, 1 unfinished, 1 missing: HG003" in out
    clean = tmp_path / "clean"
    (clean / "g" / "s1").mkdir(parents=True)
    (clean / "g" / "s1" / "summary.json").write_text(json.dumps(ok))
    assert ca.main(["status", str(clean)]) == 0
