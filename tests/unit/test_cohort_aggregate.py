# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The aggregate-only cohort report (`tools/research/cohort_aggregate.py`, D10): no genome is identified, no small group
is shown, no per-genome value is written, and money is only ever a guarded median.

Every cohort here is synthetic and built in a temporary folder, with distinctive identifiers so a leak is easy to see.
"""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import pytest

from tools.audit.partner_disclosure_scan import scan
from tools.research import cohort_aggregate as ca

RESEARCH = (1111.11, 2222.22, 3333.33, 4444.44, 5555.55, 6666.66)


def _write(path: Path, doc) -> None:
    path.write_text(json.dumps(doc), encoding="utf-8")


def _ids(i: int) -> dict:
    name = f"subj-qx7-{i:03d}"
    digest = hashlib.sha256(name.encode()).hexdigest()
    return {"folder": name, "label": f"Volunteer-q9z-{i:03d}", "input_sha256": digest, "hash": digest[-7:],
            "study_id": f"study-w4k-{i:03d}"}


def _genome(root: Path, i: int, *, source="PGP-HMS", provenance="public_benchmark", schema="partner-1.0",
            categories=("Clinical Variants", "Pharmacogenomics"), genes=("CYP2C19", "TPMT"), decisions=(),
            headline=(True, 0.0), research=0.0, depth2=True, skip=()) -> dict:
    ids = _ids(i)
    folder = (root / ("individuals" if i % 2 else "couple_parents") if depth2 else root) / ids["folder"]
    folder.mkdir(parents=True)
    if "summary.json" not in skip:
        _write(folder / "summary.json", {
            "source": source, "input_provenance": provenance, "sample": ids["folder"], "label": ids["label"],
            "input_sha256": ids["input_sha256"], "hash": ids["hash"], "commit": "302d0acbd14ca3c0049771a23fdf4b8c"})
    if "partner_export.json" not in skip:
        _write(folder / "partner_export.json", {
            "schema_version": schema,
            "analysis": {"status": "partial", "status_reason": "panel callability below 90%",
                         "study_id": ids["study_id"]},
            "callability": {"by_module": {
                "CYP2C19": {"snp_callable_fraction": round(0.80 + i / 1000, 4), "structurally_resolved": True},
                "CYP2D6": {"snp_callable_fraction": 0.5714, "structurally_resolved": False}}},
            "pathways": [{"decision": d, "economic_state": "conditional", "blocked_by": "No sourced trigger probability",
                          "conditional_payoff": p, "expected_present_value": None} for d, p in decisions],
            "price_basis": {"currency": "USD", "price_year": 2026}})
    if "economics-payload.json" not in skip:
        _write(folder / "economics-payload.json", {
            "findings": [{"category": c, "gene": g} for c, g in zip(categories, genes, strict=False)],
            "qualified_economics": {
                "results": [{"economic_state": "REFUSED", "qualification": "refused", "blocker": "identity_not_verified"}],
                "headline": {"headline_available": headline[0], "evidence_qualified_total": headline[1]}},
            "unpriced_findings": [{"state": "ZERO_DECISION_DELTA"}],
            "modeled_total": {"available": True, "research_value": research}})
    return ids


def _cohort(root: Path, n: int = 12, **per_genome) -> tuple[Path, list[dict]]:
    cohort = root / "cohort"
    ids = []
    for i in range(n):
        kwargs = {key: (fn(i) if callable(fn) else fn) for key, fn in per_genome.items()}
        ids.append(_genome(cohort, i, **kwargs))
    return cohort, ids


def _outputs(out: Path) -> dict[str, str]:
    return {name: (out / name).read_text() for name in ca.OUTPUT_NAMES}


def _keys(doc) -> set[str]:
    if isinstance(doc, dict):
        return set(doc) | {k for v in doc.values() for k in _keys(v)}
    if isinstance(doc, list):
        return {k for v in doc for k in _keys(v)}
    return set()


def test_the_report_names_no_genome_and_passes_the_disclosure_scan(tmp_path):
    cohort, ids = _cohort(tmp_path, research=lambda i: RESEARCH[i] if i < len(RESEARCH) else 0.0,
                          decisions=lambda i: [("CYP2C19 / clopidogrel", 1000.0 + 10 * i)] if i < 7 else [])
    out = tmp_path / "report"
    assert ca.main([str(cohort), "--out", str(out)]) == 0
    texts = _outputs(out)
    assert json.loads(texts["cohort_aggregate.json"])["cohort"]["genomes_found"] == 12
    for name, text in texts.items():
        for genome in ids:
            for value in genome.values():
                assert value not in text, f"{name} carries an input identifier"
        assert str(tmp_path) not in text and "/Users/" not in text
        assert scan(text) == [], f"{name}: {scan(text)}"


def test_a_small_group_of_carriers_or_of_non_carriers_is_not_shown():
    assert ca.shown(0, 50, 5) == 0 and ca.shown(50, 50, 5) == 50
    assert ca.shown(1, 50, 5) == "<5" and ca.shown(4, 50, 5) == "<5" and ca.shown(5, 50, 5) == 5
    assert ca.shown(46, 50, 5) == ">45" and ca.shown(49, 50, 5) == ">45" and ca.shown(45, 50, 5) == 45


def _consistent_values(cells: dict[str, int], out: dict, k: int) -> dict[str, set[int]]:
    """For each hidden cell, every value it could take given what is shown and the total."""
    total = sum(cells.values())

    def domain(name: str) -> range:
        v = out[name]
        if isinstance(v, int):
            return range(v, v + 1)
        if v == f"<{k}":
            return range(1, k)
        if v.startswith(">"):
            return range(int(v[1:]) + 1, total)
        return range(1, total + 1)

    names = list(cells)
    seen: dict[str, set[int]] = {n: set() for n in names}
    for combo in itertools.product(*(domain(n) for n in names)):
        if sum(combo) == total:
            for n, v in zip(names, combo, strict=True):
                seen[n].add(v)
    return seen


@pytest.mark.parametrize("cells", [
    {"A": 30, "B": 14, "C": 4, "D": 2},
    {"A": 40, "B": 6, "C": 4},
    {"A": 20, "B": 27, "C": 2, "D": 1},
    {"A": 47, "B": 3},
    {"A": 11, "B": 1},
    {"A": 9, "B": 9, "C": 2},
])
def test_a_partition_never_lets_the_total_give_a_hidden_cell_away(cells):
    k = 5
    out = ca.shown_partition(cells, k)
    hidden = [n for n, v in out.items() if isinstance(v, str)]
    assert all(n in hidden for n in cells if 0 < cells[n] < k)
    seen = _consistent_values(cells, out, k)
    for name in hidden:
        assert len(seen[name]) > 1, f"{name} can be recovered from the total: {out}"


def test_no_per_genome_value_minimum_or_maximum_is_written(tmp_path):
    cohort, _ = _cohort(tmp_path, research=lambda i: RESEARCH[i] if i < len(RESEARCH) else 0.0)
    out = tmp_path / "report"
    assert ca.main([str(cohort), "--out", str(out)]) == 0
    texts = _outputs(out)
    report = json.loads(texts["cohort_aggregate.json"])
    research = next(m for m in report["money"] if m["key"] == "research_value_median")
    assert research["value"] == round((3333.33 + 4444.44) / 2, 2)
    for text in texts.values():
        for value in RESEARCH:
            assert f"{value:.2f}" not in text and f"{value:,.2f}" not in text
    extremes = {k for k in _keys(report) - {"min_cell"} if {"min", "max", "minimum", "maximum"} & set(k.split("_"))}
    assert not extremes


def test_a_median_over_an_odd_count_is_released_only_at_the_minimum_cell(tmp_path):
    """Over an odd count the median IS one genome's value. It is released at n >= k without saying whose, and the
    report states that; below k it is withheld."""
    cohort, _ = _cohort(tmp_path, research=lambda i: RESEARCH[i] if i < 5 else 0.0)
    report, _ids = ca.build(cohort)
    research = next(m for m in report["money"] if m["key"] == "research_value_median")
    assert research["genomes"] == 5 and research["value"] == RESEARCH[2]
    assert any("odd number" in rule for rule in report["disclosure"]["rules"])
    small, _ = _cohort(tmp_path / "small", research=lambda i: RESEARCH[i] if i < 3 else 0.0)
    held = next(m for m in ca.build(small)[0]["money"] if m["key"] == "research_value_median")
    assert held["value"] is None and held["withheld"] == "fewer than 5 genomes carry one"


def test_a_zero_or_absent_value_never_enters_a_median_as_zero(tmp_path):
    cohort, _ = _cohort(tmp_path, headline=(True, 0.0), research=lambda i: 0.0 if i % 2 else None)
    report, _ids = ca.build(cohort)
    money = {m["key"]: m for m in report["money"]}
    for key in ("evidence_qualified_median", "research_value_median"):
        assert money[key]["value"] is None and money[key]["withheld"] == "no genome carries one"
    assert report["headline"]["genomes_with_a_headline"] == 12
    assert report["headline"]["genomes_with_a_nonzero_headline"] == 0


def test_the_median_is_taken_over_the_genomes_that_carry_a_value(tmp_path):
    cohort, _ = _cohort(tmp_path, research=lambda i: RESEARCH[i] if i < 6 else 0.0)
    report, _ids = ca.build(cohort)
    research = next(m for m in report["money"] if m["key"] == "research_value_median")
    assert research["genomes"] == 6 and research["value"] == round((3333.33 + 4444.44) / 2, 2)


def test_money_is_only_ever_a_median_through_the_contract(tmp_path):
    cohort, _ = _cohort(tmp_path, decisions=lambda i: [("CYP2C19 / clopidogrel", 1000.0 + 10 * i)])
    report, _ids = ca.build(cohort)
    rows = list(report["money"]) + [d[k] for d in report["decisions"] for k in ("payoff_if_triggered",
                                                                              "expected_value") if d[k]]
    assert all(r.get("basis") == "median_across_genomes" for r in rows if r["value"] is not None)
    assert not {k for k in _keys(report) if "sum" in k or "total" in k}
    payoff = report["decisions"][0]["payoff_if_triggered"]
    assert payoff["state"] == "modeled_conditional" and payoff["value"] == round(1000.0 + 10 * 5.5, 2)


def test_a_decision_carried_by_a_small_group_says_nothing_more_about_it(tmp_path):
    cohort, _ = _cohort(tmp_path, decisions=lambda i: [("NUDT15 / thiopurines", None)] if i < 2 else [])
    report, _ids = ca.build(cohort)
    (row,) = report["decisions"]
    assert row["genomes"] == "<5" and row["withheld"] == "the decision is carried by fewer than 5 genomes"
    assert row["states"] is None and row["payoff_if_triggered"] is None and row["most_often_blocked_by"] is None
    section = ca.render_markdown(report).split("## Pharmacogenomic decisions")[1].split("\n## ")[0]
    assert "NUDT15" in section and "no genome carries one" not in section


def test_a_genome_with_a_missing_file_is_counted_with_its_reason(tmp_path):
    cohort, _ = _cohort(tmp_path, skip=lambda i: ("economics-payload.json",) if i == 3 else ())
    report, _ids = ca.build(cohort)
    assert report["cohort"]["genomes_found"] == 12
    read = {r["label"]: r["genomes"] for r in report["cohort"]["read"]}
    assert read == {"readable": ">7", "not readable: no economics-payload.json": "<5"}


def test_a_batch_count_that_does_not_match_refuses_the_report(tmp_path):
    cohort, _ = _cohort(tmp_path)
    _write(cohort / "RUN_PROVENANCE.json", {"expected": 13})
    with pytest.raises(ValueError, match="may not drop a genome"):
        ca.build(cohort)


@pytest.mark.parametrize("override", [{"provenance": "personal_upload"}, {"source": "own_lab"},
                                      {"skip": ("summary.json",)}])
def test_a_genome_without_a_public_provenance_refuses_the_whole_report(tmp_path, override):
    cohort, _ = _cohort(tmp_path, **{k: (lambda i, k=k, v=v: v if i == 5 else _default(k))
                                     for k, v in override.items()})
    with pytest.raises(ca.NotAPublicCohort):
        ca.build(cohort)
    out = tmp_path / "report"
    assert ca.main([str(cohort), "--out", str(out)]) == 1
    assert not out.exists()


def _default(key: str):
    return {"provenance": "public_benchmark", "source": "PGP-HMS", "skip": ()}[key]


def test_an_unknown_partner_schema_is_counted_as_not_readable(tmp_path):
    cohort, _ = _cohort(tmp_path, schema=lambda i: "partner-2.0" if i == 0 else "partner-1.0")
    report, _ids = ca.build(cohort)
    labels = {r["label"] for r in report["cohort"]["read"]}
    assert "not readable: partner export schema 'partner-2.0' is not one this report reads" in labels


def test_every_name_of_version_one_of_the_partner_contract_is_readable(tmp_path):
    """C1 renamed version 1.0 to `genomelens_partner_v1.0` and made 1.1 the one a run writes; a cohort of runs made after it must read."""
    from econ.partner import partner_export as px
    names = ["partner-1.0", px.PREVIOUS_VERSION, px.SCHEMA_VERSION]
    cohort, _ = _cohort(tmp_path, schema=lambda i: names[i % 3])
    report, _ids = ca.build(cohort)
    assert not [r for r in report["cohort"]["read"] if str(r["label"]).startswith("not readable")], report["cohort"]["read"]


@pytest.mark.parametrize("leak", ["identifier", "/Users/someone/Desktop/cohort"])
def test_a_leak_stops_the_report_and_nothing_is_written(tmp_path, leak):
    cohort, ids = _cohort(tmp_path)
    report, identifiers = ca.build(cohort)
    report["what"] += " " + (ids[4]["label"] if leak == "identifier" else leak)
    out = tmp_path / "report"
    with pytest.raises(ca.ReportWouldDisclose):
        ca.write_report(report, out, identifiers)
    assert not out.exists()


def test_the_output_folder_may_not_be_inside_the_cohort(tmp_path):
    cohort, _ = _cohort(tmp_path)
    with pytest.raises(SystemExit):
        ca.main([str(cohort), "--out", str(cohort / "aggregate")])


def test_a_cohort_too_small_for_the_minimum_cell_is_refused(tmp_path):
    cohort, _ = _cohort(tmp_path, n=4)
    with pytest.raises(ValueError, match="minimum cell"):
        ca.build(cohort)
    with pytest.raises(ValueError, match="at least 2"):
        ca.build(cohort, min_cell=1)


def test_genomes_one_or_two_levels_down_are_all_found(tmp_path):
    cohort, _ = _cohort(tmp_path, depth2=lambda i: i % 3 != 0)
    assert len(ca.genome_folders(cohort)) == 12
    report, _ids = ca.build(cohort)
    assert report["cohort"]["genomes_found"] == 12
