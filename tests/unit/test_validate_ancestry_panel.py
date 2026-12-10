# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancestry fallback panel's measure (`tools/benchmark/validate_ancestry_panel.py`, D17): the shipped frequencies against founders'
own, and what the engine's own fallback would prefer for each founder. Synthetic genotypes only; no public file is read here."""
from __future__ import annotations

import copy
import json

import pysam
import pytest

from ancestry import pca
from core.rsid_coordinates import lookup
from tools.benchmark import validate_ancestry_panel as A


def _typical(sp: str) -> dict[str, str]:
    """Genotypes at every marker that a person of group `sp` would most often have, by the code's own frequencies."""
    out = {}
    for rsid, info in pca.AIMS_PRIORS.items():
        f = info[sp]
        dose = 2 if f >= 0.75 else 0 if f <= 0.25 else 1
        eff, oth = info["effect_allele"], info["other_allele"]
        out[rsid] = "".join(sorted(eff * dose + oth * (2 - dose)))
    return out


def test_the_interval_has_the_known_values():
    assert A.wilson(0, 40) == (0.0, 0.0876)
    assert A.wilson(5, 10) == (0.2366, 0.7634)
    assert A.wilson(0, 0) == (0.0, 1.0)


def test_frequencies_count_alleles_by_group_and_flag_a_shipped_value_outside_the_interval():
    table = {"rsX": {"effect_allele": "A", "other_allele": "G", "gene": "X", "EUR": 0.5, "AFR": 0.9, "EAS": 0.0, "SAS": 0.0, "AMR": 0.0}}
    superpop = {"e1": "EUR", "e2": "EUR", "e3": "EUR", "e4": "EUR", "a1": "AFR", "a2": "AFR", "a3": "AFR", "a4": "AFR", "x": "EAS"}
    genotypes = {"e1": {"rsX": "AA"}, "e2": {"rsX": "AG"}, "e3": {"rsX": "GG"}, "e4": {"rsX": "AG"},
                 "a1": {"rsX": "GG"}, "a2": {"rsX": "GG"}, "a3": {"rsX": "AT"}, "a4": {}, "x": {"rsX": "GG"}}
    out = A.measured_frequencies(genotypes, superpop, table)["rsX"]
    m = out["by_superpopulation"]
    assert (m["EUR"]["effect_alleles"], m["EUR"]["alleles"], m["EUR"]["measured"]) == (4, 8, 0.5)
    assert m["EUR"]["outside_interval"] is False
    # a genotype that is not the table's two alleles on either strand (a third allele) adds nothing and is counted; so does no genotype at all
    assert (m["AFR"]["effect_alleles"], m["AFR"]["alleles"]) == (0, 4) and out["excluded"] == 1
    assert m["AFR"]["outside_interval"] is True and m["AFR"]["difference"] == pytest.approx(0.9, abs=1e-3)
    assert (m["ALL"]["effect_alleles"], m["ALL"]["alleles"]) == (4, 14)
    assert "shipped" not in m["ALL"]


def test_the_strand_is_read_as_the_engines_dosage_read_does_it():
    # a table written on the other strand (ADH1B's coding-strand A/G is C/T on the forward strand): the forward-strand genotype is counted
    assert A.effect_dose("TT", "A", "G") == 2 and A.effect_dose("CT", "A", "G") == 1 and A.effect_dose("CC", "A", "G") == 0
    assert A.effect_dose("AG", "A", "G") == 1 and A.effect_dose("GG", "A", "G") == 0
    assert A.effect_dose("AT", "A", "G") is None and A.effect_dose("", "A", "G") is None and A.effect_dose("A", "A", "G") is None
    # a palindromic marker cannot be oriented and is counted as given
    assert A.effect_dose("GG", "G", "C") == 2 and A.effect_dose("CG", "G", "C") == 1
    # and it agrees with the engine on every shipped marker for the genotypes of its own two alleles
    for rsid, info in pca.AIMS_PRIORS.items():
        e, o = info["effect_allele"], info["other_allele"]
        for gt, want in ((e + e, 2), (e + o, 1), (o + e, 1), (o + o, 0)):
            assert A.effect_dose(gt, e, o) == want == pca._dosage(gt, e, o), (rsid, gt)


def test_the_keys_the_tool_reads_are_in_the_engines_result_and_it_makes_no_ancestry_call():
    from tools.benchmark.validate_supplement_rules import genotype_table
    res = pca.estimate_ancestry_heuristic(genotype_table(_typical("EUR")))
    for key in ("available", "marker_best_affinity", "ambiguous", "evidence_margin_nats", "n_aims_independent", "primary_population"):
        assert key in res, f"the engine no longer returns {key}; the tool reads it"
    assert res["primary_population"] is None and res["ancestry_call_suppressed"] is True


def test_a_typical_person_of_three_groups_is_matched_to_their_group_and_no_call_is_made():
    superpop = {f"{sp}{i}": sp for sp in ("EUR", "AFR", "EAS") for i in range(3)}
    genotypes = {s: _typical(sp) for s, sp in superpop.items()}
    r = A.run_fallback(genotypes, superpop, pca.AIMS_PRIORS)
    assert (r["founders_run"], r["founders_scored"], r["any_call_made"]) == (9, 9, 0)
    assert r["overall"]["k"] == 9 and r["overall"]["n"] == 9
    assert r["by_true_superpopulation"]["EAS"] == A._share(3, 3)
    assert r["by_true_superpopulation"]["SAS"]["n"] == 0 and r["by_true_superpopulation"]["SAS"]["rate"] is None
    assert r["confusion"]["EUR"] == {"EUR": 3}
    assert sum(v["n"] for v in r["by_ambiguous_flag"].values()) == 9


def test_a_person_with_no_genotype_at_any_marker_is_not_scored():
    r = A.run_fallback({"s": {"rs999": "AA"}}, {"s": "EUR", "t": "AFR"}, pca.AIMS_PRIORS)
    assert (r["founders_run"], r["founders_scored"]) == (0, 0)


def test_measured_frequencies_replace_the_shipped_ones_only_where_one_was_read_and_the_table_is_left_alone():
    table = copy.deepcopy(pca.AIMS_PRIORS)
    superpop = {"e1": "EUR", "e2": "EUR"}
    genotypes = {"e1": {r: _typical("EUR")[r] for r in table}, "e2": {r: _typical("EUR")[r] for r in table}}
    freq = A.measured_frequencies(genotypes, superpop, table)
    new = A.with_measured_frequencies(table, freq)
    some = next(iter(table))
    assert new[some]["EUR"] == freq[some]["by_superpopulation"]["EUR"]["measured"]
    assert new[some]["AFR"] == table[some]["AFR"], "no AFR founder was read, so the shipped value stays"
    assert table == pca.AIMS_PRIORS, "the shipped table is not edited"
    A.build_report(genotypes, superpop, sources=["synthetic"], not_read={})
    assert table == pca.AIMS_PRIORS, "the measured-frequency run restores the engine's table"


def _record(pos: int, ref: str, alt: str, gts: list[str], chrom: str) -> str:
    return "\t".join([chrom, str(pos), ".", ref, alt, ".", "PASS", ".", "GT", *gts]) + "\n"


def _dataset(tmp_path):
    names = [*(f"E{i}" for i in range(4)), *(f"A{i}" for i in range(4)), *(f"S{i}" for i in range(4)), "KID"]
    header = pysam.VariantHeader()
    header.contigs.add("chr1", length=250_000_000)
    header.add_meta("FORMAT", items=[("ID", "GT"), ("Number", 1), ("Type", "String"), ("Description", "Genotype")])
    for n in names:
        header.add_sample(n)
    names_vcf = tmp_path / "names.vcf"
    with pysam.VariantFile(str(names_vcf), "w", header=header):
        pass
    ped = tmp_path / "ped.txt"
    ped.write_text("FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
                   + "".join(f"F{n} {n} 0 0 1 X {sp}\n" for n, sp in [(n, {"E": "EUR", "A": "AFR", "S": "EAS"}[n[0]]) for n in names if n != "KID"])
                   + "F0 KID E0 E1 1 X EUR\n")
    kind = {"E": "EUR", "A": "AFR", "S": "EAS", "K": "EUR"}
    regions = tmp_path / "regions"
    regions.mkdir()
    for rsid, info in pca.AIMS_PRIORS.items():
        c = lookup(rsid)
        gts = []
        for n in names:
            gt = _typical(kind[n[0]])[rsid]
            dose = gt.count(info["effect_allele"])
            gts.append(["0|0", "0|1", "1|1"][dose])
        (regions / f"{rsid}_chr{c.chrom}_{c.pos}.tsv").write_text(
            _record(c.pos, info["other_allele"], info["effect_allele"], gts, f"chr{c.chrom}"))
    return names_vcf, ped, regions


def test_the_command_reads_the_files_and_writes_both_reports_and_says_it_is_not_an_accuracy(tmp_path):
    names_vcf, ped, regions = _dataset(tmp_path)
    (regions / "rs111_chr1_5.tsv").write_text(_record(5, "A", "C", ["0|1"] * 13, "chr1") + _record(5, "A", "G", ["0|1"] * 13, "chr1"))
    out = tmp_path / "out"
    assert A.main(["--pedigree", str(ped), "--regions", str(regions), "--samples-from", str(names_vcf), "--out", str(out)]) == 0
    report = json.loads((out / A.OUTPUT_NAMES[0]).read_text())
    assert "not the accuracy" in report["what"] and report["founders_counted"] == 12
    assert report["founders_by_superpopulation"] == {"EUR": 4, "AFR": 4, "EAS": 4}, "the child is not counted"
    assert set(report["region_files_not_read"]) == {"rs111"}
    assert report["markers"] == len(pca.AIMS_PRIORS) and report["independent_markers"] == pca.N_INDEPENDENT_AIMS
    shipped, measured = report["with_shipped_frequencies"], report["with_measured_frequencies"]
    assert shipped["founders_scored"] == measured["founders_scored"] == 12
    assert shipped["any_call_made"] == 0 and measured["any_call_made"] == 0
    # these people are typical by the shipped numbers, so the shipped numbers match them; and every shipped value that the
    # founders' own counts contradict is listed
    assert shipped["overall"]["rate"] == 1.0
    listed = {(x["rsid"], x["superpopulation"]) for x in report["frequencies_outside_interval"]}
    assert listed == {(r, sp) for r, m in report["frequencies"].items() for sp, row in m["by_superpopulation"].items()
                      if sp != "ALL" and row.get("outside_interval")}
    md = (out / A.OUTPUT_NAMES[1]).read_text()
    assert "Region files not read: rs111" in md and "not the accuracy" in md
    assert "The shipped frequencies against the founders'" in md and "in-sample" in md
    assert md.count("| True group |") == 3 and "held out" in md
    held = report["held_out"]
    assert held["founders_scored"] == 12 and held["any_call_made"] == 0
    with pytest.raises(SystemExit):
        A.main(["--pedigree", str(ped), "--regions", str(regions), "--out", str(out)])


def test_the_held_out_check_scores_each_founder_once_with_frequencies_from_the_other_half_and_restores_the_table():
    from unittest import mock
    superpop = {f"{sp}{i}": sp for sp in ("EUR", "AFR", "EAS") for i in range(4)}
    genotypes = {s: _typical(sp) for s, sp in superpop.items()}
    before = copy.deepcopy(pca.AIMS_PRIORS)
    trained: list[set[str]] = []
    scored: list[set[str]] = []
    real_freq, real_rows = A.measured_frequencies, A.fallback_rows

    def spy_freq(g, sp, table):
        trained.append(set(sp))
        return real_freq(g, sp, table)

    def spy_rows(g, sp, table):
        scored.append(set(sp))
        return real_rows(g, sp, table)

    with mock.patch.object(A, "measured_frequencies", spy_freq), mock.patch.object(A, "fallback_rows", spy_rows):
        first = A.held_out(genotypes, superpop, pca.AIMS_PRIORS)
    assert len(trained) == len(scored) == 2
    for train, test in zip(trained, scored, strict=True):
        assert train.isdisjoint(test), "a founder is never scored with frequencies measured on that founder"
    assert scored[0] | scored[1] == set(superpop) and scored[0].isdisjoint(scored[1]), "each founder is scored once"
    assert first["founders_scored"] == 12 and first == A.held_out(genotypes, superpop, pca.AIMS_PRIORS), "and the split is deterministic"
    assert before == pca.AIMS_PRIORS, "the engine's table is restored"


def test_a_measured_frequency_is_never_written_below_the_floor():
    table = copy.deepcopy(pca.AIMS_PRIORS)
    superpop = {f"s{i}": "EUR" for i in range(6)}
    genotypes = {s: {r: info["other_allele"] * 2 for r, info in table.items()} for s in superpop}      # nobody carries any effect allele
    freq = A.measured_frequencies(genotypes, superpop, table)
    assert all(m["by_superpopulation"]["EUR"]["measured"] == 0.0 for m in freq.values())
    floored = A.with_measured_frequencies(table, freq, floor=A.FLOOR)
    assert all(info["EUR"] == A.FLOOR for info in floored.values())
    assert all(info["AFR"] == table[r]["AFR"] for r, info in floored.items()), "a group nobody was read for keeps the shipped value"


# ── the committed checks and the table in the code hold each other ──────────────────────────────────────────────────────────────────────

EVIDENCE = __import__("pathlib").Path(__file__).resolve().parents[2] / "docs" / "evidence"


def _committed(name: str) -> dict:
    return json.loads((EVIDENCE / name).read_text(encoding="utf-8"))


def test_the_shipped_frequencies_are_the_ones_the_committed_check_measured_and_none_lies_outside_its_interval():
    r = _committed("ANCESTRY-FALLBACK-CHECK.json")
    assert set(r["frequencies"]) == set(pca.AIMS_PRIORS) and r["founders_counted"] == 2590
    for rsid, m in r["frequencies"].items():
        for sp in A.SUPERPOPS:
            row = m["by_superpopulation"][sp]
            assert row["shipped"] == pca.AIMS_PRIORS[rsid][sp], f"{rsid} {sp}: the check was not made on the table in the code; run it again"
            assert abs(pca.AIMS_PRIORS[rsid][sp] - max(row["measured"], A.FLOOR)) <= 0.0006, (rsid, sp)
    assert r["frequencies_outside_interval"] == []


def test_the_committed_markdown_is_what_the_tool_renders_from_the_committed_numbers():
    for stem in ("ANCESTRY-FALLBACK-CHECK", "ANCESTRY-FALLBACK-CHECK-BEFORE-D17"):
        assert A.render_markdown(_committed(f"{stem}.json")) == (EVIDENCE / f"{stem}.md").read_text(encoding="utf-8"), stem


def test_the_numbers_the_engines_comment_cites_are_in_the_before_file_and_the_change_helped_out_of_sample():
    before, after = _committed("ANCESTRY-FALLBACK-CHECK-BEFORE-D17.json"), _committed("ANCESTRY-FALLBACK-CHECK.json")
    assert len(before["frequencies_outside_interval"]) == 33 and before["markers"] * len(A.SUPERPOPS) == 60
    cells = {(x["rsid"], x["superpopulation"]): (x["shipped"], x["measured"]) for x in before["frequencies_outside_interval"]}
    assert cells[("rs17822931", "SAS")][0] == 0.05 and round(cells[("rs17822931", "SAS")][1], 2) == 0.48
    assert cells[("rs16891982", "SAS")][0] == 0.30 and round(cells[("rs16891982", "SAS")][1], 2) == 0.06
    assert round(100 * before["with_shipped_frequencies"]["by_true_superpopulation"]["SAS"]["rate"]) == 56
    assert round(100 * before["held_out"]["by_true_superpopulation"]["SAS"]["rate"]) == 85
    # out of sample, measured frequencies beat the typed ones overall and for the group they hurt most, and no group got worse by more than sampling noise
    held, typed = before["held_out"], before["with_shipped_frequencies"]
    assert held["overall"]["rate"] > typed["overall"]["rate"] + 0.05
    assert all(held["by_true_superpopulation"][g]["rate"] >= typed["by_true_superpopulation"][g]["rate"] - 0.02 for g in A.SUPERPOPS)
    # and the engine still makes no ancestry call from this panel, whatever its frequencies
    assert before["with_shipped_frequencies"]["any_call_made"] == after["with_shipped_frequencies"]["any_call_made"] == 0
