# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancestry PCA panel experiment (`tools/research/ancestry_panel_experiment.py`, D20): the split, the choice of markers on the training half only, the
classifier against the program's own full path, and the command. A small synthetic VCF with known structure; nothing public is read."""
from __future__ import annotations

import gzip
import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from tools.research import ancestry_panel_experiment as X

pytestmark = pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools is not installed")

PER_GROUP = 24
N_INFORMATIVE = 150
N_FLAT = 60
N_TEST_ONLY = 6      # markers that tell the groups apart only among the people held out for testing


def _people() -> dict[str, str]:
    return {f"{g}{i:02d}": g for g in X.GROUPS for i in range(PER_GROUP)}


def _write_vcf(path: Path, people: dict[str, str], *, seed: int = 3) -> Path:
    """One chromosome, 'N_INFORMATIVE' markers whose allele frequency differs by group, 'N_FLAT' that do not, and 'N_TEST_ONLY' that differ by group only among
    the people the split will hold out for testing."""
    rng = np.random.default_rng(seed)
    names = sorted(people)
    _train, test = X.split_halves(people)
    test_set = set(test)
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=22,length=60000000>", '##INFO=<ID=AF,Number=A,Type=Float,Description="af">',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">', "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *names])]
    for i in range(N_INFORMATIVE + N_FLAT + N_TEST_ONLY):
        if i < N_INFORMATIVE:
            freqs = dict(zip(X.GROUPS, rng.permutation([0.08, 0.3, 0.55, 0.75, 0.92]), strict=True))
        elif i < N_INFORMATIVE + N_FLAT:
            freqs = dict.fromkeys(X.GROUPS, 0.4)
        else:
            freqs = dict(zip(X.GROUPS, [0.05, 0.3, 0.5, 0.7, 0.95], strict=True))
        gts, alt = [], 0
        for s in names:
            f = freqs[people[s]] if (i < N_INFORMATIVE + N_FLAT or s in test_set) else 0.4
            a, b = (1 if rng.random() < f else 0), (1 if rng.random() < f else 0)
            alt += a + b
            gts.append(f"{a}|{b}")
        af = alt / (2 * len(names))
        lines.append("\t".join(["22", str(100_000 + i * 400_000), f"rs{i + 1000}", "A", "G", ".", "PASS", f"AF={af:.4f}", "GT", *gts]))
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def _pedigree(path: Path, people: dict[str, str]) -> Path:
    path.write_text("FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n" + "".join(f"F{s} {s} 0 0 1 X {g}\n" for s, g in people.items()))
    return path


def test_the_split_is_deterministic_balanced_within_each_group_and_disjoint():
    people = _people()
    train, test = X.split_halves(people)
    assert (train, test) == X.split_halves(people) and set(train).isdisjoint(test) and len(train) == len(test) == len(people) // 2
    for g in X.GROUPS:
        assert sum(1 for s in train if people[s] == g) == sum(1 for s in test if people[s] == g) == PER_GROUP // 2


def test_the_pedigree_is_read_for_the_five_groups_and_the_people_in_the_file_only(tmp_path):
    people = _people()
    ped = tmp_path / "ped.txt"
    ped.write_text("FamilyID SampleID FatherID MotherID Sex Population Superpopulation\nA S1 0 0 1 X EUR\nA S2 0 0 1 X UNK\nA S3 0 0 1 X AFR\n")
    assert X.read_groups(ped, ["S1", "S2", "S4"]) == {"S1": "EUR"} and X.read_groups(_pedigree(tmp_path / "p2.txt", people), list(people)) == people


def test_fst_is_zero_for_equal_frequencies_one_for_a_fixed_difference_and_zero_for_a_monomorphic_marker():
    assert X.fst([0.4] * 5) == 0.0 and X.fst([0, 0, 0, 0, 1]) == pytest.approx(1.0) and X.fst([0.0] * 5) == 0.0 and X.fst([1.0] * 5) == 0.0


def test_markers_are_taken_from_the_top_of_the_list_skipping_those_too_near_one_already_taken():
    rows = [{"chrom": "1", "pos": 1000, "fst": 0.9, "rsid": "a"}, {"chrom": "1", "pos": 1500, "fst": 0.8, "rsid": "b"},
            {"chrom": "1", "pos": 9000, "fst": 0.7, "rsid": "c"}, {"chrom": "2", "pos": 1200, "fst": 0.6, "rsid": "d"}, {"chrom": "2", "pos": 5000, "fst": 0.5, "rsid": "e"}]
    assert [r["rsid"] for r in X.choose(rows, 10, 2000)] == ["a", "c", "d", "e"], "b is within 2,000 bases of a, on the same chromosome; d is on another"
    assert [r["rsid"] for r in X.choose(rows, 2, 2000)] == ["a", "c"]
    assert X.choose(rows, 3, 2000) == X.choose(rows, 3, 2000)


def test_markers_are_chosen_on_the_training_half_only_and_the_synthetic_structure_is_recovered(tmp_path):
    people = _people()
    vcf, ped = _write_vcf(tmp_path / "chr22.vcf.gz", people), _pedigree(tmp_path / "ped.txt", people)
    result = X.run([vcf], ped, tmp_path / "out", sizes=[100], spacing=1_000, engine_people=10, min_group_people=5)
    chosen = {p["rsid"] for p in result["panel"]}
    ids = lambda lo, hi: {f"rs{i + 1000}" for i in range(lo, hi)}          # noqa: E731
    assert chosen <= ids(0, N_INFORMATIVE), "no flat marker and no marker informative only among the test people was chosen"
    assert not chosen & ids(N_INFORMATIVE + N_FLAT, N_INFORMATIVE + N_FLAT + N_TEST_ONLY)
    assert result["people"] == {"train": 60, "test": 60, "by_group_test": dict.fromkeys(X.GROUPS, 12)}
    r = result["results"]["100"]
    assert r["people"] == 60 and r["overall"]["rate"] >= 0.95, "five well-separated synthetic groups are told apart"
    assert result["sizes"] == [100] and result["candidates_considered"] > 0


def test_the_arithmetic_here_agrees_with_the_programs_own_full_path_on_every_person_checked(tmp_path):
    pytest.importorskip("sklearn")
    people = _people()
    vcf, ped = _write_vcf(tmp_path / "chr22.vcf.gz", people), _pedigree(tmp_path / "ped.txt", people)
    result = X.run([vcf], ped, tmp_path / "out", sizes=[100], spacing=1_000, engine_people=12, min_group_people=5)
    e = result["engine_check"]
    assert e["people_checked"] == 12 and e["same_call_as_this_tool"] == 12, e
    assert 0 <= e["flagged_ambiguous_by_the_program"] <= 12
    labels = e["confidence_labels"]
    assert sum(labels.values()) == 12 and labels["high"] == 0, "100 markers are below the 400 a high label needs, whatever the margin"
    assert labels["low"] == e["flagged_ambiguous_by_the_program"], "the program's label is low exactly when its own result flags the call ambiguous"
    assert e["labeled_high_confidence"] == 0


def test_the_report_names_the_split_the_panel_sizes_and_the_ambiguous_columns_and_the_command_writes_both_files(tmp_path, capsys):
    people = _people()
    vcf, ped = _write_vcf(tmp_path / "chr22.vcf.gz", people), _pedigree(tmp_path / "ped.txt", people)
    out = tmp_path / "out"
    assert X.main(["--vcf", str(vcf), "--pedigree", str(ped), "--out", str(out), "--sizes", "100", "--spacing", "1000", "--engine-people", "5", "--min-group-people", "5"]) == 0
    data = json.loads((out / X.OUTPUT_NAMES[0]).read_text())
    md = (out / X.OUTPUT_NAMES[1]).read_text()
    assert X.render_markdown(data) == md
    assert "Markers were chosen on the training half only" in md and "| 100 |" in md and "Ambiguous" in md and "`ancestry.pca._try_full_pca`" in md
    assert "whatever the margin" in md


def test_each_genotype_column_is_assigned_to_its_own_sample_whatever_order_the_list_is_given_in(tmp_path):
    """bcftools writes the columns in the order of the list given with -S, not the file's header order; a first version assumed the header and scored 52%."""
    people = _people()
    vcf = _write_vcf(tmp_path / "chr22.vcf.gz", people)
    truth: dict[tuple[str, int], str] = {}
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                header = line.rstrip("\n").split("\t")[9:]
            elif not line.startswith("#"):
                cols = line.rstrip("\n").split("\t")
                truth.update({(s, int(cols[1])): gt for s, gt in zip(header, cols[9:], strict=True)})
    chosen = [{"chrom": "22", "pos": 100_000 + i * 400_000} for i in (0, 7, 40)]
    scrambled = sorted(people, key=lambda s: (hash(s) % 7, s))[::-1]       # an order that is neither the header's nor the sorted one
    work = tmp_path / "w"
    work.mkdir()
    M = X.genotypes([vcf], chosen, scrambled, work)
    for si, s in enumerate(scrambled):
        for j, r in enumerate(chosen):
            assert M[si, j] == truth[(s, r["pos"])].count("1"), (s, r)


def test_a_marker_with_no_rsid_is_kept_and_named_by_its_position():
    assert X.marker_label("22", 16050075, "A", "G", ".") == "22:16050075:A:G"
    assert X.marker_label("22", 16050075, "A", "G", "rs123;rs456") == "rs123"
    assert X.marker_label("1", 5, "C", "T", "rs9") == "rs9"


def test_a_file_without_rsids_still_gives_candidates_and_a_file_with_nothing_to_choose_says_so(tmp_path):
    people = {f"{g}{i:02d}": g for g in X.GROUPS for i in range(PER_GROUP)}
    with_ids = _write_vcf(tmp_path / "with_ids.vcf.gz", people)
    with gzip.open(with_ids, "rt", encoding="utf-8") as fh:                     # the same file with the ID column blanked, as the EBI phase 3 files are
        text = "".join(line if line.startswith("#") else "\t".join([*line.split("\t")[:2], ".", *line.split("\t")[3:]]) for line in fh)
    no_ids = tmp_path / "no_ids.vcf.gz"
    with gzip.open(no_ids, "wt", encoding="utf-8") as fh:
        fh.write(text)
    train, _test = X.split_halves(people)
    rows = X.candidates(no_ids, train, people, tmp_path, min_group_people=5)
    assert rows and all(r["rsid"] == f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" for r in rows), "named by position, not dropped"
    rows_with_ids = X.candidates(with_ids, train, people, tmp_path, min_group_people=5)
    assert [(r["chrom"], r["pos"]) for r in rows] == [(r["chrom"], r["pos"]) for r in rows_with_ids] and all(r["rsid"].startswith("rs") for r in rows_with_ids)
    ped = _pedigree(tmp_path / "ped.txt", people)
    with pytest.raises(SystemExit, match="no marker could be chosen"):
        X.run([no_ids], ped, tmp_path / "o", sizes=[10], spacing=1, min_group_people=500)


# ── the committed measure (docs/evidence/ANCESTRY-PANEL-EXPERIMENT.json and .md) ──────────────────────────────────────

def _committed() -> dict:
    return json.loads((Path(__file__).resolve().parents[2] / "docs" / "evidence" / "ANCESTRY-PANEL-EXPERIMENT.json").read_text(encoding="utf-8"))


def test_the_committed_markdown_is_what_the_tool_renders_from_the_committed_numbers():
    md = (Path(__file__).resolve().parents[2] / "docs" / "evidence" / "ANCESTRY-PANEL-EXPERIMENT.md").read_text(encoding="utf-8")
    assert X.render_markdown(_committed()) == md


def test_the_committed_measure_holds_the_numbers_the_notes_cite():
    c = _committed()
    assert [f.split(".")[1] for f in c["files"]] == ["chr20", "chr21", "chr22"]
    assert (c["people"]["train"], c["people"]["test"], c["candidates_considered"], c["spacing_bases"], c["sizes"]) == (1254, 1250, 347_427, 100_000, [100, 200, 400, 800])
    overall = {n: c["results"][str(n)]["overall"]["k"] for n in c["sizes"]}
    assert overall == {100: 988, 200: 1119, 400: 1178, 800: 1210}
    flag = {n: (c["results"][str(n)]["by_ambiguous_flag"]["not ambiguous"], c["results"][str(n)]["by_ambiguous_flag"]["ambiguous"]) for n in c["sizes"]}
    assert {n: ((a["k"], a["n"]), (b["k"], b["n"])) for n, (a, b) in flag.items()} == {
        100: ((718, 778), (270, 472)), 200: ((951, 1021), (168, 229)), 400: ((1034, 1047), (144, 203)), 800: ((1104, 1118), (106, 132))}
    assert c["engine_check"] == {"people_checked": 40, "same_call_as_this_tool": 40, "labeled_high_confidence": 40, "flagged_ambiguous_by_the_program": 18}


def test_the_committed_panel_lists_markers_only_named_by_position_and_names_no_person():
    import re
    c = _committed()
    assert len(c["panel"]) == 800 and all(set(m) == {"rsid", "chrom", "pos", "ref", "alt", "fst"} for m in c["panel"])
    assert all(re.fullmatch(r"(20|21|22):\d+:[ACGT]:[ACGT]", m["rsid"]) for m in c["panel"]), "the phase 3 files carry no rsIDs, so every marker is named by its GRCh37 position"
    assert not re.search(r"\b(HG|NA)\d{5}\b", json.dumps(c)), "no sample name is in the committed file"


def test_the_committed_250_kilobase_run_is_the_same_measure_with_markers_further_apart_and_it_does_better_at_equal_counts():
    ev = Path(__file__).resolve().parents[2] / "docs" / "evidence"
    far = json.loads((ev / "ANCESTRY-PANEL-EXPERIMENT-250KB.json").read_text(encoding="utf-8"))
    assert X.render_markdown(far) == (ev / "ANCESTRY-PANEL-EXPERIMENT-250KB.md").read_text(encoding="utf-8")
    near = _committed()
    assert (far["spacing_bases"], far["sizes"], far["people"]) == (250_000, [100, 200, 390], near["people"])
    assert [far["results"][str(n)]["overall"]["k"] for n in far["sizes"]] == [1007, 1149, 1213]
    # markers that are not neighbors carry more independent information: 390 of them beat 400 packed at 100 kilobases (97.0% against 94.2%) and 200 beat 200 (91.9% against 89.5%)
    assert far["results"]["390"]["overall"]["k"] > near["results"]["400"]["overall"]["k"] and far["results"]["200"]["overall"]["k"] > near["results"]["200"]["overall"]["k"]
    assert far["engine_check"]["flagged_ambiguous_by_the_program"] == 17 and far["engine_check"]["labeled_high_confidence"] == 40
