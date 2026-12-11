# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The synthetic matched sequencing fixture (`tests/fixtures/synthetic/matched_wgs/`) and the script that builds it
(`tools/demo/make_synthetic_matched_wgs.py`). SYNTHETIC - NOT A REAL PERSON.

What is pinned here, without rewriting the committed files (the script's `main` is never called):

- `build()` is deterministic, and the committed gVCF (decompressed) and manifest.json are what it builds today;
- `place()` writes a consumer-chip call the way the program reads it (`core.genotype_strand`): a het, a hom-alt, a
  strand-flipped call (complemented only at a site the register says the file wrote on the other strand), a one-copy call on
  chrY, a hom-ref and a no-call; and leaves a call uncovered (a "hole") when its letters are not a plus-strand allele of the
  site, when two different letters sit on one copy, when two different alternates sit on two, and at an indel site;
- `haploid()` and `contig()` name the one-copy stretches of an XY person (chrX and chrY outside their pseudoautosomal regions,
  chrM) and write the mitochondrion as chrM;
- the file's variant records are exactly the chip's non-reference calls at the sites the engine reads, as `place()` writes
  them, plus the one LDLR finding; every chip-typed site is a call, a reference block or a listed hole (the manifest names
  each hole and no record or block covers it), and every indel site the engine reads lies inside a reference block;
- the file is well formed: every contig it uses is declared (chrM, never chrMT), records are sorted and do not overlap, no
  END passes its contig's length, and chrY and chrM blocks are haploid;
- the LDLR finding manifest.json names is the one the rule picks, is in the file as 0/1 at a site the chip does not type,
  and the committed tabix index finds it;
- the header says SYNTHETIC - NOT A REAL PERSON, and every reference block has ALT <NON_REF> and an END at or after its
  start.
"""
from __future__ import annotations

import gzip
import json
import re
from pathlib import Path

import pytest

from tools.demo import make_synthetic_matched_wgs as M

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "tests" / "fixtures" / "synthetic" / "matched_wgs"
GVCF = FIXTURE / "SYN-TESTGENOME-WGS.snp-indel.genome.vcf.gz"
CHIP = ROOT / "data" / "test_genome.txt"
SYNTHETIC = "SYNTHETIC - NOT A REAL PERSON"
REFERENCE_GT = ("0/0", "0")


@pytest.fixture(scope="module")
def committed() -> str:
    with gzip.open(GVCF, "rt", encoding="utf-8") as fh:
        return fh.read()


@pytest.fixture(scope="module")
def records(committed) -> list[tuple[str, int, str, str, str, str]]:
    """(chrom, pos, ref, alt, info, GT) for each data line of the committed file."""
    rows = [line.split("\t") for line in committed.splitlines() if not line.startswith("#")]
    return [(f[0], int(f[1]), f[3], f[4], f[7], f[9].split(":")[0]) for f in rows]


def _manifest() -> dict:
    return json.loads((FIXTURE / "manifest.json").read_text(encoding="utf-8"))


def _chip() -> dict[str, str]:
    """rsID -> genotype, read from the synthetic chip file here rather than through the script."""
    rows = (line.split("\t") for line in CHIP.read_text(encoding="utf-8").splitlines() if line and not line.startswith("#"))
    return {r[0]: r[3].strip().upper() for r in rows if len(r) >= 4}


def _end(info: str) -> int:
    fields = dict(kv.split("=", 1) for kv in info.split(";") if "=" in kv)
    return int(fields.get("END") or 0)


def _covered_by_a_block(records, chrom: str, pos: int, length: int = 1) -> bool:
    return any(c == chrom and gt in REFERENCE_GT and p <= pos and pos + length - 1 <= _end(info)
               for c, p, _r, _a, info, gt in records)


def test_the_build_is_deterministic_and_the_committed_files_are_current(committed):
    text, manifest = M.build()
    again = M.build()
    assert again == (text, manifest)
    current = committed == text and _manifest() == manifest     # one comparison, so a failure prints no 4,000-line diff
    assert current, "the committed fixture is not what the script builds: python -m tools.demo.make_synthetic_matched_wgs"


@pytest.mark.parametrize("rsid, chip_gt, chrom, pos, ref, alts, expected", [
    ("rsA", "AG", "chr1", 100, "G", ("A",), ("call", "A", "0/1")),             # het
    ("rsA", "AA", "chr1", 100, "G", ("A",), ("call", "A", "1/1")),             # hom-alt
    ("rsA", "GG", "chr1", 100, "G", ("A",), ("reference", None, "")),          # hom-ref
    ("rsA", "--", "chr1", 100, "G", ("A",), ("no_call", None, "")),            # the chip did not call it
    ("rsA", "", "chr1", 100, "G", ("A",), ("no_call", None, "")),
    ("rs1006737", "TT", "chr12", 2236129, "G", ("A",), ("call", "A", "1/1")),   # registered, written on the other strand: AA
    ("rs1006737", "CT", "chr12", 2236129, "G", ("A",), ("call", "A", "0/1")),   # the other strand's het: GA
    ("rs1006737", "CC", "chr12", 2236129, "G", ("A",), ("reference", None, "")),  # the other strand's hom-ref: GG
    ("rs9786153", "T", "chrY", 20577481, "C", ("G", "T"), ("call", "T", "1")),  # one copy on chrY: a haploid call
    ("rs9786153", "TT", "chrY", 20577481, "C", ("G", "T"), ("call", "T", "1")),
    ("rs9786153", "C", "chrY", 20577481, "C", ("G", "T"), ("reference", None, "")),
])
def test_place_writes_a_chip_call_the_way_the_program_reads_it(rsid, chip_gt, chrom, pos, ref, alts, expected):
    assert M.place(rsid, chip_gt, chrom, pos, ref, alts) == expected


@pytest.mark.parametrize("rsid, chip_gt, chrom, pos, ref, alts, why", [
    ("rs10156191", "AA", "chr7", 150856517, "C", ("T",), "not a plus-strand allele"),    # not in the register: read as typed
    ("rsA", "GT", "chr1", 100, "C", ("G", "T"), "two different alternate alleles"),
    ("rs9786153", "TG", "chrY", 20577481, "C", ("G", "T"), "one copy"),
    ("rsA", "A", "chr1", 100, "G", ("A",), "two-letter"),
    ("rs113993960", "TT", "chr7", 117559591, "TCTT", ("T", "TCTTCTT"), "indel"),
])
def test_place_leaves_a_call_uncovered_when_it_cannot_be_written_on_the_plus_strand(rsid, chip_gt, chrom, pos, ref, alts, why):
    kind, alt, reason = M.place(rsid, chip_gt, chrom, pos, ref, alts)
    assert (kind, alt) == ("hole", None) and why in reason


def test_the_one_copy_stretches_of_an_xy_person_and_the_mitochondrion_name():
    assert [M.haploid(c, p) for c, p in (("chrX", 5_000_000), ("chrX", 1_000_000), ("chrX", 155_800_000),
                                          ("chrY", 5_000_000), ("chrY", 1_000_000), ("chrY", 57_000_000),
                                          ("chrM", 100), ("chr1", 100))] == [True, False, False, True, False, False, True, False]
    assert [M.contig(c) for c in ("7", "chr7", "X", "MT", "M", "chrM")] == ["chr7", "chr7", "chrX", "chrM", "chrM", "chrM"]


def test_the_variant_records_are_the_chips_non_reference_calls_and_the_ldlr_finding(records):
    chip, manifest = _chip(), _manifest()
    typed = {rsid: s for rsid, s in M.engine_sites().items() if rsid in chip}
    expected, holes = {}, []
    for rsid, (chrom, pos, ref, alts) in typed.items():
        kind, alt, gt = M.place(rsid, chip[rsid], chrom, pos, ref, alts)
        if kind == "call":
            expected[(chrom, pos)] = (ref, alt, gt)
        elif kind == "hole":
            holes.append((chrom, pos, ref))
    finding = manifest["sequencing_only_finding"]
    expected[("chr" + finding["chrom"], finding["pos"])] = (finding["ref"], finding["alt"], "0/1")
    calls = {(c, p): (ref, alt.removesuffix(",<NON_REF>"), gt) for c, p, ref, alt, _, gt in records if alt != "<NON_REF>"}
    assert calls == expected
    assert len(calls) == manifest["n_variant_records"] == manifest["non_reference_calls_from_the_chip"] + 1
    # every chip-typed site is a call, a reference block or a hole; a hole has no record and no block over it
    for rsid, (chrom, pos, ref, _alts) in typed.items():
        if (chrom, pos) in calls:
            continue
        assert _covered_by_a_block(records, chrom, pos, len(ref)) != ((chrom, pos, ref) in holes), rsid
    listed = {(u["chrom"], u["pos"]) for u in manifest["chip_calls_left_uncovered"]}
    assert listed == {(c, p) for c, p, _ in holes}
    for chrom, pos in listed:
        assert not any(c == chrom and p <= pos <= max(p, _end(info)) for c, p, _r, _a, info, _gt in records)


def test_every_indel_site_the_engine_reads_lies_inside_a_reference_block(records):
    sites = M.engine_sites()
    indels = {rsid: s for rsid, s in sites.items() if not M.is_snv(s[2], s[3])}
    assert indels and len(indels) == _manifest()["engine_indel_sites"]
    missing = [rsid for rsid, (chrom, pos, ref, _) in indels.items() if not _covered_by_a_block(records, chrom, pos, max(1, len(ref)))]
    assert not missing, f"indel sites with no coverage: {missing}"


def test_the_file_is_well_formed_and_the_one_copy_stretches_are_haploid(committed, records):
    lengths = {m.group(1): int(m.group(2)) for line in committed.splitlines() if line.startswith("##contig")
               for m in [re.search(r"ID=([^,>]+),length=(\d+)", line)] if m}
    assert "chrM" in lengths and "chrMT" not in lengths
    previous: dict[str, int] = {}
    for chrom, pos, ref, _alt, info, gt in records:
        assert chrom in lengths, f"{chrom} is used but not declared"
        end = _end(info) or pos + len(ref) - 1
        assert end <= lengths[chrom], (chrom, pos, end, lengths[chrom])
        assert pos > previous.get(chrom, 0), f"{chrom}:{pos} overlaps or is out of order"
        previous[chrom] = end
        if M.haploid(chrom, pos):
            assert "/" not in gt, (chrom, pos, gt)
    assert {c for c, *_ in records if c in ("chrY", "chrM")} == {"chrY", "chrM"}


def test_the_ldlr_finding_is_the_one_the_rule_picks_a_heterozygous_call_the_chip_does_not_type(records):
    f = _manifest()["sequencing_only_finding"]
    assert M.ldlr_finding() == {k: f[k] for k in ("chrom", "pos", "ref", "alt", "vcv", "title", "stars", "sig")}
    site = ("chr" + f["chrom"], f["pos"])
    assert "LDLR" in f["title"] and f["sig"] == "Pathogenic" and f["stars"] >= 2 and f["gt"] == "0/1"
    assert [(r[2], r[3], r[5]) for r in records if r[:2] == site] == [(f["ref"], f"{f['alt']},<NON_REF>", "0/1")]
    chip = _chip()
    assert all((c, pos) != site for rsid, (c, pos, _, _) in M.engine_sites().items() if rsid in chip)


def test_the_committed_index_finds_the_ldlr_finding():
    pysam = pytest.importorskip("pysam")
    f = _manifest()["sequencing_only_finding"]
    tbx = pysam.TabixFile(str(GVCF))
    try:
        found = [line.split("\t") for line in tbx.fetch("chr" + f["chrom"], f["pos"] - 1, f["pos"])]
    finally:
        tbx.close()
    assert [(x[0], int(x[1]), x[3], x[9].split(":")[0]) for x in found] == [("chr" + f["chrom"], f["pos"], f["ref"], "0/1")]


def test_the_header_says_synthetic_and_every_block_has_non_ref_and_an_end(committed, records):
    header = [line for line in committed.splitlines() if line.startswith("##")]
    assert any(line.startswith("##source=") and SYNTHETIC in line for line in header)
    assert any(line.startswith("##comment=") and SYNTHETIC in line for line in header)
    assert _manifest()["source"] == SYNTHETIC
    blocks = [r for r in records if r[5] in REFERENCE_GT]
    assert blocks and len(blocks) == _manifest()["n_reference_blocks"]
    for chrom, pos, _ref, alt, info, gt in records:
        if gt in REFERENCE_GT or alt == "<NON_REF>":
            assert alt == "<NON_REF>" and _end(info) >= pos, (chrom, pos, alt, info)
        else:
            assert alt.endswith(",<NON_REF>"), (chrom, pos, alt)
