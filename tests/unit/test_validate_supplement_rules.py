# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Supplement-rule firing rates (`tools/benchmark/validate_supplement_rules.py`, D9): the engine's own rules, counted
only where every locus was read, founders only, and never called an accuracy. Synthetic genotypes only."""
from __future__ import annotations

import pysam
import pytest

from core.rsid_coordinates import lookup
from tools.benchmark import validate_supplement_rules as V


def test_each_rule_reads_the_loci_in_its_own_source():
    from wellness.supplements import _KEY_RULE_SNPS
    found = V.rules()
    assert found["comt"][1] == ("rs4680",)
    assert found["b12"][1] == ("rs1801198", "rs602662")
    assert found["vitamin_d"][2] == ("wellness", "phewas")
    every = {rs for _fn, loci, _c in found.values() for rs in loci}
    assert {rs for rs, *_rest in _KEY_RULE_SNPS} - {"rs1801133", "rs1801131"} <= every


def test_a_locus_named_only_in_a_comment_or_docstring_is_not_required():
    def _rule_example(snps_df):
        """Mentions rs111 in the docstring."""
        # and rs222 in a comment
        return snps_df.get("rs333"), f"rs444 {snps_df}"
    assert V._rsid_literals(_rule_example) == ("rs333",)


def test_a_rule_with_an_unread_locus_is_not_assessable():
    fn, loci, context = V.rules()["b12"]
    assert V.fires(fn, loci, context, {"rs1801198": "CG"}) is None


def test_comt_fires_for_both_homozygotes_and_not_for_a_heterozygote():
    fn, loci, context = V.rules()["comt"]
    assert V.fires(fn, loci, context, {"rs4680": "AA"}) is True
    assert V.fires(fn, loci, context, {"rs4680": "GG"}) is True
    assert V.fires(fn, loci, context, {"rs4680": "AG"}) is False


def test_rates_count_founders_only_by_superpopulation(tmp_path):
    ped = tmp_path / "ped.txt"
    ped.write_text("FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
                   "F1 E1 0 0 1 GBR EUR\nF1 E2 0 0 2 GBR EUR\nF2 A1 0 0 1 YRI AFR\nF2 A2 0 0 2 YRI AFR\n"
                   "F1 KID E1 E2 1 GBR EUR\n")
    superpop = V.founders(ped)
    assert set(superpop) == {"E1", "E2", "A1", "A2"}
    genotypes = {"E1": {"rs4680": "AA"}, "E2": {"rs4680": "AG"}, "A1": {"rs4680": "GG"}, "A2": {"rs4680": "GG"},
                 "KID": {"rs4680": "AA"}}
    r = V.rates(genotypes, superpop)
    comt = r["comt"]["by_superpopulation"]
    assert (comt["EUR"]["fired"], comt["EUR"]["assessable"]) == (1, 2)
    assert (comt["AFR"]["fired"], comt["AFR"]["assessable"]) == (2, 2)
    assert (comt["ALL"]["fired"], comt["ALL"]["assessable"], comt["ALL"]["founders"]) == (3, 4, 4)
    assert r["b12"]["by_superpopulation"]["ALL"]["assessable"] == 0, "b12's FUT2 locus was not read"
    assert r["mthfr"]["note"] == "by design: the rule never suggests a product"
    md = V.render_markdown({"sources": ["synthetic"], "rules": r})
    assert "not an accuracy" in md and "| comt | rs4680 |" in md


def _vcf(path, sample: str, records: list[tuple[str, int, str, str, tuple]]) -> None:
    header = pysam.VariantHeader()
    for chrom in sorted({r[0] for r in records} | {"chr22"}):
        header.contigs.add(chrom, length=250_000_000)
    header.add_meta("FORMAT", items=[("ID", "GT"), ("Number", 1), ("Type", "String"), ("Description", "Genotype")])
    header.add_sample(sample)
    plain = path.with_suffix("")
    with pysam.VariantFile(str(plain), "w", header=header) as out:
        for chrom, pos, ref, alt, gt in records:
            rec = out.new_record(contig=chrom, start=pos - 1, stop=pos, alleles=(ref, alt))
            rec.samples[sample]["GT"] = gt
            out.write(rec)
    pysam.tabix_index(str(plain), preset="vcf", force=True)


def test_read_loci_from_a_vcf_and_reference_only_when_asked(tmp_path):
    c = lookup("rs4680")
    other = lookup("rs1801198")
    assert c is not None and other is not None
    path = tmp_path / "S1.vcf.gz"
    _vcf(path, "S1", [(f"chr{c.chrom}".replace("chrchr", "chr"), c.pos, c.ref.upper(), "A", (0, 1))])
    plain = V.read_loci(path, ("rs4680", "rs1801198"), ["S1"])
    assert plain["S1"] == {"rs4680": "".join(sorted(c.ref.upper() + "A"))}
    as_ref = V.read_loci(path, ("rs4680", "rs1801198"), ["S1"], absent_is_reference=True)
    assert as_ref["S1"]["rs1801198"] == other.ref.upper() * 2


def test_the_command_writes_both_reports_and_says_it_is_not_an_accuracy(tmp_path):
    c = lookup("rs4680")
    vcfs = tmp_path / "vcfs"
    vcfs.mkdir()
    _vcf(vcfs / "E1.vcf.gz", "E1", [(f"chr{c.chrom}".replace("chrchr", "chr"), c.pos, c.ref.upper(), "A", (1, 1))])
    ped = tmp_path / "ped.txt"
    ped.write_text("FamilyID SampleID FatherID MotherID Sex Population Superpopulation\nF1 E1 0 0 1 GBR EUR\n")
    out = tmp_path / "out"
    assert V.main(["--pedigree", str(ped), "--vcf", str(vcfs / "E1.vcf.gz"), "--out", str(out)]) == 0
    md = (out / V.OUTPUT_NAMES[1]).read_text()
    assert "not an accuracy" in md and "1 / 1" in md
    with pytest.raises(SystemExit):
        V.main(["--pedigree", str(ped), "--out", str(out)])


def test_genotype_of_reads_a_call_and_refuses_what_it_cannot():
    assert V.genotype_of("A", "G", "0|1") == "AG"
    assert V.genotype_of("A", "G", "1|1") == "GG"
    assert V.genotype_of("A", "G", "1/0") == "AG"
    assert V.genotype_of("A", "G", "0|1:99:12") == "AG", "fields after the call are ignored"
    assert V.genotype_of("A", "G,T", "2|1") == "GT"
    assert V.genotype_of("A", "G", ".|.") is None
    assert V.genotype_of("A", "G", "0|.") is None
    assert V.genotype_of("A", "G", "0|2") is None, "an allele number the record does not have"
    assert V.genotype_of("A", "AG", "0|1") is None, "an insertion is not a genotype at this locus"
    assert V.genotype_of("A", "*", "0|1") is None
    assert V.genotype_of("A", "G", "0") is None, "a haploid call has no pair"


def _record(pos: int, ref: str, alt: str, gts: list[str], chrom: str = "chr22", rsid: str = ".") -> str:
    return "\t".join([chrom, str(pos), rsid, ref, alt, ".", "PASS", ".", "GT", *gts]) + "\n"


def test_region_files_are_read_and_the_ones_that_cannot_be_are_reported(tmp_path):
    d = tmp_path / "regions"
    d.mkdir()
    (d / "rs4680_chr22_19963748.tsv").write_text(_record(19963748, "G", "A", ["0|0", "0|1", "1|1", ".|."]))
    # a position with two single-base records (a split multi-allelic site) is not read
    (d / "rs111_chr1_5.tsv").write_text(_record(5, "A", "C", ["0|1"] * 4) + _record(5, "A", "G", ["0|1"] * 4))
    # a record with a missing sample column is not read
    (d / "rs222_chr2_7.tsv").write_text(_record(7, "A", "C", ["0|1"] * 3))
    # a deletion beside the SNV does not count as a second single-base record
    (d / "rs333_chr3_9.tsv").write_text(_record(9, "A", "C", ["0|1"] * 4) + _record(9, "AT", "A", ["0|1"] * 4))
    (d / "notes.txt").write_text("not a region file")
    samples = ["S1", "S2", "S3", "S4"]
    got, skipped = V.read_region_files(d, samples)
    assert got["S1"] == {"rs4680": "GG", "rs333": "AC"}
    assert got["S2"] == {"rs4680": "AG", "rs333": "AC"}
    assert got["S3"] == {"rs4680": "AA", "rs333": "AC"}
    assert got["S4"] == {"rs333": "AC"}, "a missing call is left out, not read as reference"
    assert set(skipped) == {"rs111", "rs222"}
    assert "2 single-base records" in skipped["rs111"] and "3 genotype columns for 4 samples" in skipped["rs222"]


def test_merging_keeps_the_earlier_reading_and_counts_pairs_that_differ():
    have = {"S1": {"rs4680": "AG"}, "S2": {"rs4680": "GG"}}
    compared, differing = V.merge_regions(have, {"S1": {"rs4680": "AG", "rs1": "CC"}, "S2": {"rs4680": "AG"},
                                                 "S3": {"rs4680": "AA"}})
    assert (compared, differing) == (2, 1)
    assert have["S2"]["rs4680"] == "GG", "the earlier reading stays; the difference is only counted"
    assert have["S1"]["rs1"] == "CC" and have["S3"] == {"rs4680": "AA"}


def test_the_command_reads_region_files_and_reports_what_it_could_not(tmp_path):
    header = pysam.VariantHeader()
    header.contigs.add("chr22", length=60_000_000)
    header.add_meta("FORMAT", items=[("ID", "GT"), ("Number", 1), ("Type", "String"), ("Description", "Genotype")])
    for name in ("E1", "E2", "A1"):
        header.add_sample(name)
    names = tmp_path / "names.vcf"
    with pysam.VariantFile(str(names), "w", header=header):
        pass
    d = tmp_path / "regions"
    d.mkdir()
    # COMT: E1 homozygous, E2 heterozygous, A1 homozygous (fires, does not fire, fires)
    (d / "rs4680_chr22_19963748.tsv").write_text(_record(19963748, "G", "A", ["1|1", "0|1", "0|0"]))
    (d / "rs111_chr1_5.tsv").write_text(_record(5, "A", "C", ["0|1"] * 3) + _record(5, "A", "G", ["0|1"] * 3))
    ped = tmp_path / "ped.txt"
    ped.write_text("FamilyID SampleID FatherID MotherID Sex Population Superpopulation\n"
                   "F1 E1 0 0 1 GBR EUR\nF1 E2 0 0 2 GBR EUR\nF2 A1 0 0 1 YRI AFR\n")
    out = tmp_path / "out"
    assert V.main(["--pedigree", str(ped), "--regions", str(d), "--samples-from", str(names), "--out", str(out)]) == 0
    report = __import__("json").loads((out / V.OUTPUT_NAMES[0]).read_text())
    comt = report["rules"]["comt"]["by_superpopulation"]
    assert (comt["EUR"]["fired"], comt["EUR"]["assessable"]) == (1, 2)
    assert (comt["AFR"]["fired"], comt["AFR"]["assessable"]) == (1, 1)
    assert set(report["region_files_not_read"]) == {"rs111"}
    assert report["cross_check_between_sources"] is None
    md = (out / V.OUTPUT_NAMES[1]).read_text()
    assert "Region files not read: rs111" in md and "not an accuracy" in md
    with pytest.raises(SystemExit):
        V.main(["--pedigree", str(ped), "--regions", str(d), "--out", str(out)])


def test_rates_say_how_many_suggestions_rest_on_a_carried_variant_and_how_strong_they_are():
    """ACTN3: the creatine rule suggests a product for every genotype it reads. It tells people apart only by tier
    and by whether an R allele is carried, so a 100% firing rate alone would mislead."""
    superpop = {"E1": "EUR", "E2": "EUR", "E3": "EUR", "A1": "AFR"}
    genotypes = {"E1": {"rs1815739": "CC"}, "E2": {"rs1815739": "CT"}, "E3": {"rs1815739": "TT"},
                 "A1": {"rs1815739": "TT"}}
    r = V.rates(genotypes, superpop)["creatine"]["by_superpopulation"]
    assert (r["EUR"]["fired"], r["EUR"]["assessable"]) == (3, 3)
    assert r["EUR"]["on_a_carried_variant"] == 2 and r["EUR"]["strongest_tier"] == {"optional": 1, "recommended": 2}
    assert (r["AFR"]["fired"], r["AFR"]["on_a_carried_variant"]) == (1, 0)
    assert r["ALL"]["strongest_tier"] == {"optional": 2, "recommended": 2}
    md = V.render_markdown({"sources": ["synthetic"], "rules": V.rates(genotypes, superpop)})
    assert "What a suggestion rests on" in md and "| creatine | 4 | 2 (50%) | 0 (0%) | 2 (50%) | 2 (50%) |" in md


def test_the_strongest_tier_wins_when_a_rule_makes_several_suggestions():
    assert V.strongest_tier([{"tier": "optional"}, {"tier": "essential"}, {"tier": "recommended"}]) == "essential"
    assert V.strongest_tier([{"tier": "optional"}, {"tier": "recommended"}]) == "recommended"
    assert V.strongest_tier([{"tier": "informational"}]) == "informational"
    assert V.strongest_tier([]) == ""
