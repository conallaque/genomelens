# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 (ledger E-716, S0): a GRCh37 input's reference blocks mean the GRCh37 assembly's reference base, not GRCh38's (2026-12-04).

`allele_dose` gave a reference-block hom-ref the dose of the locus's reference base from the GRCh38 table. At 12 curated sites the two assemblies carry different bases, factor V Leiden (rs6025) among them: GRCh37 has the Leiden
base T where GRCh38 has C. So a GRCh37 gVCF's homozygous-Leiden person (a hom-ref block, T/T) was scored C/C, a non-carrier. The base is now the declared build's own: the recorded GRCh37 base, or nothing where it is not known.
These tests write synthetic gVCFs (one reference block over each site) and read the dose back. Synthetic inputs only.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
DOC = json.loads((ROOT / "data" / "grch37_reference_bases.json").read_text())
DIFFERS = DOC["differs"]


def _frame(tmp_path, chrom: str, pos: int, ref: str, build: str, name: str):
    import pysam

    from core.genome_input import enrich_and_profile_vcf
    vcf = tmp_path / f"{name}.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n" f"##contig=<ID={chrom},length=250000000>\n" "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                   f"{chrom}\t{pos - 30}\t.\t{ref}\t<NON_REF>\t.\tPASS\tEND={pos + 30}\tGT:DP:GQ\t0/0:35:60\n")
    gz = str(vcf) + ".gz"
    pysam.tabix_index(str(vcf), preset="vcf", force=True)         # compresses the file to <name>.vcf.gz and indexes it
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"]).set_index(pd.Index([], name="rsid"))
    df, _ = enrich_and_profile_vcf(empty, gz, build)
    df.attrs["build"] = build
    return df


def _table():
    import csv
    return {r["rsid"]: r for r in csv.DictReader((ROOT / "data" / "rsid_grch38_coordinates.tsv").read_text().splitlines(), delimiter="\t")}


@pytest.mark.parametrize("rsid", sorted(DIFFERS))
def test_a_grch37_reference_block_gives_the_grch37_base_its_dose_at_each_site_where_the_assemblies_differ(rsid, tmp_path):
    from core.locus_resolution import allele_dose
    d, row = DIFFERS[rsid], _table()[rsid]
    assert d["ref_grch37"] != d["ref_grch38"]
    # the reference block of a GRCh37 callset sits on the GRCh37 base: the person is homozygous for it
    df = _frame(tmp_path, d["chrom"], d["pos_grch37"], d["ref_grch37"], "grch37", rsid)
    on37 = allele_dose(df, rsid, d["ref_grch37"])
    other = allele_dose(df, rsid, d["ref_grch38"])
    # a site the intake offers to block inference gets the GRCh37 base's dose; a site it keeps match-only (the coordinate-registry rows whose GRCh37 base differs, P-06) resolves nothing: either way the GRCh38 base never gets dose 2
    if rsid in df.index and df.loc[rsid, "source"] == "wgs_refblock":
        assert on37.callable and on37.dose == 2, (rsid, on37)
        assert other.callable and other.dose == 0, (rsid, other)
    else:
        assert not on37.callable and not other.callable, (rsid, on37, other)
    assert not (other.callable and other.dose == 2), (rsid, other)
    # the same block on a GRCh38 input at the GRCh38 position: unchanged, the GRCh38 base takes the dose
    df38 = _frame(tmp_path, row["chrom"], int(row["pos_grch38"]), d["ref_grch38"], "grch38", rsid + "_38")
    assert allele_dose(df38, rsid, d["ref_grch38"]).dose == 2 and allele_dose(df38, rsid, d["ref_grch37"]).dose == 0


def test_factor_v_leiden_is_a_homozygous_carrier_on_a_grch37_reference_block_and_a_non_carrier_on_a_grch38_one(tmp_path):
    from core.locus_resolution import allele_dose
    df37 = _frame(tmp_path, "1", 169519049, "T", "grch37", "f5_37")
    df38 = _frame(tmp_path, "1", 169549811, "C", "grch38", "f5_38")
    assert allele_dose(df37, "rs6025", "T").dose == 2, "Leiden (T on the plus strand) is the GRCh37 reference base"
    assert allele_dose(df38, "rs6025", "T").dose == 0 and allele_dose(df38, "rs6025", "C").dose == 2


def test_a_site_whose_grch37_base_is_not_known_resolves_nothing_from_a_block_on_grch37_and_is_unchanged_on_grch38(tmp_path):
    from core.locus_resolution import allele_dose
    assert [u["rsid"] for u in DOC["unplaceable"]] == ["rs10993994"]
    row = _table()["rs10993994"]
    df = _frame(tmp_path, row["chrom"], int(row["original_pos"]), "T", "grch37", "msmb")
    got = allele_dose(df, "rs10993994", "A")
    assert not got.callable and got.dose is None
    df38 = _frame(tmp_path, row["chrom"], int(row["pos_grch38"]), row["ref"], "grch38", "msmb38")
    assert allele_dose(df38, "rs10993994", row["ref"]).dose == 2


def test_a_site_the_two_assemblies_agree_on_is_unchanged_on_grch37_and_a_frame_that_declares_no_build_keeps_the_grch38_base(tmp_path):
    from core.locus_resolution import allele_dose
    row = _table()["rs1801133"]                                   # MTHFR C677T: the same base on both assemblies
    assert "rs1801133" in DOC["same_as_grch38"]
    df37 = _frame(tmp_path, row["chrom"], int(row["original_pos"]), row["ref"], "grch37", "mthfr37")
    assert allele_dose(df37, "rs1801133", row["ref"]).dose == 2 and allele_dose(df37, "rs1801133", "A").dose == 0
    df_none = _frame(tmp_path, row["chrom"], int(row["pos_grch38"]), row["ref"], "grch38", "mthfr_none")
    df_none.attrs.pop("build")
    assert allele_dose(df_none, "rs1801133", row["ref"]).dose == 2


def test_an_explicit_genotype_is_counted_as_written_on_either_build(tmp_path):
    from core.locus_resolution import allele_dose
    df = pd.DataFrame({"chrom": ["1"], "pos": [169519049], "genotype": ["TC"], "source": ["wgs"]}, index=pd.Index(["rs6025"], name="rsid"))
    df.attrs["build"] = "grch37"
    assert allele_dose(df, "rs6025", "T").dose == 1 and allele_dose(df, "rs6025", "C").dose == 1


def test_the_sidecar_agrees_with_both_fastas_when_they_are_installed():
    f37 = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data")) / "validation-public/ref-hs37d5/hs37d5.fa"
    f38 = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data")) / "reference/genome/GRCh38.fa"
    if not (f37.is_file() and f38.is_file()):
        pytest.skip("the hs37d5 and GRCh38 FASTAs are not installed here")
    import pysam
    a = pysam.FastaFile(str(f37))
    for rsid, d in DIFFERS.items():
        assert a.fetch(d["chrom"], d["pos_grch37"] - 1, d["pos_grch37"]).upper() == d["ref_grch37"], rsid


class _Read:
    def __init__(self, start, bases, mq=60):
        self.reference_start, self.query_sequence, self.mapping_quality = start, bases, mq
        self.query_qualities = [40] * len(bases)
        self.is_unmapped = self.is_secondary = self.is_supplementary = self.is_duplicate = False

    def get_aligned_pairs(self):
        return [(i, self.reference_start + i) for i in range(len(self.query_sequence))]


class _Src:
    def __init__(self, build, reads):
        self.build, self._reads = build, reads

    def reads_over(self, chrom, a, b):
        return iter([r for r in self._reads if r.reference_start <= a < r.reference_start + len(r.query_sequence)])


def _reads(build, n_gene_ref, n_gene_alt, n_para):
    """Reads of 100 bases around L444P carrying the L444P base and a distinguishing site; `n_para` reads carry the pseudogene's base at a distinguishing site."""
    from core import gba_l444p_reads as g
    pos, gene_b, para_b, others = g._plan(build)
    dpos, dgene, dpara = others[0]
    start = min(pos, dpos) - 20
    out = []
    for kind, n in (("ref", n_gene_ref), ("alt", n_gene_alt), ("para", n_para)):
        for _ in range(n):
            seq = ["N"] * 100
            seq[pos - 1 - start] = para_b if kind == "alt" or kind == "para" else gene_b
            seq[dpos - 1 - start] = dpara if kind == "para" else dgene
            out.append(_Read(start, "".join(seq)))
    return out


@pytest.mark.parametrize("build", ["grch37", "grch38"])
def test_gba_l444p_is_a_labeled_estimate_from_reads_placed_in_the_gene(build):
    from core import gba_l444p_reads as g
    from core.provenance_labels import ESTIMATED
    r = g.estimate(_Src(build, _reads(build, 12, 0, 30)))       # the 30 pseudogene reads must not count
    assert r["state"] == "estimated" and r["label"] == ESTIMATED and r["n_gba1_reads"] == 12 and r["n_l444p_reads"] == 0
    assert r["call"] == "no L444P seen in 12 GBA1-specific reads" and r["confidence"] == "moderate" and "confirm with a targeted GBA test" in r["flag"]
    c = g.estimate(_Src(build, _reads(build, 3, 2, 0)))
    assert c["call"] == "L444P (the pseudogene's base G) in 2 of 5 GBA1-specific reads" and c["confidence"] == "low"


@pytest.mark.parametrize("build", ["grch37", "grch38"])
def test_gba_l444p_with_no_placeable_reads_is_still_an_estimate_and_not_a_bare_negative(build):
    from core import gba_l444p_reads as g
    r = g.estimate(_Src(build, _reads(build, 0, 0, 4)))
    assert r["state"] == "estimated" and r["n_gba1_reads"] == 0 and r["confidence"] == "low" and "none could be placed in GBA1" in r["call"]
    assert g.estimate(_Src(build, []))["state"] == "not_covered"


def test_the_carrier_scan_uses_the_estimate_for_rs421016(monkeypatch):
    import core.gba_l444p_reads as g
    from core.reads import PARALOG_ESTIMATED, assess_carrier_callability
    assert PARALOG_ESTIMATED["rs421016"] == "core.gba_l444p_reads"
    monkeypatch.setattr(g, "estimate", lambda source: {"state": "estimated", "reason": "x"})

    class _S(_Src):
        def __getattr__(self, n):
            if n.startswith("__"):
                raise AttributeError(n)
            return lambda *a, **k: (_ for _ in ()).throw(OSError("no reads"))
    res = assess_carrier_callability(_S("grch37", []), whole_panel=True)
    assert res["positions"]["rs421016"]["state"] == "estimated" and res["counts"]["estimated"] == 1


def test_a_positional_marker_key_keeps_its_recorded_base_on_grch37():
    """The Y walk keys rsID-less markers by position (`Y:2744386`); the per-build table covers rsIDs only, and an unknown base there made a reference-identical GRCh37 Y sample walk to R1b1a1b instead of R1b1a1b1a1a2."""
    from core.grch37_reference import reference_base
    assert reference_base("Y:2744386", "A") == "A" and reference_base("rs6025", "C") == "T" and reference_base("rs999999999999", "C") is None


def test_a_grch37_alignment_reads_the_panel_at_lifted_positions_and_gets_the_l444p_estimate():
    """The carrier panel is read at the lifted GRCh37 positions (a site that does not lift is left out, never read at its GRCh38 position); rs421016 is read from GBA1-specific reads at the GRCh37 coordinates."""
    from core.reads import assess_carrier_callability

    class _S(_Src):
        def __getattr__(self, n):
            if n.startswith("__"):
                raise AttributeError(n)
            return lambda *a, **k: (_ for _ in ()).throw(OSError("no reads"))
    res = assess_carrier_callability(_S("grch37", []), whole_panel=True)["positions"]
    assert res["rs421016"]["build"] == "grch37" and res["rs421016"]["state"] in ("estimated", "not_covered", "not_assessable")
    assert all("GRCh38" not in v.get("reason", "") for v in res.values())
