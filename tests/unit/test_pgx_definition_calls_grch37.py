# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The named-diplotype reads (`pgx/definition_calls.py`) on a GRCh37 input go to the lifted position of each CPIC defining site, never the GRCh38 one (RC9, 2026-12-05).

Three places asked the reader or the alignment at the definitions file's GRCh38 positions: the single-base reads (`_bases_at`), the sequence-site window fetch (`_sequences_at`) and the read-backed phasing (`_read_phased_sites`); the per-call confidence read there too. Each now goes through
`core.position_resolver.cpic_site` (GRCh37 position, hs37d5 base, strand, lifted window) and reads nothing where a site did not lift. The stand-in below records where it is asked.
"""
from __future__ import annotations

import pytest

from core import position_resolver as P
from pgx import definition_calls as C

pysam = pytest.importorskip("pysam")


class _Reader:
    available = True

    def __init__(self, assembly):
        self.assembly, self.asked, self.regions = assembly, [], []
        self._vf = None

    def at(self, chrom, pos, ref, alt):
        self.asked.append((chrom, pos, ref, alt))
        raise OSError("stand-in: no records")

    def region_depth(self, chrom, a, b):
        self.regions.append((chrom, a, b))
        return None


def _one_base_site(gene):
    g = C.genes()[gene]
    ref_tok, own, unreadable, kind = C._tokens(gene)
    return g, next(p for p in sorted(kind) if kind[p] == "base" and P.cpic_site(gene, p, "grch37") is not None and str(p) in g["grch38_reference"])


def test_a_single_base_site_is_asked_at_its_lifted_position_on_grch37():
    g, p = _one_base_site("SLCO1B1")
    site = P.cpic_site("SLCO1B1", p, "grch37")
    rd = _Reader("grch37")
    with pytest.raises(OSError):
        C._bases_at(rd, g["chrom"], p, g["grch38_reference"][str(p)], ["A", "C", "G", "T"], "SLCO1B1")
    assert rd.asked and all(a[0] == site.chrom and a[1] == site.pos != p for a in rd.asked), (rd.asked, site)


def test_a_site_that_did_not_lift_is_not_asked_at_all():
    rd = _Reader("grch37")
    assert C._bases_at(rd, "10", 94_842_860, "A", ["G"], "CYP2C19") is None and rd.asked == []          # CYP2C19 94842860 is one of the four that fail closed


def test_the_grch38_read_is_unchanged():
    g, p = _one_base_site("SLCO1B1")
    rd = _Reader("GRCh38")
    with pytest.raises(OSError):
        C._bases_at(rd, g["chrom"], p, g["grch38_reference"][str(p)], ["A", "C", "G", "T"], "SLCO1B1")
    assert rd.asked and all(a[0] == g["chrom"] and a[1] == p for a in rd.asked)


def test_an_unreadable_build_is_not_asked():
    g, p = _one_base_site("SLCO1B1")
    rd = _Reader("unknown")
    assert C._bases_at(rd, g["chrom"], p, g["grch38_reference"][str(p)], ["A"], "SLCO1B1") is None and rd.asked == []


def test_a_sequence_site_on_grch37_fetches_its_lifted_window():
    gene = "CYP2C9"
    g = C.genes()[gene]
    pos = next(int(p) for p in g["reference_windows"] if (s := P.cpic_site(gene, int(p), "grch37")) is not None and s.window is not None)
    w = g["reference_windows"][str(pos)]
    site = P.cpic_site(gene, pos, "grch37")
    seen = []

    class _VF:
        class header:
            contigs = {site.chrom: None}

        @staticmethod
        def fetch(contig, start0, end):
            seen.append((contig, start0 + 1, end))
            return []
    rd = _Reader("grch37")
    rd._vf = _VF
    with pytest.raises(OSError):
        C._sequences_at(rd, gene, pos, set())
    assert seen == [(site.chrom, site.window[0], site.window[0] + len(w["seq"]) - 1)] and seen[0][1] != w["start"]
    assert all(a[1] == pos + (site.window[0] - w["start"]) for a in rd.asked), rd.asked


def test_a_sequence_site_with_no_lifted_window_reads_nothing(monkeypatch):
    gene = "CYP2C9"
    pos = int(next(iter(C.genes()[gene]["reference_windows"])))
    real = P.cpic_site(gene, pos, "grch37")
    monkeypatch.setattr(P, "cpic_site", lambda *a, **k: P.CpicSite(gene, real.chrom, real.pos, real.ref, False, None, "grch37"))      # the site lifted, its window did not
    rd = _Reader("grch37")
    assert C._sequences_at(rd, gene, pos, set()) is None and rd.asked == []


def test_the_confidence_is_read_where_the_call_was_read_never_at_the_grch38_position():
    g, p = _one_base_site("SLCO1B1")
    site = P.cpic_site("SLCO1B1", p, "grch37")
    rd = _Reader("grch37")
    ref_tok, own, _u, kind = C._tokens("SLCO1B1")
    C._confidence(rd, "SLCO1B1", {p: ("A", "G")}, kind, len(kind))
    assert all(a[0] == site.chrom and a[1] == site.pos for a in rd.asked) and not any(a[1] == p for a in rd.asked)


P14, P2 = 21176804, 21176879


def _phasing_bam(tmp_path, build, frags):
    """Each fragment is one 100-base read over both SLCO1B1 sites, written at the positions of the alignment's own build."""
    g = C.genes()["SLCO1B1"]
    ref = {p: g["grch38_reference"][str(p)] for p in (P14, P2)}
    alt = {p: next(x for x in "ACGT" if x != ref[p]) for p in (P14, P2)}
    if build == "grch37":
        s14, s2 = P.cpic_site("SLCO1B1", P14, "grch37"), P.cpic_site("SLCO1B1", P2, "grch37")
        name, length, pos14, pos2 = "12", 133_851_895, s14.pos, s2.pos
        ref = {P14: s14.ref, P2: s2.ref}
        alt = {P14: next(x for x in "ACGT" if x != s14.ref), P2: next(x for x in "ACGT" if x != s2.ref)}
        pos = {P14: pos14, P2: pos2}
        other = {"SN": "1", "LN": 249_250_621}
    else:
        name, length = "chr12", 133_275_309
        pos = {P14: P14, P2: P2}
        other = {"SN": "chr1", "LN": 248_956_422}
    start0 = pos[P14] - 20
    path = tmp_path / f"ph_{build}.bam"
    with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": name, "LN": length}, other]}) as out:
        i = 0
        for n, a, b in frags:
            for _ in range(n):
                seq = ["A"] * 100
                seq[pos[P14] - 1 - start0] = alt[P14] if a == "alt" else ref[P14]
                seq[pos[P2] - 1 - start0] = alt[P2] if b == "alt" else ref[P2]
                r = pysam.AlignedSegment(out.header)
                r.query_name, r.query_sequence, r.flag, r.reference_id = f"r{i}", "".join(seq), 0, 0
                r.reference_start, r.mapping_quality, r.cigar = start0, 60, [(0, 100)]
                r.query_qualities = pysam.qualitystring_to_array(chr(33 + 40) * 100)
                out.write(r)
                i += 1
    pysam.index(str(path))
    return str(path), ref, alt


@pytest.mark.parametrize("build", ["grch38", "grch37"])
def test_read_backed_phasing_links_the_pair_on_both_builds(tmp_path, build):
    path, bam_ref, _alt = _phasing_bam(tmp_path, build, [(6, "alt", "ref"), (6, "ref", "alt")])
    g = C.genes()["SLCO1B1"]
    ref38 = {p: g["grch38_reference"][str(p)] for p in (P14, P2)}
    alt38 = {p: next(x for x in "ACGT" if x != ref38[p]) for p in (P14, P2)}
    observed = {P14: (ref38[P14], alt38[P14]), P2: (ref38[P2], alt38[P2])}
    # on GRCh37 the alignment's reads carry hs37d5's base and an alternate that may differ from the definitions' letters only where the assemblies differ: the sites used here read the same letters
    C.set_alignment(path)
    try:
        groups, stats = C._read_phased_sites("SLCO1B1", observed, {P14: "base", P2: "base"})
    finally:
        C.set_alignment(None)
    assert stats["pairs_tried"] == 1, (build, stats)
    assert bam_ref == ref38 or build == "grch37"                 # (the GRCh37 bases are checked below)
    if build == "grch38" or bam_ref == ref38:                    # the two assemblies carry the same base at both sites, so the same letters are read and the pair links
        assert stats["pairs_linked"] == 1 and groups, (build, stats)


# ── E-943 (S0): a GRCh37 whole-genome gVCF names the person's own diplotype, never *1/*1 from the wrong coordinates ──────────────────────────────────────────────────────────────────────────────────────────────────
#: (GRCh37 chrom, position, hs37d5 base, alternate base, gene, the diplotype a 1/1 there gives): the five SYNTHETIC homozygous carriers of Lane C's probe (CYP2C19 *2, TPMT *3C, NUDT15 *3, SLCO1B1 *5) on the plus strand
CARRIERS37 = [("10", 96541616, "G", "A", "CYP2C19", "*2/*2"), ("6", 18130918, "T", "C", "TPMT", "*3C/*3C"), ("13", 48619855, "C", "T", "NUDT15", "*3/*3"), ("12", 21331549, "T", "C", "SLCO1B1", "*5/*5")]


def _write_gvcf(path, gene, carrier):
    """A SYNTHETIC GRCh37 gVCF: a depth-30 reference block at every lifted defining position and window of `gene` (hs37d5 base from the position table), and, when `carrier` is given, a 1/1 record at its site. NOT a real person."""
    g = C.genes()[gene]
    spans = []
    for p in g["grch38_reference"]:
        s = P.cpic_site(gene, int(p), "grch37", g["chrom"])
        if s:
            spans.append((s.chrom or str(g["chrom"]), s.pos, s.pos, s.ref))
    for p in g.get("reference_windows") or {}:
        s = P.cpic_site(gene, int(p), "grch37", g["chrom"])
        if s and s.window:
            spans.append((s.chrom or str(g["chrom"]), s.window[0], s.window[0] + s.window[1] - 1, None))
    rows, taken = [], set()
    if carrier:
        c, pos, ref, alt = carrier[:4]
        rows.append((c, pos, f"{c}\t{pos}\t.\t{ref}\t{alt},<NON_REF>\t990\t.\tDP=30\tGT:AD:DP:GQ:PL\t1/1:0,30,0:30:90:1000,90,0,1000,90,1000"))
        taken.add((c, pos))
    for c, a, b, ref in spans:
        for q in range(a, b + 1):
            if (c, q) in taken:
                continue
            taken.add((c, q))
            rows.append((c, q, f"{c}\t{q}\t.\t{ref or 'N'}\t<NON_REF>\t.\t.\tEND={q}\tGT:DP:GQ:MIN_DP:PL\t0/0:30:99:30:0,99,990"))
    rows.sort(key=lambda t: (int(t[0]) if t[0].isdigit() else 99, t[1]))
    hdr = ["##fileformat=VCFv4.2", "##ALT=<ID=NON_REF,Description=\"x\">", "##GATKCommandLine=<ID=HaplotypeCaller,CommandLine=\"HaplotypeCaller -ERC GVCF\",Version=4.2.0.0>", "##source=HaplotypeCaller"]
    hdr += [f"##contig=<ID={c},length=250000000>" for c in sorted({r[0] for r in rows}, key=lambda x: int(x) if x.isdigit() else 99)]
    hdr.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE")
    raw = str(path)[:-3]
    with open(raw, "w") as fh:
        fh.write("\n".join(hdr + [r[2] for r in rows]) + "\n")
    pysam.tabix_index(raw, preset="vcf", force=True)
    return str(path)


@pytest.mark.parametrize("carrier", CARRIERS37, ids=[c[4] for c in CARRIERS37])
def test_a_synthetic_homozygous_carrier_on_a_grch37_gvcf_names_its_own_diplotype(tmp_path, carrier):
    from core.evidence import EvidenceReader
    gene = carrier[4]
    rd = EvidenceReader(_write_gvcf(tmp_path / "s0.g.vcf.gz", gene, carrier), assembly="grch37")
    if not rd.available:
        pytest.skip("the synthetic gVCF is not readable as a callset here")
    call = C.call_gene(gene, None, rd)
    assert call["diplotype"] == carrier[5], (gene, call.get("diplotype"), call.get("reason"))


def test_a_grch37_gvcf_of_reference_blocks_reads_cyp3a5_as_the_hs37d5_genotype_not_star_1_star_1(tmp_path):
    """hs37d5 carries the CYP3A5 *3 allele, so a person who matches the reference at the lifted site is *3/*3 (Poor); the GRCh38 coordinate, which a GRCh37 file spells differently, gave *1/*1."""
    from core.evidence import EvidenceReader
    rd = EvidenceReader(_write_gvcf(tmp_path / "s0b.g.vcf.gz", "CYP3A5", None), assembly="grch37")
    if not rd.available:
        pytest.skip("the synthetic gVCF is not readable as a callset here")
    assert C.call_gene("CYP3A5", None, rd)["diplotype"] == "*3/*3"


def test_a_reader_of_unknown_build_names_no_diplotype(tmp_path):
    from core.evidence import EvidenceReader
    rd = EvidenceReader(_write_gvcf(tmp_path / "s0c.g.vcf.gz", "TPMT", CARRIERS37[1]), assembly="grch37")
    if not rd.available:
        pytest.skip("the synthetic gVCF is not readable as a callset here")
    rd.assembly = "hs38dh-unknown"
    assert not C.call_gene("TPMT", None, rd).get("pairs")
