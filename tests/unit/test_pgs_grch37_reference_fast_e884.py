# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The vectorized GRCh37-through-GRCh38 reference reader (E-884) gives exactly the per-variant loop's answer, and opens the FASTA once. SYNTHETIC FILES ONLY."""
from __future__ import annotations

import gzip

import numpy as np
import pysam

from risk import pgs_catalog as P

HDR = "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_source\thm_rsID\thm_chr\thm_pos\thm_inferOtherAllele\n"


def _oracle(panel_variants: dict, needed_packed, fasta38):
    """(copy of the pre-E-884 per-variant loop) GRCh37 reference bases at `needed_packed`, read through each score variant's GRCh38 position (RC7 R-01).

    The PGS Catalog harmonizes every scoring file to both builds, row for row, so the GRCh37 file's variant and the GRCh38 file's
    are the same variant (checked: the same rsID and effect allele). The GRCh38 base at its GRCh38 position is the GRCh37
    reference base unless the reference changed between the builds, which this cannot see; so a base is accepted only when it
    is one of the variant's two alleles, and a position two panels read differently gets none. 0 = no base."""
    import numpy as np
    want37: dict[int, tuple[int, frozenset]] = {}
    clash: set[int] = set()
    for slug, vs37 in panel_variants.items():
        f38 = P.PGS_DIR / f"{P.CONDITIONS[slug]['pgs_id']}_hmPOS_GRCh38.txt.gz"
        if not f38.exists():
            continue
        vs38 = P.parse_pgs_scoring_file(f38)
        if len(vs38) == len(vs37):
            pairs = zip(vs37, vs38, strict=True)
        else:
            by = {(v["rsid"], v["effect_allele"]): v for v in vs38 if v["rsid"]}
            pairs = ((v, by.get((v["rsid"], v["effect_allele"]))) for v in vs37)
        for v37, v38 in pairs:
            if not v38 or not v37.get("pos") or not v38.get("pos") or v37["rsid"] != v38["rsid"] \
                    or v37["effect_allele"] != v38["effect_allele"]:
                continue
            k37, k38 = P._pack(v37["chrom"], v37["pos"]), P._pack(v38["chrom"], v38["pos"])
            if k37 <= 0 or k38 <= 0:
                continue
            al = frozenset({v37["effect_allele"], v37["other_allele"]})
            if k37 in want37 and want37[k37] != (k38, al):
                clash.add(k37)
            want37[k37] = (k38, al)
    keys38 = np.array(sorted({k for k, _ in want37.values()}), dtype=np.int64)
    ref38 = P.reference_bases(fasta38, keys38) if len(keys38) else np.zeros(0, dtype=np.uint8)
    out = np.zeros(len(needed_packed), dtype=np.uint8)
    for i, k37 in enumerate(needed_packed.tolist()):
        hit = want37.get(int(k37))
        if hit is None or int(k37) in clash:
            continue
        j = int(np.searchsorted(keys38, hit[0]))
        code = int(ref38[j]) if j < len(keys38) and keys38[j] == hit[0] else 0
        if code and P._CODE_ALLELE.get(code) in hit[1]:
            out[i] = code
    return out


def _write(path, rows, header=HDR):
    with gzip.open(path, "wt") as f:
        f.write("#pgs_id=X\n" + header + "".join("\t".join(r) + "\n" for r in rows))


def _fasta(tmp_path):
    p = tmp_path / "g38.fa"
    seq = "ACGTACGTACGTACGTACGTACGTACGTAC" * 4
    p.write_text(f">1\n{seq}\n>2\n{seq[::-1]}\n>X\n{seq}\n")
    pysam.faidx(str(p))
    return p


def _row(rs, c37, p37, ea, oa, w, c38, p38):
    return [rs, c37, p37, ea, oa, w, "ENSEMBL", rs, c38, p38, ""]


def _setup(tmp_path, monkeypatch, rows37_by_panel, rows38_by_panel):
    monkeypatch.setattr(P, "PGS_DIR", tmp_path)
    monkeypatch.setattr(P, "CONDITIONS", {k: {"pgs_id": k} for k in rows37_by_panel})
    pv = {}
    for k in rows37_by_panel:
        _write(tmp_path / f"{k}_hmPOS_GRCh37.txt.gz", rows37_by_panel[k])
        _write(tmp_path / f"{k}_hmPOS_GRCh38.txt.gz", rows38_by_panel[k])
        pv[k] = P.parse_pgs_scoring_file(tmp_path / f"{k}_hmPOS_GRCh37.txt.gz")
    keys = sorted({P._pack(v["chrom"], v["pos"]) for vs in pv.values() for v in vs if v["pos"]})
    return pv, np.array(keys, dtype=np.int64)


def test_same_answer_as_the_per_variant_loop_on_every_branch(tmp_path, monkeypatch):
    fa = _fasta(tmp_path)
    # reference bases by GRCh38 position (1-based): seq = ACGT repeated -> pos1 A, pos2 C, pos3 G, pos4 T
    r37 = {"PA": [_row("rs1", "1", "101", "A", "C", "0.1", "1", "1"), _row("rs2", "1", "102", "G", "T", "0.2", "1", "2"),
                  _row("rs3", "1", "103", "A", "T", "x", "1", "3"),                       # weight not a number: dropped by the parser
                  _row("rs4", "chr2", "104", "C", "G", "0.4", "2", "4"), _row("rs5", "1", "0", "A", "G", "0.5", "1", "5"),
                  _row("rs6", "1", "106", "A", "C", "0.6", "1", "6"), _row("rs7", "X", "107", "G", "A", "0.7", "X", "7")],
           "PB": [_row("rs1", "1", "101", "A", "C", "0.3", "1", "1"),                       # same key, same GRCh38 position and alleles: agrees
                  _row("rs6", "1", "106", "A", "C", "0.9", "1", "9"),                       # same GRCh37 key, other GRCh38 position: a clash
                  _row("rs8", "1", "108", "T", "A", "0.8", "1", "8")]}
    r38 = {"PA": [_row("rs1", "1", "1", "A", "C", "0.1", "1", "1"), _row("rs2", "1", "2", "G", "T", "0.2", "1", "2"),
                  _row("rs3", "1", "3", "A", "T", "0.3", "1", "3"), _row("rs4", "2", "4", "C", "G", "0.4", "2", "4"),
                  _row("rs5", "1", "5", "A", "G", "0.5", "1", "5"), _row("rs6", "1", "6", "A", "C", "0.6", "1", "6"),
                  _row("rs7", "X", "7", "G", "A", "0.7", "X", "7")],
           "PB": [_row("rs1", "1", "1", "A", "C", "0.3", "1", "1"), _row("rs8", "1", "8", "T", "A", "0.8", "1", "8"),   # fewer rows than GRCh37: paired by (rsID, allele)
                  _row("rs6", "1", "6", "A", "C", "0.6", "1", "9")]}
    pv, needed = _setup(tmp_path, monkeypatch, r37, r38)
    got = P._grch37_mapped_codes(pv, needed, fa)
    want = _oracle(pv, needed, fa)
    assert got.dtype == want.dtype and got.tolist() == want.tolist() and int((want > 0).sum()) >= 2


def test_a_missing_rsid_column_and_other_allele_fallbacks_read_as_the_parser_does(tmp_path, monkeypatch):
    fa = _fasta(tmp_path)
    hdr = "chr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_source\thm_rsID\thm_chr\thm_pos\thm_inferOtherAllele\n"
    rows37 = [["1", "101", "a", "", "0.1", "liftover", "", "1", "101", "c"], ["1", "102", "G", "T", "1e-3", "liftover", "", "1", "102", ""]]
    rows38 = [["1", "1", "a", "", "0.1", "liftover", "", "1", "1", "c"], ["1", "2", "G", "T", "1e-3", "liftover", "", "1", "2", ""]]
    monkeypatch.setattr(P, "PGS_DIR", tmp_path)
    monkeypatch.setattr(P, "CONDITIONS", {"PC": {"pgs_id": "PC"}})
    _write(tmp_path / "PC_hmPOS_GRCh37.txt.gz", rows37, hdr)
    _write(tmp_path / "PC_hmPOS_GRCh38.txt.gz", rows38, hdr)
    pv = {"PC": P.parse_pgs_scoring_file(tmp_path / "PC_hmPOS_GRCh37.txt.gz")}
    needed = np.array([P._pack("1", 101), P._pack("1", 102)], dtype=np.int64)
    assert P._grch37_mapped_codes(pv, needed, fa).tolist() == _oracle(pv, needed, fa).tolist()


def test_the_reference_fasta_is_opened_once_for_the_whole_run(tmp_path, monkeypatch):
    fa = _fasta(tmp_path)
    r37 = {f"P{i}": [_row("rs1", "1", "101", "A", "C", "0.1", "1", "1"), _row("rs2", "2", "102", "G", "T", "0.2", "2", "2")] for i in range(3)}
    pv, needed = _setup(tmp_path, monkeypatch, r37, r37)
    opened = []
    real = pysam.FastaFile

    def counting(*a, **k):
        opened.append(a)
        return real(*a, **k)

    monkeypatch.setattr(pysam, "FastaFile", counting)
    monkeypatch.setattr(P, "PGS_GRCH37_EXCEPTIONS", tmp_path / "none.tsv.gz")
    P.grch37_reference_codes(pv, needed, fa)
    assert len(opened) == 1
