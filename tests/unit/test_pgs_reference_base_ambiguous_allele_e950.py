# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-950: one panel's missing or listed other allele (PGS005151's inferred "A/C/T") never removes the GRCh37 reference base other panels' rows give. SYNTHETIC FILES ONLY."""
from __future__ import annotations

import gzip

import numpy as np
import pysam

from risk import pgs_catalog as P
from risk import pgs_grch37_reference as R

HDR = "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_source\thm_rsID\thm_chr\thm_pos\thm_inferOtherAllele\n"


def _write(path, rows):
    with gzip.open(path, "wt") as f:
        f.write("#pgs_id=X\n" + HDR + "".join("\t".join(r) + "\n" for r in rows))


def _fasta(tmp_path):
    p = tmp_path / "g38.fa"
    seq = "ACGTACGTACGTACGTACGTACGTACGTAC" * 4          # position 1 A, 2 C, 3 G, 4 T
    p.write_text(f">1\n{seq}\n>2\n{seq}\n")
    pysam.faidx(str(p))
    return p


def _row(rs, p37, ea, oa, p38=None, infer=""):
    p38 = p38 or p37
    return [rs, "1", p37, ea, oa, "0.1", "ENSEMBL", rs, "1", p38, infer]


def _run(tmp_path, monkeypatch, panels, panels38=None):
    monkeypatch.setattr(P, "PGS_DIR", tmp_path)
    monkeypatch.setattr(P, "CONDITIONS", {k: {"pgs_id": k} for k in panels})
    pv = {}
    for k, rows in panels.items():
        _write(tmp_path / f"{k}_hmPOS_GRCh37.txt.gz", rows)
        _write(tmp_path / f"{k}_hmPOS_GRCh38.txt.gz", (panels38 or panels)[k])
        pv[k] = P.parse_pgs_scoring_file(tmp_path / f"{k}_hmPOS_GRCh37.txt.gz")
    keys = np.array(sorted({P._pack(v["chrom"], v["pos"]) for vs in pv.values() for v in vs}), dtype=np.int64)
    out = R.mapped_codes(pv, keys, _fasta(tmp_path))
    return {int(k) % 1_000_000_000: int(c) for k, c in zip(keys.tolist(), out.tolist(), strict=True)}


def test_a_listed_other_allele_does_not_remove_another_panels_base(tmp_path, monkeypatch):
    got = _run(tmp_path, monkeypatch, {
        "clean": [_row("rs1", "1", "G", "A")],
        "listed": [_row("rs1", "1", "G", "", infer="A/C/T")],
    })
    assert got[1] == 1                                  # the reference base A, as the clean panel alone gives


def test_the_order_of_the_panels_does_not_matter(tmp_path, monkeypatch):
    got = _run(tmp_path, monkeypatch, {
        "listed": [_row("rs1", "1", "G", "", infer="A/C/T")],
        "clean": [_row("rs1", "1", "G", "A")],
    })
    assert got[1] == 1


def test_a_position_only_the_listed_panel_has_is_matched_on_its_effect_allele_alone(tmp_path, monkeypatch):
    got = _run(tmp_path, monkeypatch, {
        "clean": [_row("rs1", "1", "G", "A")],
        "listed": [_row("rs2", "2", "C", "", infer="A/C/T"), _row("rs3", "3", "T", "", infer="A/C/T")],
    })
    assert got[2] == 2                                  # reference C is that row's effect allele
    assert got[3] == 0                                  # reference G is not: unmatched for that panel, no guess


def test_the_report_counts_the_listed_rows_by_panel(tmp_path, monkeypatch):
    _run(tmp_path, monkeypatch, {
        "clean": [_row("rs1", "1", "G", "A")],
        "listed": [_row("rs2", "2", "C", "", infer="A/C/T"), _row("rs3", "3", "T", "", infer="A/C/T")],
    })
    assert R.REPORT["ambiguous_by_panel"] == {"clean": 0, "listed": 2}
    assert R.REPORT["keys_only_ambiguous"] == 2


def test_real_clashes_still_remove_the_base(tmp_path, monkeypatch):
    # position 1: the two panels put it at different GRCh38 positions; position 2: two clean panels disagree on the allele pair
    got = _run(tmp_path, monkeypatch, {
        "a": [_row("rs1", "1", "G", "A"), _row("rs2", "2", "G", "C")],
        "b": [_row("rs1", "1", "G", "A"), _row("rs2", "2", "T", "C")],
    }, {
        "a": [_row("rs1", "1", "G", "A"), _row("rs2", "2", "G", "C")],
        "b": [_row("rs1", "1", "G", "A", p38="2"), _row("rs2", "2", "T", "C")],
    })
    assert got[1] == 0 and got[2] == 0
