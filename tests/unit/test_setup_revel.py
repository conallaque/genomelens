# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""setup.py --revel (2026-10-21): the installer failed three ways on REVEL v1.3 -- it only accepted a `.csv` zip member, held every row
in memory, and crashed on REVEL's "." marker for a variant with no GRCh38 position."""
from __future__ import annotations

import zipfile

import pysam

import setup as S

HEADER = "chr,hg19_pos,grch38_pos,ref,alt,aaref,aaalt,REVEL,Ensembl_transcriptid\n"
ROWS = [
    "2,2000,2500,A,G,K,E,0.812,ENST1\n",
    "1,1000,1900,C,T,R,W,0.644,ENST2\n",
    "1,1100,.,C,A,R,S,0.101,ENST3\n",          # no GRCh38 position: skipped, not parsed
    "1,1200,1500,G,A,V,M,0.903,ENST4\n",        # sorts before the 1900 row on GRCh38
    "X,3000,,T,C,L,P,0.222,ENST5\n",            # empty position: skipped
    "short,row\n",
]


def _zip(path, member):
    with zipfile.ZipFile(path, "w") as z:
        z.writestr(member, HEADER + "".join(ROWS))
    return path


def test_member_without_a_csv_extension_is_found():
    assert S._revel_member(["revel_with_transcript_ids", "README.txt"], {"revel_with_transcript_ids": 9_000, "README.txt": 50}) == \
        "revel_with_transcript_ids"
    assert S._revel_member(["x.csv", "y"], {"x.csv": 1, "y": 99}) == "x.csv"
    assert S._revel_member([], {}) is None


def test_a_missing_position_is_skipped_not_parsed():
    rows = list(S._revel_rows(iter([HEADER] + ROWS)))
    assert [(c, p) for c, p, *_ in rows] == [("2", 2500), ("1", 1900), ("1", 1500)]
    assert rows[0] == ("2", 2500, "A", "G", "0.812")


def test_the_streamed_table_is_sorted_indexed_and_queryable(tmp_path, monkeypatch):
    zp = _zip(tmp_path / "revel_all.zip", "revel_with_transcript_ids")
    monkeypatch.setattr(S, "REF_DIR", tmp_path / "reference")
    monkeypatch.setattr(S, "download_to", lambda url, dest, label="", **k: (dest.write_bytes(zp.read_bytes()), True)[1])
    S.setup_revel(force=True)
    out = tmp_path / "reference" / "revel" / "revel_grch38.tsv.gz"
    assert out.exists() and (tmp_path / "reference" / "revel" / "revel_grch38.tsv.gz.tbi").exists()
    tbx = pysam.TabixFile(str(out))
    assert list(tbx.fetch("1")) == ["1\t1500\tG\tA\t0.903", "1\t1900\tC\tT\t0.644"]          # position order within a chromosome
    assert list(tbx.fetch("2")) == ["2\t2500\tA\tG\t0.812"]
    tbx.close()
    assert not (tmp_path / "reference" / "revel" / "revel_all.zip").exists()                # the download is removed once used
