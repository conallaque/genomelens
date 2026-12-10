# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""S1 (2026-12-07): a scoring file held as packed arrays gives back exactly the rows the list parser gave, in the same order, with the same frequency fills, so every score is computed over the same numbers (memory: ~60 bytes a variant, not ~700).
Synthetic scoring files; plus every installed file of up to 400,000 rows when a store is present."""
from __future__ import annotations

import gzip
import math
from pathlib import Path

import pytest

from risk import pgs_catalog as P
from risk.pgs_packed import PackedVariants

HEAD = "#pgs_id=PGS999999\n#genome_build=GRCh37\nrsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect\thm_chr\thm_pos\thm_rsID\n"
ROWS = [
    "rs1\t1\t100\ta\tG\t0.5\t0.2\t1\t100\trs1\n",
    "rs2\t1\t200\tC\tT\t-0.25\t\t1\t200\trs2\n",                       # no frequency in the file
    "rs3\tX\t300\tAT\t\t1.0\t0.9\tX\t300\trs3\n",                      # an indel allele, no other allele
    "rs4\t2\tabc\tG\tA\tnotanumber\t0.1\t2\t0\trs4\n",                 # a weight that is not a number: dropped
    "rs5\t22\t\tT\tC\t2\t0.4\t22\t\trs5\n",                            # no position
    "\n",
    "rs6\tMT\t7\tg\tc\t0.1\t0.3\tMT\t7\trs6\n",
]


def _write(tmp_path: Path, name="PGS999999_hmPOS_GRCh37.txt.gz") -> Path:
    f = tmp_path / name
    with gzip.open(f, "wt") as fh:
        fh.write(HEAD + "".join(ROWS))
    return f


def _same(a: list[dict], b) -> None:
    assert len(a) == len(b)
    for x, y in zip(a, b, strict=True):
        assert x == y and list(x) == list(y), (x, y)
        assert type(x["pos"]) is type(y["pos"]) and type(x["weight"]) is type(y["weight"])


def test_the_packed_rows_equal_the_list_rows_in_order(tmp_path):
    f = _write(tmp_path)
    _same(P.parse_pgs_scoring_file(f), P.parse_pgs_scoring_file_packed(f))


def test_the_sidecar_and_reference_frequency_fills_are_the_same(tmp_path, monkeypatch):
    import json
    f = _write(tmp_path)
    side = tmp_path / "side"
    side.mkdir()
    (side / "PGS999999_nfe_af.json").write_text(json.dumps({"variants": {"rs2": {"effect_allele": "C", "af": 0.31}, "rs3": {"effect_allele": "G", "af": 0.5}}}))
    ref = tmp_path / "ref"
    ref.mkdir()
    with gzip.open(ref / "PGS999999_af_1kg_EUR.tsv.gz", "wt") as fh:
        fh.write("#header\n0.11\n0.22\n0.33\n\n0.44\n")
    monkeypatch.setattr(P, "AF_SIDECAR_DIR", side)
    monkeypatch.setattr(P, "PGS_AF_REFERENCE_DIR", ref)
    old, new = P.parse_pgs_scoring_file(f), P.parse_pgs_scoring_file_packed(f)
    _same(old, new)
    assert any("af_source" in v for v in old) and old[1]["af"] == 0.31 and "sidecar" in old[1]["af_source"]


def test_a_reference_file_of_the_wrong_length_is_not_used_by_either_parser(tmp_path, monkeypatch):
    f = _write(tmp_path)
    ref = tmp_path / "ref"
    ref.mkdir()
    with gzip.open(ref / "PGS999999_af_1kg_EUR.tsv.gz", "wt") as fh:
        fh.write("0.1\n0.2\n")
    monkeypatch.setattr(P, "PGS_AF_REFERENCE_DIR", ref)
    old, new = P.parse_pgs_scoring_file(f), P.parse_pgs_scoring_file_packed(f)
    _same(old, new)
    assert old[1]["af"] is None and new[1]["af"] is None


def test_indexing_slicing_and_no_frequency_round_trip():
    pv = PackedVariants()
    pv.append({"rsid": "rs9", "chrom": "7", "pos": 5, "effect_allele": "A", "other_allele": "C", "weight": 0.125, "af": None})
    assert pv[0]["af"] is None and pv[-1] == pv[0] and len(pv[0:1]) == 1 and len(pv) == 1
    with pytest.raises(IndexError):
        pv[1]
    assert pv.n_with_af() == 0 and math.isnan(pv.af[0])


def test_every_small_installed_scoring_file_packs_to_the_same_rows():
    files = sorted(P.PGS_DIR.glob("*_hmPOS_GRCh3?.txt.gz")) if P.PGS_DIR.exists() else []
    if not files:
        pytest.skip("no scoring files installed")
    checked = 0
    for f in files:
        if f.stat().st_size > 8_000_000:
            continue
        _same(P.parse_pgs_scoring_file(f), P.parse_pgs_scoring_file_packed(f))
        checked += 1
    assert checked


def test_the_coordinate_keys_equal_the_dict_loops(tmp_path):
    f = _write(tmp_path)
    old = P.parse_pgs_scoring_file(f)
    want = set()
    for v in old:
        k = P._pack(v["chrom"], v["pos"]) if v.get("pos") else -1
        if k > 0:
            want.add(k)
    assert P.parse_pgs_scoring_file_packed(f).coordinate_keys(P._pack) == want and want


# ── the GRCh38 coordinate arrays are read in blocks of rows: the same arrays as the whole-file read ──────────────────────────────────────────────────────────────────────
import contextlib  # noqa: E402


def _first(df, *names):
    import numpy as np
    out = None
    for n in names:
        col = df[n].to_numpy(dtype=object) if n in df.columns else np.full(len(df), "", dtype=object)
        out = col if out is None else np.where(out != "", out, col)
    return out


def _whole_file_arrays(path):
    """What `_grch37_mapped_codes` reads of a harmonized scoring file, as arrays: (rsid, packed key or -1, position > 0, effect allele, other allele) for the rows
    `parse_pgs_scoring_file` keeps (a row whose weight is not a number is dropped). One vectorized read in place of the dict-per-row parser: the frequency fills
    that parser also does are not used here. The row rules are the parser's: `a or b` column fallbacks, an unreadable position is 0, alleles upper-cased."""
    import numpy as np
    import pandas as pd

    from risk import pgs_catalog as P
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str, keep_default_na=False, na_values=[], engine="c").fillna("")
    rsid = _first(df, "rsID", "hm_rsID", "rsid")
    chrom = _first(df, "hm_chr", "chr_name")
    pos_s = _first(df, "hm_pos", "chr_position")
    ea = np.char.upper(_first(df, "effect_allele").astype(str)).astype(object)
    oa = np.char.upper(_first(df, "other_allele", "hm_inferOtherAllele").astype(str)).astype(object)
    wt = _first(df, "effect_weight", "OR")
    ok = ~pd.isna(pd.to_numeric(pd.Series(wt), errors="coerce")).to_numpy()
    for i in np.where(~ok & (wt != ""))[0].tolist():          # python's float() accepts a few spellings pandas does not (the parser's own test)
        try:
            float(wt[i])
            ok[i] = True
        except ValueError:
            pass
    pos = np.zeros(len(df), dtype=np.int64)
    digits = pd.Series(pos_s).str.fullmatch(r"\d+").to_numpy(dtype=bool)
    pos[digits] = pd.to_numeric(pd.Series(pos_s[digits]), errors="coerce").to_numpy(dtype=np.int64)
    for i in np.where(~digits & (pos_s != ""))[0].tolist():
        with contextlib.suppress(ValueError):
            pos[i] = int(pos_s[i])
    cn = {c: P._chrom_num(c) for c in set(chrom.tolist())}
    n = np.fromiter((cn[c] for c in chrom.tolist()), dtype=np.int64, count=len(chrom))
    key = np.where(n > 0, n * 1_000_000_000 + pos, -1)
    return rsid[ok], key[ok], pos[ok], ea[ok], oa[ok]




def test_the_blocked_coordinate_read_equals_the_whole_file_read_across_block_boundaries(tmp_path, monkeypatch):
    import numpy as np

    from risk import pgs_grch37_reference as R
    f = _write(tmp_path, "PGS999999_hmPOS_GRCh38.txt.gz")
    for rows in (1, 2, 3, 100):
        monkeypatch.setattr(R, "CHUNK_ROWS", rows)
        got = R._hm_coordinate_arrays(f)
        want = _whole_file_arrays(f)
        for x, y in zip(got, want, strict=True):
            assert x.dtype == y.dtype and len(x) == len(y) and bool((x == y).all()), rows
    assert isinstance(got[1], np.ndarray)


# ── memory: the packed file and the blocked read stay small as the file grows (a generous ceiling; the dict-per-row list was about 700 bytes a variant) ──────────────────────────────────
def _big_file(tmp_path: Path, n: int, name: str) -> Path:
    f = tmp_path / name
    with gzip.open(f, "wt") as fh:
        fh.write(HEAD)
        for i in range(n):
            fh.write(f"rs{i}\t{1 + i % 22}\t{1000 + i}\tA\tG\t{(i % 100) / 1000:.4f}\t0.{1 + i % 9}\t{1 + i % 22}\t{1000 + i}\trs{i}\n")
    return f


def test_a_packed_file_holds_a_variant_in_well_under_two_hundred_bytes(tmp_path):
    import tracemalloc
    n = 120_000
    f = _big_file(tmp_path, n, "PGS999998_hmPOS_GRCh37.txt.gz")
    tracemalloc.start()
    pv = P.parse_pgs_scoring_file_packed(f)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert len(pv) == n and peak / n < 200, peak / n               # the list of dicts took about 700 bytes a variant


def test_the_blocked_coordinate_read_peaks_at_a_few_blocks_not_the_whole_file(tmp_path, monkeypatch):
    import tracemalloc

    from risk import pgs_grch37_reference as R
    n = 120_000
    f = _big_file(tmp_path, n, "PGS999997_hmPOS_GRCh38.txt.gz")
    monkeypatch.setattr(R, "CHUNK_ROWS", 10_000)
    tracemalloc.start()
    arrays = R._hm_coordinate_arrays(f)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert len(arrays[1]) == n and peak < 300 * n, peak / n


# ── the whole stage: peak resident memory, measured on public HG002 GRCh37 (opt in: it reads the installed store and takes minutes) ──────────────────────────────────────────────
STAGE_PEAK_GB_BOUND = 4.26         # the measured peak after the reference-step change (3.70 GB, new store, 2026-12-07; 9.09 GB before it, 13.06 GB before any change) plus about 15 percent


def test_the_expanded_pgs_stage_stays_under_its_measured_peak_on_public_hg002():
    import os
    import resource
    import subprocess
    import sys
    vcf = os.environ.get("GENOMELENS_PGS_MEMORY_VCF")
    if not vcf or not Path(vcf).is_file() or not P.PGS_DIR.exists() or not list(P.PGS_DIR.glob("*_hmPOS_GRCh37.txt.gz")):
        pytest.skip("opt in with GENOMELENS_PGS_MEMORY_VCF=<public GRCh37 callset> and an installed PGS store")
    code = f"import pandas as pd; from risk import pgs_catalog as P; P.analyze_expanded_pgs(pd.DataFrame(), 'male', {vcf!r}, 'grch37')"
    before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    subprocess.run([sys.executable, "-I", "-c", code], cwd=str(Path(__file__).resolve().parents[2]), check=True, capture_output=True, env={**os.environ, "PYTHONPATH": str(Path(__file__).resolve().parents[2])})
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    assert max(peak, before) / 1e9 < STAGE_PEAK_GB_BOUND, max(peak, before) / 1e9      # macOS reports bytes
