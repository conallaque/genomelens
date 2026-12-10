# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The GRCh37 reference bases read through each score variant's GRCh38 position, vectorized (E-884, 2026-12-06).

Layer: L1 analysis (risk). Called by `risk.pgs_catalog.grch37_reference_codes` (RC7 R-01). The rules and the result are those of the per-variant loop this replaced, which is kept as the oracle in
`tests/unit/test_pgs_grch37_reference_fast_e884.py`: the GRCh38 scoring files are read once each into arrays, a key's value is its LAST panel's, a key whose rows disagree anywhere (a different
GRCh38 position or allele pair) is a clash and gets no base, and a base is accepted only when it is one of the variant's two alleles.
"""
from __future__ import annotations

import contextlib


def _first(df, *names):
    """The first of these columns that exists, else a column of empty strings; a cell counts only when non-empty, as `parse_pgs_scoring_file`'s `a or b` does."""
    import numpy as np
    out = None
    for n in names:
        col = df[n].to_numpy(dtype=object) if n in df.columns else np.full(len(df), "", dtype=object)
        out = col if out is None else np.where(out != "", out, col)
    return out


_USED = ("rsID", "hm_rsID", "rsid", "hm_chr", "chr_name", "hm_pos", "chr_position", "effect_allele", "other_allele", "hm_inferOtherAllele", "effect_weight", "OR")
CHUNK_ROWS = 250_000


def _hm_chunk_arrays(df):
    """The five arrays of one block of rows of a harmonized scoring file (every step is row by row, so blocks give what the whole file gave)."""
    import numpy as np
    import pandas as pd

    from risk import pgs_catalog as P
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


def _hm_coordinate_arrays(path):
    """What `_grch37_mapped_codes` reads of a harmonized scoring file, as arrays: (rsid, packed key or -1, position > 0, effect allele, other allele) for the rows
    `parse_pgs_scoring_file` keeps (a row whose weight is not a number is dropped). A vectorized read in place of the dict-per-row parser: the frequency fills
    that parser also does are not used here. The row rules are the parser's: `a or b` column fallbacks, an unreadable position is 0, alleles upper-cased.

    Read in blocks of `CHUNK_ROWS` rows and only the columns it uses (S1, 2026-12-07): the whole file as one frame of strings was about 10 GB for PGS020001 (6.8 million rows), the largest part of the stage's peak; the result is the same arrays."""
    import numpy as np
    import pandas as pd
    head = pd.read_csv(path, sep="\t", comment="#", dtype=str, keep_default_na=False, na_values=[], engine="c", nrows=0)
    use = [c for c in head.columns if c in _USED]
    parts: list[tuple] = []
    for df in pd.read_csv(path, sep="\t", comment="#", dtype=str, keep_default_na=False, na_values=[], engine="c", usecols=use, chunksize=CHUNK_ROWS):
        parts.append(_hm_chunk_arrays(df.fillna("")))
    if not parts:
        e = np.array([], dtype=object)
        return e, np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64), e, e
    return tuple(np.concatenate([p[i] for p in parts]) for i in range(5))


def _variant_arrays(vs):
    """The same five arrays from variant dicts `parse_pgs_scoring_file` returned."""
    import numpy as np

    from risk import pgs_catalog as P
    rsid = np.array([v["rsid"] for v in vs], dtype=object)
    pos = np.array([v["pos"] or 0 for v in vs], dtype=np.int64)
    chrom = [v["chrom"] for v in vs]
    cn = {c: P._chrom_num(c) for c in set(chrom)}
    n = np.fromiter((cn[c] for c in chrom), dtype=np.int64, count=len(chrom))
    key = np.where(n > 0, n * 1_000_000_000 + pos, -1)
    return rsid, key, pos, np.array([v["effect_allele"] for v in vs], dtype=object), np.array([v["other_allele"] for v in vs], dtype=object)


REPORT: dict = {}                              # the last mapped_codes call counts of rows with no usable other allele (E-950), for the audit


def mapped_codes(panel_variants: dict, needed_packed, fasta38):
    """GRCh37 reference bases at `needed_packed`, read through each score variant's GRCh38 position (RC7 R-01).

    The PGS Catalog harmonizes every scoring file to both builds, row for row, so the GRCh37 file's variant and the GRCh38 file's
    are the same variant (checked: the same rsID and effect allele). The GRCh38 base at its GRCh38 position is the GRCh37
    reference base unless the reference changed between the builds, which this cannot see; so a base is accepted only when it
    is one of the variant's two alleles, and a position two panels read differently gets none. 0 = no base.

    Vectorized (E-884): the rules and the result are those of the per-variant loop this replaced (kept as the oracle in
    tests/unit/test_pgs_grch37_reference_fast_e884.py): the GRCh38 files are read once each into arrays, a key's value is its LAST panel's, and a key whose rows
    disagree anywhere (a different GRCh38 position or a different allele pair) is a clash and gets no base."""
    import numpy as np

    from risk import pgs_catalog as P
    REPORT.clear()
    REPORT.update(ambiguous_rows=0, ambiguous_by_panel={}, keys_only_ambiguous=0)
    parts: list[tuple] = []
    codes: dict[str, int] = {}                 # each distinct allele string gets a small integer once, so the rows kept across panels are integers, not Python strings (S1, 2026-12-07)

    def code_of(arr):
        return np.fromiter((codes.setdefault(a, len(codes)) for a in arr.tolist()), dtype=np.int32, count=len(arr))

    for slug, vs37 in panel_variants.items():
        f38 = P.PGS_DIR / f"{P.CONDITIONS[slug]['pgs_id']}_hmPOS_GRCh38.txt.gz"
        if not f38.exists():
            continue
        r38, k38, p38, e38, o38 = _hm_coordinate_arrays(f38)
        r37, k37, p37, e37, o37 = _variant_arrays(vs37)
        if len(r38) == len(r37):
            a38 = (r38, k38, p38, e38)
            sel = np.ones(len(r37), dtype=bool)
        else:                                  # unequal row counts: pair by (rsID, effect allele), the last GRCh38 row of a pair winning
            by: dict = {}
            for i, (r, e) in enumerate(zip(r38.tolist(), e38.tolist(), strict=True)):
                if r:
                    by[(r, e)] = i
            idx = np.array([by.get((r, e), -1) for r, e in zip(r37.tolist(), e37.tolist(), strict=True)], dtype=np.int64)
            sel = idx >= 0
            take = np.where(sel, idx, 0)
            a38 = (r38[take], k38[take], p38[take], e38[take]) if len(r38) else (r37, k37, p37, e37)
            if not len(r38):
                sel = np.zeros(len(r37), dtype=bool)
        ok = sel & (p37 > 0) & (a38[2] > 0) & (r37 == a38[0]) & (e37 == a38[3]) & (k37 > 0) & (a38[1] > 0)
        if ok.any():
            ea_ok, oa_ok = e37[ok], o37[ok]
            amb = ~np.fromiter((len(a) == 1 and a in "ACGT" for a in oa_ok.tolist()), dtype=bool, count=len(oa_ok))   # no usable other allele (empty, or a list like A/C/T): E-950
            oa_pair = np.where(amb, ea_ok, oa_ok)                  # such a row allowed set is its effect allele alone
            swap = ea_ok > oa_pair             # the allele PAIR as an unordered set: (lo, hi)
            parts.append((k37[ok], a38[1][ok], code_of(np.where(swap, oa_pair, ea_ok)), code_of(np.where(swap, ea_ok, oa_pair)), amb.astype(np.uint8)))
            REPORT["ambiguous_rows"] += int(amb.sum())
            REPORT["ambiguous_by_panel"][slug] = int(amb.sum())
        del r38, k38, p38, e38, o38, r37, k37, p37, e37, o37, a38, ok
    if not parts:
        return np.zeros(len(needed_packed), dtype=np.uint8)
    k37 = np.concatenate([p[0] for p in parts])
    k38 = np.concatenate([p[1] for p in parts])
    lo_i = np.concatenate([p[2] for p in parts])
    hi_i = np.concatenate([p[3] for p in parts])
    amb = np.concatenate([p[4] for p in parts])
    del parts
    # E-950: a key is a clash when its rows put it at different GRCh38 positions (any row), or when the rows with a usable allele pair disagree on that pair.
    # A row whose other allele is missing or a list (PGS005151 inferred "A/C/T") says nothing about the pair, so it can no longer remove the base other panels rows give
    # (it was removing 603,535 of 642,446 unused rows): it counts only where no other panel has the position, and then its allowed base is its effect allele alone.
    order = np.argsort(k37, kind="stable")
    ks, k38s = k37[order], k38[order]
    pos_clash = np.unique(ks[1:][(ks[1:] == ks[:-1]) & (k38s[1:] != k38s[:-1])])
    del ks, k38s
    order = np.lexsort((amb, k37))             # by key, clean rows first within a key, panel order kept
    k37, k38, lo_i, hi_i, amb = k37[order], k38[order], lo_i[order], hi_i[order], amb[order]
    first = np.r_[True, k37[1:] != k37[:-1]]
    key_has_clean = np.repeat(amb[first] == 0, np.diff(np.r_[np.flatnonzero(first), len(k37)]))
    keep = (amb == 0) | ~key_has_clean
    REPORT["keys_only_ambiguous"] = int((first & (amb == 1)).sum())
    k37, k38, lo_i, hi_i = k37[keep], k38[keep], lo_i[keep], hi_i[keep]
    last = np.r_[k37[1:] != k37[:-1], True]    # the last row of each key
    differs = (lo_i[1:] != lo_i[:-1]) | (hi_i[1:] != hi_i[:-1])
    clash_keys = np.union1d(pos_clash, np.unique(k37[1:][(k37[1:] == k37[:-1]) & differs]))
    u37, u38, ulo, uhi = k37[last], k38[last], lo_i[last], hi_i[last]
    base_of = _codes_of(np.array(list(codes), dtype=object)) if codes else np.zeros(0, dtype=np.uint8)
    keys38 = np.unique(u38)
    ref38 = P.reference_bases(fasta38, keys38) if len(keys38) else np.zeros(0, dtype=np.uint8)
    out = np.zeros(len(needed_packed), dtype=np.uint8)
    needed = np.asarray(needed_packed, dtype=np.int64)
    at = np.searchsorted(u37, needed)
    at_c = np.minimum(at, len(u37) - 1)
    hit = (at < len(u37)) & (u37[at_c] == needed) & ~np.isin(needed, clash_keys)
    j = np.searchsorted(keys38, u38[at_c])
    code = np.where(hit, ref38[np.minimum(j, len(keys38) - 1)], 0).astype(np.uint8)
    lo_c, hi_c = base_of[ulo], base_of[uhi]
    good = hit & (code > 0) & ((code == lo_c[at_c]) | (code == hi_c[at_c]))
    out[good] = code[good]
    return out


def _codes_of(alleles):
    """A/C/G/T allele strings as their codes (1-4), anything else (an indel, an empty cell) 0."""
    import numpy as np
    import pandas as pd

    from risk import pgs_catalog as P
    return pd.Series(alleles).map(P._ALLELE_CODE).fillna(0).to_numpy(dtype=np.uint8)
