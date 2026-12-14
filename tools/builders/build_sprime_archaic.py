#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the optional archaic-ancestry table from the published Sprime calls (Browning et al. 2018). Optional pack, local only.

SOURCE. "Sprime results for 1000 Genomes non-African populations and SGDP Papuans", Mendeley Data V1, doi:10.17632/y7hyt83vxr.1, deposited by Sharon
Browning (University of Washington), license CC BY 4.0 (the dataset's own license field). Twenty per-population archives, `<POP>_sprime_results.tar.gz`, 49.5 MB
in all. The method is Browning SR, Browning BL, Zhou Y, Tucci S, Akey JM, Cell 2018;173:53-61 (doi:10.1016/j.cell.2018.02.031); the Sprime program is Apache-2.0.
The coordinates are GRCh37 (the 1000 Genomes phase 3 release).

THE DOWNLOAD IS MANUAL. The dataset's file URLs sit behind the host's bot challenge (an HTTP 403 with `cf-mitigated: challenge`), which no installer should try to get
past, so `setup.py --archaic` does not fetch anything: a person downloads the files in a browser from the dataset page (its "Download All" button gives one zip) and points the
installer at the folder or the zip. Each archive is checked against the size and SHA-256 the dataset's public listing records for it, so another file, or a damaged one, is
refused. THOSE PINS WERE READ FROM THE LISTING (the host's public API, 2026-12-13), NOT FROM A DOWNLOAD: the first successful build is also the first check of them. A build
from the downloaded files on 2026-12-13 matched all twenty.

WHAT THE FILES HOLD (as the Sprime documentation states): a tab-delimited score table with CHROM, POS, ID, REF, ALT, SEGMENT, ALLELE, SCORE, one row per variant in an
introgressed segment whose score reached the program's threshold; ALLELE is the putative introgressed allele (an index into REF then the ALT alleles). Columns are read
BY NAME from a header line when there is one (a headerless file must have the eight columns in that order); any other column is recorded by name in the table's `meta` and
not read, because its meaning was not seen. Nothing here is guessed: a file that is not that table is reported and skipped, and a build that reads no row writes nothing.

THE MATCH COLUMNS. The dataset's files (`<POP>.chr<N>.ND_match`, read 2026-12-13) carry two more columns, which its README describes: NMATCH and DMATCH, whether the Altai
Neanderthal genome (NMATCH) and the Altai Denisovan genome (DMATCH) carry the putatively archaic allele at the site, as "match" (it carries that allele), "mismatch" (it does
not) or "notcomp" (the archaic genome is filtered there for potential quality issues). They are read by name, from a header line only; a missing value, or one that is not of those three, is stored as
"not given" and counted. Each site keeps one code per genome (`MATCH_CODES`). The populations' files give the same value for a site in the published data (none disagree), but
the rule is written down: a site's value is the one every row that gives a value agrees on (a row that gives none does not count), and a site whose rows give different values,
in two populations or twice in one, is stored as "the files disagree", read as not comparable for that genome, and counted.

WHAT IS KEPT. Autosomal single-nucleotide variants only; strand-ambiguous sites (A/T, C/G) are dropped, as `ancestry/pc_panel.py` drops them, because a file on the other strand
cannot be told apart; a site two populations call with different introgressed alleles is dropped and counted. The twenty populations are merged by site: one row per site with the
introgressed allele, a bit mask of the populations that called it, the highest segment score and its two match codes. Each population's segments are the first and last kept variant
of each SEGMENT index; the union of overlapping segments is a region, and each site carries its region's number (`ancestry/archaic_pack.py` reports a person's alleles per region
and splits them by the match codes).

OUTPUT. `reference/archaic/sprime_grch37.npz` (never tracked: `reference/` is ignored) with a JSON `meta` string that names the source, its license, the attribution
the license requires and a notice that the data were transformed. It is built once, offline; nothing is sent anywhere.

    python3 -m tools.builders.build_sprime_archaic --source PATH [--out reference/archaic]
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import io
import json
import os
import sys
import tarfile
import zipfile
from collections.abc import Callable
from pathlib import Path

#: where the files are, what they are and how they are licensed (the dataset's own record, read 2026-12-13)
SOURCE = {
    "name": "Sprime results for 1000 Genomes non-African populations and SGDP Papuans",
    "depositor": "Sharon Browning (University of Washington)",
    "repository": "Mendeley Data",
    "version": 1,
    "doi": "10.17632/y7hyt83vxr.1",
    "url": "https://data.mendeley.com/datasets/y7hyt83vxr/1",
    "license": "CC BY 4.0",
    "license_url": "https://creativecommons.org/licenses/by/4.0/",
    "published": "2018-02-23",
    "build": "grch37",
}
CITATION = ("Browning SR, Browning BL, Zhou Y, Tucci S, Akey JM. Analysis of human sequence data reveals two pulses of archaic Denisovan admixture. "
            "Cell 2018;173(1):53-61, doi:10.1016/j.cell.2018.02.031, PMID 29551270")
ATTRIBUTION = ("Archaic-segment calls: Browning, Sharon (2018), \"Sprime results for 1000 Genomes non-African populations and SGDP Papuans\", Mendeley Data, V1, "
               "doi:10.17632/y7hyt83vxr.1, licensed CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). Method: " + CITATION + ". The Sprime program is Apache-2.0. "
               "Changes: GenomeLens merged the twenty per-population call files into one table of autosomal single-nucleotide sites (one row per site, with a mask of the "
               "populations that called it and the highest segment score), dropped strand-ambiguous and indel sites, and added regions made from the overlapping segments. "
               "It keeps each site's NMATCH and DMATCH values (whether the Altai Neanderthal and Altai Denisovan genomes carry the putatively archaic allele) as one code per "
               "genome, recording a site whose files give different values as not comparable for that genome. "
               "The authors do not endorse GenomeLens or this use.")

PACK_NAME = "sprime_grch37.npz"
#: 2 (2026-12-13): the table keeps the NMATCH and DMATCH codes (`nmatch`, `dmatch`); a format-1 table has neither and is still read
FORMAT_VERSION = 2

#: the twenty archives, in the order of the dataset's listing (this order is the bit order of a site's population mask), each with the size and SHA-256 the listing records
SOURCE_FILES: dict[str, tuple[int, str]] = {
    "BEB": (3547368, "2c04a24eac05346bc4ac271ece9451035237d9f8df3abe5f641f0f99b8c5d415"),
    "CDX": (2242377, "ac7336a0cb0461a979db6d0a381957c39621112f4298a55f97ba47a04666e923"),
    "CEU": (2278487, "f695e484db15d1974d0fb6bd15a3e8d769a872f2a3803908d9197a057b9472f0"),
    "CHB": (2316563, "345885d49379477ec48bb470bb8489bb339f24898db09676fcc10840e7337c05"),
    "CHS": (2222876, "c43b76dee120c1b60a9982a058e9c9ca26136c1bc7a8d349390421820133ccb4"),
    "CLM": (2423745, "958f9223eace3506b581371dd4a5259f93a4fc4cafb73751a4859530b251244a"),
    "FIN": (2325235, "447e0234213167cd50718b02354bd711d5bbd8ee74e4228d1a700bee11caaa7c"),
    "GBR": (2169187, "e3492663fbf8390c7fb6aaaea43ecc686314c65b20265506050f403cba26b8a3"),
    "GIH": (3069570, "e1c26d457bf04cab9e548b28446b7733d7ad7a61e690761ccc3ee39b1e701e48"),
    "IBS": (2299363, "cc0907d2864ab6a67f632efa0d9317e2aa9fed1e612d98bda87fcceab9348604"),
    "ITU": (3283284, "d87ed8e0690dae34f5323face6b480fe3e2824ebdba9d0b0d3c3fb7542fbab3c"),
    "JPT": (2130397, "ef92f06f7e576d6b5c5777be9192542c00a736675e374a54da8d03941f89f376"),
    "KHV": (2530128, "aa0f04475e2cba5bf54d5571b2b615d64b199019319c70f2d5220f98efb20038"),
    "MXL": (2320240, "81ab87c396c1e5db8e145e2104e985b22fc9b7be6fd531f20170efb2e7788b59"),
    "Papuans": (862218, "850402fffdf6a2805e9345664406bcf222e27ed9da3575a6babeec7248137820"),
    "PEL": (2077413, "458476a50aada2f85975834908d2967a0ea1ddaf944605fafa3b87c1c08ec030"),
    "PJL": (3288851, "578a7abbf2fed26c54c10fa9b8f840d8e08df714a5b6e1018a8ae8d4967e8f52"),
    "PUR": (2498671, "9c6613d11f60d91b0dda1a17c0018aa941f5c1ec5a7186191d160ac1a0da894a"),
    "STU": (3294560, "642602f5708b9d41e42da4c288ec26fbd082826f8373010e3cb8b02635de55bd"),
    "TSI": (2298386, "6596f7fde651092c4e2d43e5917e3c17b50ab519b49caea59136214a4f1a5723"),
}
POPULATIONS = tuple(SOURCE_FILES)
ARCHIVE_SUFFIX = "_sprime_results.tar.gz"
#: the columns the Sprime documentation names, in its order
SPRIME_COLUMNS = ("CHROM", "POS", "ID", "REF", "ALT", "SEGMENT", "ALLELE", "SCORE")
#: the dataset's two match columns (its README: the 9th and 10th), as (column, array name in the table, the archaic genome it is read against)
MATCH_COLUMNS = (("NMATCH", "nmatch", "Altai Neanderthal"), ("DMATCH", "dmatch", "Altai Denisovan"))
#: a site's match code for one archaic genome; 1 to 3 are the dataset's own values, 0 and 4 are this table's
NOT_GIVEN, MATCH, MISMATCH, NOTCOMP, FILES_DISAGREE = 0, 1, 2, 3, 4
MATCH_VALUES = {"match": MATCH, "mismatch": MISMATCH, "notcomp": NOTCOMP}
MATCH_CODES = {NOT_GIVEN: "not given", MATCH: "match", MISMATCH: "mismatch", NOTCOMP: "notcomp", FILES_DISAGREE: "the files disagree"}
#: the match values as the dataset's README defines them
MATCH_DEFINITIONS = {"match": "the archaic genome carries the putatively archaic allele", "mismatch": "the archaic genome does not carry it",
                     "notcomp": "the archaic genome is filtered at the site for potential quality issues"}
_BASES = "ACGT"
_AMBIGUOUS = {frozenset("AT"), frozenset("CG")}

Opener = Callable[[], bytes]


def _say(msg: str) -> None:
    print(f"[build_sprime_archaic] {msg}", flush=True)


def find_archives(source: Path) -> dict[str, Opener]:
    """The archives under `source` (a folder searched below, or the dataset's "Download All" zip), as {population: a function that returns the archive's bytes}.
    A name that does not match `<POP>_sprime_results.tar.gz` for one of the twenty populations is ignored; nothing is extracted to disk."""
    source = Path(source)
    found: dict[str, Opener] = {}
    if source.is_file() and zipfile.is_zipfile(source):
        zf = zipfile.ZipFile(source)
        for info in zf.infolist():
            base = Path(info.filename).name
            if base.endswith(ARCHIVE_SUFFIX) and base[:-len(ARCHIVE_SUFFIX)] in SOURCE_FILES and not info.is_dir():
                found[base[:-len(ARCHIVE_SUFFIX)]] = (lambda i=info: zf.read(i))
    elif source.is_dir():
        for p in sorted(source.rglob(f"*{ARCHIVE_SUFFIX}")):
            if p.is_file() and not p.name.startswith(".") and p.name[:-len(ARCHIVE_SUFFIX)] in SOURCE_FILES:
                found[p.name[:-len(ARCHIVE_SUFFIX)]] = (lambda q=p: q.read_bytes())
    return found


def check_archives(found: dict[str, Opener]) -> tuple[dict[str, bytes], list[str]]:
    """Each archive's bytes, checked against the pinned size and SHA-256, and the problems found (a missing population, a size or hash that is not the pinned one).
    Only archives that pass are returned."""
    good: dict[str, bytes] = {}
    problems: list[str] = []
    for pop, (size, sha) in SOURCE_FILES.items():
        if pop not in found:
            problems.append(f"{pop}{ARCHIVE_SUFFIX}: not found")
            continue
        data = found[pop]()
        if len(data) != size:
            problems.append(f"{pop}{ARCHIVE_SUFFIX}: {len(data):,} bytes, the listing records {size:,}")
        elif hashlib.sha256(data).hexdigest() != sha:
            problems.append(f"{pop}{ARCHIVE_SUFFIX}: SHA-256 is not the one the listing records ({sha})")
        else:
            good[pop] = data
    return good, problems


def _chrom(value: str) -> int | None:
    s = str(value).strip()
    s = s[3:] if s.lower().startswith("chr") else s
    return int(s) if s.isdigit() and 1 <= int(s) <= 22 else None


def parse_score_table(text: str, *, match: bool = False) -> tuple[list[tuple], dict]:
    """The rows of one Sprime score table as (chrom, pos, ref, alt, segment, intro, score) kept for the pack, and a count of what was left out and why.
    `intro` is 0 when the introgressed allele is REF and 1 when it is ALT. A header line (any line that names CHROM and POS) fixes the column order by name; without
    one the eight documented columns are read in order. A row that does not fit is counted under its reason, never guessed.

    With `match` each row also carries its NMATCH and DMATCH codes (`MATCH_CODES`), read by name from the header, and those two columns are no longer listed as extra. A table
    whose header names neither (or that has no header) gives "not given"; a value that is missing or is not "match", "mismatch" or "notcomp" is "not given" too, and counted."""
    stats = {"rows": 0, "kept": 0, "not_autosome": 0, "not_a_snv": 0, "multi_allelic": 0, "bad_allele_index": 0, "strand_ambiguous": 0, "malformed": 0, "extra_columns": [],
             "match_columns": [], "match_values_unread": 0}
    rows: list[tuple] = []
    idx = {name: i for i, name in enumerate(SPRIME_COLUMNS)}
    midx: dict[str, int] = {}                               # the match columns this table's header names (read only with `match`)
    for line in io.StringIO(text):
        line = line.rstrip("\r\n")
        if not line.strip() or line.startswith("##"):
            continue
        fields = line.split("\t")
        upper = [f.strip().lstrip("#").upper() for f in fields]
        if "CHROM" in upper and "POS" in upper:
            if not set(SPRIME_COLUMNS) <= set(upper):
                raise ValueError("the header does not name the documented Sprime columns " + ", ".join(sorted(set(SPRIME_COLUMNS) - set(upper))) + " (it has: " + ", ".join(upper) + ")")
            idx = {name: upper.index(name) for name in SPRIME_COLUMNS}
            midx = {col: upper.index(col) for col, _, _ in MATCH_COLUMNS if match and col in upper}
            stats["extra_columns"] = [u for u in upper if u not in SPRIME_COLUMNS and u not in midx]
            stats["match_columns"] = list(midx)
            continue
        stats["rows"] += 1
        if len(fields) < len(SPRIME_COLUMNS) or max(idx.values()) >= len(fields):
            stats["malformed"] += 1
            continue
        chrom = _chrom(fields[idx["CHROM"]])
        try:
            pos = int(fields[idx["POS"]])
            allele = int(fields[idx["ALLELE"]])
            score = float(fields[idx["SCORE"]])
        except ValueError:
            stats["malformed"] += 1
            continue
        if chrom is None:
            stats["not_autosome"] += 1
            continue
        ref, alt = fields[idx["REF"]].strip().upper(), fields[idx["ALT"]].strip().upper()
        if "," in alt:
            stats["multi_allelic"] += 1
            continue
        if len(ref) != 1 or len(alt) != 1 or ref not in _BASES or alt not in _BASES or ref == alt:
            stats["not_a_snv"] += 1
            continue
        if allele not in (0, 1) or pos <= 0:
            stats["bad_allele_index"] += 1
            continue
        if frozenset((ref, alt)) in _AMBIGUOUS:
            stats["strand_ambiguous"] += 1
            continue
        row: tuple = (chrom, pos, ref, alt, fields[idx["SEGMENT"]].strip(), allele, score)
        if match:
            codes = []
            for col, _, _ in MATCH_COLUMNS:
                j = midx.get(col)
                code = MATCH_VALUES.get(fields[j].strip().lower()) if j is not None and j < len(fields) else None
                if code is None and j is not None:
                    stats["match_values_unread"] += 1
                codes.append(NOT_GIVEN if code is None else code)
            row += tuple(codes)
        rows.append(row)
        stats["kept"] += 1
    return rows, stats


def _frame(rows: list[tuple]):
    """One table's kept rows as a compact frame: chromosome and position as integers, the alleles as indexes into ACGT, the segment as a number, and the two match codes
    when the rows carry them (`parse_score_table(..., match=True)`)."""
    import numpy as np
    import pandas as pd

    code = {b: i for i, b in enumerate(_BASES)}
    seg = [r[4] for r in rows]
    try:
        seg_no = np.array([int(x) for x in seg], dtype=np.int64)
    except ValueError:                                       # a segment named by something other than a number: numbered by first appearance
        seg_no = pd.factorize(pd.Series(seg))[0].astype(np.int64)
    frame = pd.DataFrame({"chrom": np.array([r[0] for r in rows], dtype=np.int8), "pos": np.array([r[1] for r in rows], dtype=np.int32),
                          "ref": np.array([code[r[2]] for r in rows], dtype=np.uint8), "alt": np.array([code[r[3]] for r in rows], dtype=np.uint8),
                          "segment": seg_no, "intro": np.array([r[5] for r in rows], dtype=np.int8), "score": np.array([r[6] for r in rows], dtype=np.float32)})
    if rows and len(rows[0]) > 7:
        for k, (_, name, _) in enumerate(MATCH_COLUMNS):
            frame[name] = np.array([r[7 + k] for r in rows], dtype=np.uint8)
    return frame


def read_population(data: bytes) -> tuple[object, dict]:
    """All the score tables inside one population's archive, as one compact frame (columns chrom, pos, ref, alt, segment, intro, score, nmatch, dmatch; the segment index
    is made unique across the archive's tables) and the counts of what was kept and left out. The archive is read in memory, member by member, and nothing is extracted to
    disk. A member that is not a regular file, or whose lines are not a Sprime score table, is skipped (a log file is one) and its name is returned."""
    import pandas as pd

    frames = []
    total = {"files_read": 0, "files_skipped": [], "rows": 0, "kept": 0, "not_autosome": 0, "not_a_snv": 0, "multi_allelic": 0, "bad_allele_index": 0,
             "strand_ambiguous": 0, "malformed": 0, "extra_columns": [], "files_with_match_column": {col: 0 for col, _, _ in MATCH_COLUMNS}, "match_values_unread": 0}
    offset = 0
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        for m in tar:
            base = Path(m.name).name
            if not m.isfile() or base.startswith(".") or base.endswith(".log"):
                continue
            fh = tar.extractfile(m)
            if fh is None:
                continue
            text = fh.read().decode("utf-8", errors="replace")
            try:
                part, st = parse_score_table(text, match=True)
            except ValueError as exc:
                total["files_skipped"].append(f"{base}: {exc}")
                continue
            if st["rows"] == 0:
                total["files_skipped"].append(f"{base}: no score rows")
                continue
            total["files_read"] += 1
            if part:
                f = _frame(part)
                f["segment"] += offset                      # segments of different tables of one archive never share a number
                offset = int(f["segment"].max()) + 1
                frames.append(f)
            for k in ("rows", "kept", "not_autosome", "not_a_snv", "multi_allelic", "bad_allele_index", "strand_ambiguous", "malformed", "match_values_unread"):
                total[k] += st[k]
            total["extra_columns"] = sorted(set(total["extra_columns"]) | set(st["extra_columns"]))
            for col in st["match_columns"]:
                total["files_with_match_column"][col] += 1
    frame = pd.concat(frames, ignore_index=True) if frames else None
    return frame, total


def assemble(per_pop: dict[str, object]) -> tuple[dict, dict]:
    """The merged table from every population's frame (`read_population`), as arrays and the counts of the merge."""
    import numpy as np
    import pandas as pd

    frames = []
    for pop, df in per_pop.items():
        if df is not None and len(df):
            df = df.copy()
            df["bit"] = np.uint32(1 << POPULATIONS.index(pop))
            df["pop"] = np.int8(POPULATIONS.index(pop))
            for _, name, _ in MATCH_COLUMNS:
                if name not in df.columns:                  # a frame made without the match codes gives none
                    df[name] = np.uint8(NOT_GIVEN)
            frames.append(df)
    if not frames:
        raise ValueError("no Sprime row was read from any archive, so no table was made")
    allrows = pd.concat(frames, ignore_index=True)
    key = ["chrom", "pos", "ref", "alt"]
    # a site one population lists twice (in two segments) counts once for that population
    site_pop = allrows.drop_duplicates(subset=[*key, "pop"])
    conflicts = site_pop.groupby(key)["intro"].nunique()
    bad = conflicts[conflicts > 1].index
    n_conflict = len(bad)
    if n_conflict:
        drop_a = allrows.set_index(key).index.isin(bad)
        drop_s = site_pop.set_index(key).index.isin(bad)
        allrows = allrows[~drop_a].reset_index(drop=True)
        site_pop = site_pop[~drop_s].reset_index(drop=True)
    sites = site_pop.groupby(key, sort=True).agg(intro=("intro", "first"), pops=("bit", lambda s: int(np.bitwise_or.reduce(s.to_numpy()))),
                                                   score=("score", "max")).reset_index()
    match = match_codes(allrows, sites[key])           # over every row, before the one-row-per-population reduction above
    # each population's segments: the first and last kept variant of each SEGMENT index
    seg = allrows.groupby(["pop", "chrom", "segment"]).agg(start=("pos", "min"), end=("pos", "max"), score=("score", "max"), bit=("bit", "first")).reset_index()
    regions = []                                           # (chrom, start, end, pops mask, score)
    for chrom, g in seg.groupby("chrom"):
        g = g.sort_values(["start", "end"])
        cur = None
        for s, e, sc, b in zip(g["start"], g["end"], g["score"], g["bit"], strict=True):
            if cur is not None and s <= cur[2]:
                cur[2] = max(cur[2], int(e))
                cur[3] |= int(b)
                cur[4] = max(cur[4], float(sc))
            else:
                if cur is not None:
                    regions.append(tuple(cur))
                cur = [int(chrom), int(s), int(e), int(b), float(sc)]
        if cur is not None:
            regions.append(tuple(cur))
    regions.sort(key=lambda r: (r[0], r[1]))
    r_chrom = np.array([r[0] for r in regions], dtype=np.int8)
    r_start = np.array([r[1] for r in regions], dtype=np.int32)
    r_end = np.array([r[2] for r in regions], dtype=np.int32)
    r_pops = np.array([r[3] for r in regions], dtype=np.uint32)
    r_score = np.array([r[4] for r in regions], dtype=np.float32)
    # region of each site: the last region on its chromosome that starts at or before it (regions on one chromosome do not overlap)
    s_chrom = sites["chrom"].to_numpy().astype(np.int8)
    s_pos = sites["pos"].to_numpy().astype(np.int32)
    region = np.full(len(sites), -1, dtype=np.int32)
    for c in np.unique(s_chrom):
        sel = np.flatnonzero(s_chrom == c)
        ridx = np.flatnonzero(r_chrom == c)
        if len(ridx) == 0:
            continue
        j = np.searchsorted(r_start[ridx], s_pos[sel], side="right") - 1
        hit = (j >= 0) & (s_pos[sel] <= r_end[ridx][np.clip(j, 0, None)])
        region[sel[hit]] = ridx[j[hit]]
    r_n = np.bincount(region[region >= 0], minlength=len(regions)).astype(np.int32)
    arrays = {
        "chrom": s_chrom, "pos": s_pos, "ref": sites["ref"].to_numpy().astype(np.uint8), "alt": sites["alt"].to_numpy().astype(np.uint8),
        "intro": sites["intro"].to_numpy().astype(np.int8), "pops": sites["pops"].to_numpy().astype(np.uint32), "score": sites["score"].to_numpy().astype(np.float32),
        "region": region, "region_chrom": r_chrom, "region_start": r_start, "region_end": r_end, "region_n": r_n, "region_pops": r_pops, "region_score": r_score,
        **match,
    }
    counts = {"sites": len(sites), "regions": len(regions), "conflicting_sites_dropped": int(n_conflict), "sites_outside_every_region": int((region < 0).sum())}
    return arrays, counts


def match_codes(rows, site_keys) -> dict:
    """Each site's NMATCH and DMATCH code (arrays `nmatch`, `dmatch`, in the order of `site_keys`), taken over ALL of its rows: every population that calls it, and a site one
    population lists in two segments. The rule: the value every row that gives one agrees on; FILES_DISAGREE when they give different values (the site is then not comparable
    for that genome, never resolved by row order); NOT_GIVEN when no row gives one."""
    import numpy as np
    import pandas as pd

    key = list(site_keys.columns)
    where = pd.MultiIndex.from_frame(site_keys)
    out = {}
    for _, name, _ in MATCH_COLUMNS:
        given = rows.loc[rows[name] != NOT_GIVEN, [*key, name]].drop_duplicates()
        per_site = given.groupby(key, sort=False)[name]
        value = per_site.first().where(per_site.nunique() == 1, FILES_DISAGREE)
        out[name] = value.reindex(where).fillna(NOT_GIVEN).to_numpy().astype(np.uint8)
    return out


def match_summary(arrays: dict, files: list[dict]) -> dict:
    """What the table holds of the match columns, for its `meta`: the codes and the dataset's definitions, the rule for files that disagree, how many tables named each column,
    and the sites by code (per genome, and by the pair of codes)."""
    import numpy as np

    tables_with = {col: int(sum(f.get("files_with_match_column", {}).get(col, 0) for f in files)) for col, _, _ in MATCH_COLUMNS}
    n, d = (np.asarray(arrays[name]) for _, name, _ in MATCH_COLUMNS)
    pairs = {f"{MATCH_CODES[a]} / {MATCH_CODES[b]}": int(((n == a) & (d == b)).sum()) for a in MATCH_CODES for b in MATCH_CODES}
    return {
        "columns": {col: {"array": name, "archaic_genome": genome} for col, name, genome in MATCH_COLUMNS},
        "codes": {str(c): v for c, v in MATCH_CODES.items()},
        "definitions": dict(MATCH_DEFINITIONS), "definitions_from": "the dataset's README (inside its \"Download All\" zip)",
        "rule": ("a site's value is the one every row that gives a value agrees on (all populations, and a site one population lists twice); rows that give different values "
                 "make it 'the files disagree', read as not comparable for that genome; a missing value or one the dataset does not define is 'not given'"),
        "tables_read": int(sum(f.get("files_read", 0) for f in files)), "tables_with_column": tables_with,
        "values_unread": int(sum(f.get("match_values_unread", 0) for f in files)),
        "sites_by_code": {name: {MATCH_CODES[c]: int((arr == c).sum()) for c in MATCH_CODES} for (_, name, _), arr in zip(MATCH_COLUMNS, (n, d), strict=True)},
        "sites_by_pair": {k: v for k, v in pairs.items() if v},          # "NMATCH code / DMATCH code"
    }


def build(source: Path, out_dir: Path, log: Callable[[str], None] = _say, today: datetime.date | None = None) -> Path | None:
    """Read the twenty archives under `source`, check them against the pinned sizes and hashes, merge them and write `out_dir/sprime_grch37.npz`. None when a file
    is missing or is not the pinned one, or no row could be read (nothing is written then); the table appears under its name only when it is whole."""
    import numpy as np

    found = find_archives(Path(source))
    good, problems = check_archives(found)
    if problems:
        log(f"the Sprime archives are not complete or not the pinned files ({len(problems)} problem(s)); nothing was built:")
        for p in problems:
            log(f"  {p}")
        return None
    per_pop: dict[str, object] = {}
    files: list[dict] = []
    extra: set[str] = set()
    for pop in POPULATIONS:
        frame, st = read_population(good[pop])
        per_pop[pop] = frame
        extra |= set(st["extra_columns"])
        size, sha = SOURCE_FILES[pop]
        files.append({"file": pop + ARCHIVE_SUFFIX, "bytes": size, "sha256": sha, **{k: st[k] for k in ("files_read", "rows", "kept", "not_autosome", "not_a_snv", "multi_allelic",
                                                                                                   "bad_allele_index", "strand_ambiguous", "malformed", "files_with_match_column",
                                                                                                   "match_values_unread")}, "files_skipped": st["files_skipped"]})
        log(f"  {pop}: {st['rows']:,} rows read in {st['files_read']} file(s), {st['kept']:,} kept"
            + (f"; skipped {st['files_skipped']}" if st["files_skipped"] else ""))
    try:
        arrays, counts = assemble(per_pop)
    except ValueError as exc:
        log(f"ERROR: {exc}")
        return None
    match = match_summary(arrays, files)
    for col, name, genome in MATCH_COLUMNS:
        by = match["sites_by_code"][name]
        log(f"  {col} ({genome}; named in {match['tables_with_column'][col]} of {match['tables_read']} tables): "
            + ", ".join(f"{v} {by[v]:,}" for v in ("match", "mismatch", "notcomp", "not given")) + f"; the files disagree at {by[MATCH_CODES[FILES_DISAGREE]]:,} site(s)")
    meta = {"name": "sprime_archaic", "format_version": FORMAT_VERSION, "built": (today or datetime.date.today()).isoformat(), "tool": "tools/builders/build_sprime_archaic.py",
            "build": SOURCE["build"], "populations": list(POPULATIONS), "source": SOURCE, "citation": CITATION, "attribution": ATTRIBUTION,
            "transformed": True, "counts": counts, "match": match, "files": files, "extra_columns_not_read": sorted(extra),
            "pins_note": "the sizes and SHA-256 pinned in the builder were read from the dataset's public listing on 2026-12-13, not from a download"}
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / PACK_NAME
    part = out_dir / (PACK_NAME + ".part")
    with open(part, "wb") as fh:
        np.savez_compressed(fh, meta=np.array(json.dumps(meta, sort_keys=True)), **arrays)
    os.replace(part, dest)
    log(f"wrote {dest} ({dest.stat().st_size:,} bytes; {counts['sites']:,} sites, {counts['regions']:,} regions)")
    return dest


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--source", required=True, type=Path, help="a folder holding the twenty <POP>_sprime_results.tar.gz files, or the dataset's \"Download All\" zip")
    ap.add_argument("--out", type=Path, default=Path("reference") / "archaic", help="the folder the table is written to (default reference/archaic)")
    args = ap.parse_args(argv)
    return 0 if build(args.source, args.out) else 1


if __name__ == "__main__":
    sys.exit(main())
