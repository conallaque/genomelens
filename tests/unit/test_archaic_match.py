# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The archaic-segment pack's split by sequenced archaic genome: the dataset's NMATCH and DMATCH columns (Altai Neanderthal, Altai Denisovan), 2026-12-13.

SYNTHETIC FILES ONLY. Every table here is written by this test in the layout of the published files (`<POP>.chr<N>.ND_match`: ten tab-separated columns, CHROM POS ID REF
ALT SEGMENT ALLELE SCORE NMATCH DMATCH, the match values "match", "mismatch" and "notcomp"); none is read from the real dataset. What is held:

  * POSITIVE CONTROL: the builder keeps one code per site and genome, the reader splits a person's archaic-matching alleles into the Neanderthal genome only, the Denisovan
    genome only, both, neither and not comparable, and the split equals a count made here by hand from the sites' raw values (and adds up to the headline count);
  * THE DISAGREEMENT RULE: a site whose rows give different values for a genome (two populations, or one population listing it twice) is "the files disagree", read as not
    comparable, never resolved by row order; a row that gives no value does not vote; the disagreements are counted in the table's `meta`;
  * WITHOUT THE PACK the deep-ancestry result and page are byte-for-byte what they were before the split existed (hashes taken at cab55b3, the commit before it);
  * A FORMAT-1 TABLE (the builder before the split: no match arrays) still works: the page is today's block plus ONE line that says rebuilding the table adds the split
    (hashes taken at cab55b3), and the result differs only by that key.
"""
from __future__ import annotations

import hashlib
import io
import json
import tarfile

import numpy as np
import pandas as pd
import pytest

from ancestry import archaic_pack as A
from ancestry import deep
from report.pages.ancestry import build_deep_ancestry_html
from tools.builders import build_sprime_archaic as B

_B = "ACGT"

# ── a table in the layout the format-1 builder wrote (no match arrays) ─────────

OLD_META = {"name": "sprime_archaic", "format_version": 1, "built": "2026-12-13", "tool": "tools/builders/build_sprime_archaic.py", "build": "grch37",
            "populations": ["AAA", "BBB", "CCC"], "source": {"doi": "10.17632/y7hyt83vxr.1", "license": "CC BY 4.0"},
            "citation": "Synthetic method citation (test).", "attribution": "Synthetic credit for a format-1 table (test). Changes: merged.", "transformed": True,
            "counts": {"sites": 20, "regions": 2, "conflicting_sites_dropped": 0, "sites_outside_every_region": 0}, "files": [], "extra_columns_not_read": ["DMATCH", "NMATCH"],
            "pins_note": "synthetic"}

#: (chrom, pos, ref, alt, introgressed allele 0=REF 1=ALT, region): region 0 on chromosome 3 alternates ALT- and REF-introgressed sites, region 1 on chromosome 7
OLD_SITES = ([(3, 1_000_000 + 100 * k, "A", "G", 1, 0) if k % 2 == 0 else (3, 1_000_000 + 100 * k, "C", "T", 0, 0) for k in range(12)]
             + [(7, 2_000_000 + 200 * k, "G", "A", 1, 1) for k in range(8)])
OLD_POPS = [0b011] * 12 + [0b100] * 8

#: a chip read at eighteen of the twenty sites (chromosome 3's k=11 and chromosome 7's last site are not on it); doses of the introgressed allele in the comments
OLD_PERSON_ROWS = ([(3, 1_000_000, "GG"), (3, 1_000_200, "AG"), (3, 1_000_400, "AG"), (3, 1_000_600, "AG"), (3, 1_000_800, "AA"), (3, 1_001_000, "AG"),   # 2,1,1,1,0,1
                    (3, 1_000_100, "CC"), (3, 1_000_300, "CT"), (3, 1_000_500, "CT"), (3, 1_000_700, "TT"), (3, 1_000_900, "CT")]                        # 2,1,1,0,1
                   + [(7, 2_000_000 + 200 * k, "GG") for k in range(6)] + [(7, 2_001_200, "AG")])                                                    # 0 x6, 1

# taken at cab55b3 (the commit before the split) with `deep.analyze_deep_ancestry(chip(OLD_PERSON_ROWS), build="grch37")` and `build_deep_ancestry_html` on it
NO_PACK_RESULT_SHA256 = "5d44bfe4f02e177f5e39048d51a83ad167ee296e247273aef0e169a2de07b783"
NO_PACK_HTML_SHA256 = "286800fe5081ab4efa7935283a807d625570bfd372c475441422e4a0f5ff5d3b"
FORMAT1_RESULT_SHA256 = "050d22e0829e420ae24c01e7ae87a7cea1f00736f1ce4eb733fe3d1c3aecbeed"      # with `write_format1_table` installed, MIN_SITES_READ = REGION_MIN_READ = 5
FORMAT1_HTML_SHA256 = "e6d012a62eb5f025ee754fb403ece2a5a12ff6f773ced5dd3d3345341d43b296"


def _region_arrays(chrom, pos, region, pops, score) -> dict:
    n = int(region.max()) + 1
    return {"region_chrom": np.array([chrom[region == r][0] for r in range(n)], dtype=np.int8),
            "region_start": np.array([pos[region == r].min() for r in range(n)], dtype=np.int32),
            "region_end": np.array([pos[region == r].max() for r in range(n)], dtype=np.int32),
            "region_n": np.bincount(region, minlength=n).astype(np.int32),
            "region_pops": np.array([np.bitwise_or.reduce(pops[region == r]) for r in range(n)], dtype=np.uint32),
            "region_score": np.array([score[region == r].max() for r in range(n)], dtype=np.float32)}


def write_format1_table(path) -> None:
    """The twenty synthetic sites written exactly as the format-1 builder wrote a table: a JSON `meta` string and fifteen arrays, no match arrays."""
    chrom = np.array([s[0] for s in OLD_SITES], dtype=np.int8)
    pos = np.array([s[1] for s in OLD_SITES], dtype=np.int32)
    region = np.array([s[5] for s in OLD_SITES], dtype=np.int32)
    pops = np.array(OLD_POPS, dtype=np.uint32)
    score = np.array([160_000.0 + i for i in range(len(OLD_SITES))], dtype=np.float32)
    arrays = {"chrom": chrom, "pos": pos, "ref": np.array([_B.index(s[2]) for s in OLD_SITES], dtype=np.uint8),
              "alt": np.array([_B.index(s[3]) for s in OLD_SITES], dtype=np.uint8), "intro": np.array([s[4] for s in OLD_SITES], dtype=np.int8),
              "pops": pops, "score": score, "region": region, **_region_arrays(chrom, pos, region, pops, score)}
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as fh:
        np.savez_compressed(fh, meta=np.array(json.dumps(OLD_META, sort_keys=True)), **arrays)


#: the curated-panel rows of `tests/unit/test_archaic_pack.py`'s baseline frame, so the rest of the Deep Ancestry page is drawn too
CURATED = {"rs11024102": "CC", "rs2549794": "TC", "rs35044562": "AA", "rs73921499": "TA", "rs4988235": "AA", "rs16891982": "GG", "rs1426654": "AA", "rs12913832": "AA",
           "rs1042602": "AA", "rs1805007": "CC"}


def chip(rows, build="grch37", curated=True) -> pd.DataFrame:
    """A chip frame (chromosome, position, genotype) whose table-site rows are named so they cannot be a real rsID a curated panel reads, with the curated rows (no position) first."""
    cur = CURATED if curated else {}
    df = pd.DataFrame({"chrom": pd.Series([None] * len(cur) + [str(r[0]) for r in rows], dtype=object), "pos": pd.Series([None] * len(cur) + [r[1] for r in rows], dtype=object),
                       "genotype": list(cur.values()) + [r[2] for r in rows]})
    df.index = list(cur) + [f"syn{i}" for i in range(len(rows))]
    df.attrs["build"] = build
    return df


def _hashes(da) -> tuple[str, str]:
    return (hashlib.sha256(json.dumps(da, sort_keys=True, default=str).encode()).hexdigest(), hashlib.sha256(build_deep_ancestry_html(da).encode()).hexdigest())


# ── a synthetic dataset with the match columns ─────────────────────────────────

POPS = ("AAA", "BBB", "CCC")
HEADER10 = "CHROM\tPOS\tID\tREF\tALT\tSEGMENT\tALLELE\tSCORE\tNMATCH\tDMATCH"
HEADER10_SWAPPED = "CHROM\tPOS\tID\tREF\tALT\tSEGMENT\tALLELE\tSCORE\tDMATCH\tNMATCH"      # the two match columns the other way round: read by name


def _pos(k: int) -> int:
    return 5_000_000 + 100 * k


#: k -> (ALT-introgressed A>G when 1, REF-introgressed C>T when 0, the rows that call it as (population, segment, NMATCH, DMATCH); None is a headerless row that gives no value,
#:       and "<missing>" a row cut short before its DMATCH value), with the group a person's allele there belongs to, as read by hand from those raw values, and the
#:       expected (NMATCH, DMATCH) codes: 1 match, 2 mismatch, 3 notcomp, 0 no value, 4 the files disagree
SITES = {
    0: (1, [("AAA", 1, "match", "mismatch")], "neanderthal_only", (1, 2)),
    1: (0, [("AAA", 1, "match", "mismatch")], "neanderthal_only", (1, 2)),
    2: (1, [("AAA", 1, "mismatch", "match")], "denisovan_only", (2, 1)),
    3: (0, [("BBB", 4, "mismatch", "match")], "denisovan_only", (2, 1)),
    4: (1, [("AAA", 1, "match", "match"), ("CCC", 7, "match", "match")], "both", (1, 1)),                         # two populations agree
    5: (0, [("BBB", 4, "match", "match")], "both", (1, 1)),
    6: (1, [("AAA", 1, "mismatch", "mismatch")], "neither", (2, 2)),
    7: (0, [("CCC", 7, "mismatch", "mismatch")], "neither", (2, 2)),
    8: (1, [("AAA", 1, "match", "notcomp")], "not_comparable", (1, 3)),                                           # a match beside a notcomp is not "only"
    9: (0, [("AAA", 1, "notcomp", "match")], "not_comparable", (3, 1)),
    10: (1, [("BBB", 4, "notcomp", "notcomp")], "not_comparable", (3, 3)),
    11: (1, [("AAA", 1, "match", "mismatch"), ("BBB", 4, "mismatch", "mismatch")], "not_comparable", (4, 2)),     # two populations disagree on NMATCH
    12: (0, [("AAA", 1, "match", "match"), ("AAA", 2, "match", "notcomp")], "not_comparable", (1, 4)),            # one population lists it twice, DMATCH differs
    13: (1, [("AAA", 1, "maybe", "mismatch")], "not_comparable", (0, 2)),                                         # a value the dataset does not define
    14: (1, [("AAA", 1, "notcomp", "mismatch"), ("CCC", 7, "match", "mismatch")], "not_comparable", (4, 2)),     # notcomp against match is a disagreement too
    15: (0, [("AAA", 1, "match", "mismatch"), ("CCC", 9, None, None)], "neanderthal_only", (1, 2)),              # a row with no value does not vote
    16: (1, [("CCC", 9, None, None)], "not_comparable", (0, 0)),
    17: (1, [("AAA", 1, "match", "<missing>")], "not_comparable", (1, 0)),
}
#: the person's dose of the introgressed allele at each site; k=17 is not on the chip (unread, never a zero)
DOSES = {0: 2, 1: 1, 2: 1, 3: 2, 4: 1, 5: 0, 6: 1, 7: 2, 8: 1, 9: 1, 10: 2, 11: 1, 12: 1, 13: 1, 14: 2, 15: 1, 16: 1}


def _genotype(k: int) -> str:
    alt_intro, dose = SITES[k][0], DOSES[k]
    return ("AA", "AG", "GG")[dose] if alt_intro else ("TT", "CT", "CC")[dose]      # A>G: the archaic allele is G; C>T: it is C (REF)


def _row(k: int, segment: int, n, d, swapped=False) -> str:
    ref, alt, allele = ("A", "G", 1) if SITES[k][0] else ("C", "T", 0)
    core = f"5\t{_pos(k)}\t.\t{ref}\t{alt}\t{segment}\t{allele}\t{160_000 + k}"
    if n is None:
        return core                                                                     # the eight documented columns only
    if d == "<missing>":
        return f"{core}\t{n}"
    return f"{core}\t{d}\t{n}" if swapped else f"{core}\t{n}\t{d}"


def _member(tar: tarfile.TarFile, name: str, text: str) -> None:
    data = text.encode()
    info = tarfile.TarInfo(name)
    info.size = len(data)
    tar.addfile(info, io.BytesIO(data))


def _archive(pop: str, with_match=True) -> bytes:
    rows = [(k, seg, n, d) for k, (_, calls, _, _) in SITES.items() for p, seg, n, d in calls if p == pop]
    if not with_match:                                                                  # the same calls with the eight documented columns only
        rows = [(k, seg, None, None) for k, seg, _, _ in rows]
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w:gz") as tar:
        given = [r for r in rows if r[2] is not None]
        bare = [r for r in rows if r[2] is None]
        if given:
            swapped = pop == "BBB"
            _member(tar, f"mendeley_data/{pop}.chr5.ND_match",
                    "\n".join([HEADER10_SWAPPED if swapped else HEADER10] + [_row(k, s, n, d, swapped) for k, s, n, d in given]) + "\n")
        if bare:                                                                        # no header line: the eight columns in order, so no match value
            _member(tar, f"mendeley_data/{pop}.chr5.bare", "\n".join(_row(k, s, None, None) for k, s, _, _ in bare) + "\n")
    return buf.getvalue()


def _source(tmp_path, monkeypatch, with_match=True):
    src = tmp_path / ("source" if with_match else "source8")
    src.mkdir()
    pins = {}
    for pop in POPS:
        data = _archive(pop, with_match)
        (src / f"{pop}{B.ARCHIVE_SUFFIX}").write_bytes(data)
        pins[pop] = (len(data), hashlib.sha256(data).hexdigest())
    monkeypatch.setattr(B, "SOURCE_FILES", pins)
    monkeypatch.setattr(B, "POPULATIONS", POPS)
    return src


@pytest.fixture
def table(tmp_path, monkeypatch):
    """The synthetic dataset built into a home folder's reference/archaic, installed for the reader."""
    home = tmp_path / "home"
    path = B.build(_source(tmp_path, monkeypatch), home / "reference" / "archaic", log=lambda m: None)
    assert path is not None
    monkeypatch.setenv("GENOMELENS_HOME", str(home))
    monkeypatch.setattr(A, "MIN_SITES_READ", 5)
    monkeypatch.setattr(A, "REGION_MIN_READ", 5)
    return path


def _person():
    return chip([(5, _pos(k), _genotype(k)) for k in DOSES])


def _hand_count() -> dict:
    """The split counted by hand from SITES and DOSES: no table, no code, no reader."""
    out = {g: {"n_archaic_alleles": 0, "n_sites_carrying": 0, "n_sites_read": 0} for g in A.MATCH_GROUPS}
    for k, dose in DOSES.items():
        g = out[SITES[k][2]]
        g["n_archaic_alleles"] += dose
        g["n_sites_carrying"] += dose >= 1
        g["n_sites_read"] += 1
    return out


# ── the builder ────────────────────────────────────────────────────────────────

def test_the_match_columns_are_read_by_name_only_when_asked_and_odd_values_are_counted():
    text = "\t".join(["DMATCH", "SCORE", "ALLELE", "SEGMENT", "ALT", "REF", "ID", "POS", "CHROM", "WHAT", "NMATCH"]) + "\n" + "\n".join(
        ["\t".join([d, "9", "1", "4", "G", "A", ".", str(p), "3", "q", n]) for p, n, d in ((77, "match", "notcomp"), (78, "MISMATCH ", "match"), (79, "maybe", ""))]) + "\n"
    rows, st = B.parse_score_table(text, match=True)
    assert rows == [(3, 77, "A", "G", "4", 1, 9.0, 1, 3), (3, 78, "A", "G", "4", 1, 9.0, 2, 1), (3, 79, "A", "G", "4", 1, 9.0, 0, 0)]
    assert st["match_columns"] == ["NMATCH", "DMATCH"] and st["extra_columns"] == ["WHAT"] and st["match_values_unread"] == 2
    plain, st0 = B.parse_score_table(text)
    assert [r[:7] for r in rows] == plain and st0["extra_columns"] == ["DMATCH", "WHAT", "NMATCH"] and st0["match_columns"] == [], "not asked: not read, listed as extra"
    bare, st8 = B.parse_score_table("3\t77\t.\tA\tG\t4\t1\t9\n", match=True)
    assert bare == [(3, 77, "A", "G", "4", 1, 9.0, 0, 0)] and st8["match_values_unread"] == 0, "no header: no name to read a match column by, so no value (not an odd one)"


def test_the_codes_are_taken_over_every_row_and_files_that_disagree_are_not_comparable():
    key = ["chrom", "pos", "ref", "alt"]
    rows = pd.DataFrame({"chrom": [1] * 7, "pos": [10, 10, 20, 20, 30, 30, 40], "ref": [0] * 7, "alt": [2] * 7,
                         "nmatch": [1, 1, 1, 2, 3, 0, 0], "dmatch": [2, 2, 3, 3, 1, 1, 0]})
    sites = pd.DataFrame({"chrom": [1, 1, 1, 1, 1], "pos": [10, 20, 30, 40, 50], "ref": [0] * 5, "alt": [2] * 5})
    got = B.match_codes(rows, sites[key])
    assert got["nmatch"].tolist() == [1, B.FILES_DISAGREE, 3, 0, 0] and got["dmatch"].tolist() == [2, 3, 1, 0, 0]
    assert got["nmatch"].dtype == np.uint8 and B.MATCH_CODES[B.FILES_DISAGREE] == "the files disagree"


def test_the_builder_keeps_one_code_per_site_and_genome_and_counts_what_it_did(table):
    with np.load(table, allow_pickle=False) as z:
        meta = json.loads(str(z["meta"]))
        pos, nmatch, dmatch = z["pos"], z["nmatch"], z["dmatch"]
    assert meta["format_version"] == 2 == B.FORMAT_VERSION and len(pos) == len(SITES) == 18
    assert meta["counts"] == {"sites": 18, "regions": 1, "conflicting_sites_dropped": 0, "sites_outside_every_region": 0}, "the split adds no key to the merge's counts"
    for k, (_, _, _, codes) in SITES.items():
        i = int(np.flatnonzero(pos == _pos(k))[0])
        assert (int(nmatch[i]), int(dmatch[i])) == codes, k
    m = meta["match"]
    assert m["sites_by_code"]["nmatch"] == {"not given": 2, "match": 8, "mismatch": 4, "notcomp": 2, "the files disagree": 2}
    assert m["sites_by_code"]["dmatch"] == {"not given": 2, "match": 5, "mismatch": 8, "notcomp": 2, "the files disagree": 1}
    assert m["tables_read"] == 4 and m["tables_with_column"] == {"NMATCH": 3, "DMATCH": 3} and m["values_unread"] == 2, "the headerless table names no column; 'maybe' and a cut row"
    assert sum(m["sites_by_pair"].values()) == 18 and m["sites_by_pair"]["match / mismatch"] == 3
    assert m["columns"]["NMATCH"]["archaic_genome"] == "Altai Neanderthal" and m["columns"]["DMATCH"]["archaic_genome"] == "Altai Denisovan"
    assert set(m["definitions"]) == {"match", "mismatch", "notcomp"} and "disagree" in m["rule"] and meta["extra_columns_not_read"] == []
    assert "NMATCH and DMATCH" in meta["attribution"] and "not comparable" in meta["attribution"] and "Changes:" in meta["attribution"] and "CC BY 4.0" in meta["attribution"]


def test_the_disagreement_rule_never_picks_a_value_by_row_order(tmp_path, monkeypatch):
    """The same two disagreeing rows in either order give the same code, and a population that lists a site twice is not reduced to its first row first."""
    def build_with(order):
        sub = tmp_path / order
        sub.mkdir()
        rows = [_row(11, 1, "match", "mismatch"), _row(11, 2, "mismatch", "mismatch")]
        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as tar:
            _member(tar, "AAA.chr5.ND_match", "\n".join([HEADER10, *(rows if order == "ab" else rows[::-1])]) + "\n")
        (sub / f"AAA{B.ARCHIVE_SUFFIX}").write_bytes(buf.getvalue())
        monkeypatch.setattr(B, "SOURCE_FILES", {"AAA": (len(buf.getvalue()), hashlib.sha256(buf.getvalue()).hexdigest())})
        monkeypatch.setattr(B, "POPULATIONS", ("AAA",))
        with np.load(B.build(sub, sub / "out", log=lambda m: None), allow_pickle=False) as z:
            return int(z["nmatch"][0]), int(z["dmatch"][0]), json.loads(str(z["meta"]))["match"]["sites_by_code"]["nmatch"]["the files disagree"]
    assert build_with("ab") == build_with("ba") == (B.FILES_DISAGREE, B.MISMATCH, 1)


def test_files_without_the_match_columns_build_a_table_that_says_so(tmp_path, monkeypatch):
    home = tmp_path / "home"
    path = B.build(_source(tmp_path, monkeypatch, with_match=False), home / "reference" / "archaic", log=lambda m: None)
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z["meta"]))
        assert not z["nmatch"].any() and not z["dmatch"].any()
    assert meta["match"]["tables_with_column"] == {"NMATCH": 0, "DMATCH": 0} and meta["match"]["values_unread"] == 0
    monkeypatch.setenv("GENOMELENS_HOME", str(home))
    monkeypatch.setattr(A, "MIN_SITES_READ", 5)
    r = A.analyze(_person())
    assert r["available"] and r["genome_match"] == {"available": False, "reason": A.NO_COLUMNS_NOTE}
    da = deep.analyze_deep_ancestry(_person(), build="grch37")
    html = build_deep_ancestry_html(da)
    assert "have no NMATCH or DMATCH column" in html and "Which sequenced archaic genome" not in html and "so a call does not say" in html


# ── the split for a person ─────────────────────────────────────────────────────

def test_positive_control_the_split_equals_a_count_made_by_hand_and_adds_up_to_the_total(table):
    r = A.analyze(_person())
    assert r["available"] and r["n_sites_in_table"] == 18 and r["n_sites_read"] == 17, "k=17 is not on the chip: unread, not a zero"
    gm = r["genome_match"]
    assert gm["available"] and gm["n_sites_read"] == 17 and gm["groups"] == _hand_count()
    assert gm["groups"]["neanderthal_only"] == {"n_archaic_alleles": 4, "n_sites_carrying": 3, "n_sites_read": 3}, "k=0 (2), k=1 REF-introgressed (1), k=15 (1)"
    assert gm["groups"]["not_comparable"]["n_archaic_alleles"] == 10 and gm["groups"]["both"]["n_archaic_alleles"] == 1
    assert sum(g["n_archaic_alleles"] for g in gm["groups"].values()) == r["n_archaic_alleles"] == sum(DOSES.values()) == 21
    assert sum(g["n_sites_read"] for g in gm["groups"].values()) == r["n_sites_read"]
    assert sum(g["n_sites_carrying"] for g in gm["groups"].values()) == r["n_sites_carrying"]
    assert gm["archaic_genomes"] == {"NMATCH": "Altai Neanderthal", "DMATCH": "Altai Denisovan"}


def test_the_page_shows_the_split_says_what_a_match_means_and_keeps_every_caveat(table):
    da = deep.analyze_deep_ancestry(_person(), build="grch37")
    html = build_deep_ancestry_html(da)
    flat = " ".join(html.split())
    for label, alleles, sites in (("The Altai Neanderthal genome only", 4, 3), ("The Altai Denisovan genome only", 3, 2), ("Both genomes", 1, 2),
                                  ("Neither, or not comparable", 13, 10)):
        assert f"<td>{label}</td><td>{alleles}</td><td>{sites}</td>" in html, label
    assert "of the 13 alleles in that row, 3 match neither genome" in flat
    assert "over the 17 sites read and add up to the 21 above" in flat and ">21<" in html
    assert "A match means the sequenced archaic genome carries the same allele at that site" in flat and '"notcomp"' in flat
    assert "not by itself proof of which archaic population an allele came from" in flat
    assert "the dataset then compared each called allele with two sequenced archaic genomes" in flat and "so a call does not say" not in flat
    for must in ("doi:10.17632/y7hyt83vxr.1", "CC BY 4.0", "Changes:", "NMATCH and DMATCH", "population-history information only", "ranks no group",
                 "not an ancestry percentage", "not comparable between files", "GRCh37 coordinates"):
        assert must in flat.replace("&quot;", '"'), must
    block = html.split("Archaic-Segment Markers")[1].split("<h3")[0].lower()
    for never in ("percentile", "higher than", "lower than", "most archaic", "risk", "$", "trait of", "disease", "health risk"):
        assert never not in block, never
    split = html.split("Which sequenced archaic genome carries the same allele")[1].split("A shared allele is not")[0]
    assert "%" not in split, "counts only: no share that reads as an ancestry percentage"


def test_every_pair_of_codes_falls_in_exactly_one_group():
    codes = range(5)
    n = np.array([a for a in codes for _ in codes], dtype=np.uint8)
    d = np.array([b for _ in codes for b in codes], dtype=np.uint8)
    got = {(int(a), int(b)): A.MATCH_GROUPS[g] for a, b, g in zip(n, d, A.match_group(n, d), strict=True)}
    want = {(1, 2): "neanderthal_only", (2, 1): "denisovan_only", (1, 1): "both", (2, 2): "neither"}
    assert got == {pair: want.get(pair, "not_comparable") for pair in got} and len(got) == 25


def test_the_build_log_names_the_match_codes_it_kept(tmp_path, monkeypatch):
    lines: list[str] = []
    assert B.build(_source(tmp_path, monkeypatch), tmp_path / "out", log=lines.append) is not None
    n_line = next(ln for ln in lines if ln.strip().startswith("NMATCH"))
    assert "Altai Neanderthal" in n_line and "match 8, mismatch 4, notcomp 2, not given 2" in n_line and "disagree at 2 site(s)" in n_line


# ── without the pack, and with a format-1 table ────────────────────────────────

def test_without_the_pack_the_result_and_the_page_are_byte_identical(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    da = deep.analyze_deep_ancestry(chip(OLD_PERSON_ROWS), build="grch37")
    assert "archaic_sprime" not in da and _hashes(da) == (NO_PACK_RESULT_SHA256, NO_PACK_HTML_SHA256)


def test_a_format1_table_still_works_and_adds_one_line_that_says_rebuilding_adds_the_split(tmp_path, monkeypatch):
    write_format1_table(tmp_path / "reference" / "archaic" / A.PACK_NAME)
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    monkeypatch.setattr(A, "MIN_SITES_READ", 5)
    monkeypatch.setattr(A, "REGION_MIN_READ", 5)
    assert A.load().nmatch is None
    da = deep.analyze_deep_ancestry(chip(OLD_PERSON_ROWS), build="grch37")
    html = build_deep_ancestry_html(da)
    lines = html.split("\n")
    note = [i for i, ln in enumerate(lines) if "Rebuilding it" in ln]
    assert len(note) == 1, "one line"
    assert "--archaic-from" in lines[note[0]] and "Altai Neanderthal and Altai Denisovan" in lines[note[0]]
    del lines[note[0]]
    assert hashlib.sha256("\n".join(lines).encode()).hexdigest() == FORMAT1_HTML_SHA256, "the rest is today's page, byte for byte"
    assert da["archaic_sprime"].pop("genome_match") == {"available": False, "reason": A.REBUILD_NOTE}
    assert _hashes(da)[0] == FORMAT1_RESULT_SHA256, "the result differs only by that key"


def test_a_rebuilt_table_replaces_the_note_with_the_split(table, tmp_path):
    """The same person over the format-2 table: the note is gone and the split is there."""
    html = build_deep_ancestry_html(deep.analyze_deep_ancestry(_person(), build="grch37"))
    assert "Rebuilding it" not in html and "Which sequenced archaic genome carries the same allele" in html
