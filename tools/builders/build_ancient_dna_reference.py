#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the ancient-DNA reference tables under `data/ancient_dna/` from their public sources.

Layer: outside the product (a builder). It writes the curated tables the ancient-DNA novelty page reads
(`ancestry/ancient_dna_data.py`); nothing in a run calls it.

SOURCES
  * Allen Ancient DNA Resource (AADR) v66.p1, 1240K panel (Harvard Dataverse doi:10.7910/DVN/FFIDCW, CC0 1.0):
    the `.anno` file (per-person metadata with Y and mtDNA haplogroups), the `.snp` and `.ind` files, and the bytes of
    each person's genotype record that hold the panel markers, read from the 7.1 GB `.geno` file (datafile 13994829)
    with HTTP range requests, so the file is never downloaded whole. The genotype file is transposed packed EIGENSTRAT
    ("TGENO"): a 48-byte header, then one 308,254-byte record per person, four 2-bit genotypes per byte, high bits
    first; the value is the number of copies of the first allele the `.snp` file lists (3 = missing).
  * Present-day allele frequencies and GRCh38 alleles from the Ensembl REST API (release 116): 1000 Genomes phase 3
    CEU, GBR, FIN and IBS, and gnomAD genomes NFE. One JSON per rsID, `GET /variation/human/<rsid>?pops=1`.
  * `data/ancient_dna/y_names.tsv` (curated, read here): familiar Y-marker names the tree lists under a synonym.

THE VIKING-AGE SET (applied in this order; the counts are printed):
  1. Political Entity Denmark, Norway or Sweden and a Group ID containing "Viking" (excluding "PreViking");
  2. mean date 850-1300 BP (650-1100 CE);
  3. AADR assessment "Pass" (drops Questionable, CRITICAL and the PROVISIONAL_PASS rows of an unreviewed preprint);
  4. one row per Individual ID (the one with most 1240K SNPs hit);
  5. of each first- or second-degree pair in "Family relations", the member with fewer SNPs hit is dropped.

THE CELTIC-SPEAKING IRON AGE SET: rules 3-5 as above, applied to the rows of six groups (`CELTIC_GROUPS`): Iron Age
Britain (Group IDs England/Scotland/Wales with an Iron Age label, 850 BC-AD 400), Picts (early medieval Pictish),
Gaul (French Iron Age), Celtiberians, Hallstatt and La Tene (Group IDs naming the culture, inside its date range).
"Celtic" is a language label: these are people from places and cultures linked to Celtic speech, not a genetic group.

THE OTHER PERIODS (allele trajectories): AADR rows from Scandinavia, and from Britain, Ireland and the Isle of Man,
with assessment "Pass", a positive mean date, not Human Origins or reference data and not in either set, binned by
mean date in BP (`SCANDINAVIA_BINS`, `BRITAIN_BINS`).

Y CALLS: AADR's manual call when it gives one; else its automatic terminal-marker call placed on the engine's Y tree
(`data/y_phylogeny.tsv`) when the marker, or its synonym in `y_names.tsv`, is on the tree at or below the automatic
ISOGG call; else the automatic ISOGG call. AADR's ISOGG column often stops above the terminal marker (R-DF13 men
carry the L21 code), so the terminal marker places many men deeper.

    python -m tools.builders.build_ancient_dna_reference --aadr DIR --fetch-genotypes
    python -m tools.builders.build_ancient_dna_reference --aadr DIR --ensembl DIR [--out data/ancient_dna]
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

AADR_VERSION = "v66.p1"
ANNO, IND, SNP = "v66.p1_1240K.aadr.PUB.anno", "v66.p1_1240K.aadr.patch.PUB.ind", "v66.p1_1240K.aadr.patch.PUB.snp"
GENO_DATAFILE = "https://dataverse.harvard.edu/api/access/datafile/13994829"
NIND, NSNP, HEADER = 23089, 1233013, 48
RLEN = math.ceil(NSNP * 2 / 8)
ENSEMBL_RELEASE = "116"
GENOTYPE_CACHE = "panel_genotypes.json"     # in the --aadr folder: {genetic id: {rsid: 2-bit code}}

# The marker panel. Plus-strand GRCh38 alleles, checked against Ensembl's record and data/dbsnp_alleles.tsv by
# `ancestry.ancient_dna_data.validate_markers`. Only "trait" markers are read from the reader's genome. "history"
# markers sit near diet or immune genes and "medical" markers carry a known health association (MC1R red-hair
# alleles and melanoma, HFE C282Y and hemochromatosis): both are shown as population history only, never as anyone's
# genotype.
MARKERS = [
    # rsid, gene, trait, category, effect allele, other allele, evidence, sources
    ("rs4988235", "MCM6/LCT", "Lactase persistence (digesting milk as an adult)", "trait", "A", "G",
     "Strongest selection signal in ancient Europeans; appreciable frequency only in the last ~4,000 years.",
     "Enattah 2002; Mathieson 2015; Margaryan 2020; Patterson 2022; Irving-Pease 2024"),
    ("rs12913832", "HERC2", "Blue eyes", "trait", "G", "A",
     "Blue-eye allele common in Mesolithic hunter-gatherers; selection evidence in ancient Europeans.",
     "Eiberg 2008; Mathieson 2015; Ju & Mathieson 2021"),
    ("rs16891982", "SLC45A2", "Lighter skin (SLC45A2)", "trait", "G", "C",
     "Second-strongest selection signal in ancient Europeans; rose to near fixation.",
     "Graf 2005; Mathieson 2015; Irving-Pease 2024"),
    ("rs1426654", "SLC24A5", "Lighter skin (SLC24A5)", "trait", "A", "G",
     "Brought to high frequency by Neolithic farmer migration.",
     "Lamason 2005; Mathieson 2015"),
    ("rs12203592", "IRF4", "Freckles", "trait", "T", "C",
     "Allele much more common in hunter-gatherers than in later Europeans (an ancestry effect).",
     "Han 2008; Praetorius 2013; Ju & Mathieson 2021"),
    ("rs12821256", "KITLG", "Blond hair", "trait", "C", "T",
     "Regulatory variant behind classic blond hair; no clear selection signal in ancient time series.",
     "Sulem 2007; Guenther 2014; Ju & Mathieson 2021"),
    ("rs1805007", "MC1R", "Red hair (MC1R R151C)", "medical", "T", "C",
     "The commonest strong red-hair allele in Britain today (about 1 in 10 chromosomes); not on the ancient-DNA "
     "capture panel.",
     "Morgan 2018; Raimondi 2008"),
    ("rs1805008", "MC1R", "Red hair (MC1R R160W)", "medical", "T", "C",
     "One of the strong red-hair alleles; no evidence of positive selection at MC1R in ancient Europeans.",
     "Duffy 2004; Morgan 2018; Ju & Mathieson 2021"),
    ("rs1805009", "MC1R", "Red hair (MC1R D294H)", "medical", "C", "G",
     "One of the strong red-hair alleles; no evidence of positive selection at MC1R in ancient Europeans.",
     "Duffy 2004; Morgan 2018; Ju & Mathieson 2021"),
    ("rs1800562", "HFE", "Iron-overload gene (HFE C282Y)", "medical", "A", "G",
     "The main hemochromatosis allele; already in Ireland about 2000 BC and favored by selection about 5,000 to "
     "2,000 years ago; most common in Ireland today.",
     "Merryweather-Clarke 1997; Cassidy 2016; Akbari 2026"),
    ("rs174546", "FADS1", "Fatty-acid metabolism (FADS1)", "history", "C", "T",
     "Selection at the FADS cluster in Europe; C is the derived allele of the selected haplotype.",
     "Mathieson 2015; Buckley 2017; Irving-Pease 2024"),
    ("rs7940244", "DHCR7/NADSYN1", "Vitamin D region (DHCR7/NADSYN1)", "history", "C", "T",
     "Selection candidate in ancient Europeans; highly differentiated among Northern European populations.",
     "Mathieson 2015"),
    ("rs1050152", "SLC22A4", "Ergothioneine transporter (SLC22A4 L503F)", "history", "T", "C",
     "Long-proposed selection target that reached high frequency only relatively recently.",
     "Mathieson 2015"),
    ("rs2549794", "ERAP2", "Immune gene ERAP2", "history", "C", "T",
     "Proposed Black Death selection in London and Denmark (allele C); the statistical evidence is contested.",
     "Klunk 2022; Barton 2023; Vilgalys 2023"),
]
PRESENT_DAY = {"pd_ceu": "1000GENOMES:phase_3:CEU", "pd_gbr": "1000GENOMES:phase_3:GBR",
               "pd_fin": "1000GENOMES:phase_3:FIN", "pd_ibs": "1000GENOMES:phase_3:IBS", "pd_gnomad_nfe": "gnomADg:nfe"}

SCANDINAVIA = ("Denmark", "Norway", "Sweden")
BRITAIN_IRELAND = ("United Kingdom", "Ireland", "Isle of Man")
SCANDINAVIA_BINS = (("Mesolithic", 6000, 20000), ("Neolithic", 4000, 6000), ("Bronze Age", 2500, 4000),
                    ("Iron Age", 1300, 2500), ("Medieval", 400, 850))
SCANDINAVIA_ORDER = ("Mesolithic", "Neolithic", "Bronze Age", "Iron Age", "Viking Age", "Medieval")
BRITAIN_BINS = (("Mesolithic", 6000, 20000), ("Neolithic", 4450, 6000), ("Beaker and Early Bronze Age", 3450, 4450),
                ("Middle and Late Bronze Age", 2750, 3450), ("Iron Age", 1900, 2750), ("Roman", 1550, 1900),
                ("Early medieval", 1000, 1550), ("Medieval", 400, 1000))
BRITAIN_ORDER = tuple(name for name, *_ in BRITAIN_BINS)
# subgroup, Political Entities, Group ID pattern, mean date range in BP (inclusive)
CELTIC_GROUPS = (
    ("Iron Age Britain", ("United Kingdom",), r"^(England|Scotland|Wales)_(?:.*_)?(EIA|MIA|LIA|IA)(?:[_-]|$)",
     1550, 2800),
    ("Picts", ("United Kingdom",), r"Pictish", 1300, 1700),
    ("Gaul", ("France",), r"_IA(?:[_-]|$)", 1900, 2800),
    ("Celtiberians", ("Spain",), r"CeltIberian", 1900, 2800),
    ("La Tene", ("Austria", "Czechia", "Germany", "Hungary", "Slovakia", "Switzerland"), r"LaTene|_IA_Celt",
     1900, 2500),
    ("Hallstatt", ("Austria", "Czechia", "Germany", "Hungary", "Switzerland"), r"Hallstatt", 2350, 2950),
)

# AADR .anno columns (0-based), from the v66.p1 header.
GID, IID, PUB, DOI, REPO, BP, FULLDATE, GROUP, LOC = 0, 2, 6, 7, 8, 10, 12, 14, 15
COUNTRY, SEX, FAMILY, SNPS1240 = 16, 30, 31, 26
YTERM, YISOGG, YMANUAL, MT, ASSESS = 34, 35, 36, 38, 47

ON_PANEL = [m[0] for m in MARKERS if m[0] != "rs1805007"]       # R151C is not on the 1240K capture panel
PEOPLE_COLUMNS = ["genetic_id", "subgroup", "country", "group_id", "locality", "date_mean_bp", "date", "publication",
                  "doi", "data_repository", "molecular_sex", "y_call", "y_call_basis", "y_terminal", "mt_call",
                  *ON_PANEL]
MARKER_COLUMNS = ["rsid", "gene", "trait", "category", "chrom", "pos_grch38", "ref_grch38", "ensembl_alleles",
                  "effect_allele", "other_allele", "on_1240k", *PRESENT_DAY, "evidence", "sources",
                  "present_day_source"]
PERIOD_COLUMNS = ["genetic_id", "period", "country", "group_id", "date_mean_bp", "publication"]
TIMELINE_COLUMNS = ["region", "rsid", "period", "start_ce", "end_ce", "mean_ce", "n_people", "effect_reads", "reads"]


def _f(row: list[str], i: int) -> str:
    return row[i].strip() if i < len(row) else ""


def _number(text: str) -> float:
    try:
        return float(text)
    except ValueError:
        return float("nan")


def _anno(aadr: Path) -> list[list[str]]:
    return list(csv.reader(open(aadr / ANNO, encoding="utf-8", errors="replace"), delimiter="\t"))[1:]


def _dedupe_and_unrelate(kept: list[list[str]], log: dict) -> list[list[str]]:
    """Rules 4 and 5: one row per Individual ID, then one of each first- or second-degree pair."""
    best: dict[str, list[str]] = {}
    for r in kept:
        key = _f(r, IID)
        if key in best:
            log["duplicate_individual"] = log.get("duplicate_individual", 0) + 1
            if _number(_f(r, SNPS1240)) <= _number(_f(best[key], SNPS1240)):
                continue
        best[key] = r
    kept = sorted(best.values(), key=lambda r: -_number(_f(r, SNPS1240)))
    present, dropped = {_f(r, IID) for r in kept}, set()
    for r in kept:
        me = _f(r, IID)
        if me in dropped:
            continue
        for rel in _f(r, FAMILY).split(","):
            m = re.match(r"\s*[12](?:\.\d)?d:([^:]+):([^:\s]+)", rel)
            if not m:
                continue
            other = m.group(2) if m.group(1) == me else m.group(1) if m.group(2) == me else None
            if other and other in present and other != me:
                dropped.add(other)
    log["close_relative"] = len(dropped)
    return sorted((r for r in kept if _f(r, IID) not in dropped), key=lambda r: _f(r, GID))


def viking_rows(rows: list[list[str]]) -> tuple[list[list[str]], dict[str, int]]:
    """The Viking-age set (rules 1-5 in the module docstring) and how many rows each rule removed."""
    log = {"viking_labelled": 0, "date_outside_650_1100_ce": 0, "assessment_not_pass": 0,
           "duplicate_individual": 0, "close_relative": 0}
    kept = []
    for r in rows:
        if _f(r, COUNTRY) not in SCANDINAVIA:
            continue
        group = _f(r, GROUP).lower()
        if "viking" not in group or "previking" in group:
            continue
        log["viking_labelled"] += 1
        if not 850 <= _number(_f(r, BP)) <= 1300:
            log["date_outside_650_1100_ce"] += 1
        elif not _f(r, ASSESS).startswith("Pass"):
            log["assessment_not_pass"] += 1
        else:
            kept.append(r)
    return _dedupe_and_unrelate(kept, log), log


def celtic_subgroup(row: list[str]) -> str | None:
    """The Celtic-speaking group an AADR row belongs to, or None (first match in `CELTIC_GROUPS`)."""
    bp = _number(_f(row, BP))
    for name, countries, pattern, lo, hi in CELTIC_GROUPS:
        if _f(row, COUNTRY) in countries and re.search(pattern, _f(row, GROUP)) and lo <= bp <= hi:
            return name
    return None


def celtic_rows(rows: list[list[str]]) -> tuple[list[list[str]], dict[str, int]]:
    log = {"celtic_labelled": 0, "assessment_not_pass": 0, "duplicate_individual": 0, "close_relative": 0}
    kept = []
    for r in rows:
        if celtic_subgroup(r) is None:
            continue
        log["celtic_labelled"] += 1
        if not _f(r, ASSESS).startswith("Pass"):
            log["assessment_not_pass"] += 1
        else:
            kept.append(r)
    return _dedupe_and_unrelate(kept, log), log


def period_rows(rows: list[list[str]], countries: tuple[str, ...], bins, exclude: set[str]) -> dict[str, list]:
    """AADR rows from `countries` outside both sets, binned by mean date."""
    out: dict[str, list[list[str]]] = {name: [] for name, *_ in bins}
    for r in rows:
        if (_f(r, COUNTRY) not in countries or not _f(r, ASSESS).startswith("Pass")
                or _f(r, GID).endswith((".HO", ".REF")) or _f(r, GID) in exclude):
            continue
        bp = _number(_f(r, BP))
        for name, lo, hi in bins:
            if bp > 0 and lo <= bp < hi:
                out[name].append(r)
                break
    return {k: sorted(v, key=lambda r: _f(r, GID)) for k, v in out.items()}


def _y_names() -> dict[str, str]:
    """Familiar marker name -> engine tree clade, for markers the tree lists under a synonym."""
    path = ROOT / "data" / "ancient_dna" / "y_names.tsv"
    with open(path, newline="") as fh:
        return {r["name"]: r["clade"] for r in csv.DictReader(fh, delimiter="\t")}


def _tree_index() -> dict[str, str]:
    from core.y_phylogeny import markers_by_clade

    out: dict[str, str] = {}
    for clade, markers in markers_by_clade().items():
        for name, *_ in markers:
            out.setdefault(name, clade)
    return out


def y_call(row: list[str], tree: dict[str, str], names: dict[str, str]) -> tuple[str, str]:
    """The Y call used and its basis (see the module docstring).

    An automatic call whose terminal-mutation letter disagrees with its ISOGG letter (two automatic calls that
    contradict each other) is dropped as unreliable.
    """
    manual = _f(row, YMANUAL)
    if manual and manual != ".." and not manual.startswith("n/a"):
        return manual, "manual"
    isogg, terminal = _f(row, YISOGG), _f(row, YTERM)
    if not isogg or isogg == ".." or isogg.startswith("n/a"):
        return "", "none"
    letter = terminal.split("-")[0][:1] if terminal and terminal != ".." else ""
    if letter and terminal not in ("BT", "CT", "F") and isogg[:1] != letter:
        return "", "conflicting automatic calls"
    marker = terminal.split("-", 1)[1].split()[0] if "-" in terminal else ""
    placed = names.get(marker) or tree.get(marker)
    base = isogg.rstrip("~")
    if placed and placed != base and placed.startswith(base):
        return placed, "automatic terminal marker"
    return isogg, "automatic"


def snp_index(aadr: Path, rsids) -> dict[str, tuple[int, str, str]]:
    """rsid -> (0-based row in the .snp file, first allele, second allele)."""
    want, out = set(rsids), {}
    with open(aadr / SNP) as fh:
        for i, line in enumerate(fh):
            parts = line.split()
            if parts[0] in want:
                out[parts[0]] = (i, parts[4], parts[5])
    missing = want - set(out)
    if missing:
        raise SystemExit(f"not on the AADR 1240K panel: {sorted(missing)}")
    return out


def _geno_url() -> tuple[str, str]:
    """Dataverse answers the datafile request with a 303 to a signed storage URL that honors byte ranges."""
    import http.client
    import urllib.parse

    first = urllib.parse.urlsplit(GENO_DATAFILE)
    dv = http.client.HTTPSConnection(first.netloc, timeout=60)
    dv.request("GET", first.path)
    redirect = dv.getresponse()
    location = redirect.getheader("Location")
    redirect.read()
    if redirect.status not in (302, 303) or not location:
        raise SystemExit(f"Dataverse answered {redirect.status} without a download location")
    url = urllib.parse.urlsplit(location)
    return url.netloc, url.path + ("?" + url.query if url.query else "")


def _byte_spans(indices: list[int], gap: int = 12_000) -> list[tuple[int, int]]:
    """Record byte offsets holding the panel markers, merged into inclusive spans."""
    spans: list[list[int]] = []
    for b in sorted({j // 4 for j in indices}):
        if spans and b - spans[-1][1] <= gap:
            spans[-1][1] = b
        else:
            spans.append([b, b])
    return [(a, b) for a, b in spans]


def fetch_genotypes(aadr: Path, ids: list[str], index: dict[str, tuple[int, str, str]], workers: int = 12) -> None:
    """Range-read, for each person in `ids` not yet cached, the record bytes holding the panel markers.

    The 2-bit genotype codes go to `<aadr>/panel_genotypes.json`. A person whose whole record an earlier version of
    this builder fetched (`refset_records`, `period_records`) is filled from that file without a download.
    """
    import http.client
    import threading
    from concurrent.futures import ThreadPoolExecutor

    cache_path = aadr / GENOTYPE_CACHE
    cache: dict[str, dict[str, int]] = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    for prefix in ("refset_records", "period_records"):
        meta_path = aadr / f"{prefix}.json"
        if meta_path.exists():
            meta = json.loads(meta_path.read_text())
            raw = (aadr / f"{prefix}.bin").read_bytes()
            for k, g in enumerate(meta["ids"]):
                rec = raw[k * meta["rlen"]:(k + 1) * meta["rlen"]]
                cache.setdefault(g, {}).update({rs: _code(rec, j) for rs, (j, _a, _b) in index.items()})
    with open(aadr / IND) as fh:
        order = [line.split()[0] for line in fh if line.strip()]
    if len(order) != NIND:
        raise SystemExit(f"{IND}: {len(order)} individuals, expected {NIND}")
    where = {g: i for i, g in enumerate(order)}
    todo = [g for g in ids if set(index) - set(cache.get(g, {}))]
    if todo:
        host, path = _geno_url()
        spans = _byte_spans([j for j, _a, _b in index.values()])
        local = threading.local()

        def byte_range(start: int, end: int) -> bytes:
            for attempt in range(6):
                try:
                    conn = getattr(local, "conn", None) or http.client.HTTPSConnection(host, timeout=120)
                    local.conn = conn
                    conn.request("GET", path, headers={"Range": f"bytes={start}-{end}"})
                    resp = conn.getresponse()
                    body = resp.read()
                    if resp.status == 206 and len(body) == end - start + 1:
                        return body
                except OSError:
                    pass
                time.sleep(1 + attempt)
                local.conn = None
            raise SystemExit(f"range {start}-{end} failed")

        head = byte_range(0, HEADER - 1).split(b"\0")[0].decode()
        if not head.startswith("TGENO") or f" {NIND} {NSNP} " not in head:
            raise SystemExit(f"unexpected genotype header {head!r}")

        def one(g: str) -> tuple[str, dict[str, int]]:
            base = HEADER + where[g] * RLEN
            got = {a: byte_range(base + a, base + b) for a, b in spans}
            out = {}
            for rs, (j, _a, _b) in index.items():
                a = next(s for s, e in spans if s <= j // 4 <= e)
                out[rs] = (got[a][j // 4 - a] >> (6 - 2 * (j % 4))) & 3
            return g, out

        with ThreadPoolExecutor(workers) as pool:
            for g, codes in pool.map(one, todo):
                cache.setdefault(g, {}).update(codes)
    cache_path.write_text(json.dumps(cache, sort_keys=True))
    print(f"genotypes cached for {len(cache)} people ({len(todo)} fetched now)")


def _code(record: bytes, index: int) -> int:
    return (record[index // 4] >> (6 - 2 * (index % 4))) & 3


def allele_read(code: int, first: str, second: str) -> str:
    """The allele(s) a person's genotype code stands for: two copies of the first allele reads as that allele."""
    return {3: "", 2: first, 0: second, 1: first + second}[code]


def present_day(ensembl_dir: Path, rsid: str, effect: str) -> tuple[dict[str, str], str, str]:
    """Present-day effect-allele frequencies, Ensembl's GRCh38 location and its allele string."""
    data = json.loads((ensembl_dir / f"{rsid}.json").read_text())
    maps = [m for m in data.get("mappings", []) if m.get("assembly_name") == "GRCh38"
            and "_" not in str(m.get("seq_region_name", "_"))]
    if len(maps) != 1:
        raise SystemExit(f"{rsid}: expected one primary GRCh38 mapping, got {len(maps)}")
    freqs = {p["population"]: p for p in data.get("populations", []) if p.get("allele") == effect}
    out = {}
    for col, pop in PRESENT_DAY.items():
        if pop not in freqs:
            raise SystemExit(f"{rsid}: Ensembl gives no {pop} frequency for {effect}")
        out[col] = f"{freqs[pop]['frequency']:.4f}"
    return out, maps[0]["location"], maps[0]["allele_string"]


def _sets(rows):
    viking, vlog = viking_rows(rows)
    celtic, clog = celtic_rows(rows)
    taken = {_f(r, GID) for r in viking} | {_f(r, GID) for r in celtic}
    scand = period_rows(rows, SCANDINAVIA, SCANDINAVIA_BINS, taken)
    brit = period_rows(rows, BRITAIN_IRELAND, BRITAIN_BINS, taken)
    return viking, vlog, celtic, clog, scand, brit


def _write(path: Path, header: list[str], rows) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def write_tables(aadr: Path, ensembl_dir: Path, out_dir: Path) -> None:
    rows = _anno(aadr)
    viking, vlog, celtic, clog, scand, brit = _sets(rows)
    print(json.dumps({"viking": {**vlog, "kept": len(viking)}, "celtic": {**clog, "kept": len(celtic)},
                      "scandinavia_periods": {k: len(v) for k, v in scand.items()},
                      "britain_periods": {k: len(v) for k, v in brit.items()}}))
    index = snp_index(aadr, ON_PANEL)
    codes = json.loads((aadr / GENOTYPE_CACHE).read_text())
    tree, names = _tree_index(), _y_names()

    def read(gid: str, rsid: str) -> str:
        j, a1, a2 = index[rsid]
        return allele_read(codes[gid][rsid], a1, a2)

    def people(rs, subgroup):
        for r in rs:
            call, basis = y_call(r, tree, names) if _f(r, SEX) == "M" else ("", "not male")
            term = _f(r, YTERM) if _f(r, SEX) == "M" else ""
            mt = _f(r, MT)
            yield [_f(r, GID), subgroup(r), _f(r, COUNTRY), _f(r, GROUP), _f(r, LOC), _f(r, BP), _f(r, FULLDATE),
                   _f(r, PUB), _f(r, DOI), _f(r, REPO), _f(r, SEX), call, basis,
                   "" if term in ("..", "") or term.startswith("n/a") else term.split()[0],
                   "" if mt == ".." else mt, *(read(_f(r, GID), rs_) for rs_ in ON_PANEL)]

    out_dir.mkdir(parents=True, exist_ok=True)
    _write(out_dir / "viking_people.tsv", PEOPLE_COLUMNS, people(viking, lambda r: "Viking Age"))
    _write(out_dir / "celtic_people.tsv", PEOPLE_COLUMNS, people(celtic, celtic_subgroup))
    _write(out_dir / "scandinavia_periods.tsv", PERIOD_COLUMNS,
           ([_f(r, GID), name, _f(r, COUNTRY), _f(r, GROUP), _f(r, BP), _f(r, PUB)]
            for name in SCANDINAVIA_ORDER for r in scand.get(name, [])))
    _write(out_dir / "britain_periods.tsv", PERIOD_COLUMNS,
           ([_f(r, GID), name, _f(r, COUNTRY), _f(r, GROUP), _f(r, BP), _f(r, PUB)]
            for name in BRITAIN_ORDER for r in brit.get(name, [])))

    s_groups = {**scand, "Viking Age": viking}
    b_groups = dict(brit)
    b_groups["Iron Age"] = [r for r in celtic if celtic_subgroup(r) == "Iron Age Britain"] + brit["Iron Age"]
    timeline = []
    for rsid, *_rest in MARKERS:
        if rsid not in index:
            continue
        effect = _rest[3]
        for region, order, groups in (("Scandinavia", SCANDINAVIA_ORDER, s_groups),
                                      ("Britain and Ireland", BRITAIN_ORDER, b_groups)):
            for name in order:
                group = groups.get(name) or []
                if not group:
                    continue
                reads = [x for x in (read(_f(r, GID), rsid) for r in group) if x]
                k = sum(x.count(effect) / len(x) for x in reads)
                dates = [1950 - _number(_f(r, BP)) for r in group]
                timeline.append([region, rsid, name, round(min(dates)), round(max(dates)),
                                 round(sum(dates) / len(dates)), len(group), f"{k:g}", len(reads)])
    _write(out_dir / "timeline.tsv", TIMELINE_COLUMNS, timeline)

    marker_rows = []
    for rsid, gene, trait, category, effect, other, evidence, sources in MARKERS:
        pd, location, alleles = present_day(ensembl_dir, rsid, effect)
        chrom, span = location.split(":")
        marker_rows.append([rsid, gene, trait, category, chrom, span.split("-")[0], alleles.split("/")[0], alleles,
                            effect, other, "yes" if rsid in index else "no", *pd.values(), evidence, sources,
                            f"Ensembl REST release {ENSEMBL_RELEASE} (1000 Genomes phase 3; gnomAD genomes)"])
    _write(out_dir / "markers.tsv", MARKER_COLUMNS, marker_rows)
    print(f"wrote viking_people.tsv, celtic_people.tsv, scandinavia_periods.tsv, britain_periods.tsv, timeline.tsv "
          f"and markers.tsv in {out_dir}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--aadr", type=Path, required=True, help="folder with the AADR .anno, .ind and .snp files")
    ap.add_argument("--fetch-genotypes", action="store_true",
                    help="range-read the panel genotypes of everyone in the sets and the other periods into --aadr")
    ap.add_argument("--ensembl", type=Path, help="folder with one Ensembl /variation JSON per rsID")
    ap.add_argument("--out", type=Path, default=ROOT / "data" / "ancient_dna")
    args = ap.parse_args(argv)
    if args.fetch_genotypes:
        viking, _v, celtic, _c, scand, brit = _sets(_anno(args.aadr))
        ids = sorted({_f(r, GID) for group in (viking, celtic, *scand.values(), *brit.values()) for r in group})
        fetch_genotypes(args.aadr, ids, snp_index(args.aadr, ON_PANEL))
        return 0
    if not args.ensembl:
        ap.error("--ensembl is needed to write the tables")
    write_tables(args.aadr, args.ensembl, args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
