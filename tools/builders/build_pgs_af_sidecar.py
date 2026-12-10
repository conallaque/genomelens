# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the effect-allele frequency sidecar for a PGS Catalog score whose scoring file publishes no frequencies (2026-10-13).

PGS002292 (keratoconus, 36 SNVs, He 2022) carries weights and alleles but no allele frequencies, and the scoring module would then give every variant
a frequency of 0.30, which mis-centers and mis-scales the score: a rare effect allele (rs116792882, weight -0.686) would be treated as a 30% allele.
The expected mean and variance of the score under Hardy-Weinberg equilibrium need the real European frequency of each effect allele.

This reads the harmonized GRCh38 scoring file the author approved (kept in reference/pgs_scores/, never in git) ONLY for its variant identities, and
writes a sidecar of FREQUENCIES keyed by rsID: no weights, so nothing of the score is redistributed (core/pgs_policy.py: DO_NOT_BUNDLE). The
frequencies are gnomAD v4.1 non-Finnish European (nfe), exome plus genome, of the effect allele; the query sends a variant identifier and nothing else.

    python3 -m tools.build_pgs_af_sidecar PGS002292 --scoring PATH/PGS002292_hmPOS_GRCh38.txt.gz --cache DIR

A SECOND SOURCE FOR LARGER SCORES (2026-11-12). The gnomAD API answers one variant per request, under a rate limit; a
score of tens of thousands of variants (PGS001919, 26,145, the research-only cognitive-test score) would take most of a
day. `--source ensembl` asks Ensembl's variation endpoint for 200 rsIDs per request and takes the gnomAD genomes
non-Finnish European frequency it serves (population "gnomADg:nfe"), or, when it has none, 1000 Genomes phase 3 European
("1000GENOMES:phase_3:EUR"); each variant records which. The query sends rsIDs and nothing else.

    python3 -m tools.builders.build_pgs_af_sidecar PGS001919 --scoring PATH/PGS001919_hmPOS_GRCh38.txt.gz \
        --cache DIR --source ensembl
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_pgs_af_sidecar` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_pgs_af_sidecar"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_pgs_af_sidecar", _sys.modules[__name__])

import argparse
import gzip
import json
import pathlib
import time
import urllib.error
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "data" / "pgs_af"
API = "https://gnomad.broadinstitute.org/api"
Q = ('query { variant(variantId: "%s", dataset: gnomad_r4) { variant_id exome { ac an filters populations { id ac an } } '
     'genome { ac an filters populations { id ac an } } } }')


def read_variants(path: pathlib.Path) -> list[dict]:
    """rsID, GRCh38 chromosome and position, effect allele, other allele: identities only, no weights."""
    rows, cols = [], None
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if cols is None:
                cols = parts
                continue
            r = dict(zip(cols, parts))
            rows.append({"rsid": r["rsID"], "chrom": r["hm_chr"], "pos": int(r["hm_pos"]), "effect": r["effect_allele"].upper(),
                         "other": r["other_allele"].upper()})
    return rows


def query(variant_id: str, cache: pathlib.Path) -> dict | None:
    f = cache / f"{variant_id}.json"
    if f.exists():
        return json.loads(f.read_text())
    req = urllib.request.Request(API, json.dumps({"query": Q % variant_id}).encode(), {"Content-Type": "application/json"})
    for attempt in range(8):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                d = json.loads(r.read())
            break
        except urllib.error.HTTPError as e:
            if e.code != 429 or attempt == 7:
                raise
            time.sleep(15 + 15 * attempt)
    else:
        return None
    v = (d.get("data") or {}).get("variant")
    f.write_text(json.dumps(v))
    time.sleep(1.0)
    return v


def nfe_alt_frequency(v: dict) -> tuple[float, int, int]:
    """Alt-allele frequency in the non-Finnish European population over exome and genome, with the counts behind it; filtered datasets count nothing."""
    ac = an = 0
    for ds in ("exome", "genome"):
        d = v.get(ds)
        if not d or d.get("filters"):
            continue
        for p in d["populations"]:
            if p["id"] == "nfe":
                ac += p["ac"]
                an += p["an"]
    return (ac / an if an else float("nan")), ac, an


def build(pgs_id: str, scoring: pathlib.Path, cache: pathlib.Path) -> dict:
    cache.mkdir(parents=True, exist_ok=True)
    out = {}
    for r in read_variants(scoring):
        hit = None
        for ref, alt in ((r["other"], r["effect"]), (r["effect"], r["other"])):
            vid = f"{r['chrom']}-{r['pos']}-{ref}-{alt}"
            v = query(vid, cache)
            if v:
                hit = (vid, ref, alt, v)
                break
        if hit is None:
            out[r["rsid"]] = {"effect_allele": r["effect"], "af": None, "reason": "variant not found in gnomAD v4.1 in either orientation"}
            continue
        vid, ref, alt, v = hit
        af_alt, ac, an = nfe_alt_frequency(v)
        af_eff = af_alt if r["effect"] == alt else 1.0 - af_alt
        out[r["rsid"]] = {"effect_allele": r["effect"], "af": round(af_eff, 6) if af_eff == af_eff else None, "gnomad_variant": vid,
                          "nfe_ac": ac, "nfe_an": an}
    return {"pgs_id": pgs_id, "build": "GRCh38", "population": "gnomAD v4.1 non-Finnish European (nfe), exome + genome, filters empty",
            "quantity": "frequency of the EFFECT allele (the alt frequency, or one minus it when the effect allele is the reference)",
            "no_weights": "frequencies only: the scoring weights stay in reference/pgs_scores/ (core/pgs_policy.py: DO_NOT_BUNDLE)",
            "variants": out}


ENSEMBL = "https://rest.ensembl.org"
ENSEMBL_POPS = ("gnomADg:nfe", "1000GENOMES:phase_3:EUR")
ENSEMBL_WORKERS = 4
ENSEMBL_BATCH = 50
DISCORDANT = 0.2


def _ensembl_post(ids: list[str]) -> dict:
    body = json.dumps({"ids": ids}).encode()
    req = urllib.request.Request(f"{ENSEMBL}/variation/homo_sapiens?pops=1", body,
                                 {"Content-Type": "application/json", "Accept": "application/json"})
    for attempt in range(8):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or attempt == 7:
                raise
            time.sleep(float(e.headers.get("Retry-After") or 0) or 5 * (attempt + 1))
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            if attempt == 7:
                raise
            time.sleep(10 * (attempt + 1))
    return {}


def ensembl_effect_frequency(rec: dict | None, effect: str) -> tuple[float | None, str, int | None]:
    """The effect allele's European frequency from an Ensembl variation record: (frequency, population, allele count)."""
    for pop in ENSEMBL_POPS:
        rows = [p for p in (rec or {}).get("populations") or [] if p.get("population") == pop]
        hit = [p for p in rows if str(p.get("allele", "")).upper() == effect]
        # Only a listed effect allele counts. A population that lists other alleles but not this one is NOT read as
        # frequency 0: for some multi-allelic rsIDs Ensembl's gnomAD row lists only the reference (frequency 1), which
        # would put a common HapMap3 allele at zero. The next population is tried instead.
        if hit:
            return float(hit[0]["frequency"]), pop, hit[0].get("allele_count")
    return None, "", None


def build_ensembl(pgs_id: str, scoring: pathlib.Path, cache: pathlib.Path, release: str = "") -> dict:
    cache.mkdir(parents=True, exist_ok=True)
    rows = read_variants(scoring)
    rsids = sorted({r["rsid"] for r in rows if r["rsid"].startswith("rs")})
    recs: dict = {}
    for f in sorted(cache.glob("ensembl_*.json")):              # earlier batches, whatever their size
        recs.update(json.loads(f.read_text()))
    todo = [r for r in rsids if r not in recs]

    def fetch(batch: list[str]) -> dict:
        f = cache / f"ensembl_{batch[0]}_{len(batch)}.json"
        got = _ensembl_post(batch)
        f.write_text(json.dumps(got))
        return got

    # Each request with population frequencies is slow on Ensembl's side, and many large ones at once time out; small
    # batches with a few in flight stay far under its published limit of 15 requests per second.
    from concurrent.futures import ThreadPoolExecutor
    batches = [todo[i:i + ENSEMBL_BATCH] for i in range(0, len(todo), ENSEMBL_BATCH)]
    print(f"  {len(rsids) - len(todo):,} rsIDs cached; {len(todo):,} to fetch in {len(batches)} batches", flush=True)
    with ThreadPoolExecutor(max_workers=ENSEMBL_WORKERS) as pool:
        for k, got in enumerate(pool.map(fetch, batches), 1):
            recs.update(got)
            if k % 20 == 0 or k == len(batches):
                print(f"  {k}/{len(batches)} batches", flush=True)
    out = {}
    for r in rows:
        af, pop, ac = ensembl_effect_frequency(recs.get(r["rsid"]), r["effect"])
        # Two European samples cannot disagree by this much about one common allele: such a gnomAD row belongs to a
        # different variant under a merged rsID (rs2838512 T: gnomADg:nfe 0.0001, 1000 Genomes EUR 0.75), so the
        # 1000 Genomes frequency is used and the variant marked.
        kg = ensembl_effect_frequency({"populations": [p for p in (recs.get(r["rsid"]) or {}).get("populations") or []
                                                       if p.get("population") == ENSEMBL_POPS[1]]}, r["effect"])
        discordant = af is not None and kg[0] is not None and pop == ENSEMBL_POPS[0] and abs(af - kg[0]) > DISCORDANT
        if discordant:
            af, pop, ac = kg
        out[r["rsid"]] = ({"effect_allele": r["effect"], "af": round(af, 6), "population": pop, "allele_count": ac,
                           **({"discordant": "gnomADg:nfe disagreed with 1000 Genomes EUR by more than 0.2"}
                              if discordant else {})}
                          if af is not None else
                          {"effect_allele": r["effect"], "af": None,
                           "reason": "no European frequency for this rsID in Ensembl"})
    return {"pgs_id": pgs_id, "build": "GRCh38",
            "population": ("gnomAD genomes non-Finnish European (gnomADg:nfe) as served by Ensembl"
                           + (f" release {release}" if release else "")
                           + ", else 1000 Genomes phase 3 European, which also replaces a gnomAD value that differs "
                             "from it by more than 0.2; per variant in `population`"),
            "quantity": "frequency of the EFFECT allele, as Ensembl reports it for that allele",
            "no_weights": "frequencies only: the scoring weights stay in reference/pgs_scores/ (core/pgs_policy.py: DO_NOT_BUNDLE)",
            "variants": out}


def main(argv=None) -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("pgs_id")
    ap.add_argument("--scoring", required=True)
    ap.add_argument("--cache", required=True)
    ap.add_argument("--source", choices=("gnomad", "ensembl"), default="gnomad")
    a = ap.parse_args(argv)
    if a.source == "ensembl":
        with urllib.request.urlopen(f"{ENSEMBL}/info/data?content-type=application/json", timeout=60) as r:
            release = str((json.loads(r.read()).get("releases") or [""])[0])
        doc = build_ensembl(a.pgs_id, pathlib.Path(a.scoring), pathlib.Path(a.cache), release)
    else:
        doc = build(a.pgs_id, pathlib.Path(a.scoring), pathlib.Path(a.cache))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    f = OUT_DIR / f"{a.pgs_id}_nfe_af.json"
    f.write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    missing = [k for k, v in doc["variants"].items() if v["af"] is None]
    print(f"wrote {f.relative_to(ROOT)}: {len(doc['variants'])} variants, {len(missing)} without a frequency "
          f"{missing[:20]}")


if __name__ == "__main__":
    main()
