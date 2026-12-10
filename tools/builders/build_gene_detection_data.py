# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the vendored data behind the gene-detection report sections (risk/gene_detection).

    python3 -m tools.build_gene_detection_data BRCA1            # one gene
    python3 -m tools.build_gene_detection_data --all            # every gene in data/gene_detection/genes.json
    python3 -m tools.build_gene_detection_data BRCA1 --offline  # rebuild from the raw cache, no network
    python3 -m tools.build_gene_detection_data --resolve BRCA2 CFTR   # print genes.json entries from Ensembl's MANE Select
    python3 -m tools.build_gene_detection_data --registry R.json --out DIR BRCA2   # a scratch build that touches nothing in data/

For each gene it writes, under data/gene_detection/:

    transcripts.json        the MANE Select transcript: exons, CDS limits, exon windows with their GRCh38 sequence, a protein checksum
    clinvar/<GENE>.tsv.gz   every germline-classified ClinVar record inside the transcript span, with VCV and RCV accessions
    provenance.json         what was fetched, when, from where, with checksums
    validation.json         the annotator compared with ClinVar's own names and consequences, per gene (pinned by a test)

WHY THESE SOURCES, AND WHY THEY ARE PINNED
* The ClinVar records are cut from the WEEKLY archive file that the engine's own distilled table was built from
  (reference/clinvar/clinvar_plp_grch38.meta.json records its Last-Modified; the weekly file's Last-Modified is the same second), by remote
  tabix over the gene's span. The pathogenic/likely-pathogenic verdict in a report therefore cannot differ between the screening section and
  a gene section because they were cut from different ClinVar releases. `--release` selects another archive deliberately.
* RCV accessions and the ClinVar variant name come from the E-utilities esummary for the same variation ids; they are identifiers, not
  classifications, and the classification columns come from the VCF.
* Transcript structure comes from Ensembl REST (MANE Select, release recorded). Exon sequences come from the repository's own GRCh38 FASTA
  and are cross-checked, window by window, against Ensembl REST. The CDS is translated and compared with the Ensembl protein before anything is
  written, so a wrong exon table fails here and not in a report.

Nothing derived from any person's genome is sent anywhere: every request names a gene, a transcript or a ClinVar variation id.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_gene_detection_data` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_gene_detection_data"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_gene_detection_data", _sys.modules[__name__])

import argparse
import datetime
import gzip
import hashlib
import json
import os
import pathlib
import sys
import time

import requests

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from risk.clinical_variants import revstat_to_stars  # noqa: E402  (one star table for the engine and for these snapshots)
from risk.gene_detection.seq import plus_left  # noqa: E402
from risk.gene_detection.transcript import GeneModel  # noqa: E402

DATA = ROOT / "data" / "gene_detection"
CACHE = pathlib.Path(os.environ.get("GENOMELENS_BUILD_CACHE") or pathlib.Path.home() / ".cache" / "genomelens" / "gene_detection_build")
FASTA = ROOT / "reference" / "genome" / "GRCh38.fa"
ENSEMBL = "https://rest.ensembl.org"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
CLINVAR_WEEKLY = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/weekly/"
HEADERS = {"Content-Type": "application/json"}
NCBI_PAUSE = 0.8          # several clients share NCBI's no-key allowance; stay well under 3 requests a second


def _sha(path_or_bytes) -> str:
    h = hashlib.sha256()
    if isinstance(path_or_bytes, (bytes, bytearray)):
        h.update(path_or_bytes)
    else:
        h.update(pathlib.Path(path_or_bytes).read_bytes())
    return h.hexdigest()


def _cached_get(name: str, url: str, offline: bool, text: bool = False, **kw):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / name
    if f.exists():
        return f.read_text() if text else json.loads(f.read_text())
    if offline:
        raise SystemExit(f"--offline but {f} is not cached")
    for k in range(6):
        r = requests.get(url, headers=kw.get("headers", HEADERS), timeout=120)
        if r.status_code == 429 or r.status_code >= 500:
            time.sleep(2 * 2 ** k)
            continue
        r.raise_for_status()
        time.sleep(0.25)
        f.write_text(r.text)
        return r.text if text else r.json()
    raise SystemExit(f"{url}: no usable answer")


# ── MANE Select resolution ─────────────────────────────────────────────────────────────────────────────────────────────
def resolve_mane(symbol: str, offline: bool = False) -> dict:
    """The MANE Select transcript of a gene as a genes.json entry (Ensembl id, its current version, the matching RefSeq transcript)."""
    d = _cached_get(f"{symbol}.gene.json", f"{ENSEMBL}/lookup/symbol/homo_sapiens/{symbol}?expand=1;mane=1", offline)
    hits = [(t, m) for t in d.get("Transcript", []) for m in (t.get("MANE") or []) if m.get("type") == "MANE_Select"]
    if len(hits) != 1:
        raise SystemExit(f"{symbol}: expected one MANE Select transcript, found {len(hits)}")
    t, m = hits[0]
    return {"ensembl_transcript": t["id"], "expected_version": t["version"], "refseq_transcript": m["refseq_match"]}


# ── transcript ─────────────────────────────────────────────────────────────────────────────────────────────────────────
def build_transcript(gene: str, cfg: dict, flank: int, offline: bool) -> tuple[dict, dict]:
    enst = cfg["ensembl_transcript"]
    look = _cached_get(f"{enst}.lookup.json", f"{ENSEMBL}/lookup/id/{enst}?expand=1;mane=1", offline)
    if look["version"] != cfg["expected_version"]:
        raise SystemExit(f"{gene}: Ensembl now serves {enst}.{look['version']}, config expects .{cfg['expected_version']}; review and update")
    mane = [m for m in look.get("MANE", []) if m.get("type") == "MANE_Select"]
    if not mane or mane[0]["refseq_match"] != cfg["refseq_transcript"]:
        raise SystemExit(f"{gene}: {enst} is not MANE Select for {cfg['refseq_transcript']}: {mane}")
    strand = look["strand"]
    exons = sorted(((e["start"], e["end"]) for e in look["Exon"]), reverse=(strand < 0))      # transcript order
    tr = look["Translation"]
    cds_start, cds_end = (tr["end"], tr["start"]) if strand < 0 else (tr["start"], tr["end"])
    ensp = tr["id"]
    prot = _cached_get(f"{ensp}.protein.txt", f"{ENSEMBL}/sequence/id/{ensp}?type=protein", offline, text=True,
                       headers={"Content-Type": "text/plain"}).strip()
    if len(prot) != tr["length"]:
        raise SystemExit(f"{gene}: protein length {len(prot)} != {tr['length']}")

    import pysam
    fa = pysam.FastaFile(str(FASTA))
    spans = sorted((lo - flank, hi + flank) for lo, hi in exons)
    merged: list[list[int]] = []
    for lo, hi in spans:
        if merged and lo <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    windows = []
    for lo, hi in merged:
        seq = fa.fetch(look["seq_region_name"], lo - 1, hi).upper()
        ens = _cached_get(f"{gene}.win.{lo}-{hi}.txt", f"{ENSEMBL}/sequence/region/human/{look['seq_region_name']}:{lo}..{hi}:1"
                          f"?coord_system_version=GRCh38", offline, text=True, headers={"Content-Type": "text/plain"}).strip().upper()
        if ens != seq:
            raise SystemExit(f"{gene}: window {lo}-{hi} differs between the local FASTA and Ensembl")
        windows.append([lo, hi, seq])

    d = {
        "symbol": gene, "chrom": look["seq_region_name"], "strand": strand,
        "ensembl_transcript": f"{enst}.{look['version']}", "refseq_transcript": cfg["refseq_transcript"],
        "refseq_protein": cfg.get("refseq_protein", ""), "ensembl_protein": f"{ensp}.{tr['version']}",
        "mane_select": True, "protein_length": tr["length"], "protein_sha256": hashlib.sha256(prot.encode()).hexdigest(),
        "exons": [list(e) for e in exons], "cds": {"start": cds_start, "end": cds_end}, "windows": windows,
    }
    if cfg.get("legacy_exon_labels"):
        d["legacy_exon_labels"] = cfg["legacy_exon_labels"]
    if cfg.get("start_codon"):                                    # a declared non-ATG start (WT1 CTG): the model checks it, never infers it
        d["start_codon"] = cfg["start_codon"]
    m = GeneModel(d)
    problems = m.check()
    if m.protein != prot:
        problems.append("the CDS built from the exon windows does not translate to the Ensembl protein")
    if problems:
        raise SystemExit(f"{gene}: transcript model failed its own checks: {problems}")
    src = {"ensembl_release": _cached_get("ensembl.release.json", f"{ENSEMBL}/info/data", offline)["releases"],
           "ensembl_transcript_lookup_sha256": _sha((CACHE / f"{enst}.lookup.json").read_bytes()),
           "window_flank_bp": flank, "n_windows": len(windows), "window_bases": sum(len(w[2]) for w in windows),
           "fasta": "reference/genome/GRCh38.fa (windows verified identical to Ensembl REST sequence/region)"}
    return d, src


# ── ClinVar ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _parse_info(info: str) -> dict:
    out = {}
    for kv in info.split(";"):
        k, _, v = kv.partition("=")
        out[k] = v
    return out


def fetch_clinvar_region(gene: str, chrom: str, lo: int, hi: int, release: str, offline: bool) -> tuple[list[str], dict]:
    """Raw VCF lines of the ClinVar weekly archive inside [lo, hi] by remote tabix (no 190 MB download), with the file's identity."""
    CACHE.mkdir(parents=True, exist_ok=True)
    cache = CACHE / f"clinvar_{release}.{gene}.{chrom}_{lo}_{hi}.vcf.txt"
    meta_f = CACHE / f"clinvar_{release}.meta.json"
    if cache.exists() and meta_f.exists():
        return cache.read_text().splitlines(), json.loads(meta_f.read_text())
    if offline:
        raise SystemExit("--offline but the ClinVar region is not cached")
    import pysam
    url = f"{CLINVAR_WEEKLY}clinvar_{release}.vcf.gz"
    tbi = CACHE / f"clinvar_{release}.vcf.gz.tbi"
    if not tbi.exists():
        r = requests.get(url + ".tbi", timeout=120)
        r.raise_for_status()
        tbi.write_bytes(r.content)
    head = requests.head(url, timeout=60)
    md5 = requests.get(url + ".md5", timeout=60).text.split()[0]
    tf = pysam.TabixFile(url, index=str(tbi), encoding="utf-8")      # ClinVar condition names hold accented letters
    lines = list(tf.fetch(chrom, lo - 1, hi))
    header = [h for h in tf.header if h.startswith(("##fileDate", "##source", "##reference"))]
    meta = {"file": f"clinvar_{release}.vcf.gz", "url": url, "last_modified": head.headers.get("Last-Modified"),
            "content_length": head.headers.get("Content-Length"), "md5_published": md5, "vcf_header": header,
            "tabix_index_sha256": _sha(tbi)}
    cache.write_text("\n".join(lines))
    meta_f.write_text(json.dumps(meta))
    return lines, meta


def fetch_esummary(ids: list[str], gene: str, offline: bool) -> dict:
    """VariationID -> {accession, title, rcv}. POSTed in batches; cached per batch."""
    out = {}
    ids = sorted(set(ids), key=int)
    for i in range(0, len(ids), 150):
        batch = ids[i:i + 150]
        f = CACHE / f"clinvar_esummary.{gene}.{batch[0]}-{batch[-1]}.json"
        if f.exists():
            d = json.loads(f.read_text())
        else:
            if offline:
                raise SystemExit("--offline but esummary is not cached")
            for k in range(6):
                r = requests.post(EUTILS + "esummary.fcgi", data={"db": "clinvar", "id": ",".join(batch), "retmode": "json",
                                                                  "tool": "genomelens-build"}, timeout=180)
                if r.status_code == 200 and r.text.lstrip().startswith("{"):
                    d = r.json()
                    break
                time.sleep(3 * 2 ** k)
            else:
                raise SystemExit(f"esummary failed for {batch[0]}..")
            f.write_text(json.dumps(d))
            time.sleep(NCBI_PAUSE)
        res = d["result"]
        for uid in res.get("uids", []):
            rec = res[uid]
            out[uid] = {"accession": rec.get("accession", ""), "title": rec.get("title", ""),
                        "rcv": (rec.get("supporting_submissions") or {}).get("rcv") or [],
                        "now": ((rec.get("germline_classification") or {}).get("description", ""),
                                (rec.get("germline_classification") or {}).get("review_status", ""))}
    return out


def build_clinvar(gene: str, model: GeneModel, release: str, offline: bool) -> tuple[list[dict], dict]:
    lo, hi = model.span_g()
    lines, meta = fetch_clinvar_region(gene, model.chrom, lo, hi, release, offline)
    rows = []
    for ln in lines:
        c = ln.split("\t")
        if len(c) < 8:
            continue
        info = _parse_info(c[7])
        if "CLNSIG" not in info:                                  # a record with no germline classification of its own
            continue
        chrom, pos, vid, ref, alts = c[0], int(c[1]), c[2], c[3], c[4]
        for alt in alts.split(","):
            if alt in (".", "") or alt.startswith("<") or "*" in alt:
                continue
            kp, kr, ka = plus_left(pos, ref, alt, model.plus_base)
            rows.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "key_pos": kp, "key_ref": kr, "key_alt": ka, "vcv_id": vid,
                         "sig": info["CLNSIG"], "revstat": info.get("CLNREVSTAT", ""), "stars": revstat_to_stars(info.get("CLNREVSTAT", "")),
                         "vc": info.get("CLNVC", ""), "mc": info.get("MC", ""), "conditions": info.get("CLNDN", "").replace("_", " "),
                         "allele_id": info.get("ALLELEID", ""), "sig_conf": info.get("CLNSIGCONF", "")})
    es = fetch_esummary([r["vcv_id"] for r in rows], gene, offline)
    missing = 0
    for r in rows:
        e = es.get(r["vcv_id"])
        if not e:
            missing += 1
            r.update(vcv="", rcvs="", title="", now_sig="", now_revstat="")
            continue
        r.update(vcv=e["accession"], rcvs="|".join(e["rcv"]), title=e["title"], now_sig=e["now"][0], now_revstat=e["now"][1])
    def _norm(x: str) -> str:
        return x.lower().replace("_", " ").strip()
    stats = {"records": len(rows), "esummary_missing": missing,
             "classification_differs_from_esummary_today": sum(1 for r in rows if r["now_sig"] and _norm(r["now_sig"]) != _norm(r["sig"]))}
    return rows, {**meta, **stats}


COLS = ["chrom", "pos", "ref", "alt", "key_pos", "key_ref", "key_alt", "vcv", "rcvs", "sig", "revstat", "stars", "vc", "mc", "conditions",
        "title", "allele_id", "sig_conf"]


def write_clinvar(gene: str, rows: list[dict], meta: dict) -> pathlib.Path:
    path = DATA / "clinvar" / f"{gene}.tsv.gz"
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = sorted(rows, key=lambda r: (r["pos"], r["ref"], r["alt"], r["vcv_id"]))
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
        head = [f"#gene={gene}", f"#clinvar_file={meta['file']}", f"#clinvar_last_modified={meta['last_modified']}",
                f"#clinvar_md5_published={meta['md5_published']}", "#columns=" + ",".join(COLS)]
        gz.write(("\n".join(head) + "\n").encode())
        gz.write(("\t".join(COLS) + "\n").encode())
        for r in rows:
            gz.write(("\t".join(str(r[c]).replace("\t", " ").replace("\n", " ") for c in COLS) + "\n").encode())
    return path


def main(argv=None) -> int:
    global DATA
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("genes", nargs="*")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--offline", action="store_true")
    ap.add_argument("--release", default=None, help="ClinVar weekly archive date, default from genes.json")
    ap.add_argument("--resolve", action="store_true", help="print genes.json entries for the named genes (MANE Select) and exit")
    ap.add_argument("--registry", default=None, help="a genes.json to read instead of data/gene_detection/genes.json")
    ap.add_argument("--out", default=None, help="write transcripts, snapshots and provenance here instead of data/gene_detection")
    a = ap.parse_args(argv)
    if a.resolve:
        print(json.dumps({g: resolve_mane(g, a.offline) for g in a.genes}, indent=1))
        return 0
    if a.out:
        DATA = pathlib.Path(a.out)
        DATA.mkdir(parents=True, exist_ok=True)
    reg = json.loads(pathlib.Path(a.registry or ROOT / "data" / "gene_detection" / "genes.json").read_text())
    genes = list(reg["genes"]) if a.all else a.genes
    if not genes:
        ap.error("name genes or use --all")
    release = a.release or reg["clinvar_release"]
    tpath = DATA / "transcripts.json"
    transcripts = json.loads(tpath.read_text()) if tpath.exists() else {"schema": 1, "genome_build": "GRCh38", "genes": {}}
    prov_path = DATA / "provenance.json"
    prov = json.loads(prov_path.read_text()) if prov_path.exists() else {"schema": 1, "genes": {}}
    for g in genes:
        cfg = reg["genes"][g]
        print(f"[{g}] transcript ...", flush=True)
        d, tsrc = build_transcript(g, cfg, reg["flank"], a.offline)
        transcripts["genes"][g] = d
        model = GeneModel(d)
        print(f"[{g}] ClinVar {release} ...", flush=True)
        rows, cmeta = build_clinvar(g, model, release, a.offline)
        out = write_clinvar(g, rows, cmeta)
        prov["genes"][g] = {"transcript": tsrc, "clinvar": {**cmeta, "file_sha256": _sha(out), "rows": len(rows)},
                            "built": datetime.date.today().isoformat()}
        print(f"[{g}] {len(rows)} ClinVar rows; {len(d['windows'])} windows; protein {d['protein_length']} aa OK", flush=True)
    transcripts["genes"] = dict(sorted(transcripts["genes"].items()))
    tpath.write_text(json.dumps(transcripts, indent=1, sort_keys=True) + "\n")
    prov["transcripts_sha256"] = _sha(tpath)
    prov["genes"] = dict(sorted(prov["genes"].items()))
    prov_path.write_text(json.dumps(prov, indent=1, sort_keys=True) + "\n")

    # External-truth validation of every gene just built: the annotator against ClinVar's own names and consequences (risk/gene_detection/validate.py).
    # The numbers are written beside the data and pinned by tests/unit/test_gene_detection_validation.py.
    from risk.gene_detection.validate import compare_gene
    vpath = DATA / "validation.json"
    val = json.loads(vpath.read_text()) if vpath.exists() else {"schema": 1, "genes": {}}
    for g in genes:
        val["genes"][g] = compare_gene(g, DATA)
        v = val["genes"][g]
        print(f"[{g}] validated vs ClinVar: {v['snv_c_ok']}/{v['snv_n']} single-base c. names, {v['indel_c_ok']}/{v['indel_n']} indel c. names, "
              f"{v['cons_ok']}/{v['cons_n']} consequences", flush=True)
    val["genes"] = dict(sorted(val["genes"].items()))
    vpath.write_text(json.dumps(val, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
