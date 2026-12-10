# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the small truth tables the public-truth checks read (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_build --getrm XLSX --smn-pdf PDF [--fetch]

Writes `validation/public_truth/`:
  getrm_pgx.tsv            GeT-RM consolidated consensus genotypes (CDC GeT-RM, table V4 of 2025-01-22) for the samples in the 1000 Genomes 30x
                           set, for the genes the program calls; one row per sample and gene, the consensus text unchanged apart from whitespace.
  getrm_smn.tsv            GeT-RM SMN1/SMN2 consensus copy numbers and the g.27134T>G (rs143838139) marker (Prior et al., J Mol Diagn 2021).
  pharmvar_star_sites.json for every PharmVar star of CYP2C9, CYP2C19, CYP2D6, CYP3A5, NUDT15 and SLCO1B1: which of the program's defining
                           sites (rsID and plus-strand allele) its core carries, and which only some suballeles carry (with `--fetch`).
  cpic_phenotypes.json     CPIC's phenotype for each GeT-RM diplotype of a gene CPIC translates by diplotype table (with `--fetch`).
Each table carries its source, URL, retrieval date, the SHA-256 and size of every file it came from, and the license as stated.

Downloads (with `--fetch`) go to a temporary folder and are deleted after reduction. The CDC GeT-RM page refuses scripted requests, so the
GeT-RM files are passed in; their origin is recorded in the provenance.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import json
import re
import shutil
import tempfile
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "validation" / "public_truth"
PED = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt"
GETRM_URL = "https://www.cdc.gov/lab-quality/php/get-rm/reference-materials.html"
GENES = ("CYP2B6", "CYP2C9", "CYP2C19", "CYP2D6", "CYP3A5", "DPYD", "NAT2", "NUDT15", "SLCO1B1", "TPMT", "UGT1A1", "VKORC1")
PHARMVAR_GENES = ("CYP2C9", "CYP2C19", "CYP2D6", "CYP3A5", "NUDT15", "SLCO1B1")
PHARMVAR_ZIP = "https://www.pharmvar.org/get-download-file?name={gene}&refSeq=ALL&fileType=zip&version=current"
CPIC = "https://api.cpicpgx.org/v1"
CPIC_TABLE_GENES = ("CYP2B6", "CYP2C19", "CYP3A5", "NAT2", "NUDT15", "SLCO1B1", "TPMT", "UGT1A1")
UA = "genomelens-public-truth"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def today() -> str:
    return datetime.date.today().isoformat()


def get(url: str, dest: Path) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "*/*"})
    with urllib.request.urlopen(req, timeout=600) as r, dest.open("wb") as out:
        shutil.copyfileobj(r, out)
    return {"url": url, "file": dest.name, "bytes": dest.stat().st_size, "sha256": sha256(dest), "retrieved": today()}


def coriell_to_1000g(cell: str) -> str:
    cell = str(cell).strip()
    return "NA" + cell[2:] if cell.startswith("GM") else cell


def build_getrm(xlsx: Path, ped_ids: set[str], origin: str) -> None:
    import openpyxl
    wb = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    rows = list(wb["PGx HLA Genotypes"].iter_rows(values_only=True))
    header = [str(c).strip() if c else "" for c in rows[1]]
    cols = {g: next(i for i, h in enumerate(header) if h.startswith(g) and "Ref" not in h) for g in GENES}
    out = []
    for r in rows[2:]:
        if not r[1] or coriell_to_1000g(r[1]) not in ped_ids:
            continue
        for gene, c in cols.items():
            if r[c] is not None and str(r[c]).strip():
                out.append((coriell_to_1000g(r[1]), gene, " ".join(str(r[c]).split())))
    OUT.mkdir(parents=True, exist_ok=True)
    prov = {"source": "CDC Genetic Testing Reference Material Coordination Program (GeT-RM), consolidated PGx and HLA table V4 (1-22-25)",
            "url": GETRM_URL, "file": xlsx.name, "bytes": xlsx.stat().st_size, "sha256": sha256(xlsx), "origin": origin,
            "license": "none stated on the CDC page (a US government publication); the cell lines are Coriell's",
            "scope": "samples in the 1000 Genomes 30x set (3,202-sample list), genes the program calls; text as printed, whitespace collapsed",
            "built": today(), "builder": "tools/benchmark/public_truth_build.py"}
    with (OUT / "getrm_pgx.tsv").open("w", newline="", encoding="utf-8") as h:
        h.write("# " + json.dumps(prov) + "\n")
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "gene", "getrm_consensus"])
        w.writerows(sorted(out))


SMN_ROW = re.compile(r"^(GM|HG|NA)(\d+)\s+(\d)-(\d)\s+(yes|no)\s*$")


def build_smn(pdf: Path, ped_ids: set[str], origin: str) -> None:
    import pypdf
    text = "\n".join(p.extract_text() for p in pypdf.PdfReader(str(pdf)).pages)
    rows = []
    for line in text.splitlines():
        m = SMN_ROW.match(line.strip())
        if m:
            cell = m.group(1) + m.group(2)
            rows.append((coriell_to_1000g(cell), cell, int(m.group(3)), int(m.group(4)), m.group(5), coriell_to_1000g(cell) in ped_ids))
    prov = {"source": "GeT-RM SMN1/SMN2 consensus genotypes (Prior TW et al., J Mol Diagn 2021;23:103-110)", "url": GETRM_URL, "file": pdf.name,
            "bytes": pdf.stat().st_size, "sha256": sha256(pdf), "origin": origin, "license": "none stated (a US government publication)",
            "columns": "SMN1 and SMN2 consensus copy numbers as printed ('SMN1-SMN2'); marker g.27134T>G (rs143838139) detected",
            "built": today(), "builder": "tools/benchmark/public_truth_build.py"}
    with (OUT / "getrm_smn.tsv").open("w", newline="", encoding="utf-8") as h:
        h.write("# " + json.dumps(prov) + "\n")
        w = csv.writer(h, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "coriell_id", "smn1", "smn2", "rs143838139_detected", "in_1000g_30x"])
        w.writerows(rows)


def engine_sites() -> dict[str, dict[str, str]]:
    """gene -> {rsid: plus-strand effect allele} for the sites `pgx.core.GENES` reads."""
    from pgx import core
    return {g: {v["rsid"]: v["effect_allele"] for v in d["variants"]} for g, d in core.GENES.items()}


def build_pharmvar(work: Path) -> None:
    sites = engine_sites()
    files, release, table = [], "", {}
    for gene in PHARMVAR_GENES:
        rec = get(PHARMVAR_ZIP.format(gene=gene), work / f"pharmvar_{gene}.zip")
        files.append(rec)
        with zipfile.ZipFile(work / rec["file"]) as z:
            name = next(n for n in z.namelist() if "/GRCh38/" in n and n.endswith(".haplotypes.tsv"))
            release = release or name.split("/")[0].split("-", 1)[-1]
            text = z.read(name).decode("utf-8")
        (work / rec["file"]).unlink()
        haps: dict[str, set[tuple[str, str]]] = {}
        for line in text.splitlines():
            if line.startswith("#") or line.startswith("Haplotype Name"):
                continue
            f = line.split("\t")
            if len(f) < 9:
                continue
            haps.setdefault(f[0], set())
            if f[3] != "REFERENCE" and f[4] not in (".", ""):
                alt = "del" if f[7] in ("-", "") or f[8].lower().startswith("del") else f[7]
                haps[f[0]].add((f[2], alt))
        stars: dict[str, list[set]] = {}
        for name, vs in haps.items():
            stars.setdefault(re.sub(r"\.\d+$", "", name).split(gene, 1)[-1], []).append(vs)
        want = {(rs, "del" if a.lower() in ("del", "-") else a) for rs, a in sites[gene].items()}
        table[gene] = {s: {"core": sorted(f"{rs}:{a}" for rs, a in set.intersection(*v) & want),
                           "some_suballeles": sorted(f"{rs}:{a}" for rs, a in (set.union(*v) - set.intersection(*v)) & want)}
                       for s, v in sorted(stars.items())}
    doc = {"provenance": {"source": "PharmVar public download (GRCh38 haplotype tables)", "release": release, "files": files,
                          "license": "no license stated on the download; only star-to-site membership for the program's own sites is kept",
                          "attribution": "PharmVar, www.pharmvar.org", "built": today(), "builder": "tools/benchmark/public_truth_build.py"},
           "engine_sites": {g: sites[g] for g in PHARMVAR_GENES}, "stars": table}
    (OUT / "pharmvar_star_sites.json").write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")


def build_cpic(work: Path) -> None:
    rows_by_gene, files = {}, []
    wanted: dict[str, set[str]] = {}
    with (OUT / "getrm_pgx.tsv").open(encoding="utf-8") as h:
        for r in csv.DictReader((ln for ln in h if not ln.startswith("#")), delimiter="\t"):
            wanted.setdefault(r["gene"], set()).add(r["getrm_consensus"])
    for gene in CPIC_TABLE_GENES:
        url = f"{CPIC}/diplotype?genesymbol=eq.{gene}&select=diplotype,generesult,totalactivityscore&order=diplotype"
        rec = get(url, work / f"cpic_{gene}.json")
        rec["gene"] = gene
        files.append(rec)
        rows = json.loads((work / rec["file"]).read_text())
        (work / rec["file"]).unlink()
        index = {r["diplotype"]: r["generesult"] for r in rows}
        kept = {}
        for text in wanted.get(gene, ()):
            parts = text.split("/")
            if len(parts) == 2:
                for d in (f"{parts[0]}/{parts[1]}", f"{parts[1]}/{parts[0]}"):
                    if d in index:
                        kept[text] = index[d]
                        break
        rows_by_gene[gene] = kept
    doc = {"provenance": {"source": "CPIC database API, diplotype table (generesult)", "url": CPIC, "files": files, "license": "CC0 1.0 (CPIC data)",
                          "attribution": "Clinical Pharmacogenetics Implementation Consortium (CPIC), cpicpgx.org", "built": today(),
                          "scope": "the CPIC phenotype of each GeT-RM consensus diplotype that is a plain pair of CPIC allele names",
                          "builder": "tools/benchmark/public_truth_build.py"},
           "phenotypes": rows_by_gene}
    (OUT / "cpic_phenotypes.json").write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--getrm", type=Path, required=True)
    ap.add_argument("--smn-pdf", type=Path, required=True)
    ap.add_argument("--ped", type=Path, required=True, help="the 1000 Genomes 3,202-sample pedigree list")
    ap.add_argument("--origin", default="copied from a lane research session's download of the CDC GeT-RM page, 2026-12-04 06:14")
    ap.add_argument("--fetch", action="store_true")
    args = ap.parse_args(argv)
    ped_ids = {ln.split()[1] for ln in args.ped.read_text().splitlines() if len(ln.split()) > 1}
    build_getrm(args.getrm, ped_ids, args.origin)
    build_smn(args.smn_pdf, ped_ids, args.origin)
    if args.fetch:
        work = Path(tempfile.mkdtemp(prefix="genomelens-truth-"))
        try:
            build_pharmvar(work)
            build_cpic(work)
        finally:
            shutil.rmtree(work, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
