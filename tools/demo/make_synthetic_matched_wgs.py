# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SYNTHETIC - NOT A REAL PERSON. Builds a sequencing-style gVCF of the same made-up person as data/test_genome.txt.

    python -m tools.demo.make_synthetic_matched_wgs

Layer: outside the product (a demonstration fixture). CI runs the pipeline twice with the made-up labs in data/test_labs.json,
once on the consumer-chip test genome and once on this file, so the two outputs differ by the kind of input, not the person:

  same calls   at every site the engine reads whose rsID the chip file types (data/rsid_grch38_coordinates.tsv and the CPIC
               allele definitions give the GRCh38 position and the plus-strand alleles), the chip call as the program itself
               reads it (core.genotype_strand: complemented only where the strand register says the file used the other
               strand); a reading that is not a plus-strand allele of the site, a het call where one copy is carried, or two
               different alternate alleles is left uncovered (no record, so it reads as not sequenced) and listed in manifest.json;
  coverage     reference blocks over every gene the gene screen models, every drug-gene window and every site the engine reads
               (single-base and indel sites alike), so the sites a chip leaves untyped are read as reference, as sequencing
               reads them;
  one finding  one heterozygous LDLR variant (familial hypercholesterolemia) chosen by rule from the engine's own ClinVar
               snapshot: the first Pathogenic single-nucleotide variant with at least two review stars, by position, then
               accession. A chip does not type it.

The person is XY (the made-up labs say male and the chip types Y): chrX and chrY outside the pseudoautosomal regions and chrM
are written haploid. Every genotype comes from the committed synthetic chip file or the rule above; no person's file, read or
call is used, and no reference genome is read (blocks carry N as their reference base). DRAGEN-style: chr-prefixed GRCh38
contigs, <NON_REF> blocks with END, MIN_DP and GQ 60. Output: tests/fixtures/synthetic/matched_wgs/ (the gVCF, its index and
manifest.json).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import random
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from core import genotype_strand  # noqa: E402
from tools.demo.make_synthetic_allergy_wgs import (  # noqa: E402
    ORDER,
    PAR_X,
    _bgzip,
    _call,
    _merge,
)

SYNTHETIC = "SYNTHETIC - NOT A REAL PERSON"
CHIP = ROOT / "data" / "test_genome.txt"
COORDS = ROOT / "data" / "rsid_grch38_coordinates.tsv"
PGX = ROOT / "data" / "pgx_definitions" / "allele_definitions.json"
CLINVAR_LDLR = ROOT / "data" / "gene_detection" / "clinvar" / "LDLR.tsv.gz"
#: the existing synthetic gVCF whose ##contig lines (GRCh38 lengths) this file reuses, so no reference genome is read
CONTIG_SOURCE = ROOT / "tests" / "fixtures" / "synthetic" / "supplement_wgs" / "SYN-SUPP-RULES.snp-indel.genome.vcf.gz"
OUT = ROOT / "tests" / "fixtures" / "synthetic" / "matched_wgs"
NAME = "SYN-TESTGENOME-WGS"
LOCUS_PAD = 300
GENE_PAD = 250
#: GRCh38 pseudoautosomal regions of Y (those of X come from the allergy fixture), where an XY person carries two copies
PAR_Y = ((10_001, 2_781_479), (56_887_903, 57_217_415))
NO_CALL = {"", "-", "--", "0", "00", "N", "NN", "?", "??"}


def contig(chrom: str) -> str:
    """The GRCh38 contig name this file uses: chr-prefixed, the mitochondrion as chrM."""
    c = str(chrom).removeprefix("chr")
    return "chrM" if c in ("M", "MT") else "chr" + c


def haploid(chrom: str, pos: int) -> bool:
    """One copy in an XY person: chrX and chrY outside their pseudoautosomal regions, and chrM."""
    if chrom == "chrM":
        return True
    par = {"chrX": PAR_X, "chrY": PAR_Y}.get(chrom)
    return par is not None and not any(lo <= pos <= hi for lo, hi in par)


def _block(chrom: str, start: int, end: int, ref: str, rng: random.Random) -> str:
    dp = rng.randint(32, 41)
    mindp = rng.randint(30, dp)
    gt, pl = ("0", "0,60") if haploid(chrom, start) else ("0/0", "0,60,900")
    return f"{chrom}\t{start}\t.\t{ref}\t<NON_REF>\t.\tPASS\tEND={end}\tGT:AD:DP:GQ:MIN_DP:PL\t{gt}:{dp},0:{dp}:60:{mindp}:{pl}"


def contig_lines() -> list[str]:
    with gzip.open(CONTIG_SOURCE, "rt", encoding="utf-8") as fh:
        return [ln.rstrip("\n") for ln in fh if ln.startswith("##contig")]


def contig_lengths() -> dict[str, int]:
    out: dict[str, int] = {}
    for ln in contig_lines():
        m = re.search(r"ID=([^,>]+),length=(\d+)", ln)
        if m:
            out[m.group(1)] = int(m.group(2))
    return out


def chip_calls() -> dict[str, str]:
    """rsID -> genotype string, from the committed synthetic chip file."""
    out: dict[str, str] = {}
    for line in CHIP.read_text(encoding="utf-8").splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) >= 4:
            out[parts[0]] = parts[3].strip().upper()
    return out


def engine_sites() -> dict[str, tuple[str, int, str, tuple[str, ...]]]:
    """rsID -> (contig, GRCh38 position, reference sequence, alternate sequences) for every site the engine reads by position.

    Single-base sites carry their plus-strand alleles; indel sites (a reference or alternate longer than one base, or empty)
    are kept for coverage only."""
    sites: dict[str, tuple[str, int, str, tuple[str, ...]]] = {}
    for line in COORDS.read_text(encoding="utf-8").splitlines()[1:]:
        f = line.split("\t")
        if len(f) < 6 or not f[3].isdigit():
            continue
        sites[f[0]] = (contig(f[2]), int(f[3]), f[4].upper(), tuple(a.upper() for a in f[5].split(",")))
    genes = json.loads(PGX.read_text(encoding="utf-8"))["genes"]
    for g in genes.values():
        by_pos: dict[int, dict] = {}
        for allele in g["alleles"].values():
            for s in allele.get("sites", []):
                if s.get("rsid") and isinstance(s.get("position"), int) and len(str(s.get("allele", ""))) == 1:
                    d = by_pos.setdefault(s["position"], {"rsid": s["rsid"], "ref": None, "alts": set()})
                    if allele.get("reference"):
                        d["ref"] = s["allele"].upper()
                    else:
                        d["alts"].add(s["allele"].upper())
        for pos, d in by_pos.items():
            alts = tuple(sorted(a for a in d["alts"] if a != d["ref"]))
            if d["ref"] and alts and d["rsid"] not in sites:
                sites[d["rsid"]] = (contig(g["chrom"]), pos, d["ref"], alts)
    return sites


def is_snv(ref: str, alts: tuple[str, ...]) -> bool:
    return len(ref) == 1 and ref in "ACGT" and bool(alts) and all(len(a) == 1 and a in "ACGT" for a in alts)


def place(rsid: str, chip_gt: str, chrom: str, pos: int, ref: str, alts: tuple[str, ...]) -> tuple[str, str | None, str]:
    """How a chip call is written at an engine site: (kind, alt, GT or reason).

    kind is "no_call" (the chip did not call it: read as reference, like any untyped site), "reference", "call", or "hole"
    (the call cannot be written on the plus strand of this site; the third field says why)."""
    raw = str(chip_gt or "").strip().upper()
    if raw in NO_CALL or "-" in raw:
        return "no_call", None, ""
    if not is_snv(ref, alts):
        return "hole", None, "an indel site: a chip call cannot be written as a sequence change"
    reading = genotype_strand.read(rsid, raw)
    letters = re.sub(r"[^A-Z]", "", str(reading.genotype).upper())
    one_copy = haploid(chrom, pos)
    if one_copy:
        if len(letters) == 2 and letters[0] == letters[1]:
            letters = letters[0]
        if len(letters) != 1:
            return "hole", None, f"{raw}: two different letters where an XY person carries one copy"
    elif len(letters) != 2:
        return "hole", None, f"{raw}: not a two-letter call on a two-copy chromosome"
    if not set(letters) <= {ref, *alts}:
        return "hole", None, (f"{raw}: read as {letters} ({reading.state}), and {letters} is not a plus-strand allele of this "
                              f"site ({ref}>{','.join(alts)})")
    nonref = [x for x in letters if x != ref]
    if not nonref:
        return "reference", None, ""
    if len(set(nonref)) > 1:
        return "hole", None, f"{raw}: two different alternate alleles"
    gt = "1" if one_copy else ("1/1" if len(nonref) == 2 else "0/1")
    return "call", nonref[0], gt


def ldlr_finding() -> dict:
    """The first Pathogenic LDLR single-nucleotide variant with at least two review stars, by position, then accession."""
    with gzip.open(CLINVAR_LDLR, "rt", encoding="utf-8") as fh:
        lines = [ln.rstrip("\n").split("\t") for ln in fh if not ln.startswith("#")]
    head, rows = lines[0], lines[1:]
    rows = [dict(zip(head, r, strict=False)) for r in rows]
    picked = sorted((r for r in rows if r.get("sig") == "Pathogenic" and r.get("vc") == "single_nucleotide_variant"
                     and int(r.get("stars") or 0) >= 2 and len(r["ref"]) == 1 and len(r["alt"]) == 1),
                    key=lambda r: (int(r["pos"]), r.get("vcv", "")))
    if not picked:
        raise SystemExit("no LDLR record in the snapshot meets the rule")
    r = picked[0]
    return {"chrom": r["chrom"], "pos": int(r["pos"]), "ref": r["ref"].upper(), "alt": r["alt"].upper(), "vcv": r["vcv"],
            "title": r.get("title", ""), "stars": int(r["stars"]), "sig": r["sig"]}


def gene_regions() -> dict[str, list[tuple[int, int]]]:
    """GRCh38 spans of the gene-screen genes and the drug-gene reference windows, padded."""
    from risk.gene_detection.detect import load_model
    regions: dict[str, list[tuple[int, int]]] = {}
    for gz in sorted((ROOT / "data" / "gene_detection" / "clinvar").glob("*.tsv.gz")):
        try:
            m = load_model(gz.name.removesuffix(".tsv.gz"))
        except Exception:  # a gene the screen lists with no model on this build
            continue
        lo, hi = m.span_g()
        regions.setdefault(contig(m.chrom), []).append((lo - GENE_PAD, hi + GENE_PAD))
    for g in json.loads(PGX.read_text(encoding="utf-8"))["genes"].values():
        windows = g.get("reference_windows") or {}
        for w in (windows.values() if isinstance(windows, dict) else windows):
            if isinstance(w, dict) and isinstance(w.get("start"), int) and w.get("seq"):
                lo, hi = w["start"], w["start"] + len(w["seq"]) - 1
                regions.setdefault(contig(g["chrom"]), []).append((lo - GENE_PAD, hi + GENE_PAD))
    return regions


def header() -> list[str]:
    return ["##fileformat=VCFv4.2",
            f"##source={SYNTHETIC} (GenomeLens matched sequencing fixture, tools/demo/make_synthetic_matched_wgs.py)",
            f"##comment={SYNTHETIC}. The calls of data/test_genome.txt at the sites the engine reads, reference blocks over the "
            "gene screen, drug-gene windows and engine sites, and one public ClinVar LDLR record chosen by rule. "
            "No real sample, read or call was used.",
            '##FILTER=<ID=PASS,Description="All filters passed">',
            '##DRAGENVersion=<ID=dragen,Version="SW: 07.021.624.3.10.9">',
            '##DRAGENCommandLine=<ID=dragen,Version="SW: 07.021.624.3.10.9",CommandLineOptions="--vc-emit-ref-confidence GVCF">',
            "##reference=GRCh38", *contig_lines(),
            '##ALT=<ID=NON_REF,Description="Represents any possible alternative allele at this location">',
            '##INFO=<ID=END,Number=1,Type=Integer,Description="Stop position of the interval">',
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">',
            '##INFO=<ID=MQ,Number=1,Type=Float,Description="RMS Mapping Quality">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
            '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">',
            '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP in the block">',
            '##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled likelihoods">',
            f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{NAME}"]


def build() -> tuple[str, dict]:
    chip, sites, lengths = chip_calls(), engine_sites(), contig_lengths()
    regions = gene_regions()
    calls: dict[tuple[str, int], tuple[str, str, str]] = {}
    holes: dict[tuple[str, int], int] = {}          # (contig, start) -> length left uncovered
    unwritten: list[dict] = []
    man: dict = {"source": SYNTHETIC, "chip_file": "data/test_genome.txt",
                 "chip_sha256": hashlib.sha256(CHIP.read_bytes()).hexdigest(),
                 "person": "XY (the made-up labs say male; the chip types Y): chrX and chrY outside the PARs and chrM are haploid",
                 "engine_sites": len(sites),
                 "engine_indel_sites": sum(1 for (_, _, r, a) in sites.values() if not is_snv(r, a)),
                 "sites_typed_by_the_chip": 0, "chip_reference_calls": 0, "non_reference_calls_from_the_chip": 0,
                 "chip_no_calls_read_as_reference": 0, "sites_the_chip_leaves_untyped": 0}
    for rsid, (chrom, pos, ref, alts) in sorted(sites.items()):
        if chrom not in lengths:
            raise SystemExit(f"{rsid}: contig {chrom} is not declared in the header")
        span = max(1, len(ref))
        regions.setdefault(chrom, []).append((pos - LOCUS_PAD, pos + span - 1 + LOCUS_PAD))
        if rsid not in chip:
            man["sites_the_chip_leaves_untyped"] += 1
            continue
        kind, alt, gt = place(rsid, chip[rsid], chrom, pos, ref, alts)
        if kind == "no_call":
            man["chip_no_calls_read_as_reference"] += 1
            continue
        man["sites_typed_by_the_chip"] += 1
        if kind == "reference":
            man["chip_reference_calls"] += 1
        elif kind == "call":
            calls[(chrom, pos)] = (ref, alt or "", gt)
            man["non_reference_calls_from_the_chip"] += 1
        else:
            holes[(chrom, pos)] = span
            unwritten.append({"rsid": rsid, "chrom": chrom, "pos": pos, "chip_call": chip[rsid], "why": gt})
    f = ldlr_finding()
    key = (contig(f["chrom"]), f["pos"])
    if key in calls or key in holes:
        raise SystemExit(f"the LDLR finding at {key} collides with a chip site")
    calls[key] = (f["ref"], f["alt"], "0/1")
    man["sequencing_only_finding"] = {**f, "gt": "0/1",
                                      "rule": "first Pathogenic LDLR SNV with >= 2 review stars, by position, then accession"}
    regions.setdefault(key[0], []).append((f["pos"] - LOCUS_PAD, f["pos"] + LOCUS_PAD))
    man["chip_calls_left_uncovered"] = unwritten
    body, nb = [], 0
    for chrom in sorted(regions, key=lambda x: ORDER.get(x, 99)):
        top = lengths[chrom]
        events = sorted([p for (ch, p) in calls if ch == chrom] + [p for (ch, p) in holes if ch == chrom])
        for s, e in _merge([(max(1, lo), min(top, hi)) for lo, hi in regions[chrom]]):
            rng = random.Random(f"matched:{chrom}:{s}")
            pos = s
            while pos <= e:
                nxt = next((p for p in events if pos <= p <= e), None)
                if nxt == pos:
                    if (chrom, pos) in calls:
                        ref, alt, gt = calls[(chrom, pos)]
                        body.append(_call(chrom, pos, ref, alt, gt, rng))
                        pos += len(ref)
                    else:
                        pos += holes[(chrom, pos)]
                    continue
                stop = e if nxt is None else nxt - 1
                end = min(stop, pos + rng.randint(800, 6000) - 1)
                body.append(_block(chrom, pos, end, "N", rng))
                nb += 1
                pos = end + 1
    man["n_reference_blocks"], man["n_variant_records"] = nb, len(calls)
    return "\n".join(header() + body) + "\n", man


def main() -> int:
    text, man = build()
    OUT.mkdir(parents=True, exist_ok=True)
    plain = OUT / f"{NAME}.snp-indel.genome.vcf"
    plain.write_text(text, encoding="utf-8")
    _bgzip(plain, OUT / f"{NAME}.snp-indel.genome.vcf.gz")
    plain.unlink()
    (OUT / "manifest.json").write_text(json.dumps(man, indent=2) + "\n", encoding="utf-8")
    print(f"{NAME}: {man['n_variant_records']} variant records, {man['n_reference_blocks']} reference blocks; "
          f"{man['sites_typed_by_the_chip']} of {man['engine_sites']} engine sites typed by the chip, "
          f"{len(man['chip_calls_left_uncovered'])} left uncovered")
    return 0


if __name__ == "__main__":
    sys.exit(main())
