# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/chip/chip_regions_grch38.json: the canonical transcript's CDS exons for every clonal-hematopoiesis gene. 2026-11-07.

    python3 -m tools.builders.build_chip_regions GENES.txt            # prints what it would write
    python3 -m tools.builders.build_chip_regions GENES.txt --write    # writes data/chip/chip_regions_grch38.json

The gene list is the one in data/chip/chip_drivers.json (one symbol per line in GENES.txt). For each gene Ensembl's REST service (GRCh38) gives the canonical
transcript (for human genes Ensembl's canonical transcript is the MANE Select transcript) with its exons and the genomic start and end of its translation. The CDS exons are
those exons clipped to the translation, written in transcript order (a minus-strand gene lists its highest coordinates first), which is what core/chip_consequence.py reads.

CHECKED HERE. Each gene's CDS is read from the repository's GRCh38 FASTA and must start with ATG, end with a stop codon, have no internal stop and a length divisible by three; a gene
that fails is reported and left out, never written with a guess. The only network use in the program's builders besides the pinned-tool installer; the output is vendored so a run
never needs it.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from pathlib import Path

from core.chip_consequence import _CODON, _COMP, Gene
from core.paths import SCRIPT_DIR

REST = "https://rest.ensembl.org"
OUT = SCRIPT_DIR / "data" / "chip" / "chip_regions_grch38.json"


def _get(path: str, tries: int = 6) -> dict:
    """One Ensembl REST call, retried with a growing pause (the service answers 503 and times out under load)."""
    req = urllib.request.Request(f"{REST}{path}", headers={"Content-Type": "application/json", "Accept": "application/json"})
    for k in range(tries):
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.loads(r.read())
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(3 * (k + 1))
    raise RuntimeError("unreachable")


def canonical_cds(symbol: str) -> dict:
    """Ensembl's canonical transcript for `symbol` as {chrom, strand, transcript, cds: [[start, end], ...] in transcript order}.

    Two small calls rather than one with every transcript of the gene (`expand=1` on the symbol returns hundreds and times out): the gene gives the canonical transcript's id, and that
    transcript alone gives its exons and the genomic start and end of its translation."""
    g = _get(f"/lookup/symbol/homo_sapiens/{symbol}")
    tid = (g.get("canonical_transcript") or "").split(".")[0]
    if not tid:
        raise ValueError(f"{symbol}: Ensembl names no canonical transcript")
    t = _get(f"/lookup/id/{tid}?expand=1")
    tr = t.get("Translation")
    if not tr:
        raise ValueError(f"{symbol}: the canonical transcript {tid} has no translation")
    lo, hi = int(tr["start"]), int(tr["end"])                       # genomic, inclusive, lo < hi on either strand
    exons = sorted((int(e["start"]), int(e["end"])) for e in t["Exon"])
    cds = [(max(a, lo), min(b, hi)) for a, b in exons if b >= lo and a <= hi]
    strand = int(t["strand"])
    if strand < 0:
        cds = cds[::-1]
    return {"chrom": str(t["seq_region_name"]), "strand": strand, "transcript": t["id"] + ("." + str(t["version"]) if t.get("version") else ""),
            "cds": [list(x) for x in cds]}


UCSC = "https://api.genome.ucsc.edu"


def _ucsc(path: str, tries: int = 4) -> dict:
    """One UCSC Genome Browser API call (it answers in seconds where Ensembl's REST service was timing out), retried with a growing pause."""
    for k in range(tries):
        try:
            with urllib.request.urlopen(f"{UCSC}{path}", timeout=90) as r:
                return json.loads(r.read())
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(3 * (k + 1))
    raise RuntimeError("unreachable")


def mane_cds(symbol: str) -> dict:
    """The MANE Select transcript of `symbol` from the UCSC `mane` track (hg38) as {chrom, strand, transcript, cds: [[start, end], ...] in transcript order}.

    The track item gives the transcript's blocks (exons) and the genomic start and end of its coding sequence (`thickStart`, `thickEnd`, 0-based half open); the CDS exons are the blocks
    clipped to them, turned into 1-based inclusive intervals."""
    hits = _ucsc(f"/search?search={symbol}&genome=hg38")
    pos = None
    for m in hits.get("positionMatches", []):
        if m.get("trackName") == "mane":
            for x in m["matches"]:
                if x["posName"].split(" ")[0] == symbol:
                    pos = x["position"]
                    break
    if not pos:
        raise ValueError(f"{symbol}: no MANE Select transcript in the UCSC mane track")
    chrom, rng = pos.split(":")
    a, b = (int(x) for x in rng.split("-"))
    items = _ucsc(f"/getData/track?genome=hg38;track=mane;chrom={chrom};start={a - 1};end={b}").get("mane") or []
    sel = [t for t in items if t.get("geneName2") == symbol and t.get("maneStat") == "MANE Select"]
    if not sel:
        raise ValueError(f"{symbol}: the mane track returned no MANE Select item at {pos}")
    t = sel[0]
    starts = [int(x) for x in t["chromStarts"].strip(",").split(",")]
    sizes = [int(x) for x in t["blockSizes"].strip(",").split(",")]
    lo, hi = int(t["thickStart"]), int(t["thickEnd"])
    cds = []
    for st, sz in zip(starts, sizes, strict=True):
        e0, e1 = int(t["chromStart"]) + st, int(t["chromStart"]) + st + sz           # 0-based half open
        c0, c1 = max(e0, lo), min(e1, hi)
        if c1 > c0:
            cds.append((c0 + 1, c1))
    strand = -1 if t["strand"] == "-" else 1
    if strand < 0:
        cds = cds[::-1]
    return {"chrom": chrom[3:] if chrom.startswith("chr") else chrom, "strand": strand, "transcript": t["name"], "cds": [list(x) for x in cds]}


def refseq_cds(symbol: str, accession: str) -> dict:
    """The coding exons of RefSeq transcript `accession` (any version; the newest UCSC holds) from UCSC's curated RefSeq track (hg38), with each exon's number in
    the transcript (UTR exons counted), as {chrom, strand, transcript, cds, exon_numbers}. Used for the CHIP genes, whose driver list names the transcript its
    protein positions refer to (Bick et al. 2020, Supplementary Table 2)."""
    hits = _ucsc(f"/search?search={accession}&genome=hg38")
    pos = None
    for m in hits.get("positionMatches", []):
        if m.get("trackName") == "ncbiRefSeqCurated":
            for x in m["matches"]:
                if x["posName"].split(".")[0] == accession:
                    pos = x["position"]
                    break
    if not pos:
        raise ValueError(f"{symbol}: {accession} is not in UCSC's curated RefSeq track")
    chrom, rng = pos.split(":")
    a, b = (int(x) for x in rng.split("-"))
    items = _ucsc(f"/getData/track?genome=hg38;track=ncbiRefSeqCurated;chrom={chrom};start={a - 1};end={b}").get("ncbiRefSeqCurated") or []
    sel = sorted((t for t in items if t["name"].split(".")[0] == accession), key=lambda t: int(t["name"].split(".")[1]) if "." in t["name"] else 0)
    if not sel:
        raise ValueError(f"{symbol}: no {accession} item at {pos}")
    t = sel[-1]
    starts = [int(x) for x in t["exonStarts"].strip(",").split(",")]
    ends = [int(x) for x in t["exonEnds"].strip(",").split(",")]
    lo, hi = int(t["cdsStart"]), int(t["cdsEnd"])                         # 0-based half open
    strand = -1 if t["strand"] == "-" else 1
    n = len(starts)
    cds, nums = [], []
    for i, (e0, e1) in enumerate(zip(starts, ends, strict=True)):
        c0, c1 = max(e0, lo), min(e1, hi)
        if c1 > c0:
            cds.append((c0 + 1, c1))
            nums.append(i + 1 if strand > 0 else n - i)                  # exon 1 is the 5' exon of the transcript
    if strand < 0:
        cds, nums = cds[::-1], nums[::-1]
    return {"chrom": chrom[3:] if chrom.startswith("chr") else chrom, "strand": strand, "transcript": t["name"],
            "cds": [list(x) for x in cds], "exon_numbers": nums}


#: Transcripts whose translation genuinely starts at a non-AUG codon (RefSeq annotates it): the CDS starts with CTG there, which the check otherwise refuses.
NON_AUG_START = {"WT1": "NM_024426 initiates translation at a CUG codon upstream of the AUG"}


def check_gene(symbol: str, rec: dict, fasta) -> str | None:
    """None when the CDS is sound, else the reason it is not."""
    g = Gene(symbol, rec["chrom"], rec["strand"], tuple(tuple(x) for x in rec["cds"]), rec["transcript"])
    bases = [fasta.fetch(g.chrom, p - 1, p).upper() for p in g.positions()]      # transcript order already (a minus-strand gene runs downhill)
    seq = "".join(b.translate(_COMP) for b in bases) if g.strand < 0 else "".join(bases)
    if len(seq) % 3:
        return f"CDS length {len(seq)} is not a multiple of three"
    prot = [_CODON.get(seq[i:i + 3], "?") for i in range(0, len(seq), 3)]
    if prot[0] != "M" and not (seq[:3] == "CTG" and symbol in NON_AUG_START):
        return f"CDS starts {seq[:3]}, not ATG"
    if prot[-1] != "*":
        return "CDS does not end in a stop codon"
    if "*" in prot[:-1]:
        return f"internal stop at codon {prot.index('*') + 1}"
    if "?" in prot:
        return "an ambiguous base inside the CDS"
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("genes", help="a text file with one gene symbol per line, or - for every gene in data/chip/chip_drivers.json")
    ap.add_argument("--fasta", default=str(SCRIPT_DIR / "reference" / "genome" / "GRCh38.fa"))
    ap.add_argument("--source", choices=("refseq", "ucsc", "ensembl"), default="refseq",
                    help="refseq (default): the transcript data/chip/chip_drivers.json names for each gene, from UCSC's curated RefSeq track; ucsc or ensembl: the MANE Select transcript")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    import pysam
    fasta = pysam.FastaFile(a.fasta)
    drivers = json.loads((SCRIPT_DIR / "data" / "chip" / "chip_drivers.json").read_text())["genes"]
    accessions = {g: r["accession"] for g, r in drivers.items()}
    symbols = sorted(drivers) if a.genes == "-" else [s.strip() for s in Path(a.genes).read_text().split() if s.strip()]
    out, bad = {}, {}
    for s in symbols:
        try:
            if a.source == "refseq":
                rec = refseq_cds(s, accessions[s])
            else:
                rec = (canonical_cds if a.source == "ensembl" else mane_cds)(s)
            why = check_gene(s, rec, fasta)
        except Exception as e:
            why, rec = f"{type(e).__name__}: {e}", None
        if why:
            bad[s] = why
        else:
            out[s] = rec
        time.sleep(0.12)                                            # Ensembl allows 15 requests a second
    doc = {"build": "GRCh38", "source": ({"refseq": "UCSC curated RefSeq track (hg38): the transcript the driver list names for each gene",
                       "ucsc": "UCSC mane track (hg38): the MANE Select transcript", "ensembl": "Ensembl REST: the canonical transcript"}[a.source]
                      + "; its CDS checked against GRCh38.fa"), "genes": out}
    print(f"{len(out)} genes ok; {len(bad)} refused: {json.dumps(bad)}")
    if a.write:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        print(f"wrote {OUT}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
