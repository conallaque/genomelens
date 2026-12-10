# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Copy only the reads a hard-gene caller needs into a small private BAM, in the contig naming that caller expects. 2026-10-20.

WHY. The pinned callers (core/external_callers.py) read a BAM by region. Two problems sit between a person's alignment and them:
  * NAMING. Cyrius looks its regions up as `chr22`, `chr6` ...; an alignment against an Ensembl reference names them `22`, `6`. A slice in
    the caller's spelling fixes that without touching the person's file.
  * SIZE AND PRIVACY. A caller handed the whole genome reads only a few hundred kilobases of it. A slice holds just those regions, so a run
    leaves a few megabytes behind in a private work folder rather than a second copy of anyone's genome.
The source is opened read-only (a local BAM/CRAM or a public CRAM over HTTPS, with its reference for decoding). Reads are copied unchanged
apart from the contig names; a read that falls in two regions is written once. The slice is sorted and indexed.

The work folder must be outside iCloud-synced Desktop/Documents (same rule as tools/fastq_to_bam.py).
"""
from __future__ import annotations

from pathlib import Path

from core.variant_norm import bare_chrom

ICLOUD_ROOTS = ("Desktop", "Documents")
CHUNK_REGIONS = 40
GAP_KEEP_TOGETHER = 1_000


class SliceError(RuntimeError):
    pass


_bare = bare_chrom  # one chromosome normalizer: `core.variant_norm.bare_chrom` (chr7 -> 7, chrM -> MT)


def ucsc_name(name: str) -> str:
    b = _bare(name)
    return "chrM" if b == "MT" else f"chr{b}"


def ensembl_name(name: str) -> str:
    return _bare(name)


NAMINGS = {"ucsc": ucsc_name, "ensembl": ensembl_name}


def refuse_synced_folder(p: Path) -> None:
    p = Path(p).expanduser().resolve()
    home = Path.home().resolve()
    for part in ICLOUD_ROOTS:
        root = home / part
        if (root in p.parents or p == root) and not any(seg.endswith(".nosync") for seg in p.parts):
            raise SliceError(f"{p} is inside {root}, which syncs to the cloud; use a folder outside it")


def _resolve(src_names: set[str], chrom: str) -> str | None:
    for cand in (chrom, _bare(chrom), ucsc_name(chrom)):
        if cand in src_names:
            return cand
    return None


def _slice_part(source: str, reference: str | None, todo: list, header: dict, name_of: dict, out_path: str, add_rg: str | None = None, dedupe: bool = True) -> int:
    """One worker: fetch its regions into a sorted part BAM. Module level so a process pool can run it.

    `dedupe=False` keeps no record of the reads already written: it is only safe when the regions do not overlap, and it is what a whole-contig slice needs, because the record is
    one entry per read (tens of millions on a 30x chromosome 1)."""
    import pysam
    pysam.set_verbosity(0)
    kw = {"reference_filename": reference} if reference else {}
    src = pysam.AlignmentFile(source, "rc" if str(source).endswith(".cram") else "rb", **kw)
    tmp = out_path + ".unsorted.bam"
    seen: set[tuple] = set()
    kept = {sq["SN"] for sq in header["SQ"]}
    n = 0
    try:
        with pysam.AlignmentFile(tmp, "wb", header=header) as out:
            for c, start, end in todo:
                it = src.fetch(c) if start is None else src.fetch(c, start, end)
                for r in it:
                    if dedupe:
                        key = (r.query_name, r.flag, r.reference_id, r.reference_start)
                        if key in seen:
                            continue
                        seen.add(key)
                    d = r.to_dict()
                    if add_rg:
                        d["tags"] = [t for t in d.get("tags", []) if not t.startswith("RG:")] + [f"RG:Z:{add_rg}"]
                    d["ref_name"] = name_of.get(d["ref_name"], d["ref_name"])
                    if d.get("next_ref_name") not in ("=", "*"):
                        d["next_ref_name"] = name_of.get(d["next_ref_name"], d["next_ref_name"])
                        if d["next_ref_name"] not in kept:
                            # the mate sits on a contig this slice leaves out (a decoy, an alt or HLA contig): written as is, pysam gives it contig id -1,
                            # which a caller reads as the LAST contig (ExpansionHunter then tries to fetch "MT:142731" and aborts). Mark the mate as not in the file.
                            flag = (int(d["flag"]) | 0x8) & ~0x20
                            d.update(flag=str(flag), next_ref_name="*", next_ref_pos="0", length="0")
                    out.write(pysam.AlignedSegment.from_dict(d, out.header))
                    n += 1
    finally:
        src.close()
    pysam.sort("-o", out_path, tmp)
    Path(tmp).unlink(missing_ok=True)
    return n


def extract_slice(source: str, regions: list[tuple[str, int, int]], out_bam: Path, *, naming: str = "ucsc",
                  reference: str | None = None, extra_contig_prefixes: tuple[str, ...] = (), workers: int = 1,
                  only_contigs: set[str] | frozenset[str] | None = None, with_read_group: bool = False, dedupe: bool = True) -> dict:
    """Write the reads of `regions` (any spelling) from `source` to `out_bam`, contigs renamed by `naming`. Returns counts only.

    `extra_contig_prefixes` copies whole contigs whose names start with one of them (a public CRAM's HLA-* alt contigs, where some
    HLA reads are placed); the alignment of the person never has those, so they are simply absent there.

    `with_read_group` gives the slice ONE read group (ID genomelens, sample "sample") and tags every read with it, replacing the source's own: a caller such as GATK takes the sample
    name from the read group and refuses a read whose group the header does not list.

    `only_contigs` keeps only the header contigs whose RENAMED spelling is in the set (a caller such as GATK refuses a header that lists contigs its
    reference lacks: decoys, HLA and alt contigs); reads on a dropped contig are never fetched.

    `dedupe=False` skips the check that writes a read once when two regions both contain it; pass it only for regions that do not overlap (one region per contig is the case that needs it,
    since the check holds one entry per read).

    `workers` > 1 fetches in parallel processes, each with its own handle on the source. Worth it only for a REMOTE source: Cyrius's
    3,000 normalization windows are 3,000 separate range requests. Each contig goes to one worker, so a read can only repeat inside
    one worker, where it is dropped; the parts are sorted and merged."""
    import pysam
    if naming not in NAMINGS:
        raise SliceError(f"unknown naming {naming!r}")
    out_bam = Path(out_bam)
    refuse_synced_folder(out_bam.parent)
    out_bam.parent.mkdir(parents=True, exist_ok=True)
    rename = NAMINGS[naming]
    pysam.set_verbosity(0)
    kw = {"reference_filename": reference} if reference else {}
    with pysam.AlignmentFile(source, "rc" if str(source).endswith(".cram") else "rb", **kw) as src:
        sq = src.header.to_dict().get("SQ", [])
    names = {s["SN"] for s in sq}
    keep_extra = [s["SN"] for s in sq if extra_contig_prefixes and s["SN"].startswith(extra_contig_prefixes)]
    new_sq = [{"SN": (s["SN"] if s["SN"] in keep_extra else rename(s["SN"])), "LN": s["LN"]} for s in sq]
    if only_contigs is not None:
        dropped = {s["SN"] for s, n in zip(sq, new_sq, strict=True) if n["SN"] not in only_contigs}
        sq = [s for s in sq if s["SN"] not in dropped]
        new_sq = [n for n in new_sq if n["SN"] in only_contigs]
        names = names - dropped
    if len({s["SN"] for s in new_sq}) != len(new_sq):
        raise SliceError("renaming would merge two contigs")
    name_of = {s["SN"]: n["SN"] for s, n in zip(sq, new_sq, strict=True)}
    header = {"HD": {"VN": "1.6", "SO": "unsorted"}, "SQ": new_sq}
    rg_id = None
    if with_read_group:
        rg_id = "genomelens"
        header["RG"] = [{"ID": rg_id, "SM": "sample", "PL": "ILLUMINA"}]
    by_contig: dict[str, list] = {}
    missing: list[str] = []
    for chrom, start, end in regions:
        c = _resolve(names, chrom)
        if c is None:
            missing.append(chrom)
            continue
        by_contig.setdefault(c, []).append((c, max(0, int(start)), int(end)))
    for c in keep_extra:
        by_contig.setdefault(c, []).append((c, None, None))
    for c in by_contig:                                     # genomic order within a contig keeps the reads of one container together
        by_contig[c].sort(key=lambda x: (x[1] or 0))
    # CHUNKS, not whole contigs, so 3,000 windows spread evenly over the workers; a chunk never splits two regions closer than
    # GAP_KEEP_TOGETHER, so no read can straddle two workers (Cyrius's windows sit ~1 Mb apart; its locus rows are adjacent)
    chunks: list[list] = []
    for c in by_contig:
        cur: list = []
        for reg in by_contig[c]:
            if cur and len(cur) >= CHUNK_REGIONS and (reg[1] is None or cur[-1][2] is None
                                                       or reg[1] - cur[-1][2] > GAP_KEEP_TOGETHER):
                chunks.append(cur)
                cur = []
            cur.append(reg)
        if cur:
            chunks.append(cur)
    n_workers = max(1, min(int(workers), len(chunks)))
    buckets: list[list] = [[] for _ in range(n_workers)]
    for i, ch in enumerate(chunks):
        buckets[i % n_workers].extend(ch)
    parts = [str(out_bam) + f".part{i}.bam" for i in range(n_workers)]
    if n_workers == 1:
        n_reads = _slice_part(str(source), reference, buckets[0], header, name_of, parts[0], rg_id, dedupe)
    else:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            n_reads = sum(ex.map(_slice_part, [str(source)] * n_workers, [reference] * n_workers, buckets,
                                 [header] * n_workers, [name_of] * n_workers, parts, [rg_id] * n_workers, [dedupe] * n_workers))
    if len(parts) == 1:
        Path(parts[0]).replace(out_bam)
    else:
        pysam.merge("-f", str(out_bam), *parts)
        for p_ in parts:
            Path(p_).unlink(missing_ok=True)
    pysam.index(str(out_bam))
    return {"reads": n_reads, "regions": sum(len(v) for v in by_contig.values()), "missing_contigs": sorted(set(missing))}


def write_fastq(bam: Path, fq: Path) -> int:
    """Every primary read of a slice as single-end FASTQ (original orientation restored), for callers that align reads themselves."""
    import pysam
    n = 0
    with pysam.AlignmentFile(str(bam), "rb") as f, open(fq, "w") as out:
        for r in f.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary or r.query_sequence is None:
                continue
            seq, qual = r.query_sequence, pysam.qualities_to_qualitystring(r.query_qualities) if r.query_qualities is not None else "I" * len(r.query_sequence)
            if r.is_reverse:
                seq = seq[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))
                qual = qual[::-1]
            mate = "/2" if r.is_read2 else "/1"
            out.write(f"@{r.query_name}{mate}\n{seq}\n+\n{qual}\n")
            n += 1
    return n
