# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Star-allele truth for the ten PGx genes from phased HPRC release-2 assemblies: "computed from phased assemblies, not lab-typed" (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_assembly_pgx --align SAMPLE --minimap2 PATH --cache DIR       # stage 1: one sample, its two assemblies one at a time, deleted after use
    python3 -m tools.benchmark.public_truth_assembly_pgx --derive --cache DIR [--out FILE]                # stage 2: per-site audit trail and the diplotype of every sample-gene

STAGE 1. For every position at which CPIC's allele definitions (`validation/public_truth/assembly_truth_definitions.json`, CC0, a copy of Lane B (2)'s data) define an allele of
CYP2C19, CYP2C9, CYP3A5, TPMT, NUDT15, SLCO1B1, UGT1A1, CYP2B6, DPYD or VKORC1, a GRCh38 window of that position +/- 300 bp is aligned to the sample's haplotype assembly with
minimap2 (`-x asm20 -c --cs`), and the best alignment covering the window is kept with its `cs` string (small: a few hundred bytes per window). The assembly (~0.9 GB) is deleted
after use; only these strings are kept.

STAGE 2. From the `cs` string the haplotype's sequence over the reference span of each defining variant is rebuilt and compared with the reference window and with the window the
variant would give (from CPIC's HGVS text: substitutions, deletions, insertions, duplications and repeat counts). A site is `ref`, `alt:<allele>`, or `unresolved` (neither; or no
alignment). A haplotype's allele is the CPIC allele with the most defining sites all of which the haplotype carries, provided every variant the haplotype carries at a defining
position is explained by it; otherwise, or when a defining position a candidate allele needs is unresolved, the gene is UNRESOLVED for that haplotype and the sample-gene pair is
excluded: nothing is guessed. The audit trail keeps every site with its observed bases.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFS = ROOT / "validation" / "public_truth" / "assembly_truth_definitions.json"
REF = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "validation-public" / "ref" / "GRCh38_full_analysis_set_plus_decoy_hla.fa"
FLANK = 300
PAD = 20
IUPAC = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "N": "ACGT"}
GENES = ("CYP2C19", "CYP2C9", "CYP3A5", "TPMT", "NUDT15", "SLCO1B1", "UGT1A1", "CYP2B6", "DPYD", "VKORC1")


def defs() -> dict:
    return json.loads(DEFS.read_text())["genes"]


def read_ref(chrom: str, start: int, end: int, fasta: Path = REF) -> str:
    """1-based inclusive reference sequence from an indexed FASTA."""
    for line in Path(str(fasta) + ".fai").read_text().splitlines():
        name, _, offset, bases, width = line.split("\t")[:5]
        if name == f"chr{chrom}" or name == chrom:
            offset, bases, width = int(offset), int(bases), int(width)
            a, b = start - 1, end
            lo = offset + a // bases * width + a % bases
            hi = offset + (b - 1) // bases * width + (b - 1) % bases + 1
            with fasta.open("rb") as h:
                h.seek(lo)
                return h.read(hi - lo).decode().replace("\n", "").upper()
    raise KeyError(chrom)


def sites_of(gene_defs: dict) -> dict[int, list[dict]]:
    out: dict[int, list[dict]] = {}
    for name, a in gene_defs["alleles"].items():
        for s in a["sites"]:
            out.setdefault(int(s["position"]), []).append({"allele": name, "variant": s["allele"], "hgvs_g": s.get("hgvs_g", ""), "reference": bool(a.get("reference"))})
    return out


def windows(gene: str, gene_defs: dict) -> list[tuple[str, int, int]]:
    """Merged windows (name, start, end) over the gene's defining positions, +/- FLANK."""
    pos = sorted(sites_of(gene_defs))
    chrom = gene_defs["chrom"]
    spans: list[list[int]] = []
    for p in pos:
        lo, hi = max(1, p - FLANK), p + FLANK
        if spans and lo <= spans[-1][1]:
            spans[-1][1] = max(spans[-1][1], hi)
        else:
            spans.append([lo, hi])
    return [(f"{gene}|{chrom}|{lo}|{hi}", lo, hi) for lo, hi in spans]


def write_queries(out: Path) -> list[dict]:
    d = defs()
    meta, text = [], []
    for gene in GENES:
        for name, lo, hi in windows(gene, d[gene]):
            text.append(f">{name}\n{read_ref(d[gene]['chrom'], lo, hi)}\n")
            meta.append({"name": name, "gene": gene, "chrom": d[gene]["chrom"], "start": lo, "end": hi})
    out.write_text("".join(text))
    return meta


def assembly_urls(sample: str) -> dict[str, tuple[str, str]]:
    from tools.benchmark.public_truth_hprc import assembly_urls as au
    return au(sample)


def parse_paf_cs(stdout: str) -> dict[str, dict]:
    """Best alignment per query window: the one covering the most of it (ties: higher identity)."""
    best: dict[str, dict] = {}
    for ln in stdout.splitlines():
        f = ln.split("\t")
        if len(f) < 12:
            continue
        cs = next((x[5:] for x in f[12:] if x.startswith("cs:Z:")), None)
        if cs is None:
            continue
        qlen, qs, qe, strand, tname, ts, te, matches, blen = int(f[1]), int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])
        cand = {"qlen": qlen, "qstart": qs, "qend": qe, "strand": strand, "target": tname, "tstart": ts, "tend": te, "identity": round(matches / blen, 4), "cs": cs}
        cur = best.get(f[0])
        if cur is None or (qe - qs, cand["identity"]) > (cur["qend"] - cur["qstart"], cur["identity"]):
            best[f[0]] = cand
    return best


def align_haplotype(sample: str, hap: str, url: str, md5: str, minimap2: str, queries: Path, cache: Path, threads: int = 6) -> dict:
    work = cache / "asmpgx" / "work"
    work.mkdir(parents=True, exist_ok=True)
    gz = work / f"{sample}.{hap}.fa.gz"
    subprocess.run(["curl", "-sS", "-L", "--retry", "5", "-C", "-", "-o", str(gz), url], check=True)
    try:
        r = subprocess.run([minimap2, "-x", "asm20", "-c", "--cs", "--secondary=no", "-t", str(threads), str(gz), str(queries)], capture_output=True, text=True, check=True)
        hits = parse_paf_cs(r.stdout)
    finally:
        size = gz.stat().st_size if gz.exists() else 0
        gz.unlink(missing_ok=True)
    return {"sample": sample, "haplotype": hap, "assembly_url": url, "assembly_md5_listed": md5, "assembly_bytes": size, "windows": hits}


def align_sample(sample: str, minimap2: str, cache: Path) -> None:
    out = cache / "asmpgx"
    out.mkdir(parents=True, exist_ok=True)
    q = out / "queries.fa"
    if not q.exists():
        (out / "queries.json").write_text(json.dumps(write_queries(q)))
    for hap, (url, md5) in sorted(assembly_urls(sample).items()):
        done = out / f"{sample}.hap{hap}.json"
        if done.exists():
            continue
        done.write_text(json.dumps(align_haplotype(sample, hap, url, md5, minimap2, q, cache)))
        print(sample, hap, len(json.loads(done.read_text())["windows"]), "windows", flush=True)


# ---- stage 2 --------------------------------------------------------------------------------------------------------------------------

COMP = str.maketrans("ACGTN", "TGCAN")


def hap_sequence(hit: dict, win_start: int, lo: int, hi: int, ref_window: str) -> str | None:
    """The haplotype's sequence over reference positions lo..hi (1-based, inclusive), in the window's (GRCh38) orientation, rebuilt from the alignment's `cs` string, or None where the
    alignment does not cover them. The query is the GRCh38 window and the target is the assembly, so `cs` is written from the assembly's side: `*xy` is assembly base x against window base y,
    `+seq` is window-only sequence (deleted in the assembly), `-seq` is assembly-only sequence (inserted in the assembly). On a minus-strand hit `cs` runs along the assembly forward, which is the
    window backwards."""
    minus = hit["strand"] == "-"
    idx = hit["qend"] - 1 if minus else hit["qstart"]            # window index (0-based) of the first position the walk visits
    step = -1 if minus else 1
    base: dict[int, str] = {}
    before: dict[int, str] = {}
    after: dict[int, str] = {}
    last = None

    def fix(x: str) -> str:
        return x.upper().translate(COMP) if minus else x.upper()
    for m in re.finditer(r":(\d+)|\*([acgtn])([acgtn])|\+([acgtn]+)|-([acgtn]+)", hit["cs"]):
        if m.group(1):
            for _ in range(int(m.group(1))):
                base[idx] = ref_window[idx]
                last = idx
                idx += step
        elif m.group(2):
            base[idx] = fix(m.group(2))
            last = idx
            idx += step
        elif m.group(4):
            for _ in range(len(m.group(4))):
                base[idx] = ""
                last = idx
                idx += step
        else:
            ins = fix(m.group(5))[::-1] if minus else fix(m.group(5))
            if minus:
                before[idx] = before.get(idx, "") + ins
            elif last is not None:
                after[last] = after.get(last, "") + ins
    positions = range(lo - win_start, hi - win_start + 1)
    if any(i not in base for i in positions):
        return None
    return "".join(before.get(i, "") + base[i] + after.get(i, "") for i in positions)


def apply_hgvs(seq: str, lo: int, hgvs: str, variant: str) -> tuple[str, int, int] | None:
    """The window `seq` (starting at reference position `lo`) with a CPIC variant applied, and the span it covers, or None where the text is not understood."""
    m = re.match(r"g\.(\d+)(?:_(\d+))?(del|dup|ins([ACGT]+))?(.*)", hgvs.split(";")[0].strip())
    rep = re.match(r"g\.(\d+)([ACGT]+)\[(\d+)\]", hgvs.split(";")[0].strip())
    if rep:
        return None                                               # repeat counts are read from the haplotype directly, not applied
    if not m:
        return None
    a = int(m.group(1))
    b = int(m.group(2) or a)
    kind = m.group(3) or ""
    if kind == "del":
        return seq[: a - lo] + seq[b - lo + 1:], a, b
    if kind == "dup":
        return seq[: b - lo + 1] + seq[a - lo: b - lo + 1] + seq[b - lo + 1:], a, b
    if kind.startswith("ins"):
        return seq[: a - lo + 1] + m.group(4) + seq[a - lo + 1:], a, b
    return None


def site_state(chrom: str, gene_hits: dict[str, dict], windows_meta: list[dict], pos: int, entries: list[dict]) -> dict:
    """The haplotype's state at one defining position: 'ref', 'alt:<letter or text>' or 'unresolved', with the bases seen."""
    meta = next((w for w in windows_meta if w["chrom"] == chrom and w["start"] <= pos <= w["end"]), None)
    if meta is None or meta["name"] not in gene_hits:
        return {"state": "unresolved", "why": "no alignment of the window"}
    hit = gene_hits[meta["name"]]
    if hit["identity"] < 0.9 or (hit["qend"] - hit["qstart"]) < 0.9 * hit["qlen"]:
        return {"state": "unresolved", "why": "window aligned poorly"}
    ref_window = read_ref(chrom, meta["start"], meta["end"])
    snv_letters = {e["variant"] for e in entries if re.fullmatch(r"[A-Z]", e["variant"])}
    non_snv = [e for e in entries if not re.fullmatch(r"[A-Z]", e["variant"])]
    ref_base = ref_window[pos - meta["start"]]
    if snv_letters and not non_snv:
        seq = hap_sequence(hit, meta["start"], pos, pos, ref_window)
        if seq is None or len(seq) != 1:
            return {"state": "unresolved", "why": "position not covered by one aligned base", "seen": seq}
        return {"state": "ref" if seq == ref_base else f"alt:{seq}", "seen": seq, "ref": ref_base, "obs": seq}
    # an indel, duplication or repeat site: compare the window around it with the reference and with what each CPIC variant would give
    lo, hi = max(meta["start"], pos - PAD), min(meta["end"], pos + PAD + 12)
    seq = hap_sequence(hit, meta["start"], lo, hi, ref_window)
    if seq is None:
        return {"state": "unresolved", "why": "window not covered", "seen": None}
    ref_seq = ref_window[lo - meta["start"]: hi - meta["start"] + 1]
    reps = [e for e in non_snv if re.match(r"([ACGT]+)\((\d+)\)", e["variant"])]
    if reps:                                                      # a repeat site (UGT1A1 TA, NUDT15 GAGTCG, DPYD ATGA): CPIC counts the reference as its reference allele's number
        unit = re.match(r"([ACGT]+)\(", reps[0]["variant"]).group(1)
        runs = lambda x: max([len(m.group(0)) // len(unit) for m in re.finditer(f"(?:{unit})+", x)] or [0])   # noqa: E731
        ref_n = next((int(re.match(r"[ACGT]+\((\d+)\)", e["variant"]).group(1)) for e in reps if e.get("reference")), None)
        n_hap, n_ref = runs(seq), runs(ref_seq)
        if n_ref == 0 or n_hap == 0 or ref_n is None:
            return {"state": "unresolved", "why": "repeat not found or CPIC gives no reference count", "seen": seq}
        n_cpic = n_hap + (ref_n - n_ref)
        return {"state": "ref" if n_hap == n_ref else f"alt:{unit}({n_cpic})", "seen": seq, "obs": f"{unit}({n_cpic})", "repeat_units": n_hap}
    if seq == ref_seq:
        return {"state": "ref", "seen": seq, "obs": "ref"}
    for e in non_snv:
        applied = apply_hgvs(ref_window[lo - meta["start"]: hi - meta["start"] + 1], lo, e["hgvs_g"], e["variant"])
        if applied and applied[0] == seq:
            return {"state": f"alt:{e['variant']}", "seen": seq, "obs": e["variant"]}
    return {"state": "unresolved", "why": "differs from the reference and from every CPIC variant at the site", "seen": seq}


def expands(letter: str) -> set[str]:
    return set(IUPAC.get(letter, letter))


def site_matches(v: str, st: dict) -> bool:
    obs = st.get("obs")
    if obs is None:
        return False
    if re.fullmatch(r"[A-Z]", v):
        return len(obs) == 1 and obs in expands(v)
    return obs == v


def assign(gene: str, gene_defs: dict, states: dict[int, dict]) -> dict:
    """The CPIC allele (or, for DPYD, the set of single-variant alleles) a haplotype carries, or why the gene is unresolved for it."""
    alleles = gene_defs["alleles"]
    by_pos = sites_of(gene_defs)
    unresolved = [p for p in by_pos if states[p]["state"] == "unresolved"]
    carried = {p: states[p]["state"][4:] for p in by_pos if states[p]["state"].startswith("alt:")}
    if unresolved:
        return {"status": "unresolved", "why": f"{len(unresolved)} defining position(s) unresolved: " + ", ".join(str(p) for p in unresolved[:6]), "carried": carried}
    cand = [n for n, a in alleles.items() if a["sites"] and all(site_matches(s["allele"], states[int(s["position"])]) for s in a["sites"])]
    if gene == "DPYD":
        if not carried:
            return {"status": "called", "allele": "Reference", "carried": {}}
        covered: set[int] = set()
        chosen: list[str] = []
        for n in sorted((c for c in cand if not alleles[c].get("reference")), key=lambda c: -len(alleles[c]["sites"])):
            pos = {int(s["position"]) for s in alleles[n]["sites"]}
            if not pos <= covered:
                chosen.append(n)
                covered |= pos
        if set(carried) - covered:
            return {"status": "unresolved", "why": "carried variants match no CPIC allele: " + ", ".join(str(p) for p in sorted(set(carried) - covered)), "carried": carried}
        return {"status": "called", "allele": ", ".join(sorted(chosen)), "carried": carried}
    if not carried:                                               # every defining position reads as GRCh38: CPIC's reference allele
        ref = [n for n, a in alleles.items() if a.get("reference")]
        if len(ref) == 1:
            return {"status": "called", "allele": ref[0], "carried": {}}
    best = max(cand, key=lambda n: len(alleles[n]["sites"]), default=None)
    if best is None:
        return {"status": "unresolved", "why": "carried variants match no CPIC allele" if carried else "no CPIC allele matches", "carried": carried}
    top = [n for n in cand if len(alleles[n]["sites"]) == len(alleles[best]["sites"])]
    explained = {int(s["position"]) for s in alleles[best]["sites"]}
    if len(top) > 1:
        return {"status": "unresolved", "why": "tie between " + ", ".join(top), "carried": carried}
    if set(carried) - explained:
        return {"status": "unresolved", "why": "variants not explained by " + best + ": " + ", ".join(str(p) for p in sorted(set(carried) - explained)), "carried": carried}
    return {"status": "called", "allele": best, "carried": carried}


def derive_sample(sample: str, cache: Path, d: dict, meta: list[dict]) -> dict | None:
    haps = {}
    for p in sorted((cache / "asmpgx").glob(f"{sample}.hap*.json")):
        doc = json.loads(p.read_text())
        haps[doc["haplotype"]] = doc
    if len(haps) != 2:
        return None
    out = {"sample": sample, "genes": {}, "audit": {}}
    for gene in GENES:
        gd = d[gene]
        by_pos = sites_of(gd)
        calls, audit = {}, {}
        for hap, doc in haps.items():
            hits = {k: v for k, v in doc["windows"].items() if k.startswith(gene + "|")}
            states = {p: site_state(gd["chrom"], hits, [w for w in meta if w["gene"] == gene], p, ents) for p, ents in by_pos.items()}
            calls[hap] = assign(gene, gd, states)
            audit[hap] = {str(p): {"state": s["state"], **({"seen": s.get("seen")} if s["state"] != "ref" else {}), **({"why": s["why"]} if "why" in s else {})} for p, s in states.items() if s["state"] != "ref"}
        out["audit"][gene] = audit
        if all(c["status"] == "called" for c in calls.values()):
            out["genes"][gene] = {"status": "called", "alleles": sorted(c["allele"] for c in calls.values()), "per_haplotype": {h: c["allele"] for h, c in calls.items()}}
        else:
            out["genes"][gene] = {"status": "unresolved", "why": {h: c.get("why") for h, c in calls.items() if c["status"] != "called"}}
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--align"), ap.add_argument("--minimap2"), ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--derive", action="store_true"), ap.add_argument("--out", type=Path)
    a = ap.parse_args(argv)
    if a.align:
        align_sample(a.align, a.minimap2, a.cache)
        return 0
    d = defs()
    meta = json.loads((a.cache / "asmpgx" / "queries.json").read_text())
    samples = sorted({p.name.split(".")[0] for p in (a.cache / "asmpgx").glob("*.hap*.json")})
    rows = [r for s in samples if (r := derive_sample(s, a.cache, d, meta))]
    doc = {"label": "computed from phased assemblies, not lab-typed", "definitions_sha256": hashlib.sha256(DEFS.read_bytes()).hexdigest(), "samples": rows}
    if a.out:
        a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({r["sample"]: {g: (v.get("alleles") or "unresolved") for g, v in r["genes"].items()} for r in rows})[:3000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
