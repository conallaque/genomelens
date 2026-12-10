# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SYNTHETIC - NOT A REAL PERSON. Builds the allergy-section gVCF fixtures in tests/fixtures/synthetic/allergy_wgs/.

    python3 -m tools.make_synthetic_allergy_wgs

Every genotype is chosen by this script to exercise a reading rule; every coordinate and reference base comes from the engine's own tables
(data/rsid_grch38_coordinates.tsv, the gene-detection transcripts) and is checked against reference/genome/GRCh38.fa when it is present. A
pathogenic variant is a public ClinVar record from the engine's vendored snapshot, chosen by rule, never invented.

  carrier     each readable SNV/indel locus whose effect allele is not the reference base is called heterozygous for that allele; the rest sit in
              reference blocks (so an effect allele that IS the reference base is carried twice). Blocks over every gene-screen gene.
  allref      the same block layout and no call anywhere (control)
  gene-affected  allref + one pathogenic ClinVar variant per gene-screen condition, in the zygosity the condition needs (AR homozygous, AD
              heterozygous, X-linked hemizygous: the sample is XY)
  gene-carrier   allref + the same variants called heterozygous in the recessive conditions only
  unread      no gene blocks, and only every other SNV locus covered: the rest are silent (no record, no block)

DRAGEN-style gVCF: chr-prefixed GRCh38 contigs, <NON_REF> blocks with END/MIN_DP/GQ 60 and depth >= 30. A block never covers a called position.
chrX outside the PARs is haploid, as DRAGEN writes it for an XY sample.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.make_synthetic_allergy_wgs` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.make_synthetic_allergy_wgs"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "make_synthetic_allergy_wgs", _sys.modules[__name__])

import argparse
import json
import random
import shutil
import subprocess
from pathlib import Path

SYNTHETIC = "SYNTHETIC - NOT A REAL PERSON"
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "tests" / "fixtures" / "synthetic" / "allergy_wgs"
VARIANTS = ("carrier", "allref", "gene-affected", "gene-carrier", "unread")
LOCUS_PAD = 300
GENE_PAD = 250
PAR_X = ((10_001, 2_781_479), (155_701_383, 156_030_895))
ORDER = {f"chr{c}": i for i, c in enumerate([str(i) for i in range(1, 23)] + ["X", "Y", "M"])}


class _Fasta:
    def __init__(self):
        p = ROOT / "reference" / "genome" / "GRCh38.fa"
        self.fa, self.fai = None, {}
        if Path(str(p) + ".fai").exists():
            for ln in Path(str(p) + ".fai").read_text().splitlines():
                n, length = ln.split("\t")[:2]
                self.fai[n] = int(length)
        try:
            import pysam
            pysam.set_verbosity(0)
            self.fa = pysam.FastaFile(str(p)) if p.exists() else None
        except Exception:
            self.fa = None

    def seq(self, chrom: str, pos: int, n: int = 1) -> str | None:
        if self.fa is None:
            return None
        return self.fa.fetch(chrom.removeprefix("chr"), pos - 1, pos - 1 + n).upper()

    def length(self, chrom: str):
        return self.fai.get(chrom.removeprefix("chr"))


def _haploid(chrom: str, pos: int) -> bool:
    return chrom == "chrX" and not any(lo <= pos <= hi for lo, hi in PAR_X)


def _merge(regions):
    out: list[list[int]] = []
    for s, e in sorted(regions):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def _block(chrom, start, end, ref, rng):
    dp = rng.randint(32, 41)
    mindp = rng.randint(30, dp)
    gt, pl = ("0", "0,60") if _haploid(chrom, start) else ("0/0", "0,60,900")
    return f"{chrom}\t{start}\t.\t{ref}\t<NON_REF>\t.\tPASS\tEND={end}\tGT:AD:DP:GQ:MIN_DP:PL\t{gt}:{dp},0:{dp}:60:{mindp}:{pl}"


def _call(chrom, pos, ref, alt, gt, rng):
    dp = rng.randint(32, 44)
    if gt in ("1/1", "1"):
        ad, af, pl = f"0,{dp},0", "1.000,0.000", ("1043,0,1050" if gt == "1" else "1043,99,0,1050,102,1110")
    elif gt == "0/1":
        a = dp // 2 + rng.randint(-2, 2)
        ad, af, pl = f"{dp - a},{a},0", f"{a / dp:.3f},0.000", "512,0,498,610,597,1121"
    else:
        raise ValueError(gt)
    return (f"{chrom}\t{pos}\t.\t{ref}\t{alt},<NON_REF>\t{rng.randint(45, 70)}.{rng.randint(10, 99)}\tPASS\tDP={dp};MQ=250.00\t"
            f"GT:AD:AF:DP:GQ:PL\t{gt}:{ad}:{af}:{dp}:99:{pl}")


def _header(fa, sample, variant):
    lines = ["##fileformat=VCFv4.2", f"##source={SYNTHETIC} (GenomeLens allergy fixture '{variant}', tools/make_synthetic_allergy_wgs.py)",
             f"##comment={SYNTHETIC}. Genotypes chosen by the script at the allergy registry loci; pathogenic variants are public ClinVar records. "
             "No real sample, read or call was used.",
             '##FILTER=<ID=PASS,Description="All filters passed">',
             '##DRAGENVersion=<ID=dragen,Version="SW: 07.021.624.3.10.9">',
             '##DRAGENCommandLine=<ID=dragen,Version="SW: 07.021.624.3.10.9",CommandLineOptions="--vc-emit-ref-confidence GVCF">',
             "##reference=GRCh38"]
    for c in [str(i) for i in range(1, 23)] + ["X", "Y", "M"]:
        n = fa.length("MT" if c == "M" else c)
        lines.append(f"##contig=<ID=chr{c},length={n}>" if n else f"##contig=<ID=chr{c}>")
    lines += ['##ALT=<ID=NON_REF,Description="Represents any possible alternative allele at this location">',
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
              f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}"]
    return lines


def snv_loci():
    """(entry_id, rsid, effect_allele, type, Coordinate) for every read variant, first entry first, one row per site."""
    from core.rsid_coordinates import lookup
    from risk.allergy_genetics import load_registry
    seen, out = set(), []
    for e in load_registry()["entries"]:
        if e["assessment"]["kind"] != "snv_alleles":
            continue
        for v in e["variants"]:
            c = lookup(v["rsid"])
            if c is None:
                raise SystemExit(f"{v['rsid']}: no coordinate")
            if v["rsid"] in seen:
                continue
            seen.add(v["rsid"])
            out.append((e["entry_id"], v["rsid"], v["effect_allele"], v.get("type", "snv"), v, c))
    return out


def pick_pathogenic(cond_id: str, cond: dict):
    """A ClinVar record that the condition's first rule accepts: pathogenic, >= 2 stars, its trait, single base preferred, lowest position."""
    from risk.gene_detection.clinvar_snapshot import load_snapshot
    from risk.gene_detection.detect import _trait_ok
    req = next(r["requires"][0] for r in cond["genotype_rules"] if r["requires"][0].get("classification") == "P/LP")
    genes = req["gene"] if isinstance(req["gene"], list) else [req["gene"]]
    ok = []
    for g in genes:
        ok += [(g, r) for r in load_snapshot(g).records()
               if r.stars >= 2 and r.significance in ("Pathogenic", "Pathogenic/Likely_pathogenic") and _trait_ok(req, {"clinvar": {"conditions": r.conditions}})]
    try:
        from risk.clinical_variants import load_clinvar_table, norm_key
        table = load_clinvar_table("grch38")
    except Exception:
        table = None
    if table:
        ok = [(g, r) for g, r in ok if (table.get(norm_key(r.chrom, r.pos, r.ref, r.alt)) or {}).get("stars", 0) >= 2]
    ok.sort(key=lambda gr: (len(gr[1].ref) != 1 or len(gr[1].alt) != 1, gr[1].pos))
    return ok[0] if ok else (None, None)


def named_fixture_variant(cond: dict, fa: _Fasta):
    """For a condition with a published named-variant rule: a single-base substitution or one-base deletion that the gene's own annotator names
    exactly as the rule does (hgvs_c or hgvs_p). Found by scanning the coding exons; None when nothing matches."""
    from risk.gene_detection.detect import load_model
    for r in cond["genotype_rules"]:
        q = r["requires"][0]
        want_c, want_p = q.get("hgvs_c"), q.get("hgvs_p")
        if not (want_c or want_p) or q.get("classification"):
            continue
        want_c = [want_c] if isinstance(want_c, str) else (want_c or [])
        want_p = [want_p] if isinstance(want_p, str) else (want_p or [])
        g = q["gene"]
        m = load_model(g)
        chrom = str(m.chrom).removeprefix("chr")
        lo_c, hi_c = sorted((m.cds_start_g, m.cds_end_g)) if hasattr(m, "cds_start_g") else m.span_g()
        for lo, hi in m.exons_g:
            for pos in range(max(lo, lo_c), min(hi, hi_c) + 1):
                ref = fa.seq("chr" + chrom, pos)
                prev = fa.seq("chr" + chrom, pos - 1, 2)
                cands = [(pos, ref, b) for b in "ACGT" if b != ref] + [(pos - 1, prev, prev[0])]
                for p0, rr, aa in cands:
                    a = m.annotate(p0, rr, aa)
                    if a and (a.hgvs_c in want_c or a.hgvs_p in want_p):
                        return g, chrom, p0, rr, aa, a.hgvs_c, a.hgvs_p
    return None


def build(variant: str, fa: _Fasta):
    from risk.allergy_genetics import gene_registry
    from risk.gene_detection.detect import load_model
    import json as _j
    conds = _j.loads((ROOT / "data" / "allergy" / "gene_conditions.json").read_text())["conditions"]
    calls: dict[tuple[str, int], tuple[str, str, str]] = {}
    regions: dict[str, list[tuple[int, int]]] = {}
    man: dict = {"variant": variant, "source": SYNTHETIC, "loci": {}, "genes": {}, "pathogenic_calls": {}}
    for i, (eid, rsid, ea, typ, v, c) in enumerate(snv_loci()):
        chrom = "chr" + c.chrom
        ref = c.ref.upper()
        if typ != "snv":
            # write the indel as a caller would: at its VCF-normalized anchor position
            c = type("C", (), {"chrom": c.chrom, "pos": int(v["vcf_pos"]), "ref": v["vcf_ref"], "alt_alleles": (v["vcf_alt"],), "alt": v["vcf_alt"]})()
            ref, ea = v["vcf_ref"].upper(), v["vcf_alt"].upper()
        fref = fa.seq(chrom, c.pos, len(ref))
        if fref is not None and fref != ref:
            raise SystemExit(f"{rsid}: registry REF {ref} != GRCh38.fa {fref}")
        silent = variant == "unread" and i % 2 == 1
        if not silent:
            regions.setdefault(chrom, []).append((c.pos - LOCUS_PAD, c.pos + LOCUS_PAD + len(ref)))
        call = None
        if variant in ("carrier", "unread") and not silent and ea != ref:
            if typ == "snv" and ea not in c.alt_alleles:
                raise SystemExit(f"{rsid}: effect allele {ea} is not a dbSNP ALT ({c.alt})")
            call = (ref, ea, "1" if _haploid(chrom, c.pos) else "0/1")
            calls[(chrom, c.pos)] = call
        man["loci"][rsid] = {"entry": eid, "chrom": chrom, "pos": c.pos, "ref": ref, "effect_allele": ea, "type": typ,
                             "written": "silent (no record)" if silent else ("block" if call is None else f"{ref}>{ea} {call[2]}")}
    if variant != "unread":
        for cid, cond in sorted(conds.items()):
            for g in cond["genes"]:
                m = load_model(g)
                lo, hi = m.span_g()
                chrom = "chr" + str(m.chrom).removeprefix("chr")
                regions.setdefault(chrom, []).append((lo - GENE_PAD, hi + GENE_PAD))
                man["genes"][g] = {"condition": cid, "chrom": chrom, "span": [lo, hi]}
            inh = cond["inheritance"]
            gt = None
            if variant == "gene-affected":
                gt = {"autosomal recessive": "1/1", "autosomal dominant": "0/1", "X-linked": "1"}[inh]
            elif variant == "gene-carrier" and inh == "autosomal recessive":
                gt = "0/1"
            if gt:
                g, rec = pick_pathogenic(cid, cond)
                if rec is None:
                    # nothing in ClinVar qualifies today (IL6ST dominant HIES, STAT6 gain of function): use the published named variant when the
                    # condition has one, else the condition cannot fire and the test says so
                    nv = named_fixture_variant(cond, fa) if gt != "1/1" else None
                    if nv is None:
                        man["no_qualifying_record"] = sorted(set(man.get("no_qualifying_record", [])) | {cid})
                        continue
                    g, ch, p0, rr, aa, hc, hp = nv
                    calls[("chr" + ch, p0)] = (rr, aa, "0/1")
                    man["pathogenic_calls"][cid] = {"gene": g, "chrom": "chr" + ch, "pos": p0, "ref": rr, "alt": aa, "gt": "0/1",
                                                    "named_variant": True, "hgvs_c": hc, "hgvs_p": hp}
                    continue
                rchrom = "chr" + str(rec.chrom).removeprefix("chr")
                if gt == "1" and not _haploid(rchrom, rec.pos):
                    gt = "0/1"
                fref = fa.seq(rchrom, rec.pos, len(rec.ref))
                if fref is not None and fref != rec.ref.upper():
                    raise SystemExit(f"{cid}: snapshot REF {rec.ref} != GRCh38.fa at {rchrom}:{rec.pos}")
                calls[(rchrom, rec.pos)] = (rec.ref.upper(), rec.alt.upper(), gt)
                man["pathogenic_calls"][cid] = {"gene": g, "chrom": rchrom, "pos": rec.pos, "ref": rec.ref, "alt": rec.alt, "gt": gt,
                                                "clinvar_title": rec.title, "stars": rec.stars, "clinvar_conditions": rec.conditions}
    # a "silent" locus is silent only if no neighboring locus's block reaches it
    merged = {ch: _merge(r) for ch, r in regions.items()}
    for rsid, m in man["loci"].items():
        if m["written"].startswith("silent") and any(s <= m["pos"] <= e for s, e in merged.get(m["chrom"], [])):
            m["written"] = "covered by a neighboring locus's block"
    body, nb = [], 0
    for chrom in sorted(regions, key=lambda x: ORDER[x]):
        cc = sorted(p for (ch, p) in calls if ch == chrom)
        for s, e in _merge(regions[chrom]):
            rng = random.Random(f"{variant}:{chrom}:{s}")
            pos = s
            while pos <= e:
                nxt = next((p for p in cc if pos <= p <= e), None)
                if nxt == pos:
                    ref, alt, gt = calls[(chrom, pos)]
                    body.append(_call(chrom, pos, ref, alt, gt, rng))
                    pos += len(ref)
                    continue
                stop = e if nxt is None else nxt - 1
                end = min(stop, pos + rng.randint(150, 1800) - 1)
                body.append(_block(chrom, pos, end, fa.seq(chrom, pos) or "N", rng))
                nb += 1
                pos = end + 1
    man["n_reference_blocks"], man["n_variant_records"] = nb, len(calls)
    return "\n".join(_header(fa, f"SYN-ALG-{variant.upper()}", variant) + body) + "\n", man


def _bgzip(plain: Path, gz: Path):
    if shutil.which("bgzip") and shutil.which("tabix"):
        with open(gz, "wb") as out:
            subprocess.run(["bgzip", "-c", str(plain)], stdout=out, check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", str(gz)], check=True)
    else:
        import pysam
        pysam.tabix_compress(str(plain), str(gz), force=True)
        pysam.tabix_index(str(gz), preset="vcf", force=True)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Build the synthetic allergy gVCF fixtures")
    ap.add_argument("--out", default=str(OUT))
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    fa = _Fasta()
    if fa.fa is None:
        raise SystemExit("reference/genome/GRCh38.fa is needed to write reference blocks")
    mans = {}
    for v in VARIANTS:
        text, man = build(v, fa)
        stem = f"SYN-ALG-{v.upper()}.snp-indel.genome.vcf"
        plain = out / stem
        plain.write_text(text)
        _bgzip(plain, out / (stem + ".gz"))
        plain.unlink()
        man["file"] = stem + ".gz"
        mans[v] = man
        print(f"wrote {stem}.gz: {man['n_variant_records']} calls, {man['n_reference_blocks']} blocks")
    (out / "expected.json").write_text(json.dumps({"_source": SYNTHETIC, **mans}, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
