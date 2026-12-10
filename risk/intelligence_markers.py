# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The "Biological intelligence markers" section: the project's 38 genes, what each does, and what this file shows.

NOT A MEASURE OF INTELLIGENCE. The heading and the gene lists are the project's (19 genes on 2026-11-10, 19 more on
2026-11-12). The section says, directly under its heading, that it does not measure or predict intelligence, and the
gene tables add nothing up: there is no gene total and no conversion of any published effect into IQ points.

ONE RESEARCH SCORE, SHOWN APART (project, 2026-11-12: "Genes + published IQ score"). A published polygenic score for a
cognitive test (`risk.pgs_catalog.RESEARCH_PANELS["cognitive_ability"]`) is scored by the PGS machinery and passed in
as `research_score`. It is shown in its own block as a percentile beside the "not clinically supported" caveat, with
its missing-variant share and the published accuracy by ancestry; never as IQ points, never in a headline, never
priced.

The genes, their roles (UniProt), the conditions ClinVar ties to them, what the GWAS Catalog holds near them and their
GRCh38 and GRCh37 spans (NCBI Gene) come from data/intelligence_markers.json, built by
`tools/builders/build_intelligence_markers.py`. What THIS FILE shows comes from three readings of the input:

* THE READS (with `--bam`; the project's rule, 2026-11-10: "it must be based on what's in the bam file"). Every ClinVar
  pathogenic or likely pathogenic position in each gene is read directly from the alignment with the same gates the
  carrier panel uses (`core.reads.assess_site`): reads present, mapping usable, enough depth, then the disease allele
  counted in the reads. Read depth and mapping quality across the gene are sampled too. A position the reads show
  carrying the disease allele is reported as such, whatever the variant calls say.
* THE CALLS (VCF input): how many variant alleles the file carries inside each gene's span, and the ClinVar
  findings, uncertain and conflicting variants that `risk/clinical_variants.py` already matched (stage 12), each
  pointing to the Clinical Variants section where it is counted. This section adds no finding, count, headline or
  economic line of its own.
* Curated database rows for these genes from `tier1_lookup` (for example MTHFD1 rs2236225 and
  BDNF rs6265), with the genotype the database table already reported and nothing of the row's own text.

X-LINKED GENES (KDM5C). A male carries one copy, so a disease allele would be his only copy and would show in most
reads, at about half the autosomal depth; the reads gate (3 reads and 15%) already admits that. The sex comes from the
run's QC; when it is unknown, both readings are stated. A file with no records on a gene's chromosome says so instead
of "no variants".

Common variants: only results the builder's rule admits as readable (a single SNP, genome-wide significant for
intelligence or cognitive function, an effect allele whose strand dbSNP settles) are looked up, at their dbSNP position
on the file's build: the genotype from the calls (VCF) or the chip, with the copies of the effect allele and the
association exactly as the GWAS Catalog records it. Nothing is added up or converted. Every other result says why it
cannot be read.
"""
from __future__ import annotations

import collections
import functools
import gzip
import json
import pathlib
from collections.abc import Mapping, Sequence
from types import SimpleNamespace
from typing import Any

from core.paths import home

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA_PATH = ROOT / "data" / "intelligence_markers.json"
#: The distilled ClinVar tables, one per build (`setup.py --clinvar`): positions are build-specific, nothing else is.
CLINVAR_PLP = {"grch38": home().resolve() / "reference" / "clinvar" / "clinvar_plp_grch38.tsv.gz",
               "grch37": home().resolve() / "reference" / "clinvar" / "clinvar_plp_grch37.tsv.gz"}

#: Which span field serves which build. A file on any other build is not counted: a position means a different base.
SPAN_FIELD = {"grch38": "span_grch38", "grch37": "span_grch37"}

GROUP_TITLES = {"brain": "Brain development and nerve-signaling genes", "other": "Other genes from your list"}

_NOT_RUN = ("Not checked on this file: the ClinVar screen reads whole-genome or exome VCF files, not chip "
            "exports.")

#: Read depth across a gene is sampled, not walked base by base: spans reach 600 kb (FOXP2). A gene up to this size is
#: read whole; a larger one in this many evenly spaced windows of this width.
WHOLE_SPAN_MAX = 40_000
DEPTH_WINDOWS = 20
DEPTH_WINDOW_BP = 2_000

SITE_STATES = ("alternate_observed", "screened_negative", "not_assessable", "not_covered")

#: What this program cannot read in a gene, said where the gene is shown.
GENE_NOTES = {
    "HLA-DRB1": ("HLA types such as DRB1*15 cannot be read from short reads by this program: its read-level HLA typing "
                 "(T1K) keeps the class I genes only, and class II is not typed from the reads. The HLA section shows "
                 "the tag-SNP estimate for DRB1*15:01 (rs3135388). HLA genes are highly variable, so reads here often map "
                 "poorly and positions may not be readable."),
}


@functools.lru_cache(maxsize=1)
def load_markers() -> dict[str, Any]:
    """The committed gene table. Raises if it is missing: an empty section would read as 'nothing found'."""
    return json.loads(DATA_PATH.read_text(encoding="utf-8"))


def _finding(f: Mapping[str, Any]) -> dict[str, Any]:
    return {k: f.get(k) for k in ("gene", "condition", "significance", "zygosity", "stars", "chrom", "pos", "ref",
                                  "alt")}


def _database_row(r: Mapping[str, Any]) -> dict[str, Any]:
    return {"rsid": r.get("rsid"), "variant_name": r.get("variant_name"), "category": r.get("category"),
            "genotype": r.get("my_genotype"), "risk_allele": r.get("risk_allele"),
            "risk_copies": r.get("risk_copies"), "unresolved": bool(r.get("unresolved")),
            "unresolved_reason": r.get("unresolved_reason") or "",
            # E-181: a row whose strand is not confirmed carries its expected count; the page prints it as an estimate
            **({"strand_estimate": r["strand_estimate"]} if r.get("strand_estimate") else {})}


def _norm(chrom: Any) -> str:
    c = str(chrom or "").strip()
    return c[3:] if c.lower().startswith("chr") else c


# ── the calls: variant alleles inside each gene's span ──────────────────────────────────────────────────────────────

def readable_sites(genes: Sequence[Mapping[str, Any]], build: str) -> dict[tuple[str, int], dict[str, Any]]:
    """{(chrom, pos): result} for every readable common-variant result with a position on `build`."""
    out = {}
    for g in genes:
        for r in (g.get("gwas") or {}).get("results") or []:
            p = ((r.get("position") or {}).get(str(build or "").lower())) if r.get("readable") else None
            if p:
                out[(_norm(p["chrom"]), int(p["pos"]))] = r
    return out


def _genotype_at(cols: Sequence[str]) -> str | None:
    """The first sample's genotype at a VCF record as bases ("CT"), or None when it is not called."""
    keys = cols[8].split(":")
    if "GT" not in keys:
        return None
    alleles = [cols[3].upper(), *(a.upper() for a in cols[4].split(","))]
    gt = cols[9].split(":")[keys.index("GT")].replace("|", "/").split("/")
    bases = []
    for a in gt:
        if not a.isdigit() or int(a) >= len(alleles) or len(alleles[int(a)]) != 1:
            return None
        bases.append(alleles[int(a)])
    return "".join(sorted(bases)) if bases else None


def count_vcf_variants(vcf_path: str, build: str, genes: Sequence[Mapping[str, Any]], collect_alleles: bool = False) -> dict[str, Any]:
    """Variant alleles the file's FIRST sample carries inside each gene's span on the file's build, from passing records.

    One streaming pass, the column the ClinVar screen reads. Reference blocks and no-calls are not variants. GRCh38 and
    GRCh37 each use their own NCBI Gene span; a file of any other or unknown build is not counted. With `collect_alleles`
    the pass also hands over the alleles themselves (`alleles[gene]`: chrom, pos, ref, alt, zygosity) for the rare-variant
    scan (`risk/gene_rare_variants.py`), which reads them and counts nothing.
    """
    field = SPAN_FIELD.get(str(build or "").lower())
    if field is None:
        return {"available": False,
                "reason": f"gene spans exist for GRCh38 and GRCh37; this file is {build or 'of unknown build'}"}
    spans: dict[str, list[tuple[int, int, str]]] = collections.defaultdict(list)
    for g in genes:
        s = g.get(field) or {}
        if s:
            spans[_norm(s["chrom"])].append((int(s["start"]), int(s["end"]), g["gene"]))
    counts = {g["gene"]: {"n": 0, "het": 0, "hom": 0} for g in genes}
    alleles: dict[str, list[dict[str, Any]]] = {g["gene"]: [] for g in genes}
    seen: set[str] = set()
    want = readable_sites(genes, build)
    found: dict[tuple[str, int], str | None] = {}
    opener = gzip.open if str(vcf_path).lower().endswith((".gz", ".bgz")) else open
    with opener(vcf_path, "rt", errors="ignore") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            tab = line.find("\t")
            contig = _norm(line[:tab])
            seen.add(contig)
            iv = spans.get(contig)
            if not iv:
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 10 or cols[6] not in ("PASS", "."):
                continue
            try:
                pos = int(cols[1])
            except ValueError:
                continue
            if (contig, pos) in want and len(cols) >= 10 and cols[6] in ("PASS", "."):
                found[(contig, pos)] = _genotype_at(cols)
            hit = [g for s, e, g in iv if s <= pos <= e]
            if not hit:
                continue
            alts = cols[4].split(",")
            keys = cols[8].split(":")
            if "GT" not in keys:
                continue
            gt = cols[9].split(":")[keys.index("GT")].replace("|", "/").split("/")
            called = [a for a in gt if a not in (".", "")]
            idx = {int(a) for a in called if a.isdigit() and int(a) > 0
                   and int(a) <= len(alts) and alts[int(a) - 1] not in ("<NON_REF>", "<*>", ".")}
            if not idx:
                continue
            zyg = "hom" if len(set(called)) == 1 else "het"
            for g in hit:
                counts[g]["n"] += len(idx)
                counts[g][zyg] += 1
                if collect_alleles:
                    alleles[g] += [{"chrom": contig, "pos": pos, "ref": cols[3], "alt": alts[i - 1],
                                    "zygosity": "homozygous" if zyg == "hom" else "heterozygous"} for i in sorted(idx)]
    for g in genes:
        s = g.get(field) or {}
        counts[g["gene"]]["contig_seen"] = bool(s) and _norm(s["chrom"]) in seen
    out = {"available": True, "genes": counts, "note": "variant alleles in passing records of the first sample",
           "common_genotypes": {want[k]["rsid"]: v for k, v in found.items()},
           "common_contigs_seen": sorted({k[0] for k in want if k[0] in seen})}
    if collect_alleles:
        out["alleles"] = alleles
    return out


# ── the reads: ClinVar disease positions and depth, from the alignment ─────────────────────────────────────────────

def clinvar_sites(genes: set[str], build: str = "grch38",
                  path: pathlib.Path | None = None) -> dict[str, list[dict[str, Any]]] | None:
    """Every ClinVar pathogenic or likely pathogenic position in the genes on `build`, from the distilled table; None if
    the table is absent or the build has none."""
    path = path or CLINVAR_PLP.get(str(build or "").lower())
    if path is None or not path.exists():
        return None
    out: dict[str, list[dict[str, Any]]] = {g: [] for g in genes}
    with gzip.open(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(hdr)}
        for line in fh:
            x = line.rstrip("\n").split("\t")
            g = x[ix["gene"]]
            if g not in out or x[ix["is_vus"]] == "1":
                continue
            out[g].append({"chrom": _norm(x[ix["chrom"]]), "pos": int(x[ix["pos"]]), "ref": x[ix["ref"]].upper(),
                           "alt": x[ix["alt"]].upper(), "condition": x[ix["condition"]].replace("_", " "),
                           "significance": x[ix["sig"]].replace("_", " ")})
    return out


def _depth_windows(start: int, end: int) -> list[tuple[int, int]]:
    if end - start + 1 <= WHOLE_SPAN_MAX:
        return [(start - 1, end)]
    step = (end - start) / DEPTH_WINDOWS
    return [(int(start - 1 + i * step), int(start - 1 + i * step) + DEPTH_WINDOW_BP) for i in range(DEPTH_WINDOWS)]


def read_gene(read_source: Any, gene: Mapping[str, Any], sites: Sequence[Mapping[str, Any]],
              min_depth: int = 10, build: str = "grch38") -> dict[str, Any]:
    """Depth across the gene and the state of every ClinVar disease position in it, read from the alignment.

    `sites` and the gene span must be on the alignment's `build`."""
    from core.reads import assess_site
    s = gene.get(SPAN_FIELD.get(str(build or "").lower(), "span_grch38")) or {}
    depth: dict[str, Any] = {}
    if s:
        eff, mq, n = 0.0, 0.0, 0
        try:
            for a, b in _depth_windows(int(s["start"]), int(s["end"])):
                m = read_source.depth_profile(str(s["chrom"]), a, b)
                eff += m.effective_depth * (b - a)
                mq += m.mq50_frac * (b - a)
                n += b - a
            depth = {"mean_usable_depth": round(eff / n, 1) if n else 0.0,
                     "well_mapped_frac": round(mq / n, 3) if n else 0.0,
                     "sampled": int(s["end"]) - int(s["start"]) + 1 > WHOLE_SPAN_MAX}
        except Exception as exc:                                  # a contig the alignment lacks is not zero depth
            depth = {"error": f"depth could not be read ({type(exc).__name__})"}
    counts = {k: 0 for k in SITE_STATES}
    observed: list[dict[str, Any]] = []
    for site in sites:
        is_indel = len(site["ref"]) != len(site["alt"])
        kind = ("snv" if not is_indel else "insertion" if len(site["alt"]) > len(site["ref"]) else "deletion")
        rec = SimpleNamespace(ref=site["ref"], alt=site["alt"], vclass=kind)
        st = assess_site(read_source, site["chrom"], int(site["pos"]), rec, is_indel=is_indel, min_depth=min_depth,
                         match_indel=True)
        counts[st["state"]] += 1
        if st["state"] == "alternate_observed":
            observed.append({**site, "reason": st["reason"], "effective_depth": st.get("effective_depth")})
    return {"depth": depth, "sites": len(sites), "states": counts, "observed": observed}


def chip_genotypes(snps_df: Any) -> dict[str, str]:
    """A chip's genotypes at the readable common variants, by rsID (`snps_df` indexed by rsID, a `genotype` column)."""
    out: dict[str, str] = {}
    if snps_df is None or "genotype" not in getattr(snps_df, "columns", ()):
        return out
    for g in load_markers()["genes"]:
        for r in (g.get("gwas") or {}).get("results") or []:
            if r.get("readable") and r["rsid"] in snps_df.index:
                row = snps_df.loc[r["rsid"]]
                v = row.iloc[0]["genotype"] if hasattr(row, "columns") else row["genotype"]
                if isinstance(v, str):
                    out[r["rsid"]] = v
    return out


def common_genotypes(g: Mapping[str, Any], calls: Mapping[str, Any], build: str | None,
                     rsid_genotypes: Mapping[str, str] | None) -> list[dict[str, Any]]:
    """This file's genotype at each readable common-variant result in the gene: from the calls by position, else a
    chip's genotype by rsID, else why it was not read."""
    out = []
    cg = calls.get("common_genotypes") or {}
    for r in (g.get("gwas") or {}).get("results") or []:
        if not r.get("readable"):
            continue
        eff = str(r.get("effect_allele_plus") or r.get("effect_allele") or "")
        gt, src, why = None, "", ""
        if calls.get("available"):
            p = (r.get("position") or {}).get(str(build or "").lower())
            if not p:
                why = "this variant has no dbSNP position on this build"
            elif r["rsid"] in cg:
                gt, src = cg[r["rsid"]], "calls"
                if gt is None:
                    why = "the record there is not a called single-base genotype"
            elif _norm(p["chrom"]) not in (calls.get("common_contigs_seen") or []):
                why = f"this file has no chr{_norm(p['chrom'])} records"
            else:
                why = ("this file has no record at this position: both copies match the reference, or the site was "
                       "not called")
        elif rsid_genotypes and rsid_genotypes.get(r["rsid"]):
            gt, src = str(rsid_genotypes[r["rsid"]]).upper(), "chip"
        else:
            why = "there are no variant calls or chip genotypes to look it up in"
        out.append({"rsid": r["rsid"], "effect_allele": eff, "genotype": gt, "source": src, "why": why,
                    "effect_copies": gt.count(eff) if gt and len(gt) == 2 else None})
    return out


def read_all_genes(read_source: Any, genes: Sequence[Mapping[str, Any]], names: set[str], read_identity: str | None,
                   sites: Mapping[str, Sequence[Mapping[str, Any]]] | None) -> tuple[dict[str, Any], dict[str, dict]]:
    """The reads result and each gene's reads, or why the alignment was not read."""
    reads: dict[str, Any] = {"available": False, "reason": "no alignment was given with --bam"}
    per_gene_reads: dict[str, dict] = {}
    if read_source is not None:
        rbuild = str(getattr(read_source, "build", "") or "").lower()
        site_map = None
        if rbuild in SPAN_FIELD:
            site_map = sites if sites is not None else clinvar_sites(names, rbuild)
        if rbuild not in SPAN_FIELD:
            reads = {"available": False,
                     "reason": f"the alignment's build is {rbuild or 'not known'}, and ClinVar positions exist for "
                               f"GRCh38 and GRCh37 only"}
        elif site_map is None:
            reads = {"available": False,
                     "reason": f"the {rbuild.replace('grch', 'GRCh')} ClinVar table is not installed, so there are no "
                               f"positions to read"}
        else:
            for g in genes:
                try:
                    per_gene_reads[g["gene"]] = read_gene(read_source, g, site_map.get(g["gene"], ()), build=rbuild)
                except Exception as exc:
                    per_gene_reads[g["gene"]] = {"error": f"the reads could not be checked ({type(exc).__name__})"}
            reads = {"available": True, "identity": read_identity or "", "build": rbuild,
                     "rule": ("a ClinVar disease position counts as read when confidently mapped reads cover it at 10x "
                              "or more (20x for an insertion or deletion); the disease allele is seen when at least 3 "
                              "reads and 15% of them carry it")}
    return reads, per_gene_reads


RARE_NEEDS = "the rare-variant scan needs a whole-genome or exome variant file"


def rare_variant_scan(calls: Mapping[str, Any], build: str | None, clinical_variants_result: Mapping[str, Any] | None, *,
                      vcf_path: str | None, commercial_safe: bool = False) -> dict[str, Any]:
    """The rare variants the file carries in each gene (`risk/gene_rare_variants.py`), or why none were looked for. A chip export or a
    VCF exported from a genotyping array reads rare variants poorly and is refused; a file that is not a variant file has nothing to scan."""
    if not vcf_path:
        return {"available": False, "reason": f"{RARE_NEEDS}, and this file is a chip export or another kind of genotype file"}
    scope = str((clinical_variants_result or {}).get("assay_scope") or "UNKNOWN")
    if scope == "ARRAY":
        return {"available": False, "reason": f"{RARE_NEEDS}, and this file is a genotyping array exported as a VCF"}
    if not calls.get("available"):
        return {"available": False, "reason": f"the file's variants could not be placed in the genes: {calls.get('reason') or 'the file could not be read'}"}
    from risk import gene_rare_variants
    res = gene_rare_variants.scan(calls.get("alleles") or {}, str(build or ""), clinvar_result=clinical_variants_result, commercial_safe=commercial_safe)
    res["assay_scope"] = scope
    return res


def analyze_intelligence_markers(clinical_variants_result: Mapping[str, Any] | None,
                                 tier1_results: Sequence[Mapping[str, Any]] | None, *,
                                 vcf_path: str | None = None, build: str | None = None,
                                 read_source: Any = None, read_identity: str | None = None,
                                 sites: Mapping[str, Sequence[Mapping[str, Any]]] | None = None,
                                 sex: str | None = None,
                                 research_score: Mapping[str, Any] | None = None,
                                 rsid_genotypes: Mapping[str, str] | None = None,
                                 scan_rare: bool = False, commercial_safe: bool = False) -> dict[str, Any]:
    """Join the gene table to what this run's calls and reads show. Writes nothing.

    `sites` overrides the ClinVar positions read from the alignment (tests); by default they come from the distilled
    ClinVar table. `sex` is the run's inferred sex ("male", "female" or unknown) and only words the X-linked genes.
    `research_score` is `risk.pgs_catalog.score_research_panel("cognitive_ability", ...)`, passed through unchanged.
    `rsid_genotypes` holds a chip's genotypes at the readable common variants, by rsID. With `scan_rare` the rare variants the file carries in each gene
    are listed (`risk/gene_rare_variants.py`); `commercial_safe` keeps the non-commercial predictor tables out of that scan.
    """
    data = load_markers()
    names = {g["gene"] for g in data["genes"]}
    cv = clinical_variants_result
    if cv is None:
        screen, note = "not_run", _NOT_RUN
    elif not cv.get("available"):
        screen, note = "unavailable", f"Not checked on this file: {cv.get('reason') or 'the ClinVar screen did not run'}."
    else:
        screen = "ran"
        note = (str(cv.get("coverage_note") or "") if cv.get("clinvar_subset_only") else "")
    findings: dict[str, list[dict]] = {g: [] for g in names}
    watch: dict[str, collections.Counter[str]] = {g: collections.Counter() for g in names}
    if screen == "ran":
        for f in cv.get("findings") or []:
            if f.get("gene") in findings:
                findings[f["gene"]].append(_finding(f))
        for w in ((cv.get("watchlist") or {}).get("items") or []):
            if w.get("gene") in watch:
                watch[w["gene"]]["uncertain" if w.get("kind") == "U" else "conflicting"] += 1
    rows: dict[str, list[dict]] = {g: [] for g in names}
    for r in tier1_results or []:
        if r.get("gene") in rows:
            rows[r["gene"]].append(_database_row(r))

    calls: dict[str, Any] = {"available": False, "reason": "not a VCF"}
    if vcf_path:
        try:
            calls = count_vcf_variants(vcf_path, build or "", data["genes"], collect_alleles=scan_rare)
        except Exception as exc:
            calls = {"available": False, "reason": f"the file could not be read ({type(exc).__name__})"}

    rare = None
    if scan_rare:
        try:
            rare = rare_variant_scan(calls, build, clinical_variants_result, vcf_path=vcf_path, commercial_safe=commercial_safe)
        except Exception as exc:            # the list is an addition: a failure in it must not take the section's other content with it (the stage drops a section that raises)
            rare = {"available": False, "reason": f"the scan failed ({type(exc).__name__}), so nothing was listed"}
    reads, per_gene_reads = read_all_genes(read_source, data["genes"], names, read_identity, sites)

    genes = []
    for g in data["genes"]:
        n = g["gene"]
        genes.append({**g, "findings": findings[n], "watch": dict(watch[n]), "database_rows": rows[n],
                      "calls": (calls.get("genes") or {}).get(n) if calls.get("available") else None,
                      "reads": per_gene_reads.get(n),
                      "rare": ((rare.get("genes") or {}).get(n) if rare and rare.get("available") else None),
                      "x_linked": _norm((g.get("span_grch38") or {}).get("chrom")) == "X",
                      "note": GENE_NOTES.get(n, ""),
                      "common_genotypes": common_genotypes(g, calls, build, rsid_genotypes)})
    return {
        "available": True,
        "title": data["title"],
        "caveat": data["caveat"],
        "screen": screen,
        "sex": sex if sex in ("male", "female") else "unknown",
        "research_score": dict(research_score) if research_score else None,
        "screen_note": note,
        "clinvar_date": (cv or {}).get("clinvar_date") if screen == "ran" else None,
        "negative_disclaimer": (cv or {}).get("negative_disclaimer", "") if screen == "ran" else "",
        "calls": {k: v for k, v in calls.items() if k not in ("genes", "alleles")},
        "rare_scan": ({k: v for k, v in rare.items() if k != "genes"} if rare is not None else None),
        "reads": reads,
        "sources": data["sources"],
        "genes": genes,
        "n_findings": sum(len(v) for v in findings.values()),
        "n_read_observed": sum(len((r or {}).get("observed") or []) for r in per_gene_reads.values()),
        "n_readable_common_variants": sum(int(g["gwas"].get("n_readable", 0)) for g in data["genes"]),
    }
