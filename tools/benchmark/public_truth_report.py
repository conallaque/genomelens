# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reduce the cached public-truth runs to the small committed result files and the concordance table (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_report --cache DIR --published 1000Y...txt --hla-truth HLA.txt [--table MD]

Reads what `public_truth_pgx`, `_smn`, `_cyp2d6`, `_y` and `_hla` left in the cache and writes, under `validation/public_truth/results/`:
  pgx_getrm.json     the scored rows (`public_truth_score.score`), the per-sample typed genotypes the star-allele genes were called from (so a test can
                     replay the production caller on them), and the versions of the tables measured
  smn_getrm.json     the nine SMN rows, scored
  cyp2d6_getrm.json  CYP2D6 (Cyrius) rows, scored
  y_poznik.json      the Y comparison summary and per-man relation
  hla_tags.json      sensitivity, positive predictive value and specificity by allele and superpopulation
`--table` also writes the markdown concordance table for the build notes.
"""
from __future__ import annotations

import argparse
import datetime
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TRUTH = ROOT / "validation" / "public_truth"
OUT = TRUTH / "results"


PROGRAM_COMMIT: str | None = None       # the private main commit the callers were measured on (`--program-commit`); defaults to this checkout's HEAD


def measured_on() -> dict:
    def git(*a):
        try:
            return subprocess.run(["git", "-C", str(ROOT), *a], capture_output=True, text=True, check=True).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return None
    tables = json.loads((ROOT / "data" / "cpic_cc0" / "diplotype_tables.json").read_text())["provenance"]
    return {"program_commit": PROGRAM_COMMIT or git("rev-parse", "--short=8", "HEAD"), "cpic_diplotype_tables_retrieved": tables.get("retrieved")}


def write(name: str, doc: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / name).write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")


def pgx(cache: Path) -> dict:
    from pgx import core
    from tools.benchmark import public_truth_score as S
    scored = S.score(cache / "pgx")
    star_genes = [g for g in core.GENES if g not in ("HLA-B*57:01", "CYP2D6")]
    typed = {}
    for f in sorted((cache / "pgx").glob("*.json")):
        if f.name.endswith((".full.json", ".localslice.json")):
            continue
        genes = json.loads(f.read_text())["genes"]
        typed[f.stem] = {g: {rs: [c.get("genotype"), c.get("dosage"), c.get("called")] for rs, c in genes[g]["variant_calls"].items()}
                         for g in star_genes if g in genes and genes[g].get("variant_calls")}
        typed[f.stem]["_phenotype"] = {g: genes[g].get("phenotype_code") for g in star_genes if g in genes}
    doc = {"measured_on": measured_on(), "samples": len(typed), **{k: scored[k] for k in ("by_gene", "phenotype_by_gene", "rows")}, "typed": typed}
    write("pgx_getrm.json", doc)
    return doc


def smn(cache: Path) -> dict:
    from tools.benchmark import public_truth_smn as M
    doc = {"measured_on": measured_on(), **M.score(cache)}
    write("smn_getrm.json", doc)
    return doc


def cyp2d6(cache: Path) -> dict:
    from tools.benchmark import public_truth_cyp2d6 as C
    doc = {"measured_on": measured_on(), **C.score(cache)}
    write("cyp2d6_getrm.json", doc)
    return doc


def y(cache: Path, published: Path) -> dict:
    from tools.benchmark import public_truth_y as Y
    s = Y.score(published, cache)
    doc = {"measured_on": measured_on(), "summary": s["summary"], "errors": s["errors"], "error_samples": s["error_samples"],
           "relations": {r["sample"]: r["relation"] for r in s["rows"]}}
    write("y_poznik.json", doc)
    return doc


def hla(cache: Path, truth: Path) -> dict:
    from tools.benchmark import public_truth_hla as H
    doc = {"measured_on": measured_on(), "truth_note": "computed (PolyPheMe v1.2 on exomes, IMGT/HLA 3.28), not lab-typed", **H.score(truth, cache)}
    write("hla_tags.json", doc)
    return doc


def hg002(folder: Path, files: Path, baseline: Path | None = None) -> dict:
    """The HG002 v5.0q run (`hg002_concordance --scope with-xy --truth-label v5.0q`), reduced: counts, the X/Y share, any mismatch, and the downloads' hashes."""
    import hashlib
    d = json.loads((folder / "concordance.json").read_text())
    rows = d["per_locus"]
    def digest(name: str) -> dict:
        path = files / name
        return {"file": name, "bytes": path.stat().st_size, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
    doc = {"measured_on": measured_on(), "truth": "GIAB HG002 v5.0q GRCh38 small-variant benchmark (NIST; built from the T2T-HG002 Q100 assembly)",
           "url": "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/", "license": "NIST open license: free use, acknowledge NIST, note modifications",
           "files": [digest("HG002_GRCh38_v5.0q_smvar.vcf.gz"), digest("HG002_GRCh38_v5.0q_smvar.benchmark.bed"), digest("NIST_HG002_v5.0q_variant-benchmarksets_README.md")],
           "scope": d["benchmark"]["scope"], "requested_loci": d["requested_loci"], "explicit_truth_calls": d["explicit_truth_calls"],
           "mismatches": d["genotype_concordance"]["mismatches"], "state_counts": d["state_counts"],
           "xy_explicit": sum(1 for r in rows if r["chrom"] in ("X", "Y") and r["state"] == "TRUE_MATCH"),
           "mismatch_rows": [r for r in rows if r["state"] in ("TRUE_MISMATCH", "NORMALIZATION_FAILURE")],
           "unresolved_rows": [r["rsid"] for r in rows if r["state"] == "UNRESOLVED"],
           "baseline_v4_2_1": (lambda b: {"explicit_truth_calls": b["explicit_truth_calls"], "mismatches": b["genotype_concordance"]["mismatches"]})(
               json.loads((baseline / "concordance.json").read_text())) if baseline else None}
    write("hg002_v5.0q.json", doc)
    return doc


def load_results(folder: Path = OUT) -> dict:
    return {n: json.loads((folder / f"{n}.json").read_text(encoding="utf-8"))
            for n in ("pgx_getrm", "smn_getrm", "cyp2d6_getrm", "y_poznik", "hla_tags", "hg002_v5.0q") if (folder / f"{n}.json").is_file()}


def metrics(results: dict) -> dict[str, float]:
    """Every named metric a threshold in `validation/public_truth/thresholds.json` is checked against, from the committed results."""
    out: dict[str, float] = {}
    pgx_ = results.get("pgx_getrm")
    if pgx_:
        ok = ("concordant", "concordant_uncertain", "concordant_among_alternatives", "concordant_phenotype_indeterminate", "proxy_concordant",
              "proxy_concordant_uncertain", "concordant_limit")
        for gene, buckets in pgx_["by_gene"].items():
            scored = sum(v for k, v in buckets.items() if k not in ("input_nocall", "getrm_unmapped", "not_called_by_program", "structural_outside_snv_path"))
            out[f"pgx.{gene}.scored"] = scored
            out[f"pgx.{gene}.discordant"] = sum(v for k, v in buckets.items() if "discordant" in k)
            out[f"pgx.{gene}.concordant_fraction"] = round(sum(buckets.get(k, 0) for k in ok) / scored, 4) if scored else 0.0
        out["pgx.samples"] = pgx_["samples"]
        out["pgx.phenotype_mismatch_where_sites_agree"] = sum(1 for r in pgx_["rows"] if r.get("phenotype") == "pheno_mismatch" and r["bucket"] in ok[:-1])
        out["pgx.undeclared_panel_limits"] = sum(1 for r in pgx_["rows"] if r.get("undeclared_limit"))
    s = results.get("smn_getrm")
    if s:
        out.update({"smn.samples": s["n"], "smn.smn1_match": s["smn1_match"], "smn.smn2_match": s["smn2_match"], "smn.carrier_match": s["carrier_match"]})
    c = results.get("cyp2d6_getrm")
    if c:
        b = c["buckets"]
        out["cyp2d6.scored"] = c["n"]
        out["cyp2d6.exact_fraction"] = round((b.get("exact", 0) + b.get("exact_optional", 0)) / c["n"], 4) if c["n"] else 0.0
        out["cyp2d6.mismatch"] = b.get("mismatch", 0)
    y_ = results.get("y_poznik")
    if y_:
        rel = y_["summary"].get("relations", {})
        judged = sum(rel.get(k, 0) for k in ("reached_or_deeper", "shallower", "disagrees_same_lineage", "disagrees_other_lineage"))
        out["y.disagrees_other_lineage"] = rel.get("disagrees_other_lineage", 0)
        out["y.disagrees_same_lineage"] = rel.get("disagrees_same_lineage", 0)
        out["y.reached_or_deeper_fraction"] = round(rel.get("reached_or_deeper", 0) / judged, 4) if judged else 0.0
        out["y.judged"] = judged
        out["y.no_call"] = rel.get("no_call", 0)
    h = results.get("hla_tags")
    if h:
        out["hla.alleles_without_tag"] = 0
        for allele, rows in h["by_allele"].items():
            a = rows["ALL"]
            key = allele.split(" (")[0].replace("HLA-", "")
            if a["tp"] + a["fn"] == 0:
                out["hla.alleles_without_tag"] += 1          # the program says "no tag available": nothing to score
                continue
            out[f"hla.{key}.tp_plus_fn"] = a["tp"] + a["fn"]
            out[f"hla.{key}.sensitivity"] = a["sensitivity"] if a["sensitivity"] is not None else 0.0
            out[f"hla.{key}.ppv"] = a["ppv"] if a["ppv"] is not None else 0.0
    g = results.get("hg002_v5.0q")
    if g:
        out["hg002.explicit_truth_calls"] = g["explicit_truth_calls"]
        out["hg002.mismatches"] = g["mismatches"]
        out["hg002.xy_explicit"] = g["xy_explicit"]
    return out


def thresholds_from(metrics_: dict[str, float], measured: str) -> dict:
    """The committed threshold for every metric: a ratchet at the measured value (the program must not do worse), with the basis said. Floors for coverage
    and agreement, ceilings for discordance and disagreement. Two have external anchors beyond the ratchet, named in their basis."""
    out = {}
    for name, v in sorted(metrics_.items()):
        basis = f"measured {measured}; a ratchet: the program must not do worse than this measurement"
        if name.endswith((".discordant", ".mismatch", ".mismatches", "disagrees_same_lineage", "disagrees_other_lineage", ".no_call", ".undeclared_panel_limits",
                          "phenotype_mismatch_where_sites_agree", "alleles_without_tag")):
            out[name] = {"max": v, "basis": basis}
        else:
            out[name] = {"min": v, "basis": basis}
    if "y.disagrees_other_lineage" in out:
        out["y.disagrees_other_lineage"]["basis"] = "0: the GRCh37 run D27 (docs/evidence/Y-VS-PUBLISHED.md) also has none; a call in another major lineage is a wrong call"
    if "hg002.mismatches" in out:
        out["hg002.mismatches"]["basis"] = "0: the v4.2.1 run (333 of 333) and the first v5.0q run both have none; a mismatch on an explicit truth record is a wrong genotype"
    return out


def table(p: dict, s: dict, c: dict, yy: dict, h: dict) -> str:
    L = ["# Public-truth concordance, lane E T1", ""]
    L += ["## 1. GeT-RM PGx consensus (1000 Genomes 30x samples; the program's SNV path, scored at the sites it reads)", "",
          "| Gene | Samples | concordant | concordant, GeT-RM allele outside the panel | discordant | GeT-RM ambiguous | no call (input) | other |",
          "|---|---|---|---|---|---|---|---|"]
    for gene, b in p["by_gene"].items():
        n = sum(b.values())
        ok = b.get("concordant", 0) + b.get("proxy_concordant", 0) + b.get("concordant_uncertain", 0) + b.get("proxy_concordant_uncertain", 0)
        other = {k: v for k, v in b.items() if k not in ("concordant", "concordant_limit", "discordant", "getrm_ambiguous", "input_nocall",
                                                          "proxy_concordant", "concordant_uncertain", "proxy_concordant_uncertain")}
        L.append(f"| {gene} | {n} | {ok} | {b.get('concordant_limit', 0)} | {b.get('discordant', 0) + b.get('proxy_discordant', 0)} | {b.get('getrm_ambiguous', 0)} "
                 f"| {b.get('input_nocall', 0)} | {other or ''} |")
    L += ["", "Phenotype against CPIC's translation of GeT-RM's diplotype (where CPIC translates it):", "",
          "| Gene | match | mismatch | untranslated |", "|---|---|---|---|"]
    for gene, b in p["phenotype_by_gene"].items():
        L.append(f"| {gene} | {b.get('pheno_match', 0)} | {b.get('pheno_mismatch', 0)} | {b.get('pheno_untranslated', 0)} |")
    L += ["", "## 2. GeT-RM SMN1/SMN2 copy numbers", "", f"SMN1 {s['smn1_match']}/{s['n']}, SMN2 {s['smn2_match']}/{s['n']}, carrier call {s['carrier_match']}/{s['n']}.", "",
          "| Sample | GeT-RM SMN1-SMN2 | program | outcome |", "|---|---|---|---|"]
    for r in s["rows"]:
        call = r.get("call") or {}
        L.append(f"| {r['sample']} | {r['getrm_smn1']}-{r['getrm_smn2']} | {call.get('smn1')}-{call.get('smn2')} | {r['score'].get('outcome')} |")
    L += ["", "## 3. CYP2D6 (Cyrius, from reads) against GeT-RM", "", f"{c['n']} samples: {c['buckets']}", ""]
    L += ["## 4. Y haplogroup against the 1000Y ver5 calls (GRCh38 path, by the published man's most derived SNP)", "", f"{json.dumps(yy['summary'].get('relations', yy['summary']))}", ""]
    L += ["## 5. HLA tag SNPs against the 1000 Genomes HLA types (computed, not lab-typed)", "",
          "| Allele | tp | fp | fn | tn | sensitivity | PPV |", "|---|---|---|---|---|---|---|"]
    for allele, rows in h["by_allele"].items():
        a = rows["ALL"]
        L.append(f"| {allele} | {a['tp']} | {a['fp']} | {a['fn']} | {a['tn']} | {a['sensitivity']} | {a['ppv']} |")
    return "\n".join(L) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--published", type=Path, required=True)
    ap.add_argument("--hla-truth", type=Path, required=True)
    ap.add_argument("--table", type=Path)
    ap.add_argument("--program-commit", help="the private main commit the callers were measured on (default: this checkout's HEAD)")
    ap.add_argument("--write-thresholds", action="store_true", help="rewrite validation/public_truth/thresholds.json from the committed results (review the diff)")
    ap.add_argument("--hg002-run", type=Path, help="the --scope with-xy run folder")
    ap.add_argument("--hg002-files", type=Path, help="the folder holding the v5.0q downloads")
    ap.add_argument("--hg002-baseline", type=Path, help="the v4.2.1 run folder")
    args = ap.parse_args(argv)
    global PROGRAM_COMMIT
    PROGRAM_COMMIT = args.program_commit
    p, s, c = pgx(args.cache), smn(args.cache), cyp2d6(args.cache)
    yy, h = y(args.cache, args.published), hla(args.cache, args.hla_truth)
    if args.hg002_run:
        hg002(args.hg002_run, args.hg002_files, args.hg002_baseline)
    if args.write_thresholds:
        m = measured_on()
        doc = {"about": "per-output thresholds for tests/unit/test_public_truth_results.py; rebuilt by `public_truth_report --write-thresholds` from the committed results",
               "thresholds": thresholds_from(metrics(load_results()), f"{datetime.date.today().isoformat()} on program commit {m['program_commit']}")}
        (TRUTH / "thresholds.json").write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    if args.table:
        args.table.write_text(table(p, s, c, yy, h), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
