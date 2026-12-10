# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The final scoreboard: GenomeLens and PharmCAT on the three public-truth sets, the same rules for both (lane E, T1, 2026-12-05).

    python3 -m tools.benchmark.public_truth_scoreboard --cache DIR --unseen-cache DIR --assembly-truth FILE \
        [--sealed-dir DIR] [--out-json validation/public_truth/results/scoreboard.json] [--out-md validation/public_truth/scoreboard.md]

SETS. development (the GeT-RM samples the split rule does not hold out), held-out (the sealed third), unseen (HPRC release-2 samples whose truth is computed from phased
assemblies, not lab-typed). `--cache` holds the 148 GeT-RM samples' results (`t1/pgx`, `pharmcat/`); `--unseen-cache` the unseen set's (`pgx/`, `pharmcat/`).
Per-sample rows go to `--sealed-dir` (outside the repository); what is committed is per-gene and total counts only.

THE SAME RULES FOR BOTH TOOLS (`public_truth_fair`): exact diplotype as the tool states it (no diplotype, a list of alternatives, or an unread site is a miss); phenotype
against CPIC's phenotype for the truth diplotype; a phenotype the tool calls Indeterminate or does not state is counted as such and never as correct.

THE MEASURES. (1) exact diplotype; (2) phenotype correct; (3) WRONG phenotype, a stated phenotype that differs from CPIC's for the truth (the safety measure); (4) genes called per
person (a diplotype stated) and genes the tool can express; (5) no-calls per person (no diplotype, alternatives listed, or Indeterminate phenotype); (6) calls PharmCAT cannot make,
read from the committed results of the other runners; (7) truth that is itself wrong or silent: the known consensus gaps and the reviewed PharmCAT misses.
"""
from __future__ import annotations

import argparse
import json
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

from tools.benchmark import public_truth_fair as F
from tools.benchmark import public_truth_pharmcat as P

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "validation" / "public_truth" / "results"
TOOLS = ("pharmcat", "genomelens")
CALLED = ("match", "differs")


def tally(rows: list[dict], e960: bool = True) -> dict:
    """Per-gene and total counts for one set from the fair-scorer rows."""
    by_gene: dict[str, dict] = {}
    people = defaultdict(lambda: {t: Counter() for t in TOOLS})
    for r in rows:
        if r.get("structural"):
            continue
        g = by_gene.setdefault(r["gene"], {t: Counter() for t in TOOLS} | {"n": 0})
        g["n"] += 1
        nc = bool(e960 and r.get("not_comparable"))           # E-960: truth allele outside CPIC, so the exact diplotype is neither right nor wrong, for both tools
        g["not_comparable"] = g.get("not_comparable", 0) + nc
        for t in TOOLS:
            o = r[t]["outcome"]
            ph = r["phenotype"]
            if not nc:
                g[t]["exact"] += o == "match"
                g[t]["called"] += o in CALLED
                g[t]["no_call"] += o not in CALLED
            if ph["truth"] is not None:
                g[t]["phenotype_scoreable"] += 1
                state = ph[t]
                if state is None:
                    g[t]["phenotype_not_stated"] += 1
                elif state == "IND":
                    g[t]["phenotype_indeterminate"] += 1
                elif ph[t + "_ok"]:
                    g[t]["phenotype_correct"] += 1
                else:
                    g[t]["phenotype_wrong"] += 1
            if not nc:
                people[r["sample"]][t]["called"] += o in CALLED
                people[r["sample"]][t]["no_call"] += o not in CALLED
    total = {t: Counter() for t in TOOLS} | {"n": 0, "not_comparable": 0}
    for g in by_gene.values():
        total["n"] += g["n"]
        total["not_comparable"] += g.get("not_comparable", 0)
        for t in TOOLS:
            total[t].update(g[t])
    n_people = len(people)
    per_person = {t: {"genes_called": round(sum(p[t]["called"] for p in people.values()) / n_people, 2) if n_people else None,
                      "no_calls": round(sum(p[t]["no_call"] for p in people.values()) / n_people, 2) if n_people else None} for t in TOOLS}
    clean = lambda c: {k: dict(v) if isinstance(v, Counter) else v for k, v in c.items()}  # noqa: E731
    return {"adjusted_exact": adjusted_exact([r for r in rows if not (e960 and r.get("not_comparable"))]), "samples": n_people, "pairs": total["n"], "per_gene": {k: clean(v) for k, v in by_gene.items()}, "total": clean(total), "per_person": per_person}


# ── the two scorer rules approved on 2026-12-05 (miss audit), stated once and applied to both tools ─────────────────────────────────────────────────
# RULE 1. UGT1A1 `*60` (-3279T>G) is not in CPIC's UGT1A1 definitions and has no CPIC function: it is dropped from the truth before comparing, for both tools.
# RULE 2. SLCO1B1 is scored only at the sites GeT-RM assayed: an allele is "assayed" when some SLCO1B1 consensus in the table names it; a tool's extra alleles at sites no consensus
#         names are not counted against it, and a consensus `*1` does not assert that 388A>G (`*1B`, now `*37`) is absent. A disagreement at an assayed site still counts.
# RULE 3. The consensus's retired SLCO1B1 names are mapped to their current PharmVar names before scoring (`*17` to `*15`, `*21` to `*20`), per the CPIC/PharmVar update of 2022-02-03
#         (cpicpgx.org/wp-content/uploads/2022/02/PharmVar_update_02-03-2022.pdf; ledger E-907). Applied to the adjusted columns only.
# ORDER MATTERS: rule 3 runs first, so `*21` (now `*20`) counts as an assayed allele under rule 2, and a consensus `*1` against reads that carry `*20` is then a disagreement at an assayed site.
# All three rules only ever turn a miss into a match; the unadjusted exact numbers are always shown first.
_SLCO_ALIAS = {"*1A": "*1", "*1B": "*37", "*17": "*15", "*21": "*20"}      # *17 and *21 are the retired names (rule 3)
SLCO_388 = 21176804        # GRCh38 position of 388A>G (rs2306283)


def _star_parts(label: str) -> list[str]:
    return [p for side in str(label).replace(" ", "").replace("(", "").replace(")", "").split("/") for p in [side]]


def ugt1a1_adjusted_match(truth: str, call: str) -> bool:
    def side(x: str, drop60: bool) -> str:
        parts = {p for p in x.replace(" ", "").replace("(", "").replace(")", "").split("+") if p and not (drop60 and p == "*60")}
        parts.discard("*80")
        return "+".join(sorted(parts)) or "*1"
    return sorted(side(x, True) for x in truth.split("/")) == sorted(side(x, False) for x in call.split("/"))


def slco1b1_assayed_sites(consensus_labels: list[str], defs: dict) -> set[int]:
    """Alt-site positions of every non-reference allele any SLCO1B1 consensus names."""
    import re
    named = {_SLCO_ALIAS.get(a, a) for lab in consensus_labels for a in re.findall(r"\*\d+[A-Za-z]?", lab)} - {"*1"}
    return {st["position"] for a in named if a in defs for st in defs[a]["sites"]}


def slco1b1_adjusted_match(truth: str, call: str, defs: dict, assayed: set[int]) -> bool:
    import itertools
    import re

    def alleles(lab: str) -> list[str]:
        return [_SLCO_ALIAS.get(a, a) for a in re.findall(r"\*\d+[A-Za-z]?", lab)]

    def alt_sites(a: str) -> set[int] | None:
        if a == "*1":
            return set()
        return {st["position"] for st in defs[a]["sites"]} if a in defs else None
    t, c = alleles(truth), alleles(call)
    if len(t) != 2 or len(c) != 2:
        return False
    for perm in itertools.permutations(c):
        ok = True
        for ta, ca in zip(t, perm, strict=True):
            ts, cs = alt_sites(ta), alt_sites(ca)
            if ts is None or cs is None:
                ok = False
                break
            seen = set(assayed)
            if ta == "*1":
                seen.discard(SLCO_388)           # a consensus *1 does not assert 388A>G is absent
            if (ts & seen) != (cs & seen):
                ok = False
                break
        if ok:
            return True
    return False


def adjusted_exact(rows: list[dict]) -> dict:
    """Exact-diplotype counts for UGT1A1 and SLCO1B1 under the two rules, per tool, beside the unadjusted ones."""
    defs = json.loads((ROOT / "validation/public_truth/assembly_truth_definitions.json").read_text())["genes"]
    slco_defs = defs["SLCO1B1"]["alleles"]
    assayed = slco1b1_assayed_sites([r["getrm"] for r in rows if r["gene"] == "SLCO1B1"], slco_defs)
    out: dict[str, dict] = {}
    for gene in ("UGT1A1", "SLCO1B1"):
        o = {t: {"unadjusted": 0, "adjusted": 0} for t in TOOLS} | {"n": 0}
        for r in rows:
            if r["gene"] != gene:
                continue
            o["n"] += 1
            for t in TOOLS:
                m = r[t]["outcome"] == "match"
                o[t]["unadjusted"] += m
                call = r[t].get("call")
                if m:
                    o[t]["adjusted"] += 1
                elif r[t]["outcome"] == "differs" and call:
                    ok = ugt1a1_adjusted_match(r["getrm"], call) if gene == "UGT1A1" else slco1b1_adjusted_match(r["getrm"], call, slco_defs, assayed)
                    o[t]["adjusted"] += ok
        out[gene] = o
    return out


def capabilities() -> dict:
    """Genes each tool expresses, read from the tools themselves (PharmCAT's jar; the program's tables)."""
    from pgx import core
    from pgx import drug_phenotypes as D
    with zipfile.ZipFile(P.pharmcat_dir() / "pharmcat.jar") as z:
        pc = sorted(n.split("/")[-1].split("_translation")[0] for n in z.namelist() if n.endswith("_translation.json") and "/alleles/" in n)
    gl = sorted(set(core.GENES) | set(D.GENES) | {"DPYD"})
    return {"pharmcat_genes_with_definitions": len(pc), "genomelens_pgx_genes": len(gl), "benchmark_genes": len(F.GENES)}


def beyond_pharmcat() -> dict:
    """Calls PharmCAT does not make, measured by the other runners (committed results, read here, not retyped)."""
    out = {}
    cy = json.loads((RESULTS / "cyp2d6_getrm.json").read_text())
    out["cyp2d6_from_reads"] = {"samples": cy["n"], "buckets": cy["buckets"], "note": "CYP2D6 structure from the alignment (Cyrius); PharmCAT takes a CYP2D6 call from a separate caller and cannot read the BAM"}
    smn = json.loads((RESULTS / "smn_getrm.json").read_text())
    out["smn_copy_number"] = {"samples": smn["n"], "smn1_match": smn["smn1_match"], "smn2_match": smn["smn2_match"], "carrier_match": smn["carrier_match"]}
    hla = json.loads((RESULTS / "hla_tags.json").read_text())
    b57 = hla["by_allele"].get("HLA-B*57:01", {}).get("ALL", {})
    out["hla_from_tag_snps"] = {"samples": hla["samples_scored"], "B*57:01_sensitivity": b57.get("sensitivity"), "B*57:01_ppv": b57.get("ppv"),
                                "note": "PharmCAT reads HLA-A/B only from an external typing; GenomeLens infers B*57:01 and others from tag SNPs, with the measured sensitivity"}
    y = json.loads((RESULTS / "y_poznik.json").read_text())
    out["y_haplogroup"] = y["summary"]["relations"]
    out["grch37_native_input"] = "GenomeLens reads GRCh37 and GRCh38 input; PharmCAT's preprocessor requires GRCh38"
    return out


def truth_problems() -> dict:
    known = json.loads((ROOT / "validation/public_truth/known_findings.json").read_text())["findings"]
    review = json.loads((RESULTS / "unseen_pharmcat_miss_review.json").read_text())
    return {"known_consensus_gaps_listed": len(known), "by_gene": dict(Counter(k.split(":")[1] for k in known)),
            "pending_fix_entries": sum(1 for v in known.values() if v.get("pending_fix")),
            "unseen_reviewed_pharmcat_misses": {f"{e['gene']}: {e['class']}": e["n"] for e in review["assembly_set_misses"] + review["cram_sample_differences"]}}


PED_URL = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt"


def first_degree_relatives(ped: dict[str, tuple[str, str]], seed: set[str]) -> set[str]:
    """Parents, children and full siblings of `seed` in the pedigree (the rule the DPYD haplotype builder states)."""
    out: set[str] = set()
    for s, (f, m) in ped.items():
        if s in seed:
            out |= {x for x in (f, m) if x not in ("0", "")}
        if (f in seed or m in seed) and f != "0" and m != "0":
            out.add(s)
        if (f, m) != ("0", "0") and any(t in ped and ped[t] == (f, m) for t in seed):
            out.add(s)
    return out


def leakage_check(table: Path, ped_text: str, test_samples: dict[str, set[str]], seed_extra: set[str]) -> dict:
    """Rebuild the DPYD haplotype table's exclusion set and compare its hash; then say, per test set, how many samples are in it.
    `seed_extra` is every sample the builder was given; the hash match proves the seed, the membership counts show whether any test sample is outside it."""
    import hashlib
    ped = {r.split()[1]: (r.split()[2], r.split()[3]) for r in ped_text.splitlines()[1:] if r.strip()}
    excluded = seed_extra | first_degree_relatives(ped, seed_extra)
    want = json.loads(table.read_text())["provenance"]["excluded_ids_sha256"]
    got = hashlib.sha256("\n".join(sorted(excluded)).encode()).hexdigest()
    return {"table_hash": want, "rebuilt_hash": got, "hash_matches": want == got, "excluded_samples": len(excluded),
            "test_samples_outside_the_exclusion_set": {k: sorted(v - excluded) for k, v in test_samples.items()}}


def build(cache: Path, unseen_cache: Path, assembly_truth: Path, sealed: Path | None) -> dict:
    sets = {}
    for name in ("development", "heldout"):
        res = F.run(cache, name)
        sets[name] = tally(res["rows"])
        if sealed:
            (sealed / f"scoreboard_rows_{name}.json").write_text(json.dumps(res["rows"], indent=1))
    res = F.run(unseen_cache, "all", assembly_truth)
    sets["unseen"] = tally(res["rows"])
    if sealed:
        (sealed / "scoreboard_rows_unseen.json").write_text(json.dumps(res["rows"], indent=1))
    return {"sets": sets, "capabilities": capabilities(), "beyond_pharmcat": beyond_pharmcat(), "truth_problems": truth_problems()}


def pct(a: int, b: int) -> str:
    return f"{a}/{b}"


def run_leakage(table: Path, ped_file: Path | None, seed_extra_file: Path | None = None) -> dict:
    """The check on a committed haplotype table: seed = the GeT-RM list plus the unseen samples the builder was told about, as the corrected builder is.
    The unseen v1 manifest is not in every checkout: when it is absent that part is skipped and said so. `seed_extra_file` is a whitespace-separated list of further sample IDs
    kept outside the repository (the sealed unseen-v2 list); they join the seed and the unseen test samples."""
    from tools.benchmark import public_truth_split as SP
    ids = lambda t: len(t) >= 6 and t[:2] in ("HG", "NA") and t[2:].isdigit()  # noqa: E731
    getrm = {t for line in (ROOT / "validation/public_truth/getrm_pgx.tsv").read_text().splitlines() for t in line.replace("\t", " ").split() if ids(t)}
    manifest = ROOT / "validation/public_truth/unseen_manifest.json"
    unseen = set(json.loads(manifest.read_text())["assembly_samples"]) if manifest.exists() else set()
    extra = set(seed_extra_file.read_text().split()) if seed_extra_file and seed_extra_file.exists() else set()
    held = set(SP.heldout_samples())
    dev = getrm - held
    if ped_file and ped_file.exists():
        ped_text = ped_file.read_text()
    else:
        import urllib.request
        ped_text = urllib.request.urlopen(PED_URL, timeout=120).read().decode()
    tests = {"development_and_other_getrm": dev, "heldout": held, "NA07357": {"NA07357"}}
    if unseen:
        tests["unseen"] = unseen
    if extra:
        tests["unseen_sealed_list"] = extra
    r = leakage_check(table, ped_text, tests, getrm | unseen | extra)
    r["skipped"] = ([] if unseen else ["unseen v1 manifest not in this checkout"]) + ([] if extra else ["no sealed seed list given"])
    r["table"] = str(table.relative_to(ROOT)) if table.is_relative_to(ROOT) else str(table)
    return r


def final(cache: Path, pin: str, sealed: Path | None, out_json: Path, out_md: Path, dpyd_table: Path | None = None, ped: Path | None = None,
          seed_extra_file: Path | None = None, setup_manifest: Path | None = None) -> dict:
    """The official scoreboard: development and held-out re-scored from `cache` (E-960 applied, and without it for the before/after); the unseen sets are carried frozen from
    `results/scoreboard_preview.json` (they were measured at their own commits and E-960 postdates them)."""
    import hashlib

    from tools.benchmark import public_truth_pgx as G
    from tools.benchmark import public_truth_pharmcat as PC
    G.assert_bed_covers(cache / "all.bed", what="GenomeLens slices")
    pc = PC.pharmcat_dir()
    G.assert_bed_covers(pc / "pharmcat_regions.bed", G.pharmcat_sites(pc / "pharmcat_positions.vcf"), what="PharmCAT")
    prev = json.loads((RESULTS / "scoreboard_preview.json").read_text())
    sets, before, ids, byg = {}, {}, defaultdict(list), defaultdict(lambda: {"n": 0, "alleles": Counter()})
    for name in ("development", "heldout"):
        rows = F.run(cache, name)["rows"]
        if sealed:
            sealed.mkdir(parents=True, exist_ok=True)
            (sealed / f"final_rows_{name}.json").write_text(json.dumps(rows, indent=1))
        sets[name], before[name] = tally(rows, True), tally(rows, False)
        for r in rows:
            if r.get("not_comparable") and not r.get("structural"):
                byg[r["gene"]]["n"] += 1
                for a in r["not_comparable"]:
                    byg[r["gene"]]["alleles"][a] += 1
                if name == "development":
                    ids[r["gene"]].append(r["sample"])
    sets["unseen"], sets["unseen_v2"] = prev["sets"]["unseen"], prev["sets"]["unseen_v2"]
    sb = {"sets": sets, "capabilities": capabilities(), "beyond_pharmcat": beyond_pharmcat(), "truth_problems": truth_problems(),
          "e960": {"by_gene": {g: {"n": v["n"], "alleles": dict(v["alleles"])} for g, v in byg.items()}, "development_ids": {g: sorted(v) for g, v in ids.items()}},
          "measured_on": {"program_commit": pin, "pharmcat": "v3.4.0",
                          "note": "unseen and unseen_v2 are the frozen results from scoreboard_preview.json (measured at their own commits); E-960 postdates them and is not applied"},
          "without_e960_for_comparison": {k: {"pairs": v["pairs"], "total": v["total"]} for k, v in before.items()}}
    if setup_manifest and setup_manifest.exists():
        sb["measured_on"]["setup_manifest_sha256"] = hashlib.sha256(setup_manifest.read_bytes()).hexdigest()
    if dpyd_table:
        sb["leakage_check"] = run_leakage(dpyd_table, ped, seed_extra_file)
    out_json.write_text(json.dumps(sb, indent=1) + "\n")
    out_md.write_text(markdown(sb, pin))
    return sb


def markdown(sb: dict, program_commit: str, pharmcat_version: str = "v3.4.0") -> str:
    L: list[str] = []
    w = L.append
    w("# Scoreboard: GenomeLens and PharmCAT on the public-truth sets (lane E, T1)")
    w("")
    w(f"Generated by `tools/benchmark/public_truth_scoreboard.py`; GenomeLens at `{program_commit}`, PharmCAT {pharmcat_version}. The same scorer and rules for both tools (`public_truth_fair.py`). "
      "Truth for the development and held-out sets is the GeT-RM consensus; for the unseen set it is computed from phased assemblies, not lab-typed. A miss counts against a tool whether or not the other tool made it.")
    w("")
    if sb.get("without_e960_for_comparison"):
        w("## Headline: exact diplotype, with the E-960 rule and without it")
        w("")
        w("| Set | Pairs | Not comparable (E-960) | PharmCAT exact, E-960 | GenomeLens exact, E-960 | PharmCAT exact, no E-960 | GenomeLens exact, no E-960 |")
        w("|---|---|---|---|---|---|---|")
        for k, label in (("development", "Development"), ("heldout", "Held-out")):
            a, b = sb["sets"][k]["total"], sb["without_e960_for_comparison"][k]["total"]
            w(f"| {label} | {sb['sets'][k]['pairs']} | {a['not_comparable']} | {a['pharmcat']['exact']} | {a['genomelens']['exact']} | {b['pharmcat']['exact']} | {b['genomelens']['exact']} |")
        w("")
        for n in sb.get("notes", []):
            w(f"- {n}")
        w("")
    for name, title in (("development", "Development set"), ("heldout", "Held-out set (sealed; less exposed, not unseen)"), ("unseen", "Unseen set (frozen result; spent)"), ("unseen_v2", "Unseen set v2 (frozen result; scored once)")):
        if name not in sb["sets"]:
            continue
        s = sb["sets"][name]
        nc_total = s["total"].get("not_comparable", 0)
        w(f"## {title}: {s['samples']} samples, {s['pairs']} sample-gene pairs" + (f", {nc_total} not comparable (E-960), {s['pairs'] - nc_total} compared" if "not_comparable" in s["total"] else ""))
        w("")
        w("| Gene | n | Not comparable (E-960) | Exact: PharmCAT | Exact: GenomeLens | Phenotype correct: PC | GL | WRONG phenotype: PC | GL | Indeterminate or not stated: PC | GL |")
        w("|---|---|---|---|---|---|---|---|---|---|---|")
        rows = [*sorted(s["per_gene"].items(), key=lambda kv: F.GENES.index(kv[0]) if kv[0] in F.GENES else 99), ("**Total**", s["total"])]
        for gene, g in rows:
            def v(t, k, g=g):
                return g[t].get(k, 0)

            def nd(t, g=g):
                return g[t].get("phenotype_indeterminate", 0) + g[t].get("phenotype_not_stated", 0)
            w(f"| {gene} | {g['n']} | {g.get('not_comparable', '-')} | {v('pharmcat', 'exact')} | {v('genomelens', 'exact')} | {v('pharmcat', 'phenotype_correct')} | {v('genomelens', 'phenotype_correct')} | "
              f"{v('pharmcat', 'phenotype_wrong')} | {v('genomelens', 'phenotype_wrong')} | {nd('pharmcat')} | {nd('genomelens')} |")
        pp = s["per_person"]
        w("")
        w(f"Per person (of {len(s['per_gene'])} genes): genes with a stated diplotype PharmCAT {pp['pharmcat']['genes_called']}, GenomeLens {pp['genomelens']['genes_called']}; "
          f"genes with no call, alternatives listed or no diplotype PharmCAT {pp['pharmcat']['no_calls']}, GenomeLens {pp['genomelens']['no_calls']}.")
        w("")
    e = sb.get("e960")
    if e:
        w("## Scoring rule E-960: truth alleles outside CPIC are not comparable (development and held-out sets)")
        w("")
        w("When the GeT-RM truth diplotype for a sample-gene names an allele that CPIC's allele table for that gene does not define (after the name aliases both tools already get, "
          "including the retired SLCO1B1 names `*17` and `*21` mapped to `*15` and `*20`), the exact-diplotype comparison for that pair is **not comparable**. It is reported in its own count, "
          "is neither right nor wrong, and is handled identically for GenomeLens and PharmCAT. Phenotype is still scored wherever the truth gives a phenotype. DPYD and VKORC1 are variant-count comparisons and are not affected. "
          "The rule postdates the unseen sets, so their frozen results are shown as scored and the rule is not applied to them.")
        w("")
        w("| Gene | Not-comparable pairs (development + held-out) | Truth alleles outside CPIC |")
        w("|---|---|---|")
        for g, o in e["by_gene"].items():
            w(f"| {g} | {o['n']} | {', '.join(f'{k} ({v})' for k, v in o['alleles'].items())} |")
        w("")
        w("Development sample-genes affected: " + "; ".join(f"{g} {', '.join(ids)}" for g, ids in e["development_ids"].items()) + ". "
          "Held-out sample IDs are not listed (the held-out set stays sealed); only the per-gene counts above include them.")
        w("")
    w("## Three scorer rules for UGT1A1 and SLCO1B1 (approved after the miss audit; applied to both tools, adjusted columns only)")
    w("")
    w("1. **UGT1A1 `*60`** (-3279T>G) is not in CPIC's UGT1A1 definitions and has no CPIC function, so it is dropped from the truth before comparing.")
    w("2. **SLCO1B1 is scored only at the sites GeT-RM assayed.** An allele counts as assayed when some SLCO1B1 consensus in the table names it; extra alleles at sites no consensus names are not held against a tool, and a consensus `*1` does not assert that 388A>G (`*1B`, now `*37`) is absent. A disagreement at an assayed site still counts.")
    w("")
    w("3. **Retired SLCO1B1 names** in the consensus are mapped to their current PharmVar names before scoring: `*17` to `*15` and `*21` to `*20`, per the CPIC/PharmVar update of 2022-02-03 (cpicpgx.org/wp-content/uploads/2022/02/PharmVar_update_02-03-2022.pdf; ledger E-907). Adjusted columns only.")
    w("")
    w("The rules only ever turn a miss into a match, so the unadjusted exact numbers come first (development and held-out together).")
    w("")
    w("| Gene | n | PharmCAT unadjusted | PharmCAT adjusted | GenomeLens unadjusted | GenomeLens adjusted |")
    w("|---|---|---|---|---|---|")
    ax = {g: {"n": 0, "pharmcat": {"unadjusted": 0, "adjusted": 0}, "genomelens": {"unadjusted": 0, "adjusted": 0}} for g in ("UGT1A1", "SLCO1B1")}
    for name in ("development", "heldout"):
        for g, o in sb["sets"][name]["adjusted_exact"].items():
            ax[g]["n"] += o["n"]
            for t in TOOLS:
                for k in ("unadjusted", "adjusted"):
                    ax[g][t][k] += o[t][k]
    for g, o in ax.items():
        w(f"| {g} | {o['n']} | {o['pharmcat']['unadjusted']} | {o['pharmcat']['adjusted']} | {o['genomelens']['unadjusted']} | {o['genomelens']['adjusted']} |")
    w("")
    c = sb["capabilities"]
    w("## Coverage")
    w("")
    w(f"Genes with allele definitions: PharmCAT {c['pharmcat_genes_with_definitions']}, GenomeLens {c['genomelens_pgx_genes']} (the benchmark compares {c['benchmark_genes']} genes both tools express).")
    w("")
    b = sb["beyond_pharmcat"]
    w("## Calls PharmCAT cannot make (measured by the other runners)")
    w("")
    w(f"- CYP2D6 from the alignment: {b['cyp2d6_from_reads']['samples']} samples scored, {b['cyp2d6_from_reads']['buckets']}. {b['cyp2d6_from_reads']['note']}.")
    w(f"- SMN1/SMN2 copy number: SMN1 {b['smn_copy_number']['smn1_match']} of {b['smn_copy_number']['samples']}, SMN2 {b['smn_copy_number']['smn2_match']} of {b['smn_copy_number']['samples']}.")
    w(f"- HLA tag SNPs: {b['hla_from_tag_snps']['samples']} people scored; B*57:01 sensitivity {b['hla_from_tag_snps']['B*57:01_sensitivity']}, PPV {b['hla_from_tag_snps']['B*57:01_ppv']}. {b['hla_from_tag_snps']['note']}.")
    w(f"- Y haplogroup against published calls: {b['y_haplogroup']}.")
    w(f"- {b['grch37_native_input']}.")
    w("")
    t = sb["truth_problems"]
    w("## Where the truth is wrong or silent")
    w("")
    w(f"- Consensus gaps listed (`known_findings.json`): {t['known_consensus_gaps_listed']} ({t['by_gene']}), of which {t['pending_fix_entries']} wait for a fix to land before they show as discordant.")
    w("- Reviewed PharmCAT misses on the unseen set, by cause: " + "; ".join(f"{k} ({n})" for k, n in t["unseen_reviewed_pharmcat_misses"].items()) + ". "
      "The six DPYD cases are PharmCAT reporting errors: it names two alleles for a genotype with three or more variant copies and drops the rest, while the raw genotypes agree with the truth.")
    lk = sb.get("leakage_check")
    if lk:
        out = {k: v for k, v in lk["test_samples_outside_the_exclusion_set"].items() if v}
        w("")
        w("## Fairness notes")
        w("")
        w(f"- **Leakage check on the DPYD haplotype table** (`{lk['table']}`): the exclusion set is rebuilt from the GeT-RM list plus the unseen manifest's samples and their first-degree relatives in the 1000 Genomes pedigree; "
          f"{lk['excluded_samples']} samples, rebuilt hash {'equals' if lk['hash_matches'] else 'DOES NOT equal'} the table's recorded hash `{lk['table_hash'][:12]}`. "
          + ("Every test sample, in all three sets and NA07357, is inside it." if lk["hash_matches"] and not out
             else "The table was built with a different exclusion set from the one expected, so nothing can be said about leakage and no DPYD figure from it is clean." if not lk["hash_matches"]
             else f"Test samples outside the exclusion set: {sorted(x for v in out.values() for x in v)}; no DPYD figure from this table is clean."))
        w("- **Recorded leak and fix:** the first table (hash `cf7b68bc…`, 282 excluded) was seeded with the GeT-RM list only, so 23 of the 24 unseen assembly samples were inside its frequency counts. It was rebuilt with the unseen list added (338 excluded, `ec596652…`). "
          "No figure from the first table is used here.")
    w("- **One held-out UGT1A1 pair is a listed truth problem and is not recovered by rule 1**: the consensus names two `*28` copies, while the reads show one copy.")
    w("- A phasing case is not an error by either tool: the phased assembly resolves what unphased reads cannot.")
    return "\n".join(L) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--final", action="store_true", help="the official scoreboard: re-score development and held-out from --cache with E-960, carry the unseen sets frozen from scoreboard_preview.json")
    ap.add_argument("--seed-extra", type=Path, help="(--final) a file of further sample IDs kept outside the repository, added to the leakage seed")
    ap.add_argument("--setup-manifest", type=Path, help="(--final) the setup manifest whose SHA-256 is recorded")
    ap.add_argument("--unseen-cache", type=Path)
    ap.add_argument("--assembly-truth", type=Path)
    ap.add_argument("--sealed-dir", type=Path)
    ap.add_argument("--program-commit", default="")
    ap.add_argument("--dpyd-table", type=Path, help="the committed DPYD haplotype table whose exclusion set is checked against every test sample")
    ap.add_argument("--ped", type=Path, help="a local copy of the 1000 Genomes pedigree file (fetched when absent)")
    ap.add_argument("--out-json", type=Path, default=RESULTS / "scoreboard.json")
    ap.add_argument("--out-md", type=Path, default=ROOT / "validation/public_truth/scoreboard.md")
    a = ap.parse_args(argv)
    if a.final:
        sb = final(a.cache, a.program_commit, a.sealed_dir, a.out_json, a.out_md, a.dpyd_table, a.ped, a.seed_extra, a.setup_manifest)
        for k in ("development", "heldout"):
            t, b = sb["sets"][k]["total"], sb["without_e960_for_comparison"][k]["total"]
            print(k, "pairs", sb["sets"][k]["pairs"], "not_comparable", t["not_comparable"], "PharmCAT exact", t["pharmcat"]["exact"], "GenomeLens exact", t["genomelens"]["exact"],
                  "| without E-960", b["pharmcat"]["exact"], b["genomelens"]["exact"])
        return 0
    if not (a.unseen_cache and a.assembly_truth):
        ap.error("--unseen-cache and --assembly-truth are required without --final")
    from tools.benchmark import public_truth_pgx as G
    from tools.benchmark import public_truth_pharmcat as PC
    for cache in (a.cache, a.unseen_cache):          # every set's GenomeLens input must cover every defining site, and PharmCAT's regions every position it reads
        G.assert_bed_covers(cache / "pgx_regions.bed" if (cache / "pgx_regions.bed").exists() else cache / "all.bed", what=f"GenomeLens slices in {cache}")
    pc = PC.pharmcat_dir()
    G.assert_bed_covers(pc / "pharmcat_regions.bed", G.pharmcat_sites(pc / "pharmcat_positions.vcf"), what="PharmCAT")
    sb = build(a.cache, a.unseen_cache, a.assembly_truth, a.sealed_dir)
    if a.dpyd_table:
        sb["leakage_check"] = run_leakage(a.dpyd_table, a.ped)
    sb["measured_on"] = {"program_commit": a.program_commit, "pharmcat": "v3.4.0"}
    a.out_json.write_text(json.dumps(sb, indent=1) + "\n")
    a.out_md.write_text(markdown(sb, a.program_commit))
    print(a.out_md)
    return 0


if __name__ == "__main__":
    sys.exit(main())
