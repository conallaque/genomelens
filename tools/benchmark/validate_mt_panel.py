# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mitochondrial panel's call against the whole-genome haplogroup, on public 1000 Genomes founders (D17, 2026-11-24).

Layer: outside the product (benchmark tooling). It reads one public file, the 1000 Genomes phase 3 mitochondrial genotype calls (haploid calls
from each person's consensus sequence), names every person's haplogroup with the program's own pinned HaploGrep 3 through the program's own
runner (`core.external_callers`), reads the 20 positions the engine's panel uses off the same calls, runs the engine's own panel classifier
(`ancestry.mt_haplogroup.analyze_mt_haplogroup`), and compares the two with the engine's own comparison (`combine_with_reads`' `within_call`).
It reads no other genome, no lab file and no run folder, and it downloads nothing.

WHY. When a run has no reads, or a chip, the maternal lineage the report shows is the 20-position panel's call. The D-040 trio check shows that the
read scan's haplogroup is the mother's in 24 of 24 children, which cannot catch a panel that is wrong the same way every time. HaploGrep 3 on a whole
sequence is the reference the program itself trusts for the finer call, so this measures how often the panel's call is consistent with it, by
superpopulation, and where it is not.

WHAT IT SAYS. For each founder: HaploGrep's haplogroup and quality; the panel's call and confidence; and `within_call`, the engine's own test of
whether the whole-genome haplogroup falls inside the panel's call (True), outside it (False), or cannot be compared at the panel's depth (None: the
comparison tree does not hold the lineage, or the panel made no call). Counted overall, by superpopulation, and for the founders whose HaploGrep
quality is at least 0.90.

WHAT IT DOES NOT SAY. The panel's call is a coarse lineage, so "consistent" is a weak claim: H is consistent with every H subclade. It does not say
the panel is right about anything finer, and `None` is not a failure of the panel, it is a limit of the comparison. HaploGrep is the reference here
only because the program already trusts it; it is a classifier, not a truth. The calls in this file were made from consensus sequences, so their own
errors are in both measures. Founders are people in a public sequencing project, and a person's haplogroup says nothing about them beyond a maternal line.

    python -m tools.benchmark.validate_mt_panel --vcf FILE --pedigree PED --out OUT_DIR [--haplogrep-table FILE]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
from collections import Counter, defaultdict
from pathlib import Path

from tools.benchmark.validate_supplement_rules import founders

OUTPUT_NAMES = ("mt_panel_check.json", "mt_panel_check.md")
CONFIDENT = 0.90                     # HaploGrep quality at or above this is called a confident whole-genome call here
RCRS_TABLE = Path(__file__).resolve().parents[2] / "data" / "mt_rcrs_reference.tsv"


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """The 95% Wilson score interval for k in n, as (low, high); (0, 1) for n = 0."""
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    d = 1 + z * z / n
    center = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)


def _share(k: int, n: int) -> dict:
    low, high = wilson(k, n)
    return {"k": k, "n": n, "rate": round(k / n, 4) if n else None, "low": low, "high": high}


def panel_positions() -> dict[int, tuple[str, str]]:
    """Position -> (ancestral, derived) for every position the engine's panel and its tree read, from the engine's own tables."""
    from ancestry import mt_haplogroup as M
    out: dict[int, tuple[str, str]] = {m["pos"]: (m["ancestral"], m["derived"]) for m in M.MTDNA_MARKERS}
    for node in M._tree_nodes(M.MT_TREE):
        for _name, _rsids, pos, derived, ancestral in node.get("markers", []):
            out.setdefault(pos, (ancestral, derived))
    return out


def rcrs_bases(path: Path = RCRS_TABLE) -> dict[int, str]:
    """The rCRS base at each position the engine's reference table holds."""
    return {int(r["pos"]): r["ref_base"] for r in csv.DictReader(path.open(encoding="utf-8"), delimiter="\t")}


def read_panel_bases(vcf: Path, positions: dict[int, tuple[str, str]], rcrs: dict[int, str]) -> tuple[list[str], dict[str, dict[int, str]], dict]:
    """(samples, sample -> {position: base}, a check of the file against the engine's rCRS table).

    This file writes some variants as multi-base records (a "CT" reference with a "TT" alternate is the single change C to T at the first base),
    so a record is read by what it says at each panel position inside its span, not only when it is one base long. A record whose alternate
    has a different length from its reference (an indel) says only that the anchor base, its first, is unchanged. A sample's base is the one a
    covering record gives that differs from the reference; with none it is the reference base (the file lists only places where someone
    differs, and every sample is called everywhere); with two different non-reference bases at one position the sample has no base there
    and is left out, never guessed."""
    samples: list[str] = []
    covering: dict[int, list[tuple[str, int, list[str], list[str]]]] = defaultdict(list)
    ref_at: dict[int, set[str]] = defaultdict(set)
    with gzip.open(vcf, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            c = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                samples = c[9:]
                continue
            start, ref = int(c[1]), c[3]
            hits = [p for p in positions if start <= p < start + len(ref)]
            if not hits:
                continue
            alts = c[4].split(",")
            for p in hits:
                covering[p].append((ref, p - start, alts, c[9:]))
                ref_at[p].add(ref[p - start])
    bases: dict[str, dict[int, str]] = {s: {} for s in samples}
    conflicts: Counter = Counter()
    for pos in sorted(positions):
        ref_base = rcrs.get(pos) or next(iter(ref_at[pos]), None)
        if ref_base is None:
            continue
        for i, s in enumerate(samples):
            non_ref: set[str] = set()
            for ref, off, alts, gts in covering[pos]:
                g = gts[i]
                if not g.isdigit() or int(g) > len(alts):
                    continue
                allele = ref if g == "0" else alts[int(g) - 1]
                if len(allele) == len(ref):
                    got = allele[off]
                elif off == 0:
                    got = allele[0]                          # an indel leaves its anchor base as it was
                else:
                    continue
                if got != ref[off]:
                    non_ref.add(got)
            if len(non_ref) > 1:
                conflicts[pos] += 1
            else:
                bases[s][pos] = next(iter(non_ref)) if non_ref else ref_base
    disagree = [{"position": p, "file": sorted(ref_at[p]), "engine_table": rcrs[p]} for p in sorted(positions)
                if p in rcrs and ref_at[p] and ref_at[p] != {rcrs[p]}]
    check = {"positions": len(positions), "positions_with_a_covering_record": sum(1 for p in positions if covering[p]),
             "positions_with_a_multi_base_record": sum(1 for p in positions if any(len(r) > 1 for r, _o, _a, _g in covering[p])),
             "reference_base_disagreements": disagree, "samples_with_two_different_bases_at_a_position": dict(conflicts)}
    return samples, bases, check


def panel_table(bases: dict[int, str]):
    """The engine's genotype table for one person: a complete whole-genome-style row at each panel position."""
    import pandas as pd

    from core import assay
    rows = [{"rsid": f"MT{p}", "chrom": "MT", "pos": p, "genotype": b, "source": "explicit", "depth": 30} for p, b in sorted(bases.items())]
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype", "source", "depth"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    return assay.stamp(df, assay.WGS)


def run_haplogrep(vcf: Path, work: Path, *, timeout: float = 1800.0) -> Path:
    """HaploGrep 3 on the whole VCF, through the program's own pinned tool and runner; the path of its table."""
    from core.external_callers import resolve_tool, run_tool
    from core.mito_reads import HAPLOGROUP_TREE
    hg3 = resolve_tool("haplogrep3")
    work.mkdir(parents=True, exist_ok=True)
    jtmp = work / "jtmp"
    jtmp.mkdir(exist_ok=True)
    out = work / "hg3.txt"
    r = run_tool(hg3, ["java", f"-Djava.io.tmpdir={jtmp}", "-jar", hg3.path("haplogrep3.jar"), "classify", "--tree", HAPLOGROUP_TREE,
                       "--in", str(vcf), "--out", str(out)], timeout=timeout, java=True)
    if not r.usable:
        raise SystemExit(f"HaploGrep 3 did not run: {r.status.value}: {(r.stderr_tail or r.reason or '')[-200:]}")
    return out


def read_haplogrep(path: Path) -> dict[str, tuple[str, float | None]]:
    """sample -> (haplogroup, quality) from HaploGrep's tab-separated table."""
    out: dict[str, tuple[str, float | None]] = {}
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("Rank", "1") not in ("1", ""):
                continue
            try:
                q = float(row["Quality"])
            except (KeyError, TypeError, ValueError):
                q = None
            out[row["SampleID"]] = (row["Haplogroup"], q)
    return out


#: The clades the panel can name, each as the set of top-level PhyloTree haplogroup names inside it. This is an INDEPENDENT test of "is the whole-genome
#: haplogroup inside the clade the panel named": it does not use the engine's own lineage map, whose "other" bin leaves half the founders not comparable.
#: The nesting is the standard backbone: M holds C, D, E, G, Q, Z; N holds A, I, O, S, W, X, Y and R; R holds B, F, P, R0 (with HV, H, V), JT (J, T) and
#: U (K sits inside U8, inside U); HV holds H and V. R0a, R0b and the like are in R but not in HV. L is the African trunk, which the panel has no marker for.
CLADE: dict[str, frozenset[str]] = {
    "M": frozenset(["M", "C", "D", "E", "G", "Q", "Z"]),
    "R": frozenset(["R", "B", "F", "P", "HV", "H", "V", "JT", "J", "T", "U", "K"]),
    "N": frozenset(["N", "A", "I", "O", "S", "W", "X", "Y", "R", "B", "F", "P", "HV", "H", "V", "JT", "J", "T", "U", "K"]),
    "HV": frozenset({"HV", "H", "V"}), "H": frozenset({"H"}), "V": frozenset({"V"}),
    "JT": frozenset({"JT", "J", "T"}), "J": frozenset({"J"}), "T": frozenset({"T"}),
    "U": frozenset({"U", "K"}), "K": frozenset({"K"}),
    "I": frozenset({"I"}), "W": frozenset({"W"}), "X": frozenset({"X"}),
}


def top_level(haplogroup: str) -> str:
    """The leading PhyloTree lineage of a HaploGrep name: HV and JT are two letters, everything else one ("H16a1" is H, "HV0a" is HV, "R0a'b" is R)."""
    m = re.match(r"^(HV|JT|[A-Z])", str(haplogroup))
    return m.group(1) if m else str(haplogroup)


def clade_verdict(panel_call: object, full_haplogroup: str) -> str:
    """"consistent" when the whole-genome haplogroup is inside the clade the panel named, "wrong" when it is not, "no call" when the panel named none
    (or a clade this table does not hold, which the test refuses to guess about)."""
    if panel_call in (None, "Unknown", "mt-MRCA"):
        return "no call"
    clade = CLADE.get(str(panel_call))
    if clade is None:
        return "no call"
    return "consistent" if top_level(full_haplogroup) in clade else "wrong"


def compare_one(table, full: tuple[str, float | None]) -> dict:
    """The engine's panel call for one person's table, and its own `within_call` against the whole-genome haplogroup."""
    from ancestry.ancient_dna import mt_lineage
    from ancestry.mt_haplogroup import analyze_mt_haplogroup, combine_with_reads
    panel = analyze_mt_haplogroup(table)
    combined = combine_with_reads(panel, None, {"haplogroup": full[0], "quality": full[1]})
    return {"panel": panel.get("haplogroup"), "panel_confidence": panel.get("confidence"), "panel_status": panel.get("status"),
            "full": full[0], "quality": full[1], "lineage": mt_lineage(full[0]),
            "within": combined["full_haplogroup"]["within_call"], "clade": clade_verdict(panel.get("haplogroup"), full[0])}


def summarize(rows: list[dict], superpop: dict[str, str]) -> dict:
    def block(sub: list[dict]) -> dict:
        n = len(sub)
        return {"founders": n, "within_true": _share(sum(1 for r in sub if r["within"] is True), n),
                "within_false": _share(sum(1 for r in sub if r["within"] is False), n),
                "not_comparable": _share(sum(1 for r in sub if r["within"] is None), n),
                "panel_made_no_call": _share(sum(1 for r in sub if r["panel"] in (None, "Unknown")), n),
                "of_the_comparable_consistent": _share(sum(1 for r in sub if r["within"] is True),
                                                        sum(1 for r in sub if r["within"] is not None)),
                "clade_consistent": _share(sum(1 for r in sub if r["clade"] == "consistent"), n),
                "clade_wrong": _share(sum(1 for r in sub if r["clade"] == "wrong"), n),
                "clade_no_call": _share(sum(1 for r in sub if r["clade"] == "no call"), n),
                "clade_wrong_of_the_called": _share(sum(1 for r in sub if r["clade"] == "wrong"),
                                                    sum(1 for r in sub if r["clade"] != "no call"))}
    groups = sorted({superpop.get(r["sample"], "unlisted") for r in rows})
    confident = [r for r in rows if r["quality"] is not None and r["quality"] >= CONFIDENT]
    pairs = Counter((r["lineage"], r["panel"]) for r in rows if r["within"] is False)
    wrong = Counter((top_level(r["full"]), r["panel"]) for r in rows if r["clade"] == "wrong")
    unmatched = Counter((r["lineage"], r["panel"]) for r in rows if r["within"] is None)
    confusion: dict[str, Counter] = defaultdict(Counter)
    for r in rows:
        confusion[str(r["lineage"])][str(r["panel"])] += 1
    return {"all": block(rows), "confident_whole_genome_call": block(confident),
            "by_superpopulation": {g: block([r for r in rows if superpop.get(r["sample"], "unlisted") == g]) for g in groups},
            "inconsistent_pairs": [{"whole_genome_lineage": a, "panel_call": b, "founders": n} for (a, b), n in pairs.most_common()],
            "wrong_clade_pairs": [{"whole_genome_lineage": a, "panel_call": b, "founders": n} for (a, b), n in wrong.most_common()],
            "not_comparable_pairs": [{"whole_genome_lineage": a, "panel_call": b, "founders": n} for (a, b), n in unmatched.most_common(12)],
            "lineage_by_panel_call": {k: dict(v) for k, v in sorted(confusion.items())},
            "panel_confidence": dict(Counter(str(r["panel_confidence"]) for r in rows))}


def node_marker_support(bases: dict[str, dict[int, str]], hg: dict[str, tuple[str, float | None]], superpop: dict[str, str]) -> dict:
    """For each node the engine gives a REQUIRED marker (`ancestry.mt_haplogroup.NODE_REQUIRES`): how many founders of that node's clade carry each of the
    node's markers in its derived state, and how many founders outside the clade do. A required marker is justified when the clade carries it and nobody
    outside does, and a companion marker is not enough alone when people outside the clade carry it."""
    from ancestry import mt_haplogroup as M
    out: dict[str, dict] = {}
    nodes = {n["haplogroup"]: n for n in M._tree_nodes(M.MT_TREE)}
    for name, required in getattr(M, "NODE_REQUIRES", {}).items():
        clade = CLADE.get(name, frozenset())
        inside = [s for s in bases if s in superpop and s in hg and top_level(hg[s][0]) in clade]
        outside = [s for s in bases if s in superpop and s in hg and top_level(hg[s][0]) not in clade]
        markers = {}
        for marker, _rsids, pos, derived, _anc in nodes[name]["markers"]:
            markers[marker] = {"position": pos, "derived_base": derived, "required": marker in required,
                               "clade_carrying_it": sum(1 for s in inside if bases[s].get(pos) == derived),
                               "outside_carrying_it": sum(1 for s in outside if bases[s].get(pos) == derived)}
        out[name] = {"clade_founders": len(inside), "founders_outside": len(outside), "markers": markers}
    return out


def read_scans(path: Path) -> list[dict]:
    """The rows of a JSON-lines file of read-scan results, one object per sample: sample, status, haplogroup, mean_depth (the shape
    `tools/benchmark/validate_read_scans.py mito` writes)."""
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            row = json.loads(line)
            if isinstance(row, dict) and "sample" in row:
                rows.append(row)
    return rows


def compare_reads(scans: list[dict], hg: dict[str, tuple[str, float | None]]) -> dict:
    """The haplogroup the read scan (mutserve then HaploGrep 3, from alignment reads) named for each sample, against HaploGrep 3 on the same person's
    consensus-sequence calls. The two share the classifier and the tree, so they differ only in the sequence they read: reads at thousands of times
    depth against a consensus. Samples the read scan did not call, and samples the consensus file does not hold, are counted, never dropped silently."""
    called = [r for r in scans if r.get("status") == "called" and r.get("haplogroup")]
    both = [r for r in called if r["sample"] in hg]
    differing = [{"sample": r["sample"], "from_reads": r["haplogroup"], "from_consensus": hg[r["sample"]][0],
                  "consensus_quality": hg[r["sample"]][1], "mean_depth": r.get("mean_depth")}
                 for r in both if r["haplogroup"] != hg[r["sample"]][0]]
    depths = [float(r["mean_depth"]) for r in both if r.get("mean_depth") is not None]
    return {"scan_rows": len(scans), "called_by_the_read_scan": len(called),
            "not_assessed_by_the_read_scan": sum(1 for r in scans if r.get("status") != "called"),
            "called_and_in_the_consensus_file": len(both), "called_but_not_in_the_consensus_file": len(called) - len(both),
            "identical_haplogroup": _share(len(both) - len(differing), len(both)),
            "same_top_level_lineage": _share(sum(1 for r in both if top_level(r["haplogroup"]) == top_level(hg[r["sample"]][0])), len(both)),
            "differing": differing, "mean_depth_range": [round(min(depths), 1), round(max(depths), 1)] if depths else None}


def exclusion_support(bases: dict[str, dict[int, str]], hg: dict[str, tuple[str, float | None]], superpop: dict[str, str]) -> dict:
    """For each node the engine EXCLUDES on a marker (`ancestry.mt_haplogroup.NODE_EXCLUDED_BY`): how many founders of the node's clade carry the
    excluding marker (it should be none), how many outside the clade do, and how many African (L) founders do, since the rule exists to keep
    the L trunk out of the node."""
    from ancestry import mt_haplogroup as M
    flat = {m["name"]: m for m in M.MTDNA_MARKERS}
    out: dict[str, dict] = {}
    everyone = [s for s in bases if s in superpop and s in hg]
    for name, excluded_by in getattr(M, "NODE_EXCLUDED_BY", {}).items():
        clade = CLADE.get(name, frozenset())
        inside = [s for s in everyone if top_level(hg[s][0]) in clade]
        outside = [s for s in everyone if top_level(hg[s][0]) not in clade]
        african = [s for s in everyone if top_level(hg[s][0]) == "L"]
        markers = {}
        for marker in excluded_by:
            pos, derived = flat[marker]["pos"], flat[marker]["derived"]
            markers[marker] = {"position": pos, "derived_base": derived,
                               "clade_carrying_it": sum(1 for s in inside if bases[s].get(pos) == derived),
                               "outside_carrying_it": sum(1 for s in outside if bases[s].get(pos) == derived),
                               "african_carrying_it": sum(1 for s in african if bases[s].get(pos) == derived)}
        out[name] = {"clade_founders": len(inside), "founders_outside": len(outside), "african_founders": len(african), "markers": markers}
    return out


def build_report(vcf: Path, superpop: dict[str, str], hg: dict[str, tuple[str, float | None]], *, sources: list[str],
                 scans: list[dict] | None = None) -> dict:
    positions = panel_positions()
    samples, bases, check = read_panel_bases(vcf, positions, rcrs_bases())
    rows = []
    for s in samples:
        if s not in superpop or s not in hg or len(bases[s]) != len(positions):
            continue
        rows.append({"sample": s, **compare_one(panel_table(bases[s]), hg[s])})
    return {"what": "the mitochondrial panel's call against the whole-genome haplogroup, on public 1000 Genomes founders; consistency with a classifier, "
                    "not a measure of the panel's accuracy",
            "sources": sources, "samples_in_file": len(samples), "founders_compared": len(rows),
            "founders_not_compared": len([s for s in samples if s in superpop]) - len(rows),
            "panel_positions": len(positions), "file_check": check, "haplogrep_tree": "phylotree-rcrs@17.3",
            "confident_quality": CONFIDENT, "result": summarize(rows, superpop),
            "required_markers": node_marker_support(bases, hg, superpop),
            "exclusion_markers": exclusion_support(bases, hg, superpop),
            **({"from_reads": compare_reads(scans, hg)} if scans is not None else {})}


def _pct(r: dict) -> str:
    return "n/a" if not r["n"] else f"{r['k']} of {r['n']} ({100 * r['rate']:.1f}%; {100 * r['low']:.1f}% to {100 * r['high']:.1f}%)"


def render_markdown(report: dict) -> str:
    res = report["result"]
    lines = ["# Mitochondrial panel against the whole-genome haplogroup, on public founders", "", f"{report['what'].capitalize()}.", "",
             f"Sources: {'; '.join(report['sources'])}. {report['founders_compared']} founders compared "
             f"({report['founders_not_compared']} left out for a missing call, pedigree or HaploGrep row). Panel positions: {report['panel_positions']}. "
             f"HaploGrep 3 with {report['haplogrep_tree']}; a whole-genome call is called confident at quality {report['confident_quality']:.2f} or more.", ""]
    dis = report["file_check"]["reference_base_disagreements"]
    fc = report["file_check"]
    lines += [f"File check: {fc['positions_with_a_covering_record']} of {fc['positions']} panel positions are covered by a record in the file "
              f"({fc['positions_with_a_multi_base_record']} by a multi-base record, read position by position); the file's reference base differs from the "
              f"engine's rCRS table at {len(dis)}; samples left out for two different bases at one position: {sum(fc['samples_with_two_different_bases_at_a_position'].values())}.", ""]
    lines += ["## Is the whole-genome haplogroup inside the clade the panel named (an independent test)", "",
              "| Group | Founders | Panel made no call | Named a clade holding the haplogroup | Named a clade that does not | Wrong, of those it called |", "|---|---|---|---|---|---|"]
    rows0 = [("all", res["all"]), (f"quality >= {report['confident_quality']:.2f}", res["confident_whole_genome_call"]),
             *((g, b) for g, b in res["by_superpopulation"].items())]
    for name, b in rows0:
        lines.append(f"| {name} | {b['founders']} | {_pct(b['clade_no_call'])} | {_pct(b['clade_consistent'])} | {_pct(b['clade_wrong'])} | "
                     f"{_pct(b['clade_wrong_of_the_called'])} |")
    lines += ["", "Where the clade named does not hold the haplogroup (top-level lineage of the whole-genome call, then the panel's call):", ""]
    if res["wrong_clade_pairs"]:
        lines += ["| Whole-genome lineage | Panel call | Founders |", "|---|---|---|"]
        lines += [f"| {p['whole_genome_lineage']} | {p['panel_call']} | {p['founders']} |" for p in res["wrong_clade_pairs"][:20]]
    else:
        lines.append("None.")
    lines += ["", "## The engine's own comparison (`within_call`)", "",
              "| Group | Founders | Consistent | Inconsistent | Not comparable | Panel made no call | Consistent, of the comparable |", "|---|---|---|---|---|---|---|"]
    rows = [("all", res["all"]), (f"quality >= {report['confident_quality']:.2f}", res["confident_whole_genome_call"]),
            *((g, b) for g, b in res["by_superpopulation"].items())]
    for name, b in rows:
        lines.append(f"| {name} | {b['founders']} | {_pct(b['within_true'])} | {_pct(b['within_false'])} | {_pct(b['not_comparable'])} | "
                     f"{_pct(b['panel_made_no_call'])} | {_pct(b['of_the_comparable_consistent'])} |")
    lines += ["", "## Where the engine's own comparison finds a disagreement", ""]
    if res["inconsistent_pairs"]:
        lines += ["| Whole-genome lineage | Panel call | Founders |", "|---|---|---|"]
        lines += [f"| {p['whole_genome_lineage']} | {p['panel_call']} | {p['founders']} |" for p in res["inconsistent_pairs"][:20]]
    else:
        lines.append("None.")
    lines += ["", "## Not comparable at the panel's depth (the most common)", "", "| Whole-genome lineage | Panel call | Founders |", "|---|---|---|"]
    lines += [f"| {p['whole_genome_lineage']} | {p['panel_call']} | {p['founders']} |" for p in res["not_comparable_pairs"]]
    fr = report.get("from_reads")
    if fr:
        lines += ["", "## The read scan against the consensus sequence", "",
                  f"The read scan (mutserve, then HaploGrep 3, from alignment reads of public genomes at {fr['mean_depth_range'][0]:,.0f} to "
                  f"{fr['mean_depth_range'][1]:,.0f} times depth) called {fr['called_by_the_read_scan']} of {fr['scan_rows']} samples; "
                  f"{fr['called_and_in_the_consensus_file']} of those are in the consensus file ({fr['called_but_not_in_the_consensus_file']} are not, "
                  f"and {fr['not_assessed_by_the_read_scan']} were not assessed). Against HaploGrep 3 on the same people's consensus sequences:", "",
                  f"- identical haplogroup: {_pct(fr['identical_haplogroup'])}", f"- same top-level lineage: {_pct(fr['same_top_level_lineage'])}"]
        if fr["differing"]:
            lines += ["", "| Sample | From reads | From the consensus | Consensus quality | Depth |", "|---|---|---|---|---|"]
            lines += [f"| {d['sample']} | {d['from_reads']} | {d['from_consensus']} | {d['consensus_quality']} | {d['mean_depth']} |" for d in fr["differing"]]
    if report.get("required_markers"):
        lines += ["", "## Markers the engine requires of a node, and who carries them", "",
                  "| Node | Marker | Required | Founders in the clade carrying it | Founders outside it carrying it |", "|---|---|---|---|---|"]
        for node, d in report["required_markers"].items():
            for marker, m in d["markers"].items():
                lines.append(f"| {node} ({d['clade_founders']} in the clade, {d['founders_outside']} outside) | {marker} | {'yes' if m['required'] else 'no'} | "
                             f"{m['clade_carrying_it']} | {m['outside_carrying_it']} |")
    if report.get("exclusion_markers"):
        lines += ["", "## Markers the engine excludes a node on, and who carries them", "",
                  "| Node | Excluding marker | Founders in the clade carrying it | Founders outside it carrying it | African (L) founders carrying it |", "|---|---|---|---|---|"]
        for node, d in report["exclusion_markers"].items():
            for marker, m in d["markers"].items():
                lines.append(f"| {node} ({d['clade_founders']} in the clade, {d['founders_outside']} outside, {d['african_founders']} African) | {marker} | "
                             f"{m['clade_carrying_it']} | {m['outside_carrying_it']} | {m['african_carrying_it']} |")
    lines += ["", "## How to read this", "",
              "- The first table uses a clade table written in this tool (the standard PhyloTree backbone), not the engine's own map, so it can say \"wrong\" where the engine's "
              "comparison says \"not comparable\". A clade named is a coarse claim: R is consistent with every R lineage, and H with every H subclade.",
              "- In the engine's own comparison, consistent means its test found the whole-genome haplogroup inside the panel's call.",
              "- Not comparable is a limit of the comparison (the engine's comparison tree does not hold the lineage, or the panel made no call), not a failure of the panel.",
              "- HaploGrep 3 is the reference only because the program already trusts it. The file's calls were made from consensus sequences, so their errors are in both.",
              "- Founders only, so a mother and her children are not counted as separate lineages.", ""]
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--vcf", type=Path, required=True)
    ap.add_argument("--pedigree", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--haplogrep-table", type=Path, help="a HaploGrep 3 table already made, instead of running the pinned tool")
    ap.add_argument("--scans", type=Path, help="a JSON-lines file of read-scan results (sample, status, haplogroup, mean_depth) to compare with the consensus calls")
    args = ap.parse_args(argv)
    table = args.haplogrep_table or run_haplogrep(args.vcf, args.out / "haplogrep-work")
    report = build_report(args.vcf, founders(args.pedigree), read_haplogrep(table),
                          sources=[f"public 1000 Genomes phase 3 mitochondrial calls ({args.vcf.name})",
                                   "HaploGrep 3 (the program's pinned tool)" if not args.haplogrep_table else f"a HaploGrep 3 table ({table.name})",
                                   *([f"read-scan results ({args.scans.name})"] if args.scans else [])],
                          scans=read_scans(args.scans) if args.scans else None)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / OUTPUT_NAMES[0]).write_text(json.dumps(report, indent=1) + "\n")
    (args.out / OUTPUT_NAMES[1]).write_text(render_markdown(report))
    print(f"{report['founders_compared']} founders compared; wrote {', '.join(OUTPUT_NAMES)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


from core import release_notice as _rn  # noqa: E402  (public release: every Markdown page carries the notice)
_render_markdown_body = render_markdown


def render_markdown(*args, **kwargs) -> str:  # noqa: F811
    return _rn.apply("docs/evidence/page.md", _render_markdown_body(*args, **kwargs))
