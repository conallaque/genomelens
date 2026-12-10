# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Y caller against the published Y haplogroups of the 1000 Genomes males (D27, 2026-11-26), and the page `docs/evidence/Y-VS-PUBLISHED.md` rendered from `Y-VS-PUBLISHED.json`.

Layer: outside the product (benchmark tooling). It reads public files only: the 1000 Genomes phase 3 chrY call set (GRCh37, one multi-sample haploid VCF, 1,233 men) and the haplogroup the 1000 Genomes Y chromosome group published for each male
(`1000Y.sample_level_haplogroup_calls.ver5.txt`: for each man the most derived known SNP they observed, a high-level group and a granular name in the 2014 ISOGG nomenclature).

THE QUESTION is whether the Y calls are right, not only whether they agree with each other (D8d) or contradict themselves (E-258). Each man's call is made by the engine's own reader and Y caller (`tools.benchmark.validate_y_grch37.call`, on a file built from the call set).

HOW A CALL IS COMPARED. By the published man's most derived SNP, not by the clade names: SNP names are stable across nomenclature versions and clade names are not (ISOGG renamed O3 to O2 in 2016, for one). The published SNP is looked up in the engine's tree, and each man is one of
  `reached_or_deeper`   the SNP's clade is on the man's called path: the call reaches the published level or goes below it
  `shallower`           the SNP's clade lies below the called terminal clade: the call is right as far as it goes and stops above the published SNP
  `disagrees_same_lineage`   the SNP's clade is neither on the path nor below it, but the call and the SNP are in the same major lineage (the same first letter): sibling branches somewhere below it
  `disagrees_other_lineage`  the same, in different major lineages: a wrong call at the level of the major lineage, or a marker the tree files under another clade
  `snp_name_conflict`        the tree files the published SNP's name under a lineage other than the one the published table gives it (the name is used for two different SNPs): nothing can be said
  `snp_not_in_tree`     the published SNP is not a marker of the engine's tree or table, so nothing can be said (a name the tree does not carry)
  `no_call`             the caller made no call (a status other than resolved or under_resolved)

    python -m tools.benchmark.y_vs_published --run --phase3 PHASE3.vcf.gz --out MEN.jsonl [--tmp DIR] [--batch 40] [--variant with_ref|alt_only]      the calls (about 1 s a man)
    python -m tools.benchmark.y_vs_published --published FILE --phase3 PHASE3.vcf.gz --hg19 chrY.fa.gz --men LABEL=MEN.jsonl [--write]               the comparison and the backbone scan: print, or write the JSON and the page
    python -m tools.benchmark.y_vs_published --check                                                                                                  the page against the committed JSON
"""
from __future__ import annotations

import argparse
import collections
import contextlib
import gzip
import hashlib
import json
import sys
from collections.abc import Iterable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
JSON_PATH = ROOT / "docs" / "evidence" / "Y-VS-PUBLISHED.json"
MD_PATH = ROOT / "docs" / "evidence" / "Y-VS-PUBLISHED.md"
RELATIONS = ("reached_or_deeper", "shallower", "disagrees_same_lineage", "disagrees_other_lineage", "snp_name_conflict", "snp_not_in_tree", "no_call")
CALLED = ("resolved", "under_resolved")


def parse_published(path: Path) -> dict[str, dict]:
    """{sample: {pop, snp, snp_clade_name, high, granular}} from the published table. Its columns: sample, population, `<haplogroup>-<SNP>` (the most derived known SNP observed), the high-level group, `|`, the granular name."""
    out: dict[str, dict] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        t = line.split()
        if len(t) < 6 or t[4] != "|":
            continue
        hg, _, snp = t[2].partition("-")
        out[t[0]] = {"pop": t[1], "snp": snp, "snp_clade_name": hg, "high": t[3], "granular": t[5]}
    return out


class TreeIndex:
    """The engine's tree as two maps: each clade's children, and each marker name's clades. `table_markers` are the published table's own (clade, marker) rows:
    the tree grafts the table's descendants under its hand-written backbone, so a marker of a backbone-level clade (M96 at E, M215 at E1b) is in the table and
    not on a node of the tree, and the clade it names is a node of the tree all the same."""

    def __init__(self, tree: dict, table_markers: Iterable[tuple[str, str]] = ()):
        self.children: dict[str, list[str]] = collections.defaultdict(list)
        self.marker_clades: dict[str, set[str]] = collections.defaultdict(set)
        nodes: set[str] = set()
        stack = [(tree, None)]
        while stack:
            node, parent = stack.pop()
            name = node["haplogroup"]
            nodes.add(name)
            if parent:
                self.children[parent].append(name)
            for m in node.get("markers", []):
                self.marker_clades[m[0]].add(name)
            for m in node.get("withheld_markers", []):
                self.marker_clades[m].add(name)
            stack.extend((c, name) for c in node.get("children") or [])
        for clade, marker in table_markers:
            if clade in nodes:
                self.marker_clades[marker].add(clade)
        self._below: dict[str, frozenset[str]] = {}

    def below(self, name: str) -> frozenset[str]:
        """Every clade under `name`."""
        if name not in self._below:
            seen: set[str] = set()
            stack = list(self.children.get(name, ()))
            while stack:
                n = stack.pop()
                if n not in seen:
                    seen.add(n)
                    stack.extend(self.children.get(n, ()))
            self._below[name] = frozenset(seen)
        return self._below[name]


def _letter(name: str) -> str:
    return next((ch for ch in str(name) if ch.isalpha()), "").upper()


def relate(index: TreeIndex, call: dict, snp: str, published_clade: str = "") -> str:
    """How one man's call stands to his published most derived SNP: one of RELATIONS. `published_clade` is the haplogroup the published table gives the SNP (`R1b` for `R1b-M269`); when the tree files the SNP's name under
    other lineages only, the name is used for two different SNPs and nothing is said."""
    path = [x.strip() for x in str(call.get("path") or "").split(">")] if call.get("path") else []
    if not path or call.get("status") not in CALLED:
        return "no_call"
    clades = set(index.marker_clades.get(snp, ()))
    if not clades:
        return "snp_not_in_tree"
    if published_clade:
        same = {c for c in clades if _letter(c) == _letter(published_clade)}
        if not same:
            return "snp_name_conflict"
        clades = same
    if clades & set(path):
        return "reached_or_deeper"
    if clades & index.below(path[-1]):
        return "shallower"
    return "disagrees_same_lineage" if any(_letter(c) == _letter(call.get("terminal") or path[-1]) for c in clades) else "disagrees_other_lineage"


def classify(calls: list[dict], published: dict[str, dict], index: TreeIndex) -> list[dict]:
    rows = []
    for c in calls:
        p = published.get(c["sample"])
        if p is not None and "error" not in c:
            rows.append({**c, **p, "relation": relate(index, c, p["snp"], p["snp_clade_name"])})
    return rows


def summarize(rows: list[dict]) -> dict:
    by_group: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    for r in rows:
        by_group[r["high"]][r["relation"]] += 1
    overall = collections.Counter(r["relation"] for r in rows)
    return {"men": len(rows), "relations": {k: overall.get(k, 0) for k in RELATIONS},
            "by_group": {g: {"men": sum(c.values()), **{k: c.get(k, 0) for k in RELATIONS}} for g, c in sorted(by_group.items(), key=lambda kv: (-sum(kv[1].values()), kv[0]))}}


def parents(tree: dict) -> dict[str, str]:
    """child clade -> parent clade, from the engine's tree."""
    out: dict[str, str] = {}
    stack = [tree]
    while stack:
        n = stack.pop()
        for c in n.get("children") or []:
            out[c["haplogroup"]] = n["haplogroup"]
            stack.append(c)
    return out


def members(published: dict[str, dict], men: set[str], index: TreeIndex, parent: dict[str, str]) -> dict[str, set[str]]:
    """node -> the men the published table puts under it: those whose published SNP is a marker of the node or of a clade below it (a name the tree files only under another lineage than the table gives it is not used).
    It depends on the published table and the tree and on no call of the caller."""
    out: dict[str, set[str]] = collections.defaultdict(set)
    for man, p in published.items():
        if man not in men:
            continue
        for c in (c for c in index.marker_clades.get(p["snp"], ()) if _letter(c) == _letter(p["snp_clade_name"])):
            node = c
            out[node].add(man)
            while node in parent:
                node = parent[node]
                out[node].add(man)
    return out


def scan_backbone(under: dict[str, set[str]], backbone: list[dict], phase3: Path, hg19_base) -> list[dict]:
    """Every marker of every hand-written backbone node, read in the men published under that node. `backbone` is a list of {node, marker, pos, ancestral_allele, derived_allele}; `hg19_base(pos)` the reference base.
    A site with no record in the call set is one where every man reads the reference. A marker that defines a node is derived in every man under it, so a marker that is not is a vote the node cannot use."""
    want: dict[int, list[dict]] = collections.defaultdict(list)
    for b in backbone:
        want[b["pos"]].append(b)
    seen: dict[tuple[str, str], collections.Counter] = {}
    with gzip.open(phase3, "rt", encoding="ascii") as fh:
        col: dict[str, int] = {}
        for line in fh:
            if line.startswith("#CHROM"):
                col = {n: i for i, n in enumerate(line.rstrip("\n").split("\t")[9:])}
                continue
            if line[0] == "#":
                continue
            f9 = line.split("\t", 9)
            pos = int(f9[1])
            if pos not in want:
                continue
            gts = f9[9].rstrip("\n").split("\t")
            ref, alts = f9[3], f9[4].split(",")
            for b in want[pos]:
                c: collections.Counter = collections.Counter()
                for man in under.get(b["node"], ()):
                    gt = gts[col[man]].split(":")[0]
                    if gt == ".":
                        c["missing"] += 1
                        continue
                    base = ref if gt == "0" else alts[int(gt) - 1]
                    c["derived" if base == b["derived_allele"] else "ancestral" if base == b["ancestral_allele"] else "other"] += 1
                seen[(b["node"], b["marker"])] = c
    out = []
    for b in backbone:
        n = len(under.get(b["node"], ()))
        c = seen.get((b["node"], b["marker"]))
        base = hg19_base(b["pos"])
        no_record = c is None
        if c is None:
            c = collections.Counter({"derived" if base == b["derived_allele"] else "ancestral" if base == b["ancestral_allele"] else "other": n})
        out.append({**b, "men": n, "derived": c["derived"], "ancestral": c["ancestral"], "other": c["other"], "missing": c["missing"], "no_record": no_record, "hg19_base": base})
    return sorted(out, key=lambda x: (x["node"], x["pos"]))


def flagged(scan: list[dict], minimum_men: int = 4) -> list[dict]:
    """The markers derived in under half of the men of their node, for a node of at least `minimum_men` men."""
    return [s for s in scan if s["men"] >= minimum_men and s["derived"] < 0.5 * s["men"]]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def run_men(phase3: Path, out: Path, tmp: Path, variant: str = "with_ref", batch: int = 40, limit: int | None = None) -> int:
    """Call every man of the call set through the engine's own reader and Y caller; one JSON line per man appended to `out` (a man already there is skipped). Public data only.
    Each batch of men is written as small VCFs (single-base SNVs: the alt calls, and with `with_ref` the reference calls too), called, and deleted."""
    from tools.benchmark import validate_y_grch37 as V
    tmp.mkdir(parents=True, exist_ok=True)
    done = {json.loads(line)["sample"] for line in out.read_text(encoding="utf-8").splitlines() if line.strip()} if out.exists() else set()
    with gzip.open(phase3, "rt", encoding="ascii") as fh:
        names = next(line.rstrip("\n").split("\t")[9:] for line in fh if line.startswith("#CHROM"))
    todo = [n for n in names if n not in done][:limit]
    for b in range(0, len(todo), batch):
        chunk = todo[b:b + batch]
        idx = {names.index(n): n for n in chunk}
        with contextlib.ExitStack() as stack:
            files = {n: stack.enter_context(open(tmp / f"{n}.vcf", "w", encoding="ascii")) for n in chunk}
            for f in files.values():
                f.write("\n".join(V.HEADER) + "\n")
            with gzip.open(phase3, "rt", encoding="ascii") as fh:
                for line in fh:
                    if line[0] == "#":
                        continue
                    f9 = line.split("\t", 9)
                    ref, alt = f9[3], f9[4]
                    if len(ref) != 1 or len(alt) != 1:
                        continue
                    gts = f9[9].rstrip("\n").split("\t")
                    for i, n in idx.items():
                        gt = gts[i].split(":")[0]
                        if gt == "1" or (gt == "0" and variant == "with_ref"):
                            files[n].write(f"Y\t{f9[1]}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:DP\t{gt}:30\n")
        with open(out, "a", encoding="utf-8") as o:
            for n in chunk:
                p = tmp / f"{n}.vcf"
                try:
                    r = V.call(p, "grch37")
                except Exception as e:  # one man's failure must not stop the others; it is recorded
                    r = {"error": f"{type(e).__name__}: {e}"[:200]}
                o.write(json.dumps({"sample": n, **r}) + "\n")
                p.unlink()
    return len(todo)


def engine_index() -> TreeIndex:
    """The engine's tree with the published table's own rows (the tree grafts the table's descendants under the hand-written backbone, so a backbone-level marker such as M96 is a table row and not a node's marker)."""
    from ancestry import y_haplogroup as Y
    from core import y_phylogeny
    return TreeIndex(Y.HAPLOGROUP_TREE, ((hg, m) for hg, m, _pos, _a, _d in y_phylogeny.position_rows()))


def _read_calls(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def _read_fasta(path: Path) -> str:
    with gzip.open(path, "rt", encoding="ascii") as fh:
        fh.readline()
        return "".join(line.strip() for line in fh).upper()


LISTED = ("disagrees_other_lineage", "disagrees_same_lineage", "no_call", "shallower")
JUDGED = ("reached_or_deeper", "shallower", "disagrees_same_lineage", "disagrees_other_lineage")


def run_facts(label: str, rows: list[dict]) -> dict:
    summary = summarize(rows)
    return {"tree": label, "summary": summary, "judged": sum(summary["relations"][k] for k in JUDGED),
            "listed": {rel: [{"sample": r["sample"], "pop": r["pop"], "published_snp": r["snp"], "published_group": r["high"], "published_granular": r["granular"], "terminal": r.get("terminal"),
                              "status": r.get("status"), "confidence": r.get("confidence"), "confirmed": r.get("confirmed")} for r in rows if r["relation"] == rel] for rel in LISTED}}


def facts(published: Path, runs: list[tuple[str, Path]], phase3: Path, hg19: Path, variant: str = "with_ref") -> dict:
    """The comparison of each run (a label for the code that made the calls, and the file of calls) with the published table, and the backbone scan, which depends on no run."""
    from ancestry import y_haplogroup as Y
    index, pub = engine_index(), parse_published(published)
    results = [run_facts(label, classify(_read_calls(men), pub, index)) for label, men in runs]
    called = {c["sample"] for c in _read_calls(runs[-1][1])}
    under = members(pub, called, index, parents(Y.HAPLOGROUP_TREE))
    backbone = [{"node": n["haplogroup"], "marker": m[0], "pos": int(m[2]), "ancestral_allele": m[3].upper(), "derived_allele": m[4].upper()} for n in Y._iter_nodes(Y._BACKBONE) for m in n["markers"]]
    seq = _read_fasta(hg19)
    scan = scan_backbone(under, backbone, phase3, lambda pos: seq[pos - 1])
    for s in scan:
        s["withheld_in_tree"] = (s["node"], s["marker"]) in Y._BACKBONE_EXCLUDED
    return {"lane": "Lane D", "date": "2026-11-26", "milestone": "D27", "variant": variant,
            "sources": {k: {"file": f.name, "bytes": f.stat().st_size, "sha256": sha256(f)} for k, f in (("published", published), ("phase3", phase3), ("hg19", hg19))},
            "runs": results, "backbone_scan": {"markers": len(scan), "flagged": [s for s in flagged(scan)], "all": scan}}


def _pct(n: int, d: int) -> str:
    return f"{100 * n / d:.1f}%" if d else "-"


def render_markdown(e: dict) -> str:
    last, src = e["runs"][-1], e["sources"]
    s, rel, judged = last["summary"], last["summary"]["relations"], last["judged"]
    major = rel["disagrees_other_lineage"]
    out = [f"# The Y caller against the published Y haplogroups of {s['men']:,} 1000 Genomes men ({e['milestone']}, {e['lane']}, {e['date']})", "",
           f"**Of the {judged:,} men whose published most derived SNP the engine's tree can place, the call reaches that SNP's clade or goes deeper for {rel['reached_or_deeper']:,} ({_pct(rel['reached_or_deeper'], judged)}), stops above it for {rel['shallower']:,} ({_pct(rel['shallower'], judged)}), "
           f"and names a different branch of the same major lineage for {rel['disagrees_same_lineage']:,} ({_pct(rel['disagrees_same_lineage'], judged)}). It names a different major lineage for {major:,} ({_pct(major, judged)}).** "
           f"The other {s['men'] - judged:,} cannot be judged: {rel['snp_not_in_tree']:,} published SNPs are in neither the tree nor the table, {rel['snp_name_conflict']:,} have a name the tree files under another lineage, {rel['no_call']:,} got no call "
           f"(the caller's tree starts at CT, so the African A and B lineages get `pre_ct`). Tree and table of this result: {last['tree']}.", ""]
    nobody = [g for g, c in s["by_group"].items() if c["reached_or_deeper"] == 0 and c["shallower"] + c["disagrees_same_lineage"] + c["disagrees_other_lineage"] >= 5]
    for g in nobody:
        c = s["by_group"][g]
        n = c["shallower"] + c["disagrees_same_lineage"] + c["disagrees_other_lineage"]
        stops = collections.Counter(m["terminal"] for m in last["listed"]["shallower"] + last["listed"]["disagrees_same_lineage"] + last["listed"]["disagrees_other_lineage"] if m["published_group"] == g)
        out += [f"**No judged man of {g} reaches the published SNP ({n} of {n}): the caller stops them at {', '.join(f'{k} ({v})' for k, v in stops.most_common(4))}.** The backbone scan below says why.", ""]
    if len(e["runs"]) > 1:
        out += ["## The same men, called by more than one version of the code", "", "| Relation | " + " | ".join(r["tree"] for r in e["runs"]) + " |", "|---|" + "---|" * len(e["runs"])]
        for k in RELATIONS:
            out.append(f"| {k} | " + " | ".join(f"{r['summary']['relations'][k]:,}" for r in e["runs"]) + " |")
        changed = [g for g in e["runs"][-1]["summary"]["by_group"] if any(r["summary"]["by_group"].get(g) != e["runs"][-1]["summary"]["by_group"][g] for r in e["runs"][:-1])]
        if changed:
            out += ["", "Groups whose counts differ between the versions (men reached or deeper / shallower, in each):", ""]
            out += [f"* **{g}**: " + "; ".join(f"{r['tree']}: {r['summary']['by_group'].get(g, {}).get('reached_or_deeper', 0)} / {r['summary']['by_group'].get(g, {}).get('shallower', 0)}" for r in e["runs"]) for g in changed]
        out.append("")
    out += ["## What was measured", "",
            f"Each of the {s['men']:,} males of the 1000 Genomes phase 3 chrY call set (`{src['phase3']['file']}`, SHA-256 `{src['phase3']['sha256']}`, GRCh37) was called by the engine's own reader and Y caller, on a file built from the call set "
            f"({'its alt calls and its reference calls' if e['variant'] == 'with_ref' else 'its alt calls only'}, single-base SNVs). The published haplogroup of each man is from the 1000 Genomes Y chromosome group's table "
            f"(`{src['published']['file']}`, {src['published']['bytes']:,} bytes, SHA-256 `{src['published']['sha256']}`): the most derived known SNP they observed, a high-level group and a granular name in the 2014 ISOGG nomenclature.", "",
            "The comparison is by that SNP, not by the clade names: SNP names are stable across nomenclature versions and clade names are not (O3 of 2014 is O2 now). The SNP is looked up in the engine's tree and table, and a man is `reached_or_deeper` when its clade is on his called path, "
            "`shallower` when it lies below his terminal clade, `disagrees_same_lineage` or `disagrees_other_lineage` when it is neither (the same first letter or not), and not judged when the SNP is not in the tree or table, when the tree files its name under another lineage than the published table does "
            "(a name used for two SNPs), or when the caller made no call.", "",
            "| Relation | Men | Share of the judged |", "|---|---|---|"]
    for k in ("reached_or_deeper", "shallower", "disagrees_same_lineage", "disagrees_other_lineage"):
        out.append(f"| {k} | {rel[k]:,} | {_pct(rel[k], judged)} |")
    for k in ("snp_not_in_tree", "snp_name_conflict", "no_call"):
        out.append(f"| {k} (not judged) | {rel[k]:,} | |")
    out += ["", "## By the published high-level group", "", "| Group | Men | reached or deeper | shallower | same lineage, other branch | other lineage | not judged |", "|---|---|---|---|---|---|---|"]
    for g, c in s["by_group"].items():
        out.append(f"| {g} | {c['men']} | {c['reached_or_deeper']} | {c['shallower']} | {c['disagrees_same_lineage']} | {c['disagrees_other_lineage']} | {c['snp_not_in_tree'] + c['snp_name_conflict'] + c['no_call']} |")
    for rel_name, title in (("disagrees_other_lineage", "The men called in another major lineage"), ("disagrees_same_lineage", "The men called on another branch of the same major lineage"), ("no_call", "The men with no call")):
        men = last["listed"][rel_name]
        out += ["", f"## {title} ({len(men)})", ""]
        if men:
            out += ["| Man | Population | Published SNP | Published group | Published name | Our terminal | Status | Confidence |", "|---|---|---|---|---|---|---|---|"]
            out += [f"| {m['sample']} | {m['pop']} | {m['published_snp']} | {m['published_group']} | {m['published_granular']} | {m['terminal']} | {m['status']} | {m['confidence']} |" for m in men]
        else:
            out.append("None.")
    bs = e["backbone_scan"]
    out += ["", "## The hand-written backbone, read in the men published under each node", "",
            f"A marker that defines a node is derived in every man under it. Each of the backbone's {bs['markers']} markers was read in the men the published table puts under its node (those whose published SNP is a marker of the node or of a clade below it), on the same call set. "
            "A site with no record is one where every man reads the reference (the hg19 base says whether that is the marker's ancestral allele). "
            f"**{len(bs['flagged'])} markers are derived in under half of the men of their node** (nodes of at least 4 men):", "",
            "| Node | Marker | Men under the node | Derived | Ancestral | No record | hg19 base | Withheld in the tree of this result |", "|---|---|---|---|---|---|---|---|"]
    out += [f"| {x['node']} | {x['marker']} | {x['men']} | {x['derived']} | {x['ancestral']} | {'yes' if x['no_record'] else ''} | {x['hg19_base']} ({'ancestral' if x['hg19_base'] == x['ancestral_allele'] else 'derived' if x['hg19_base'] == x['derived_allele'] else 'neither'}) | {'yes' if x['withheld_in_tree'] else 'no'} |" for x in bs["flagged"]]
    out += ["", "## What it does not say", "",
            "* It does not say the call is right where the published SNP is not in the tree or the table, or deeper than the published SNP: the published SNPs are from 2014, and a man's call can be deeper and right.",
            "* The published haplogroups are themselves calls from the same low-coverage data (with phylogenetic imputation for part of them), not a truth from sequencing each man deeply; a disagreement can be the published call's.",
            "* It measures GRCh37 variant-only call sets built from one public panel. Chip data, GRCh38 data and whole-genome files with their own noise are not covered (D8d's evidence page has the 18 men on both builds).",
            "* The per-man calls are a recorded run result; this repository cannot re-run them without the public files. The tool re-derives the table and the backbone scan from the calls and the public files.", "",
            "## Reproduce", "",
            "`python -m tools.benchmark.y_vs_published --run --phase3 PHASE3.vcf.gz --out MEN.jsonl` (about a second a man), then `python -m tools.benchmark.y_vs_published --published FILE --phase3 PHASE3.vcf.gz --hg19 chrY.fa.gz --men LABEL=MEN.jsonl [--men LABEL=MEN2.jsonl] --write`.", ""]
    return "\n".join(out) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--run", action="store_true", help="call every man of --phase3 and append the calls to --out")
    ap.add_argument("--phase3", type=Path)
    ap.add_argument("--hg19", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--tmp", type=Path, default=Path("/tmp/y_vs_published"))
    ap.add_argument("--batch", type=int, default=40)
    ap.add_argument("--variant", choices=("with_ref", "alt_only"), default="with_ref")
    ap.add_argument("--published", type=Path)
    ap.add_argument("--men", action="append", default=[], metavar="LABEL=FILE", help="a file of calls and the label of the code that made them; repeat for more than one version")
    ap.add_argument("--check", action="store_true", help="exit 1 if the page is not the rendering of the committed JSON")
    ap.add_argument("--write", action="store_true", help="with --published, --men, --phase3 and --hg19: write the JSON and the page; alone: write the page from the committed JSON")
    args = ap.parse_args(argv)
    if args.run:
        if not (args.phase3 and args.out):
            ap.error("--run needs --phase3 and --out")
        print(f"{run_men(args.phase3, args.out, args.tmp, args.variant, args.batch)} men called")
        return 0
    if args.published:
        if not (args.men and args.phase3 and args.hg19):
            ap.error("--published needs --men, --phase3 and --hg19")
        e = facts(args.published, [(m.partition("=")[0], Path(m.partition("=")[2])) for m in args.men], args.phase3, args.hg19, args.variant)
        if args.write:
            JSON_PATH.write_text(json.dumps(e, indent=1) + "\n", encoding="utf-8")
            MD_PATH.write_text(render_markdown(e), encoding="utf-8")
            print("wrote", JSON_PATH, MD_PATH)
        else:
            print(json.dumps([r["summary"]["relations"] for r in e["runs"]], indent=1))
        return 0
    if not (args.check or args.write):
        ap.error("give --run, --published, --check or --write")
    e = json.loads(JSON_PATH.read_text(encoding="utf-8"))
    if args.write:
        MD_PATH.write_text(render_markdown(e), encoding="utf-8")
        print("wrote", MD_PATH)
        return 0
    same = MD_PATH.exists() and MD_PATH.read_text(encoding="utf-8") == render_markdown(e)
    print("up to date" if same else "the page is not the rendering of the JSON")
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())


from core import release_notice as _rn  # noqa: E402  (public release: every Markdown page carries the notice)
_render_markdown_body = render_markdown


def render_markdown(*args, **kwargs) -> str:  # noqa: F811
    return _rn.apply("docs/evidence/page.md", _render_markdown_body(*args, **kwargs))
