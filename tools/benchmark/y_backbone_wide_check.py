# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Do the six backbone markers E-258 withholds vary in the men of their own clade? The wider check (E-258, 2026-11-26), and the page `docs/evidence/Y-BACKBONE-WIDE-CHECK.md` rendered from its JSON.

Layer: outside the product (benchmark tooling). It reads public files only: the 1000 Genomes phase 3 chrY call set (GRCh37, one multi-sample haploid VCF), its strict accessible mask, the hg19 chrY, and the chrY lines
of single-sample whole-genome VCFs of public genomes (the PGP genomes of the cohort runs).

THE QUESTION. A marker that defines a clade is derived in every man of it. E-258 found six hand-written backbone markers (E: M66, M155, M156; J: M280, M289; O: M297) that read ancestral in the 18 public men whose
lineage lies under their node, and withheld their votes. Eighteen men is thin, so this asks it of every public man the project can read: place each man in E, J or O by how many of the published table's markers of that
clade he carries (the table lifted to GRCh37; strand-unambiguous SNVs only; never by the markers under test), then read the six positions, and the node's other markers as controls (J: M304, O: M1530).

WHAT "NO RECORD" MEANS. A call set lists the sites where some man differs from the reference. A position with no record in a multi-sample call set is one where every man reads the reference; the strict mask says whether
the position is one where the call set could see a difference, and the hg19 base says whether the reference there is the marker's ancestral allele. A variant-only single-sample VCF reads the reference where it has no record.

    python -m tools.benchmark.y_backbone_wide_check --phase3 P.vcf.gz --mask M.fasta.gz --hg19 chrY.fa.gz --genomes RESULTS.jsonl [--write]    the run: print the JSON, or write it and the page
    gzip -dc G.vcf.gz | awk -F'\\t' '$1=="Y"||$1=="chrY"' | python -m tools.benchmark.y_backbone_wide_check --genome NAME             one genome's record (a line of RESULTS.jsonl)
    python -m tools.benchmark.y_backbone_wide_check --check | --write                                                                        the page against the committed JSON
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
JSON_PATH = ROOT / "docs" / "evidence" / "Y-BACKBONE-WIDE-CHECK.json"
MD_PATH = ROOT / "docs" / "evidence" / "Y-BACKBONE-WIDE-CHECK.md"
GROUPS = ("E", "J", "O")
MINIMUM_HITS = 10             # a man is placed in a clade only if he carries at least this many of its table markers,
RATIO = 5                     # and the next clade's count is at most a fifth of that
WINDOW = 50                   # bases either side of a marker that the strict mask must pass
NEAR = 1000                   # bases either side of a marker in which the call set's own sites are counted
_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
STATES = ("derived", "ancestral", "other", "no record")


def sites() -> list[dict]:
    """The markers the check reads, recomputed from the caller: the votes E-258 withholds (role `withheld`) and the other markers of the same three nodes (role `control`), with the backbone's own GRCh37 coordinate and, where the marker
    has an rsID the registry knows, the GRCh37 position dbSNP gave that rsID (an independent placement of the same marker)."""
    from ancestry import y_haplogroup as Y
    from core import rsid_coordinates
    out = []
    for node in Y._iter_nodes(Y._BACKBONE):
        if node["haplogroup"] not in GROUPS:
            continue
        for name, rsid, pos, anc, der in node["markers"]:
            role = "withheld" if (node["haplogroup"], name) in Y._BACKBONE_EXCLUDED else "control"
            c = rsid_coordinates.lookup(rsid) if rsid else None
            dbsnp = int(c.original_pos) if c and c.original_build == "GRCh37" and c.original_chrom.upper() in ("Y", "CHRY") and str(c.original_pos).isdigit() else None
            out.append({"marker": name, "node": node["haplogroup"], "role": role, "grch37": int(pos), "ancestral": anc.upper(), "derived": der.upper(), "rsid": rsid or None, "dbsnp_grch37": dbsnp})
    return sorted(out, key=lambda s: (GROUPS.index(s["node"]), s["role"] != "withheld", s["grch37"]))


def table_groups() -> dict[str, dict[int, frozenset]]:
    """{E, J, O: {GRCh37 position: the derived alleles of the table's markers there}}: every table clade that starts with the letter, strand-unambiguous SNVs that lifted."""
    from core import y_phylogeny
    out: dict[str, dict[int, set]] = {g: {} for g in GROUPS}
    for clade, markers in y_phylogeny.markers_by_clade().items():
        if clade[:1] in out:
            for _name, _rsid, pos37, anc, der in markers:
                if pos37 and anc in _COMP and der in _COMP and _COMP[anc] != der:
                    out[clade[:1]].setdefault(int(pos37), set()).add(der)
    return {g: {p: frozenset(d) for p, d in by_pos.items()} for g, by_pos in out.items()}


def place(hits: dict[str, int]) -> str:
    """The clade a man's table markers put him in: the one with the most, if that is at least MINIMUM_HITS and the next clade has at most a fifth as many; `other` below the minimum, `mixed` otherwise."""
    ranked = sorted(hits.values(), reverse=True)
    if ranked[0] < MINIMUM_HITS:
        return "other"
    return max(hits, key=hits.get) if ranked[1] * RATIO <= ranked[0] else "mixed"


def _carried(ref: str, alts: list[str], genotype: list[str]) -> set[str] | None:
    try:
        return {ref if g == "0" else alts[int(g) - 1] for g in genotype}
    except (ValueError, IndexError):
        return None


def scan_genome(lines, groups: dict, watched: list[dict]) -> dict:
    """One single-sample VCF's chrY lines: {y_records, hits: {E, J, O}, reads: {marker: state}}. A table marker is carried when the man is homozygous (or haploid) for its derived allele; a read is `derived`, `ancestral`,
    `other` (an allele that is neither) or `no record`, with ` (het)` after it for a heterozygous call."""
    by_pos = {s["grch37"]: s for s in watched}
    hits = dict.fromkeys(GROUPS, 0)
    reads = {s["marker"]: "no record" for s in watched}
    records = 0
    for line in lines:
        f = line.rstrip("\n").split("\t", 10)
        if len(f) < 10:
            continue
        records += 1
        pos = int(f[1])
        gt = f[9].split(":")[0].replace("|", "/").split("/")
        if any(g in (".", "") for g in gt):
            continue
        carried = _carried(f[3], f[4].split(","), gt)
        if carried is None:
            continue
        het = len(set(gt)) > 1
        if not het:
            for g in GROUPS:
                want = groups[g].get(pos)
                if want and carried & want:
                    hits[g] += 1
        s = by_pos.get(pos)
        if s:
            reads[s["marker"]] = ("derived" if s["derived"] in carried else "ancestral" if s["ancestral"] in carried else "other") + (" (het)" if het else "")
    return {"y_records": records, "hits": hits, "reads": reads}


def scan_phase3(path: Path, groups: dict, watched: list[dict]) -> dict:
    """One pass over a multi-sample haploid chrY VCF: per man his table hits and his read at each watched marker (`no record` where the call set has no record with the marker's alleles), and the call set's site positions."""
    by_pos = {s["grch37"]: s for s in watched}
    wanted = set(by_pos) | {p for g in GROUPS for p in groups[g]}
    names: list[str] = []
    hits: dict[str, list[int]] = {}
    reads: dict[str, list[str]] = {}
    records: dict[str, list[list[str]]] = {s["marker"]: [] for s in watched}
    positions: list[int] = []
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                names = line.rstrip("\n").split("\t")[9:]
                hits = {g: [0] * len(names) for g in GROUPS}
                reads = {s["marker"]: ["no record"] * len(names) for s in watched}
                continue
            f = line.split("\t", 9)
            pos = int(f[1])
            positions.append(pos)
            if pos not in wanted:
                continue
            ref, alts = f[3], f[4].split(",")
            gts = [c.split(":", 1)[0] for c in f[9].rstrip("\n").split("\t")]
            for g in GROUPS:
                want = groups[g].get(pos)
                if want:
                    idx = {str(i + 1) for i, a in enumerate(alts) if a in want} | ({"0"} if ref in want else set())
                    for k, gt in enumerate(gts):
                        if gt in idx:
                            hits[g][k] += 1
            s = by_pos.get(pos)
            if s:
                records[s["marker"]].append([ref, ",".join(alts)])
                if ref == s["ancestral"] and s["derived"] in alts:
                    di = str(alts.index(s["derived"]) + 1)
                    reads[s["marker"]] = ["derived" if gt == di else "ancestral" if gt == "0" else "no record" for gt in gts]
    return {"names": names, "hits": hits, "reads": reads, "records": records, "positions": positions}


def read_fasta(path: Path) -> str:
    """The sequence of a one-record FASTA (gzip), upper case."""
    with gzip.open(path, "rt", encoding="ascii") as fh:
        fh.readline()
        return "".join(line.strip() for line in fh).upper()


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _group_counts(placed: list[str], states: list[str]) -> dict[str, dict[str, int]]:
    """{group: {state: men}} for the men placed in E, J or O and the rest (`other`); a man placed `mixed` is left out."""
    out = {g: dict.fromkeys(STATES, 0) for g in (*GROUPS, "other")}
    for p, st in zip(placed, states, strict=True):
        if p != "mixed":
            base = st.split(" (")[0]
            out[p if p in GROUPS else "other"][base if base in STATES else "other"] += 1
    return out


def _men_summary(placed: list[str], hits: list[dict[str, int]]) -> dict:
    top = [max(h.values()) for h in hits]
    summary: dict = {"men": len(placed), "mixed": placed.count("mixed")}
    for g in (*GROUPS, "other"):
        idx = [i for i, p in enumerate(placed) if p == g]
        summary[g] = {"men": len(idx)}
        if g in GROUPS and idx:
            summary[g].update({"hits_min": min(hits[i][g] for i in idx), "hits_max": max(hits[i][g] for i in idx)})
    summary["other_most_hits"] = max((top[i] for i, p in enumerate(placed) if p == "other"), default=0)
    summary["placed_largest_second"] = max((sorted(hits[i].values())[1] for i, p in enumerate(placed) if p in GROUPS), default=0)
    return summary


def phase3_facts(path: Path, mask: Path, hg19: Path, groups: dict | None = None, watched: list[dict] | None = None) -> dict:
    watched = sites() if watched is None else watched
    groups = table_groups() if groups is None else groups
    scan = scan_phase3(path, groups, watched)
    hit_rows = [{g: scan["hits"][g][k] for g in GROUPS} for k in range(len(scan["names"]))]
    placed = [place(h) for h in hit_rows]
    mask_seq, ref_seq = read_fasta(mask), read_fasta(hg19)
    near = sorted(scan["positions"])
    positions = {}
    for s in watched:
        p = s["grch37"]
        around = mask_seq[max(0, p - 1 - WINDOW): p + WINDOW]
        positions[s["marker"]] = {
            "records": len(scan["records"][s["marker"]]), "mask": mask_seq[p - 1], "mask_window_all_pass": around == "P" * len(around),
            "call_set_sites_within_1kb": bisect.bisect_right(near, p + NEAR) - bisect.bisect_left(near, p - NEAR),
            "reference_base": ref_seq[p - 1], "table_position_of": [g for g in GROUPS if p in groups[g]], "men": _group_counts(placed, scan["reads"][s["marker"]]),
        }
    return {"call_set_sites": len(scan["positions"]), "summary": _men_summary(placed, hit_rows), "positions": positions}


def genomes_facts(records: list[dict], watched: list[dict] | None = None) -> dict:
    """The aggregate of single-genome records (the lines `--genome` prints)."""
    watched = sites() if watched is None else watched
    placed = [place(r["hits"]) for r in records]
    return {"summary": _men_summary(placed, [r["hits"] for r in records]), "genomes_with_y_records": sum(1 for r in records if r["y_records"]),
            "positions": {s["marker"]: {"men": _group_counts(placed, [r["reads"][s["marker"]] for r in records])} for s in watched}}


#: Recorded when the check was made (2026-11-26): the 50-genome cohort of the runner (`run_cohort.py --first 30 --parents --kg-parents`, its ids in the change audit's `ids.txt`), and `tabix -l` on each of its 20 other files.
COHORT = {"genomes": 50, "pgp_genomes": 30, "pgp_genomes_among_those_scanned": 30, "pgp_genomes_placed": {"E": 4, "J": 1, "O": 2},
          "other_genomes": 20, "other_genomes_with_a_y_contig": 0,
          "other_genomes_are": "the 14 parents' extracts from 1000 Genomes, the GIAB benchmark VCFs of HG003, HG004, HG006 and HG007, and the Platinum VCFs of NA12877 and NA12878"}


def run(phase3: Path, mask: Path, hg19: Path, genome_records: list[dict]) -> dict:
    watched = sites()
    return {
        "lane": "Lane D", "date": "2026-11-26", "ledger": "E-258", "sites": watched,
        "sources": {k: {"file": p.name, "bytes": p.stat().st_size, "sha256": sha256(p)} for k, p in (("phase3", phase3), ("mask", mask), ("hg19", hg19))},
        "phase3": phase3_facts(phase3, mask, hg19, watched=watched), "genomes": genomes_facts(genome_records, watched), "cohort": COHORT,
    }


def _derived_in(facts: dict, site: dict, group: str | None = None) -> tuple[int, int]:
    """(men of the site's node, or of `group`, who read the allele derived, men there are)."""
    c = facts["positions"][site["marker"]]["men"][group or site["node"]]
    return c["derived"], sum(c.values())


def _derived_elsewhere(facts: dict, site: dict) -> int:
    men = facts["positions"][site["marker"]]["men"]
    return sum(c["derived"] for g, c in men.items() if g != site["node"])


def _independent(s: dict, p3_site: dict) -> str:
    """Who else places the marker at its position: dbSNP through the rsID, the published table, or nobody."""
    parts = []
    if s["dbsnp_grch37"]:
        parts.append(f"dbSNP {s['rsid']}, " + ("same position" if s["dbsnp_grch37"] == s["grch37"] else f"at {s['dbsnp_grch37']:,}"))
    if p3_site["table_position_of"]:
        parts.append("the table")
    return "; ".join(parts) or "no"


def render_markdown(e: dict) -> str:
    p3, gn, src, co = e["phase3"], e["genomes"], e["sources"], e["cohort"]
    s3, sg = p3["summary"], gn["summary"]
    withheld = [s for s in e["sites"] if s["role"] == "withheld"]
    controls = [s for s in e["sites"] if s["role"] == "control"]
    ledger = e["ledger"]
    node_men = {g: s3[g]["men"] + sg[g]["men"] for g in GROUPS}
    derived_at_withheld = sum(c["derived"] for s in withheld for f in (p3, gn) for c in f["positions"][s["marker"]]["men"].values())
    controls_clean = all(_derived_in(f, s)[0] == _derived_in(f, s)[1] and _derived_elsewhere(f, s) == 0 for s in controls for f in (p3, gn))
    names = ", ".join(f"{s['marker']} ({s['node']})" for s in withheld)
    in_table = {s["marker"]: bool(p3["positions"][s["marker"]]["table_position_of"]) for s in e["sites"]}
    control_in = [s["marker"] for s in controls if in_table[s["marker"]]]
    placing_note = (("None of the six withheld markers is a position of the table, so none of them places a man"
                     if not any(in_table[s["marker"]] for s in withheld) else "Some of the withheld markers are positions of the table, so they help place a man")
                    + (f"; {' and '.join(control_in)} {'is' if len(control_in) == 1 else 'are'} (the table names a marker there), counted once among the dozens that place a man." if control_in else "."))
    out = [f"# Do the six withheld backbone votes ever read derived in the men of their clade? The wider check ({ledger}, {e['lane']}, {e['date']})", ""]
    if derived_at_withheld == 0:
        out += [f"**None of the {s3['men'] + sg['men']:,} genomes ({s3['men']:,} men of phase 3 and {sg['men']} PGP genomes) reads derived at the coordinate the caller uses for any of the six markers {ledger} withholds; among them are "
                f"{node_men['E']} E, {node_men['J']} J and {node_men['O']} O men.** The markers the nodes keep as controls {'separate their clades perfectly' if controls_clean else 'do not separate their clades perfectly'} in the same genomes. "
                "So withholding takes away no vote that ever read derived.", ""]
    else:
        out += [f"**{derived_at_withheld} reads at the withheld markers are derived** (the table below says in which men): the premise of {ledger} does not hold as written, and the withheld votes need another look.", ""]
    out += ["## The question", "",
            f"A marker that defines a clade is derived in every man of it. {ledger} found six hand-written backbone markers whose vote reads ancestral in the 18 public men whose lineage lies under their node, and withheld the votes (`_BACKBONE_EXCLUDED`). "
            "Eighteen men is thin, so this asks it of every public man the project can read. What is tested is the vote at the coordinate and alleles the caller reads: a vote that is ancestral in the men of its clade is wrong whether the marker "
            "does not define the clade or the coordinate is not the marker's.", "",
            "## The men", "",
            f"* **1000 Genomes phase 3 chrY call set** (`{src['phase3']['file']}`, {src['phase3']['bytes']:,} bytes, SHA-256 `{src['phase3']['sha256']}`): {s3['men']:,} men at {p3['call_set_sites']:,} sites, GRCh37, one haploid genotype each. "
            f"Its strict accessible mask is `{src['mask']['file']}` ({src['mask']['bytes']:,} bytes, SHA-256 `{src['mask']['sha256']}`); the reference is hg19 `{src['hg19']['file']}` ({src['hg19']['bytes']:,} bytes, SHA-256 `{src['hg19']['sha256']}`).",
            f"* **{sg['men']} public PGP whole-genome VCFs** on the run machine (GRCh37). The runner's cohort has {co['genomes']} genomes. "
            f"{'Its ' + str(co['pgp_genomes']) + ' PGP genomes are all among these' if co['pgp_genomes'] == co['pgp_genomes_among_those_scanned'] else str(co['pgp_genomes_among_those_scanned']) + ' of its ' + str(co['pgp_genomes']) + ' PGP genomes are among these'} "
            f"({', '.join(f'{n} {g}' for g, n in co['pgp_genomes_placed'].items())} men); its {co['other_genomes']} others ({co['other_genomes_are']}) "
            f"{'have no Y contig' if not co['other_genomes_with_a_y_contig'] else str(co['other_genomes_with_a_y_contig']) + ' of them have a Y contig'}. "
            f"{'All' if gn['genomes_with_y_records'] == sg['men'] else str(gn['genomes_with_y_records']) + ' of the'} {sg['men']} PGP genomes have Y records; a variant-only VCF has no record where a man reads the reference. Women are in this set and are placed in no clade.", "",
            "A man is placed in E, J or O by how many of the published table's markers of that clade he carries (lifted to GRCh37, strand-unambiguous SNVs, homozygous or haploid for the derived allele): "
            f"at least {MINIMUM_HITS} of one clade and at most a fifth as many of the next. {placing_note}", "",
            "| Set | Men | E | J | O | Others | Fewest markers of its clade a placed man carries (E / J / O) | Most E, J or O markers any other man carries | Largest second-highest count of a placed man |", "|---|---|---|---|---|---|---|---|---|"]
    for label, s in (("Phase 3", s3), ("PGP genomes", sg)):
        fewest = " / ".join(str(s[g].get("hits_min", "-")) for g in GROUPS)
        out.append(f"| {label} | {s['men']:,} | {s['E']['men']} | {s['J']['men']} | {s['O']['men']} | {s['other']['men']} | {fewest} | {s['other_most_hits']} | {s['placed_largest_second']} |")
    out += ["", "## The markers", "",
            "The last two columns give the men of the marker's own node who read the derived allele, of all men placed in it. A phase 3 position with no record is one where no man was called different from the reference; the mask column says whether the call set could have seen a difference there "
            f"(P passes the strict mask and the {2 * WINDOW + 1} bases around it must pass too; any other letter is a base the mask excludes, where a control may sit and the call set has a record all the same), the next column how many sites of the call set lie within {NEAR:,} bases either side, "
            "and the hg19 base whether that reference is the marker's ancestral allele. `Placed independently` names who else puts the marker at this position: dbSNP, through the marker's rsID, or the published table.", "",
            "| Marker | Node | Role | GRCh37 position | Ancestral to derived | Placed independently | hg19 base | Strict mask | Call-set sites within 1 kb | Phase 3 records | Phase 3: derived in its node | PGP: derived in its node |",
            "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for s in e["sites"]:
        f3 = p3["positions"][s["marker"]]
        d3, n3 = _derived_in(p3, s)
        dg, ng = _derived_in(gn, s)
        out.append(f"| {s['marker']} | {s['node']} | {s['role']} | {s['grch37']:,} | {s['ancestral']} to {s['derived']} | {_independent(s, f3)} | {f3['reference_base']} | {f3['mask']}{'' if f3['mask_window_all_pass'] else ' (not all around)'} | "
                   f"{f3['call_set_sites_within_1kb']} | {f3['records']} | {d3} of {n3} | {dg} of {ng} |")
    no_record = all(p3["positions"][s["marker"]]["records"] == 0 for s in withheld)
    accessible = all(p3["positions"][s["marker"]]["mask"] == "P" and p3["positions"][s["marker"]]["mask_window_all_pass"] for s in withheld)
    bad_ref = [s["marker"] for s in e["sites"] if p3["positions"][s["marker"]]["reference_base"] != s["ancestral"]]
    by_dbsnp = [s for s in withheld if s["dbsnp_grch37"] == s["grch37"]]
    off_dbsnp = [s for s in withheld if s["dbsnp_grch37"] and s["dbsnp_grch37"] != s["grch37"]]
    literal_only = [s for s in withheld if not s["dbsnp_grch37"] and not p3["positions"][s["marker"]]["table_position_of"]]
    control_text = "; ".join(
        f"{s['marker']} is derived in {_derived_in(p3, s)[0]} of {_derived_in(p3, s)[1]} {s['node']} men of phase 3 and {_derived_in(gn, s)[0]} of {_derived_in(gn, s)[1]} PGP {s['node']} men, and in "
        + (f"{_derived_elsewhere(p3, s) + _derived_elsewhere(gn, s)} other genomes" if _derived_elsewhere(p3, s) + _derived_elsewhere(gn, s) else "no other genome")
        for s in controls)
    out += ["", "## What it says", "",
            f"* The six withheld markers are {names}. "
            + (("The call set has no record at any of them" + (", although each lies in the accessible genome with other sites of the call set beside it" if accessible else "") + ", so no phase 3 man was called different from the reference there. ") if no_record else "")
            + ("The hg19 base is the marker's ancestral allele at every marker read, so that reference reading is the ancestral one." if not bad_ref else f"The hg19 base is not the marker's ancestral allele at {', '.join(bad_ref)}."),
            f"* The controls: {control_text}. The data can tell a marker that defines a node from a vote that does not.",
            f"* Where the coordinate comes from: {len(by_dbsnp)} of the {len(withheld)} withheld markers ({', '.join(s['marker'] for s in by_dbsnp)}) are also placed by dbSNP through their rsIDs at the backbone's own GRCh37 position, with the same alleles, "
            f"so for them the coordinate is not in doubt{' (' + ', '.join(s['marker'] for s in off_dbsnp) + ' differ from dbSNP)' if off_dbsnp else ''}. "
            + (f"{' and '.join(s['marker'] for s in literal_only)} {'has' if len(literal_only) == 1 else 'have'} no rsID and {'is' if len(literal_only) == 1 else 'are'} not in the table: only the hand-written coordinate places {'it' if len(literal_only) == 1 else 'them'}." if literal_only else ""), "",
            "## What it does not say", "",
            "* Which clade, if any, each of the six markers defines, or whether the backbone's coordinate is the marker's: none is re-assigned and no coordinate is corrected. "
            + (f"For {' and '.join(s['marker'] for s in literal_only)} a wrong coordinate is not excluded. " if literal_only else "") + "The remedy is the same either way: the vote the caller casts at that coordinate is withheld.",
            "* What a real chip does with them: no public chip with an E, J or O man was available.",
            "* Whether every PGP genome was called at the six positions: a genome with no record there may have no call. The phase 3 call set, whose mask passes at all six, is the stronger half of the evidence.",
            "* That no man anywhere is derived at them: a marker private to a lineage none of these men belong to would read ancestral in all of them.", "",
            "## Reproduce", "",
            "Fetch the three public files above, then `python -m tools.benchmark.y_backbone_wide_check --phase3 PHASE3.vcf.gz --mask MASK.fasta.gz --hg19 chrY.fa.gz --genomes RESULTS.jsonl --write`, where `RESULTS.jsonl` has one line per genome from "
            "`gzip -dc G.vcf.gz | awk -F'\\t' '$1==\"Y\"||$1==\"chrY\"' | python -m tools.benchmark.y_backbone_wide_check --genome NAME`. `tests/unit/test_y_backbone_wide_check.py` re-derives the phase 3 block when `GENOMELENS_PHASE3_CHRY`, "
            "`GENOMELENS_Y_STRICT_MASK` and `GENOMELENS_HG19_CHRY` name the three files; the PGP block and the cohort facts are recorded run results.", ""]
    return "\n".join(out) + "\n"


def _read_records(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--genome", metavar="NAME", help="read one genome's chrY lines from standard input and print its record")
    ap.add_argument("--phase3", type=Path)
    ap.add_argument("--mask", type=Path)
    ap.add_argument("--hg19", type=Path)
    ap.add_argument("--genomes", type=Path, help="a file of genome records, one JSON line each")
    ap.add_argument("--check", action="store_true", help="exit 1 if the page is not the rendering of the committed JSON or the JSON's sites differ from the caller's")
    ap.add_argument("--write", action="store_true", help="with the files above: write the JSON and the page; alone: write the page from the committed JSON")
    args = ap.parse_args(argv)
    if args.genome:
        print(json.dumps({"name": args.genome, **scan_genome(sys.stdin, table_groups(), sites())}))
        return 0
    if args.phase3:
        if not (args.mask and args.hg19 and args.genomes):
            ap.error("--phase3 needs --mask, --hg19 and --genomes")
        facts = run(args.phase3, args.mask, args.hg19, _read_records(args.genomes))
        if args.write:
            JSON_PATH.write_text(json.dumps(facts, indent=1) + "\n", encoding="utf-8")
            MD_PATH.write_text(render_markdown(facts), encoding="utf-8")
            print("wrote", JSON_PATH, MD_PATH)
        else:
            print(json.dumps(facts, indent=1))
        return 0
    if not (args.check or args.write):
        ap.error("give --genome, --phase3, --check or --write")
    facts = json.loads(JSON_PATH.read_text(encoding="utf-8"))
    if args.write:
        MD_PATH.write_text(render_markdown(facts), encoding="utf-8")
        print("wrote", MD_PATH)
        return 0
    bad = []
    if facts["sites"] != sites():
        bad.append("the JSON's sites differ from the caller's withheld votes and controls")
    if not MD_PATH.exists() or MD_PATH.read_text(encoding="utf-8") != render_markdown(facts):
        bad.append("the page is not the rendering of the JSON")
    for b in bad:
        print(b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())


from core import release_notice as _rn  # noqa: E402  (public release: every Markdown page carries the notice)
_render_markdown_body = render_markdown


def render_markdown(*args, **kwargs) -> str:  # noqa: F811
    return _rn.apply("docs/evidence/page.md", _render_markdown_body(*args, **kwargs))
