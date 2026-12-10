# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Ancient-DNA comparison: a genome's Y-DNA and mtDNA lineages and a gene-level marker panel beside Viking-age
Scandinavians and Iron Age people from places linked to Celtic speech.

Layer: L1 analysis. Runs in production (pipeline stage 27, `pipeline/stages/ancient_dna.py`) as a novelty page for
fun and education. It is not a health finding: nothing here is priced, scored or passed to the economics engine.

Inputs: the Y-DNA and mtDNA results the tier-1 stage computed (`ancestry.y_haplogroup`, `ancestry.mt_haplogroup`),
the genome table, and the alignment when `--bam` was given (`ancestry/ancient_dna_reads.py` reads it). Reference data
(`ancestry/ancient_dna_data.py`, AADR v66.p1, CC0): 259 Viking-age people from Denmark, Norway and Sweden; 508 Iron
Age people from Britain, Gaul, Celtiberia and the Hallstatt and La Tene cultures, plus two Picts; a 14-marker panel
with allele trajectories in Scandinavia and in Britain and Ireland. Sources and licenses: `data/ancient_dna/README.md`,
`docs/research/ancient_dna/README.md`.

What it does not do: place anyone in an ancestry stream, estimate "Viking" or "Celtic" ancestry, or combine anything
into a score. Every lineage and allele here is common European variation, so sharing one with ancient people says
nothing about descent from them. Only "trait" markers are read from the reader's genome; "medical" markers (MC1R
red-hair alleles, HFE C282Y) and "history" markers are shown as population history only, never as a genotype.
"""
from __future__ import annotations

import functools
import re
from collections import Counter
from collections.abc import Mapping
from typing import Any

from ancestry import ancient_dna_data as vd
from ancestry import ancient_dna_reads as vr

DISCLAIMER = ("For fun and education only. This page is not medical advice, not a health finding and not proof of "
              "ancestry or genealogy. \"Viking\" was something people did and a culture they shared, and \"Celtic\" "
              "names a family of languages and the cultures linked to them: neither is a genetic population, and no "
              "lineage or marker shows that anyone descends from Vikings or Celts.")

# Major Y lineages, matched on the clade name. The engine's Y tree and the AADR calls both use ISOGG notation, and
# every pattern stops at a digit or the end so that backbone nodes such as NO, LT, CT and IJ never match N, L, C or I.
# The engine's backbone names M269 `R1b1a1b`, as the published tree does; every R1b name starts with R1b.
Y_LINEAGES: tuple[tuple[str, str, str], ...] = (
    # lineage, name pattern, defining marker
    ("I1", r"^I1(?![0-9])", "M253"),
    ("R1b", r"^R1b", "M343"),
    ("R1a", r"^R1a", "M420"),
    ("N", r"^N(?:[0-9]|$)", "M231"),
    ("I2", r"^I2(?![0-9])", "M438"),
    ("G", r"^G(?:[0-9]|$)", "M201"),
    ("J", r"^J(?:[0-9]|$)", "M304"),
    ("E", r"^E(?:[0-9]|$)", "M96"),
    ("T", r"^T(?:[0-9]|$)", "M184"),
    ("Q", r"^Q(?:[0-9]|$)", "M242"),
    ("L", r"^L(?:[0-9]|$)", "M20"),
    ("O", r"^O(?:[0-9]|$)", "M175"),
    ("C", r"^C(?:[0-9]|$)", "M130"),
)

# The mtDNA tree at the depth `ancestry.mt_haplogroup` resolves (its MT_TREE): each lineage and its parent.
MT_PARENT: dict[str, str | None] = {
    "M": None, "N": None, "I": "N", "W": "N", "X": "N", "R": "N", "HV": "R", "H": "HV", "V": "HV",
    "JT": "R", "J": "JT", "T": "JT", "U": "R", "K": "U",
}


def y_lineage(call: str | None) -> str | None:
    """The major Y lineage of a clade name (engine or AADR), or None when the name stops above that level."""
    name = (call or "").strip().rstrip("~")
    for lineage, pattern, _snp in Y_LINEAGES:
        if re.match(pattern, name):
            return lineage
    return None


def mt_lineage(call: str | None) -> str | None:
    """Roll a mtDNA haplogroup name up to the engine's resolution (H1a -> H, HV0a -> HV, K1 -> K, A12a -> other).

    K is kept apart from U and V apart from HV, as the engine reports them. None for no call.
    """
    name = (call or "").strip()
    if not name or name in ("..", "Unknown", "mt-MRCA") or name.lower().startswith("n/a"):
        return None
    for prefix, lineage in (("HV", "HV"), ("V", "V"), ("H", "H"), ("R0", "R"), ("JT", "JT"), ("J", "J"),
                            ("T", "T"), ("K", "K"), ("U", "U"), ("I", "I"), ("W", "W"), ("X", "X"), ("N", "N"),
                            ("R", "R"), ("M", "M")):
        if name.startswith(prefix):
            return lineage
    return "other"


def mt_within(lineage: str | None, clade: str) -> bool:
    """Whether `lineage` is `clade` or descends from it in the engine's mtDNA tree."""
    while lineage:
        if lineage == clade:
            return True
        lineage = MT_PARENT.get(lineage)
    return False


def _y_chain(clade: str) -> list[str]:
    """The clade's ancestors and itself, root first, from ISOGG nomenclature (`core.y_phylogeny.parent_of`)."""
    from core.y_phylogeny import parent_of

    chain, c = [], clade
    while c:
        chain.append(c)
        c = parent_of(c)
    return chain[::-1]


def _descends(call: str, clade: str) -> bool:
    return clade in _y_chain(call.rstrip("~")) if call else False


# Marker-name series in the order a clade is usually named by (M269, P312, L21, U106, Z284, DF13, S21, ...).
_MARKER_SERIES = ("M", "P", "L", "U", "Z", "DF", "S", "CTS", "FGC", "Y", "BY")


def _display_marker(names) -> str:
    """The marker a reader is most likely to know a clade by: the first series in `_MARKER_SERIES`, lowest number."""
    best = None
    for name in names:
        m = re.fullmatch(r"([A-Z]+)(\d+)", name)
        if not m or m.group(1) not in _MARKER_SERIES:
            continue
        key = (_MARKER_SERIES.index(m.group(1)), int(m.group(2)))
        if best is None or key < best[0]:
            best = (key, name)
    return best[1] if best else ""


@functools.lru_cache(maxsize=1)
def _familiar() -> dict[str, str]:
    return {clade: name for name, clade in vd.y_names().items()}


def display_name(clade: str) -> str:
    """The marker a reader is most likely to know `clade` by: a curated familiar name (`y_names.tsv`, such as L21 for
    the branch the tree lists as M529), else the tree's own markers by `_display_marker`."""
    from core.y_phylogeny import markers_by_clade

    return _familiar().get(clade) or _display_marker(m[0] for m in markers_by_clade().get(clade, ()))


def reference_summary(panel: str) -> dict:
    """Counts in one comparison set, overall and by group (country or Celtic-speaking group)."""
    spec = vd.PANELS[panel]
    field, regions = spec["group_field"], ("all", *spec["groups"])
    y = {r: Counter() for r in regions}
    mt = {r: Counter() for r in regions}
    males, people = Counter(), Counter()
    for row in vd.people(panel):
        for region in ("all", row[field]):
            people[region] += 1
            lin = mt_lineage(row["mt_call"])
            if lin:
                mt[region][lin] += 1
            if row["molecular_sex"] == "M":
                males[region] += 1
                ylin = y_lineage(row["y_call"])
                if ylin:
                    y[region][ylin] += 1
    dates = [1950 - float(row["date_mean_bp"]) for row in vd.people(panel)]
    return {
        "title": spec["title"], "group_field": field, "groups": list(spec["groups"]),
        "labels": {g: vd.group_label(g) for g in spec["groups"]},
        "n_individuals": people["all"], "n_males": males["all"], "people": dict(people), "males": dict(males),
        "y": {r: dict(y[r]) for r in regions}, "y_classified": {r: sum(y[r].values()) for r in regions},
        "mt": {r: dict(mt[r]) for r in regions}, "mt_classified": {r: sum(mt[r].values()) for r in regions},
        "dates_ce": (round(min(dates)), round(max(dates))),
        "publications": dict(Counter(row["publication"] for row in vd.people(panel)).most_common()),
        "periods": vd.period_sizes(panel), "region": spec["region"],
    }


def _distribution(counts: dict, total: int) -> list[dict]:
    return [{"lineage": k, "n": v, "share": v / total if total else 0.0}
            for k, v in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))]


def branch_ladder(panel: str, clade: str, lineage: str) -> list[dict]:
    """Each branch from the major lineage down to `clade`: how many men in the set carried it.

    `n` counts the men whose call is at or below the branch. The denominator is the men resolved past the branch's
    parent (so it is known which side of that split they fall on); at the lineage itself it is every classified man.
    """
    chain = _y_chain(clade)
    chain = chain[chain.index(lineage):] if lineage in chain else [clade]
    calls = [r["y_call"].rstrip("~") for r in vd.people(panel)
             if r["molecular_sex"] == "M" and y_lineage(r["y_call"])]
    rows = []
    for i, c in enumerate(chain):
        n = sum(1 for call in calls if _descends(call, c))
        if i == 0:
            total = len(calls)
        else:
            parent = chain[i - 1]
            total = sum(1 for call in calls if _descends(call, parent) and call != parent)
        rows.append({"clade": c, "marker": display_name(c), "n": n, "of": total})
    return rows


def shared_branch_men(panel: str, clade: str, limit: int = 8) -> list[dict]:
    """The men in the set whose Y line shares the deepest branch with `clade`, with where and when they lived."""
    field = vd.PANELS[panel]["group_field"]
    chain = _y_chain(clade)
    on_chain = set(chain)
    out = []
    for r in vd.people(panel):
        call = r["y_call"].rstrip("~")
        if not call or r["molecular_sex"] != "M":
            continue
        shared = next((c for c in reversed(_y_chain(call)) if c in on_chain), None)
        if shared and len(shared) > 1:
            out.append({"genetic_id": r["genetic_id"], "call": call, "shared": shared, "depth": chain.index(shared),
                        "shared_name": display_name(shared), "group": vd.group_label(r[field]),
                        "country": r["country"], "locality": r["locality"], "date": r["date"]})
    out.sort(key=lambda m: (-m["depth"], m["genetic_id"]))
    return out[:limit]


def _y_personal(y_result: Mapping[str, Any] | None, deep: dict | None) -> dict:
    """The reader's Y call, computed once for both comparisons."""
    y = y_result or {}
    status = y.get("status", "no_y_data")
    if status in ("no_y_data", "insufficient_y_data"):
        reason = ("This file has no Y-chromosome data. Y-DNA passes from father to son, so a female genome has none; "
                  "some files also leave the Y chromosome out." if status == "no_y_data" else
                  "This file has too few Y-chromosome markers for a Y-DNA call.")
        return {"status": "not_available", "call": None, "lineage": None, "note": reason, "deep": deep}
    call = y.get("terminal_haplogroup") or ""
    if call in ("", "Unknown"):
        return {"status": "not_available", "call": None, "lineage": None, "deep": deep,
                "note": "No Y-DNA lineage could be confirmed from the markers in this file."}
    lineage = y_lineage(call) or (call if status == "pre_ct" else None)
    if lineage is None:
        return {"status": "too_shallow", "call": call, "lineage": None, "confidence": y.get("confidence"),
                "deep": deep, "note": (f"The Y-DNA call stops at {call}, above the lineage level this comparison "
                                       f"uses (I1, R1b, R1a, N, ...), so it is not compared.")}
    clade = (deep or {}).get("terminal") or vr.table_clade(y)
    if clade and y_lineage(clade) != lineage:
        clade = None
    path = []
    if deep:
        for step in deep.get("path", []):
            path.append({**step, "name": display_name(step["clade"])})
    folklore = [name for name, c in (("M222", vd.y_names().get("M222")),) if c and clade and _descends(clade, c)]
    return {"status": "compared", "call": call, "lineage": lineage, "confidence": y.get("confidence"),
            "defining_marker": next((s for name, _p, s in Y_LINEAGES if name == lineage), ""),
            "clade": clade, "clade_name": display_name(clade) if clade else "", "deep": deep, "path": path,
            "start_name": display_name(deep["start"]) if deep else "", "folklore": folklore}


def _paternal(panel: str, you: dict, summary: dict) -> dict:
    groups = summary["groups"]
    base = {"distribution": _distribution(summary["y"]["all"], summary["y_classified"]["all"]),
            "n_classified": summary["y_classified"]["all"], "n_males": summary["n_males"]}
    if you["status"] != "compared":
        return {**base, "status": you["status"]}
    lineage, clade = you["lineage"], you["clade"]
    n = summary["y"]["all"].get(lineage, 0)
    ladder = branch_ladder(panel, clade, lineage) if clade else []
    return {**base, "status": "compared", "lineage": lineage, "n": n,
            "share": n / base["n_classified"] if base["n_classified"] else 0.0,
            "by_group": {g: (summary["y"][g].get(lineage, 0), summary["y_classified"][g]) for g in groups},
            "ladder": ladder, "shared_men": shared_branch_men(panel, clade) if ladder else []}


def _subclades(panel: str, clade: str) -> list[dict]:
    """The AADR mtDNA subclade labels (first level, such as H1, U5, K1) inside `clade` in the set."""
    labels = Counter()
    for r in vd.people(panel):
        lin = mt_lineage(r["mt_call"])
        if lin and mt_within(lin, clade):
            m = re.match(r"^[A-Z]+\d*", r["mt_call"])
            labels[m.group(0) if m else r["mt_call"]] += 1
    return [{"label": k, "n": v} for k, v in labels.most_common()]


def _mt_personal(mt_result: Mapping[str, Any] | None, mt_reads: Mapping[str, Any] | None) -> dict:
    """The reader's mtDNA call, from the reads when they gave one, computed once for both comparisons."""
    file_call = (mt_result or {}).get("haplogroup") or "Unknown"
    if (mt_result or {}).get("status", "no_data") == "no_data" or (mt_result or {}).get("source") == "reads":
        file_call = "Unknown"          # stage 6 called it from the reads (decision D-040): it is not the file's call
    read_call = (mt_reads or {}).get("haplogroup") or "Unknown"
    use_reads = read_call != "Unknown"
    call = read_call if use_reads else file_call
    if call == "Unknown":
        return {"status": "not_available", "call": None, "lineage": None, "file_call": None,
                "note": "This file has no usable mitochondrial data, so the maternal line is not compared."}
    clade = mt_lineage(call)
    if clade not in MT_PARENT:
        return {"status": "too_shallow", "call": call, "lineage": None,
                "note": f"The mtDNA call {call} is not on the tree this comparison uses."}
    chosen = mt_reads if use_reads else mt_result
    out = {"status": "compared", "call": call, "lineage": clade, "source": vr.READS if use_reads else "file",
           "file_call": None if file_call == "Unknown" else file_call,
           "reads_positions": (mt_reads or {}).get("positions_read"),
           "confidence": chosen.get("confidence"), "under_resolved": bool(chosen.get("under_resolved"))}
    if (mt_result or {}).get("full_haplogroup"):
        out["full_call"] = mt_result["full_haplogroup"]          # the read scan's whole-genome haplogroup (decision D-040)
    rep = (mt_result or {}).get("reported_haplogroup")
    if (mt_result or {}).get("reported_from") == "whole_genome" and rep and mt_lineage(rep) == clade:
        out["reported"] = rep          # shown as the call; the comparison stays at `lineage` (2026-11-12)
    return out


def _maternal(panel: str, you: dict, summary: dict) -> dict:
    groups = summary["groups"]
    base = {"distribution": _distribution(summary["mt"]["all"], summary["mt_classified"]["all"]),
            "n_classified": summary["mt_classified"]["all"], "n_individuals": summary["n_individuals"]}
    if you["status"] != "compared":
        return {**base, "status": you["status"]}
    clade = you["lineage"]
    members = sorted(k for k in summary["mt"]["all"] if mt_within(k, clade))
    n = sum(summary["mt"]["all"][k] for k in members)
    return {**base, "status": "compared", "lineage": clade, "members": members, "n": n,
            "share": n / base["n_classified"] if base["n_classified"] else 0.0,
            "by_group": {g: (sum(summary["mt"][g].get(k, 0) for k in members), summary["mt_classified"][g])
                         for g in groups},
            "subclades": _subclades(panel, clade)}


def _markers(snps_df, read_source) -> list[dict]:
    from core import assay

    assay_kind = assay.assay_of(snps_df) if snps_df is not None else assay.UNKNOWN
    refused = {p.split(":")[0] for p in vd.validate_markers()}
    trajectories = vd.timeline()
    out = []
    for m in vd.PANEL_MARKERS:
        rsid, effect = m["rsid"], m["effect_allele"]
        if m["category"] == "medical":
            call = {"copies": None, "source": vr.NOT_READ,
                    "why": "a medical marker, shown as population history only; never read from genomes here"}
        elif m["category"] != "trait":
            call = {"copies": None, "source": vr.NOT_READ, "why": "population history only; not read from genomes"}
        elif rsid in refused:
            call = {"copies": None, "source": vr.NOT_READ,
                    "why": "the panel's allele definition does not match its allele records"}
        else:
            call = vr.call_marker(m, snps_df, read_source, assay_kind)
        on_panel = m["on_1240k"] == "yes"
        ancient = {}
        if on_panel:
            ancient = {"viking": vd.marker_frequency("viking", rsid, effect),
                       "britain_ia": vd.marker_frequency("celtic", rsid, effect, ("Iron Age Britain",)),
                       "continent_ia": vd.marker_frequency("celtic", rsid, effect, vd.CONTINENT)}
        out.append({"rsid": rsid, "gene": m["gene"], "trait": m["trait"], "category": m["category"],
                    "effect_allele": effect, "other_allele": m["other_allele"], "on_1240k": on_panel,
                    "evidence": m["evidence"], "sources": m["sources"], "call": call, "ancient": ancient,
                    "timeline": {region: rows.get(rsid, []) for region, rows in trajectories.items()},
                    "present_day": {k: float(m[k]) for k in vd.PRESENT_DAY_KEYS},
                    "present_day_source": m["present_day_source"]})
    return out


def analyze_ancient_dna(snps_df, y_result: Mapping[str, Any] | None = None, mt_result: Mapping[str, Any] | None = None,
                        read_source=None, read_identity: str | None = None) -> dict:
    """Compare a genome with the Viking-age and Celtic-speaking Iron Age sets. No score, no price, no health claim."""
    if not vd.available():
        return {"available": False, "reason": f"reference data missing from {vd.DATA_DIR}"}
    deep = vr.deep_y_walk(y_result, snps_df, read_source) if (y_result or {}).get("path") else None
    you_y = _y_personal(y_result, deep)
    you_mt = _mt_personal(mt_result, vr.mt_from_reads(read_source))
    panels = {}
    for panel in vd.PANELS:
        summary = reference_summary(panel)
        panels[panel] = {"reference": {k: v for k, v in summary.items() if k not in ("y", "mt")},
                         "paternal": _paternal(panel, you_y, summary),
                         "maternal": _maternal(panel, you_mt, summary)}
    return {"available": True, "kind": "novelty", "disclaimer": DISCLAIMER,
            "reads": {"attached": read_source is not None, "identity": read_identity},
            "you": {"y": you_y, "mt": you_mt}, "panels": panels, "markers": _markers(snps_df, read_source)}
