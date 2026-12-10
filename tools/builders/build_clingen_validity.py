# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ClinGen gene-disease validity for every gene the gene-detection registry prints: `data/clingen/gene_validity.json` (P1.5, 2026-12-01).

    python3 -m tools.builders.build_clingen_validity --fetch --mondo mondo.obo --hgnc hgnc_complete_set.txt     # download ClinGen's file, rebuild, report the changes
    python3 -m tools.builders.build_clingen_validity --csv FILE --mondo mondo.obo --hgnc hgnc_complete_set.txt  # the same from a file already downloaded
    python3 -m tools.builders.build_clingen_validity --check                                                    # offline: the committed matches follow from the committed rows

WHAT IT DOES. ClinGen's public download (https://search.clinicalgenome.org/kb/gene-validity/download, CC0 1.0, no account) lists every gene-disease validity curation. The builder keeps
the rows for the registry's genes and for the registry's diseases (so a new gene curated for a disease the registry reads shows up), and records the file's URL, size, SHA-256 and the date
ClinGen printed in it. Then it matches each (condition, gene) of `data/gene_detection/conditions.json` to ClinGen's rows for that gene, by HGNC ID, on the disease the condition means
(`data/clingen/condition_mondo.json` for the hand-kept conditions; the urologic records' own MONDO IDs for the urologic ones), in this order: the same MONDO ID; an ancestor or a descendant of
it in MONDO; an obsolete ClinGen ID that MONDO replaces with it; an ID the condition lists under also_accept with its reason. A sibling disease is never a match. Where ClinGen curated the gene
for other diseases only, the state is "not curated for this disease" with those curations listed; where ClinGen has no row for the gene, "not curated". When two expert panels curated the same
pair, the latest classification is used and both are listed.

THE GATE. The new matches are compared with the committed ones (and, the first time, with the validity each condition already states). A pair that drops to Disputed, Refuted or No Known Disease
Relationship, a pair that loses its curation, any downgrade, and any change that crosses the urologic reporting threshold (DEFINITIVE, STRONG, MODERATE reach the reports, `PRODUCTION_GRADES` in
tools/builders/compile_urologic_evidence.py) stops the build (exit 1) unless the change is listed in `data/clingen/reviewed_changes.json`. Upgrades and new curations are written and reported.

ONE FILE. This is the only ClinGen snapshot: the ground-truth checks (tools/audit/ground_truth.py) read it, and their --fetch compares the live download with it and reports drift without
rewriting it. Refreshing it is this builder's job, in the same change as any data/ground_truth/known_findings.json update the refresh causes.
"""
from __future__ import annotations

import argparse
import csv
import glob
import hashlib
import io
import json
import sys
import urllib.request
from collections import defaultdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "clingen" / "gene_validity.json"
CONDITION_MONDO = ROOT / "data" / "clingen" / "condition_mondo.json"
REVIEWED = ROOT / "data" / "clingen" / "reviewed_changes.json"
CONDITIONS = ROOT / "data" / "gene_detection" / "conditions.json"
URL = "https://search.clinicalgenome.org/kb/gene-validity/download"
LICENSE = "CC0 1.0 (ClinGen curated content)"

#: ClinGen's classifications, strongest first; the rank orders upgrades and downgrades
CLASSES = ("Definitive", "Strong", "Moderate", "Limited", "No Known Disease Relationship", "Disputed", "Refuted")
RANK = {c: i for i, c in enumerate(CLASSES)}
NEGATIVE = {"No Known Disease Relationship", "Disputed", "Refuted"}
#: the classifications whose condition reaches the urologic reports (tools/builders/compile_urologic_evidence.py)
REPORTED = {"Definitive", "Strong", "Moderate"}
STATES = ("matched", "not_curated_for_this_disease", "not_curated")


# ── reading the inputs ──────────────────────────────────────────────────────────────────────────

def parse_csv(text: str) -> tuple[str, list[dict]]:
    """(the date ClinGen printed, the rows) from the download's text."""
    lines = text.lstrip("﻿").splitlines()
    header_at = next(i for i, ln in enumerate(lines) if ln.startswith('"GENE SYMBOL"'))
    created = next((ln.split(":", 1)[1] for ln in lines[:header_at] if "FILE CREATED" in ln.upper()), "").replace('"', "").strip(" ,")
    rows = []
    for r in csv.DictReader(io.StringIO("\n".join(lines[header_at:]))):
        sym = (r.get("GENE SYMBOL") or "").strip()
        if not sym or sym.startswith("+"):
            continue
        rows.append({"gene": sym, "hgnc": (r.get("GENE ID (HGNC)") or "").strip(), "disease": (r.get("DISEASE LABEL") or "").strip(),
                     "mondo": (r.get("DISEASE ID (MONDO)") or "").strip(), "moi": (r.get("MOI") or "").strip(),
                     "classification": (r.get("CLASSIFICATION") or "").strip(), "date": (r.get("CLASSIFICATION DATE") or "")[:10],
                     "gcep": (r.get("GCEP") or "").strip(), "report": (r.get("ONLINE REPORT") or "").strip()})
    return created, rows


def load_mondo(path: Path) -> dict[str, dict]:
    """{MONDO id: {"name", "is_a": [...], "obsolete": bool, "replaced_by": id or ""}} from an OBO file."""
    terms: dict[str, dict] = {}
    cur: dict | None = None
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                cur = None
                continue
            if line.startswith("id: MONDO:"):
                cur = terms.setdefault(line[4:], {"name": "", "is_a": [], "obsolete": False, "replaced_by": ""})
                continue
            if cur is None:
                continue
            if line.startswith("name: "):
                cur["name"] = line[6:]
            elif line.startswith("is_a: MONDO:"):
                cur["is_a"].append(line[6:].split(" ")[0])
            elif line.startswith("is_obsolete: true"):
                cur["obsolete"] = True
            elif line.startswith("replaced_by: MONDO:"):
                cur["replaced_by"] = line[13:].split(" ")[0]
    return terms


def ancestors(terms: dict, mid: str) -> set[str]:
    seen: set[str] = set()
    todo = list(terms.get(mid, {}).get("is_a", []))
    while todo:
        m = todo.pop()
        if m not in seen:
            seen.add(m)
            todo.extend(terms.get(m, {}).get("is_a", []))
    return seen


def hgnc_ids(path: Path) -> dict[str, str]:
    """{symbol, previous symbol or alias: HGNC id}; an approved symbol wins over another gene's previous symbol or alias."""
    approved, other = {}, {}
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("status") != "Approved":
                continue
            approved[r["symbol"]] = r["hgnc_id"]
            for col in ("prev_symbol", "alias_symbol"):
                for s in (r.get(col) or "").strip('"').split("|"):
                    if s:
                        other.setdefault(s, r["hgnc_id"])
    return {**other, **approved}


def engine_conditions() -> dict[str, dict]:
    """{condition id: {"genes", "mondo", "also_accept", "basis", "validity", "inheritance"}} for every condition of the registry."""
    conds = json.loads(CONDITIONS.read_text(encoding="utf-8"))["conditions"]
    hand = json.loads(CONDITION_MONDO.read_text(encoding="utf-8"))["conditions"]
    records = {}
    for f in sorted(glob.glob(str(ROOT / "docs" / "research" / "urologic" / "dossiers" / "*" / "records.json"))):
        for rec in json.loads(Path(f).read_text(encoding="utf-8")):
            records[(rec["gene"], rec["disease"])] = rec
    out = {}
    for cid, c in conds.items():
        e = {"genes": list(c["genes"]), "validity": c.get("validity") or "", "inheritance": c.get("inheritance") or "", "also_accept": [], "basis": ""}
        if cid in hand:
            e |= {"mondo": hand[cid]["mondo"], "also_accept": list(hand[cid].get("also_accept") or []), "basis": hand[cid]["basis"]}
        else:
            reading = json.loads((ROOT / "data" / "urologic" / "readings" / f"{cid}.json").read_text(encoding="utf-8"))
            rec = records[(reading["record"]["gene"], reading["record"]["disease"])]
            e |= {"mondo": rec["mondo_id"], "basis": f"the urologic record's MONDO ID ({rec['gene']}, {rec['disease']})"}
        out[cid] = e
    return out


# ── matching ───────────────────────────────────────────────────────────────────────────────────

def relations(conds: dict, rows: list[dict], terms: dict) -> dict:
    """For each condition MONDO ID: the ClinGen MONDO IDs that are its ancestors, descendants, obsolete IDs replaced by it, or accepted by name. Stored, so matching runs offline."""
    clingen_ids = {r["mondo"] for r in rows}
    anc_of = {m: ancestors(terms, m) for m in clingen_ids}
    out = {}
    for c in conds.values():
        m = c["mondo"]
        if not m or m in out:                 # a condition with no MONDO ID can match only by also_accept
            continue
        mine = ancestors(terms, m)
        out[m] = {"name": terms.get(m, {}).get("name", ""),
                  "ancestors": sorted(x for x in clingen_ids if x in mine),
                  "descendants": sorted(x for x in clingen_ids if m in anc_of[x]),
                  "replaced_by_this": sorted(x for x in clingen_ids if terms.get(x, {}).get("obsolete") and terms[x].get("replaced_by") == m)}
    return out


def match(cond: dict, gene: str, hgnc: str, rows: list[dict], rel: dict) -> dict:
    """The ClinGen state of one (condition, gene)."""
    mine = [r for r in rows if (hgnc and r["hgnc"] == hgnc) or (not hgnc and r["gene"] == gene)]
    if not mine:
        return {"state": "not_curated", "classification": None, "why": f"ClinGen has no gene-disease validity curation of {gene}"}
    m = cond["mondo"]
    rl = rel.get(m, {}) if m else {}
    how = {**({m: "same MONDO ID"} if m else {}), **{x: "accepted by name (see condition_mondo.json)" for x in cond.get("also_accept", [])},
           **{x: "obsolete ClinGen ID that MONDO replaces with this disease" for x in rl.get("replaced_by_this", [])},
           **{x: "ClinGen curated an ancestor of this disease" for x in rl.get("ancestors", [])},
           **{x: "ClinGen curated a descendant (a subtype) of this disease" for x in rl.get("descendants", [])}}
    hits = [r for r in mine if r["mondo"] in how]
    if not hits:
        return {"state": "not_curated_for_this_disease", "classification": None,
                "why": (f"ClinGen curated {gene} only for other diseases" if m else f"the condition names no MONDO ID, and ClinGen's curations of {gene} are for other diseases"),
                "other_curations": [f"{r['classification']}: {r['disease']} ({r['mondo']}, {r['moi']})" for r in sorted(mine, key=lambda r: (RANK.get(r["classification"], 9), r["disease"]))]}
    exact = [r for r in hits if how[r["mondo"]] == "same MONDO ID"]
    pool = exact or hits
    best = max(pool, key=lambda r: (r["date"], -RANK.get(r["classification"], 9)))
    out = {"state": "matched", "classification": best["classification"], "mondo": best["mondo"], "disease": best["disease"], "moi": best["moi"],
           "date": best["date"], "gcep": best["gcep"], "report": best["report"], "how": how[best["mondo"]]}
    others = [r for r in hits if r is not best]
    if others:
        out["also"] = [f"{r['classification']}: {r['disease']} ({r['mondo']}, {r['moi']}, {r['date']}, {r['gcep']}; {how[r['mondo']]})" for r in others]
    return out


def mapping(conds: dict, rows: list[dict], rel: dict, ids: dict[str, str]) -> dict:
    return {cid: {g: {"hgnc": ids.get(g, ""), **match(c, g, ids.get(g, ""), rows, rel)} for g in c["genes"]} for cid, c in conds.items()}


# ── the changes and the gate ───────────────────────────────────────────────────────────────────

def _cls(e: dict | None) -> str | None:
    return (e or {}).get("classification")


def changes(old: dict, new: dict, conds: dict) -> list[dict]:
    """Every (condition, gene) whose state or classification differs. The first time (no committed file) the baseline is the validity the condition states."""
    out = []
    for cid, genes in new.items():
        for g, n in genes.items():
            o = (old.get(cid) or {}).get(g)
            if o is None:
                stated = conds[cid]["validity"].capitalize() if conds[cid]["validity"] else None
                o = {"classification": stated, "state": "stated_by_condition" if stated else "none"}
            oc, nc = _cls(o), _cls(n)
            if oc == nc and o.get("state") in (n["state"], "stated_by_condition"):
                continue
            if o.get("state") == "stated_by_condition" and nc is None:      # the condition's own grade rests on another source (GenCC, PanelApp, the dossier): ClinGen has no row to compare
                out.append({"condition": cid, "gene": g, "from": oc, "to": None, "from_state": o["state"], "to_state": n["state"], "kind": "stated_elsewhere_not_in_clingen",
                            "negative": False, "tier_move": False, "needs_review": False})
                continue
            if oc is None and nc is not None:
                kind = "new_curation"
            elif nc is None and oc is not None:
                kind = "curation_lost"
            elif oc is None and nc is None:
                kind = "state_changed"
            elif RANK.get(nc, 9) < RANK.get(oc, 9):
                kind = "upgrade"
            else:
                kind = "downgrade"
            urologic = cid.startswith("uro_")
            tier = urologic and ((oc in REPORTED) != (nc in REPORTED) or (oc == "Moderate") != (nc == "Moderate"))
            out.append({"condition": cid, "gene": g, "from": oc, "to": nc, "from_state": o.get("state"), "to_state": n["state"], "kind": kind,
                        "negative": nc in NEGATIVE, "tier_move": bool(tier), "needs_review": kind in ("downgrade", "curation_lost") or nc in NEGATIVE or bool(tier)})
    return out


def unreviewed(chs: list[dict], reviewed: dict) -> list[dict]:
    ok = {(r["condition"], r["gene"], r.get("to")) for r in reviewed.get("changes", [])}
    return [c for c in chs if c["needs_review"] and (c["condition"], c["gene"], c["to"]) not in ok]


# ── building ───────────────────────────────────────────────────────────────────────────────────

def record_genes() -> set[str]:
    """Every gene of the urologic evidence records and of the compiled evidence table, including those that are not conditions of the registry (their clingen_status is checked by
    tools/audit/ground_truth.py)."""
    out = set()
    for f in sorted(glob.glob(str(ROOT / "docs" / "research" / "urologic" / "dossiers" / "*" / "records.json"))):
        out |= {rec["gene"] for rec in json.loads(Path(f).read_text(encoding="utf-8")) if " " not in rec["gene"]}
    out |= {g for g in evidence_genes() if " " not in g}         # the compiled table also holds records kept outside records.json (ROBO2)
    return out


def evidence_genes() -> set[str]:
    """Every gene of the compiled urologic evidence table (data/urologic/gene_disease_evidence.json), which the engine and the ground-truth checks read."""
    d = json.loads((ROOT / "data" / "urologic" / "gene_disease_evidence.json").read_text(encoding="utf-8"))
    recs = d.get("records", d) if isinstance(d, dict) else d
    recs = recs if isinstance(recs, list) else list(recs.values())
    return {r["gene"] for r in recs if isinstance(r, dict) and r.get("gene")}


def build(text: str, raw: bytes, terms: dict, ids: dict[str, str], *, mondo_note: str, fetched: str) -> dict:
    created, rows = parse_csv(text)
    conds = engine_conditions()
    genes = {g for c in conds.values() for g in c["genes"]} | record_genes()
    gene_ids = {ids.get(g, "") for g in genes} - {""}
    rel = relations(conds, rows, terms)
    disease_ids = {m for m, r in rel.items()} | {x for r in rel.values() for k in ("ancestors", "descendants", "replaced_by_this") for x in r[k]} | {x for c in conds.values() for x in c["also_accept"]}
    kept = sorted((r for r in rows if r["hgnc"] in gene_ids or r["gene"] in genes or r["mondo"] in disease_ids), key=lambda r: (r["gene"], r["mondo"], r["moi"], r["date"]))
    return {"schema": "genomelens-clingen-gene-validity/1",
            "provenance": {"source": "ClinGen gene-disease validity curations", "url": URL, "license": LICENSE, "file_created": created, "fetched": fetched,
                           "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(), "rows_in_file": len(rows), "genes_in_file": len({r["gene"] for r in rows}),
                           "rows_kept": len(kept), "kept": ("rows for a gene the registry or the urologic evidence records name, or for a disease the registry reads "
                                                            "(its MONDO ID, an ancestor, a descendant, a replaced ID)"),
                           "genes_without_rows": sorted(g for g in genes if not any(r["gene"] == g or (ids.get(g) and r["hgnc"] == ids[g]) for r in rows)),
                           "mondo": mondo_note, "hgnc": "HGNC complete set (data/hgnc_gene_chromosomes.json names the file and its SHA-256)",
                           "citation": f"Clinical Genome Resource (ClinGen), clinicalgenome.org, gene-disease validity download of {created or fetched}",
                           # the fields the ground-truth checks read (tools/audit/ground_truth.py; one shared ClinGen file, agreed with Lane E 2026-12-01)
                           "release": created or f"download of {fetched}", "retrieved": fetched,
                           "attribution": f"Clinical Genome Resource (ClinGen), clinicalgenome.org, accessed {fetched}",
                           "scope": "every gene-disease validity row for a gene the gene-detection registry names, or for a disease it reads",
                           "builder": "tools/builders/build_clingen_validity.py",
                           "files": [{"url": URL, "file": "clingen_gene_validity.csv", "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(), "retrieved": fetched}]},
            "rows": kept, "relations": rel, "hgnc_ids": {g: ids.get(g, "") for g in sorted(genes)},
            "matches": mapping(conds, kept, rel, {g: ids.get(g, "") for g in genes})}       # genes_without_rows is checked against the whole file, not the kept rows


def check() -> int:
    """Offline: the committed matches follow from the committed rows, relations and HGNC IDs."""
    doc = json.loads(OUT.read_text(encoding="utf-8"))
    conds = engine_conditions()
    again = mapping(conds, doc["rows"], doc["relations"], doc["hgnc_ids"])
    if again != doc["matches"]:
        bad = sorted(f"{c}:{g}" for c in again for g in again[c] if again[c][g] != (doc["matches"].get(c) or {}).get(g))
        print("matches differ from the committed rows: " + ", ".join(bad[:20]))
        return 1
    print(f"{OUT.relative_to(ROOT)}: matches follow from its {len(doc['rows'])} rows")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fetch", action="store_true", help="download ClinGen's file")
    ap.add_argument("--csv", type=Path, help="a downloaded ClinGen file")
    ap.add_argument("--mondo", type=Path, help="MONDO OBO file (for ancestors, descendants and replaced IDs)")
    ap.add_argument("--mondo-note", default="", help="the MONDO release, size and SHA-256, recorded in the output")
    ap.add_argument("--hgnc", type=Path, help="HGNC complete set (tab-separated)")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--report", type=Path, help="write the changes as Markdown here")
    a = ap.parse_args(argv)
    if a.check:
        return check()
    if not (a.mondo and a.hgnc and (a.fetch or a.csv)):
        ap.error("--fetch or --csv, with --mondo and --hgnc")
    if a.fetch:
        req = urllib.request.Request(URL, headers={"User-Agent": "genomelens-builder"})
        with urllib.request.urlopen(req, timeout=120) as resp:            # a fixed https URL
            raw = resp.read()
    else:
        raw = a.csv.read_bytes()
    terms = load_mondo(a.mondo)
    mondo_note = a.mondo_note or f"{a.mondo.name}: {a.mondo.stat().st_size:,} bytes, SHA-256 {hashlib.sha256(a.mondo.read_bytes()).hexdigest()}"
    doc = build(raw.decode("utf-8-sig"), raw, terms, hgnc_ids(a.hgnc), mondo_note=mondo_note, fetched=date.today().isoformat())
    old = json.loads(OUT.read_text(encoding="utf-8"))["matches"] if OUT.exists() else {}
    chs = changes(old, doc["matches"], engine_conditions())
    reviewed = json.loads(REVIEWED.read_text(encoding="utf-8")) if REVIEWED.exists() else {"changes": []}
    stop = unreviewed(chs, reviewed)
    if a.report:
        a.report.write_text(report_md(doc, chs, stop), encoding="utf-8")
    print(f"ClinGen file {doc['provenance']['file_created']}: {doc['provenance']['rows_in_file']} rows, {doc['provenance']['rows_kept']} kept; {len(chs)} change(s), {len(stop)} needing review")
    if stop:
        for c in stop:
            print(f"  REVIEW {c['condition']} {c['gene']}: {c['from']} -> {c['to']} ({c['kind']}{', tier move' if c['tier_move'] else ''})")
        print(f"not written: list each reviewed change in {REVIEWED.relative_to(ROOT)} first")
        return 1
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}")
    return 0


def report_md(doc: dict, chs: list[dict], stop: list[dict]) -> str:
    p = doc["provenance"]
    lines = [f"# ClinGen gene-disease validity: changes ({p['file_created']})", "",
             f"Source: {p['url']} ({p['bytes']:,} bytes, SHA-256 {p['sha256']}), {p['rows_in_file']} rows; {p['rows_kept']} kept.", ""]
    by = defaultdict(list)
    for c in chs:
        by[c["kind"]].append(c)
    for kind in ("downgrade", "curation_lost", "upgrade", "new_curation", "state_changed", "stated_elsewhere_not_in_clingen"):
        if by[kind]:
            lines.append(f"## {kind.replace('_', ' ')} ({len(by[kind])})")
            lines += [f"- {c['condition']} {c['gene']}: {c['from'] or c['from_state']} -> {c['to'] or c['to_state']}" + (" (tier move)" if c["tier_move"] else "")
                      + (" **needs review**" if c in stop else "") for c in by[kind]]
            lines.append("")
    states = defaultdict(list)
    for cid, genes in doc["matches"].items():
        for g, m in genes.items():
            states[m["state"]].append(f"{cid} {g}" + (f" ({m['classification']}, {m['how']})" if m["state"] == "matched" else ""))
    for s in STATES:
        lines.append(f"## {s.replace('_', ' ')} ({len(states[s])})")
        lines += [f"- {x}" for x in sorted(states[s])]
        lines.append("")
    return "\n".join(lines)


if __name__ == "__main__":
    sys.exit(main())
