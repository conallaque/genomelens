#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the commercial-safe PGx tables from CPIC's own database (CC0).

WHY THIS EXISTS. `data/drug_database.json` and everything under `cpic_data/`
came from the ClinPGx bulk export, which is CC BY-SA 4.0 plus a research-only,
no-sale term (core/data_licence.py, `clinpgx`). A commercial build may not
ship or read them. CPIC's own curated content is a different body with
different terms: "All curated content published by CPIC is available free of
restriction under the CC0 1.0 Universal (CC0 1.0) Public Domain Dedication"
(ClinPGx data usage page, section "CPIC License", read 2026-10-12; the old
cpicpgx.org/license URL redirects there). The CPIC database and API are bound
by the same terms and ask for the URL, date accessed and version to be cited.

Writes, under data/cpic_cc0/:
  drug_table.json   same record shape as data/drug_database.json, so
                    pgx.core reads either one
  mh_variants.json  RYR1 / CACNA1S alleles CPIC classifies "Malignant
                    Hyperthermia associated" (replaces the regex over the
                    vendored ClinPGx guideline annotation PA166303941)

usage:
  python3 scripts/build_cpic_cc0_tables.py --raw DIR          build from DIR
  python3 scripts/build_cpic_cc0_tables.py --fetch DIR        download, then build

`--fetch` downloads about 3 MB from https://api.cpicpgx.org/v1/.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import re
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "cpic_cc0"
API = "https://api.cpicpgx.org/v1"
ENDPOINTS = {
    "pair_view.json": "pair_view",
    "drug.json": "drug",
    "guideline.json": "guideline",
    "recommendation.json": "recommendation",
    "allele_genesymbol_in__RYR1_CACNA1S_.json": "allele?genesymbol=in.(RYR1,CACNA1S)",
}
LICENCE = ("CC0 1.0 Universal (CPIC curated content; CPIC database and API "
           "bound by the same terms)")
LICENCE_URL = "https://www.clinpgx.org/page/dataUsagePolicy"
ATTRIBUTION = ("Clinical Pharmacogenetics Implementation Consortium (CPIC) "
               "database, https://api.cpicpgx.org/v1/, accessed {date}. CPIC "
               "content is updated over time; confirm current guidance at "
               "https://www.clinpgx.org.")
LEVELS = ("A", "A/B", "B")
#: Phenotype labels that carry no change in prescribing. They are stripped so that a row is NAMED by the genes that
#: do change it: "CYP2C19 Normal Metabolizer + CYP2D6 Poor Metabolizer" is named "CYP2D6 Poor Metabolizer".
#:
#: IT MUST NOT DECIDE WHETHER THE ROW EXISTS (E-280). It used to: a row whose labels were ALL matched here was
#: dropped, on the assumption that a normal metabolizer needs nothing said. That assumption fails on a gene whose
#: direction is inverted. CPIC's tacrolimus guideline gives CYP3A5 **Normal Metabolizer** a **Strong** "Increase
#: starting dose 1.5 to 2 times recommended starting dose" -- an expresser is the one person on that card who needs
#: MORE drug -- and the row saying so was filtered out by its own label before it reached the file, leaving the page
#: to tell an expresser that no entry applied while the gene card above it said to raise the dose. The same filter
#: dropped CYP2D6 Normal Metabolizer's two atomoxetine escalation rows. Such a row is now kept under its FULL
#: phenotype name, which is also what lets an ordinary normal metabolizer see the standard-dose row CPIC publishes
#: for them rather than nothing at all.
_NO_ACTION = re.compile(r"\b(normal|indeterminate|n/a|no result)\b", re.I)
#: recommendation text that keeps the usual prescribing
_STANDARD = re.compile(r"standard dose \(|use at standard dose|desired starting dose|"
                       r"label[- ]recommended|initiate therapy with recommended starting dose", re.I)
#: phenotype order in the summary: the rows a reader most needs come first
_RANK = [(re.compile(r"poor metabolizer|no function|positive", re.I), 0),
         (re.compile(r"intermediate metabolizer|decreased function|poor function", re.I), 1),
         (re.compile(r"ultrarapid", re.I), 2),
         (re.compile(r"rapid|increased", re.I), 3)]
#: summary lines (one per phenotype) per drug; every line is whole, and every
#: row stays in `recommendations`
MAX_LINES = 6


def fetch(raw: Path) -> None:
    raw.mkdir(parents=True, exist_ok=True)
    for fname, ep in ENDPOINTS.items():
        req = urllib.request.Request(f"{API}/{ep}", headers={"Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=120) as r:
            (raw / fname).write_bytes(r.read())


def _load(raw: Path, fname: str) -> list[dict]:
    return json.loads((raw / fname).read_text())


def _sha(raw: Path, fname: str) -> str:
    return hashlib.sha256((raw / fname).read_bytes()).hexdigest()


def _markers_by_gene() -> dict[str, list[str]]:
    """rsIDs per gene from the hand-written CPIC gene cards in pgx.core.

    HLA cards are keyed by one allele (HLA-B*57:01); its tag SNP says nothing
    about the other HLA-B alleles CPIC guidelines name, so HLA genes get no
    markers here and stay with the HLA module.
    """
    sys.path.insert(0, str(ROOT))
    from pgx.core import GENES
    out: dict[str, list[str]] = {}
    for gene, card in GENES.items():
        if gene.startswith("HLA"):
            continue
        rsids = [v["rsid"] for v in card.get("variants", []) if str(v.get("rsid", "")).startswith("rs")]
        if rsids:
            out[gene] = rsids
    return out


def _norm(s: str) -> str:
    return re.sub(r"\s+", " ", s or "").strip()


def _declined(row: dict) -> bool:
    """A row in which CPIC considered the phenotype and declined to recommend: classified "No Recommendation", or
    worded "No recommendation" under another classification (CYP2C19 IM on four tricyclics is classified Optional)."""
    text = re.sub(r"^(\[[^\]]*\] )+", "", row.get("text") or "")
    return (row.get("classification") or "").lower() == "no recommendation" or text.lower().startswith("no recommendation")


def _rank(labels: list[str], text: str) -> tuple[int, int]:
    """(phenotype tier, 1 if the text keeps usual prescribing): sorts the
    rows a reader most needs -- poor, then intermediate metabolizer -- first,
    and standard-dose rows after the ones that change something."""
    joined = " ".join(labels)
    tier = next((t for rx, t in _RANK if rx.search(joined)), 4)
    return tier, 1 if _STANDARD.search(text) else 0


def build_drug_table(raw: Path, date: str) -> dict:
    pairs = [p for p in _load(raw, "pair_view.json")
             if p.get("cpiclevel") in LEVELS and not p.get("provisional")]
    recs = _load(raw, "recommendation.json")
    markers = _markers_by_gene()

    by_drug: dict[str, dict] = {}
    for p in pairs:
        d = by_drug.setdefault(p["drugid"], {
            "drug_name": p["drugname"], "genes": set(), "levels": set(),
            "guidelines": {}})
        d["genes"].add(p["genesymbol"])
        d["levels"].add(p["cpiclevel"])
        if p.get("guidelinename"):
            d["guidelines"][p["guidelinename"]] = p.get("guidelineurl") or ""

    recs_by_drug: dict[str, list[dict]] = defaultdict(list)
    for r in recs:
        recs_by_drug[r["drugid"]].append(r)

    drugs = []
    for drugid, d in sorted(by_drug.items(), key=lambda kv: kv[1]["drug_name"]):
        genes = sorted(d["genes"])
        merged: dict[tuple, dict] = {}
        phenos = set()
        for r in sorted(recs_by_drug.get(drugid, []), key=lambda r: r.get("id") or 0):
            ph = r.get("phenotypes") or {}
            labels = [f"{g} {v}" for g, v in sorted(ph.items()) if v and not _NO_ACTION.search(v)]
            if not labels:
                # EVERY gene on this row is normal or unassigned, so there is nothing left to name it by -- but the
                # row is still CPIC's advice for that phenotype and dropping it is E-280. Keep it under its full
                # name. Only a row with no phenotypes at all has nothing to say.
                labels = [f"{g} {v}" for g, v in sorted(ph.items()) if v]
            body = _norm(r.get("drugrecommendation"))
            cls = r.get("classification") or ""
            # Tested on the recommendation ITSELF, before the condition below is put in front of it. Only a row with
            # nothing in it is dropped: an empty text, or the literal "n/a" placeholder CPIC uses for some
            # combinations (three on fluvastatin, which keeping every label above would otherwise let onto a card).
            #
            # A "No Recommendation" row is KEPT. It used to be dropped, which was E-280's mistake by classification
            # rather than by label: the builder deciding what CPIC had said. For venlafaxine CYP2D6 intermediate
            # metabolizer CPIC publishes "No action recommended based on genotype for venlafaxine because of
            # minimal evidence"; dropping it left the page to say the guideline had no entry, when it has one and
            # that entry is CPIC's considered answer. Printed in CPIC's words with its classification, it says what
            # CPIC said, and the table's silence then means CPIC's silence (172 such rows at level A/B).
            if not body or body.lower().strip(" .") == "n/a":
                continue
            # THE CONDITION THAT SELECTS THIS ROW, WHEN THE PHENOTYPE NAME DOES NOT CARRY IT (E-281). CPIC keeps an
            # HLA status in `lookupkey` and not in `phenotypes`, so two rows that say opposite things arrive under
            # ONE name: "CYP2C9 Intermediate Metabolizer" is both "No adjustments needed from typical dosing
            # strategies" (HLA-B*15:02 negative) and "If patient is phenytoin-naive, do not use phenytoin" (positive).
            # Dropping the key merged them with nothing to tell them apart -- on phenytoin, fosphenytoin,
            # carbamazepine, oxcarbazepine, abacavir and allopurinol, which is where a wrong reading costs the most.
            # The condition now leads the advice, in the same brackets the indication uses.
            where = "".join(f"[{g} {v}] " for g, v in sorted((r.get("lookupkey") or {}).items()) if g not in ph)
            text = where + body
            if not labels:
                continue
            for g, v in ph.items():
                if v and not _NO_ACTION.search(v):
                    phenos.add(v.lower())
            pop = _norm(r.get("population")) or "general"
            key = (tuple(labels), text, cls)
            row = merged.setdefault(key, {"phenotypes": labels, "populations": [],
                                          "classification": cls, "text": text})
            if pop not in row["populations"]:
                row["populations"].append(pop)
        # CPIC's "No Recommendation" rows sort after every row that says something to do.
        rows = sorted(merged.values(), key=lambda x: (_declined(x), *_rank(x["phenotypes"], x["text"])))
        # one summary line per phenotype, each indication's guidance inside it,
        # so a common phenotype (intermediate metabolizer) is never crowded out
        # by one phenotype repeated across indications.
        # THE SUMMARY LEAVES OUT CPIC'S DECLINED ROWS; `recommendations` KEEPS THEM. The page reads `recommendations`
        # (E-278) and shows a declined row in CPIC's words; the summary is a six-line digest of what changes
        # prescribing, read only for its head line and by the unstructured fallback, and a "No recommendation" line
        # there would spend one of six lines saying nothing to do.
        by_pheno: dict[tuple, list[dict]] = {}
        for x in rows:
            if not _declined(x):
                by_pheno.setdefault(tuple(x["phenotypes"]), []).append(x)
        lines = []
        for labels, xs in by_pheno.items():
            parts = []
            for x in xs:
                pops = [p for p in x["populations"] if p != "general"]
                where = f"[{', '.join(pops)}] " if pops else ""
                parts.append(f"{where}{x['text']}"
                             + (f" ({x['classification']})" if x["classification"] else ""))
            lines.append(f"{' + '.join(labels)}: {' ; '.join(parts)}")
        level = sorted(d["levels"])[0]
        urls = sorted(u for u in d["guidelines"].values() if u)
        head = (f"CPIC guideline ({', '.join(d['guidelines']) or 'CPIC'}), "
                f"CPIC level {level}.")
        rec = head + (" " + " | ".join(lines[:MAX_LINES]) if lines else "")
        if len(lines) > MAX_LINES:
            rec += (f" | {len(lines) - MAX_LINES} further phenotype rows: see the guideline"
                    + (f" ({urls[0]})" if urls else "") + ".")
        snp = sorted({m for g in genes for m in markers.get(g, [])})
        drugs.append({
            "drug_name": d["drug_name"],
            "genes": genes,
            "snp_markers": snp,
            "dosing_recommendation": rec,
            "phenotypes": sorted(phenos),
            "recommendations": rows,
            "cpic_level": level,
            "guideline_urls": urls,
            "source": "CPIC (CC0)",
        })

    files = ("pair_view.json", "drug.json", "guideline.json", "recommendation.json")
    return {
        "provenance": {
            "_comment": ("CPIC-only replacement for data/drug_database.json in "
                         "commercial builds. Built by "
                         "scripts/build_cpic_cc0_tables.py; never hand-edited."),
            "source": f"CPIC database via {API}/ ({', '.join(f[:-5] for f in files)})",
            "licence": LICENCE,
            "licence_url": LICENCE_URL,
            "attribution": ATTRIBUTION.format(date=date),
            "date_accessed": date,
            "cpic_snapshot_date": date,
            "levels_included": list(LEVELS),
            "raw_sha256": {f: _sha(raw, f) for f in files},
            "n_drugs": len(drugs),
            "n_with_markers": sum(1 for x in drugs if x["snp_markers"]),
            "staleness_threshold_days": 120,
            "refresh": "python3 scripts/build_cpic_cc0_tables.py --fetch <dir>",
            "scope_note": ("CPIC guidelines only. DPWG and other non-CPIC "
                           "guidelines in the ClinPGx export are not included."),
        },
        "drugs": drugs,
    }


def build_mh_table(raw: Path, date: str) -> dict:
    fname = "allele_genesymbol_in__RYR1_CACNA1S_.json"
    alleles = [a for a in _load(raw, fname)
               if "malignant hyperthermia" in str(a.get("clinicalfunctionalstatus", "")).lower()]
    rows = sorted(({"gene": a["genesymbol"], "allele": a["name"],
                    "clinical_function": a["clinicalfunctionalstatus"]} for a in alleles),
                  key=lambda r: (r["gene"], r["allele"]))
    return {
        "provenance": {
            "source": f"CPIC allele functionality, {API}/allele (RYR1, CACNA1S)",
            "selection": "clinicalfunctionalstatus contains 'Malignant Hyperthermia'",
            "basis_note": ("CPIC's classification draws on ClinGen MHS Variant Curation "
                           "Expert Panel curation (ACMG codes in each allele's findings); "
                           "it is not the EMHG diagnostic list named in the 2019 guideline text."),
            "licence": LICENCE,
            "licence_url": LICENCE_URL,
            "attribution": ATTRIBUTION.format(date=date),
            "date_accessed": date,
            "raw_sha256": {fname: _sha(raw, fname)},
            "n_alleles": len(rows),
        },
        "alleles": rows,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--raw", type=Path, help="directory of CPIC API JSON already downloaded")
    g.add_argument("--fetch", type=Path, help="download the CPIC API JSON into this directory, then build")
    ap.add_argument("--date", default=None, help="date accessed (default: today, UTC)")
    a = ap.parse_args()
    raw = a.fetch or a.raw
    if a.fetch:
        fetch(raw)
    date = a.date or dt.datetime.now(dt.timezone.utc).date().isoformat()
    OUT.mkdir(parents=True, exist_ok=True)
    dt_ = build_drug_table(raw, date)
    mh = build_mh_table(raw, date)
    (OUT / "drug_table.json").write_text(json.dumps(dt_, indent=1, ensure_ascii=False) + "\n")
    (OUT / "mh_variants.json").write_text(json.dumps(mh, indent=1, ensure_ascii=False) + "\n")
    print(f"drug_table.json: {dt_['provenance']['n_drugs']} drugs "
          f"({dt_['provenance']['n_with_markers']} with markers); "
          f"mh_variants.json: {mh['provenance']['n_alleles']} alleles")
    return 0


if __name__ == "__main__":
    sys.exit(main())
