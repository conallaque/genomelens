# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/chip/chip_drivers.json from the consensus CHIP driver list: Bick et al. 2020, Supplementary Table 2. 2026-11-07.

    python3 -m tools.builders.build_chip_drivers            # prints the summary and every token it could not use
    python3 -m tools.builders.build_chip_drivers --write    # writes data/chip/chip_drivers.json

THE SOURCE. docs/evidence/chip/BICK2020-SUPPLEMENTARY-TABLE-2.tsv, transcribed cell for cell from the publisher's supplementary file: the prespecified list of leukemogenic driver
mutations TOPMed used to call CHIP in 97,691 genomes (Bick et al., Nature 2020;586:763-768, PMID 33057201), the list Jaiswal et al. 2017 introduced. Each row names a gene, the mutations that
count, and the RefSeq transcript its protein positions refer to; tools/builders/build_chip_regions.py builds the coding exons of exactly that transcript, so a position here and a consequence
computed by core/chip_consequence.py are on the same protein.

HOW A ROW BECOMES A RULE (one gene can have several):
  * "Frameshift/nonsense/splice-site" -> classes frameshift, nonsense, splice; "Frameshift/nonsense" -> frameshift, nonsense (no splice).
  * "... in exon 11-12" (ASXL1, ASXL2) and "exon 5 or 6" (PPM1D) limit the truncating classes to those exons. The table counts ASXL1 and ASXL2 exons the older way: since NM_015338.5
    (2009) and NM_018263.5 the RefSeq transcripts carry a 3-base exon 3 (between codons 47 and 48) that the older count skips, so the table's "exon 11-12" is today's exons 12-13, the last two
    exons, which hold ASXL1's most common change (G646fs, codon 646, today's exon 13). A paper that uses both counts for the same region: Cancer Med 2023, PMC10315855 (CC BY), "exon 13"
    in its abstract and "exon 12" in its methods. `LEGACY_EXON_SHIFT` applies the +1 and the note says so; PPM1D's six exons are counted the same both ways.
  * "truncating c.741-791" (CSF3R) limits them to protein positions 741-791, the known membrane-proximal truncation cluster; the table writes "c." and the reading is noted.
  * "R882H" is a hotspot with that alternate amino acid; "R603*" a stop at that codon; "P95fs" or "p.W288fs" a frameshift at that codon.
  * "missense ... p.1104-1481 and 1843-2002" (TET2) and "RING finger missense p.381-421" (CBL, CBLB) are missense ranges.
  * "del835", "del/ins537-539L", "S1680del", "W515-518KT", "ins503" and the like are in-frame insertions or deletions at those codons.
  * A qualifier that names no positions ("ZNF domain" for GATA3's truncations) cannot be applied, so that gene's truncating rule is withheld rather than widened; a synonymous token ("A138A")
    is never a driver and is skipped. Every token not used is listed in `not_applied`.
"""
from __future__ import annotations

import argparse
import json
import re

from core.paths import SCRIPT_DIR

SRC = SCRIPT_DIR / "docs" / "evidence" / "chip" / "BICK2020-SUPPLEMENTARY-TABLE-2.tsv"
OUT = SCRIPT_DIR / "data" / "chip" / "chip_drivers.json"
SYMBOL = {"MLL": "KMT2A", "MLL2": "KMT2D"}          # the table's names for genes HGNC has since renamed
LEGACY_EXON_SHIFT = {"ASXL1": 1, "ASXL2": 1}         # the table's exon numbers + this = the exon numbers of today's RefSeq transcript (see the docstring)
HOTSPOT = re.compile(r"^([A-Z])(\d+)([A-Z*])$")
FS = re.compile(r"^(?:p\.)?([A-Z])?(\d+)fs$")
INDEL = re.compile(r"(del|ins)", re.I)


def _codons(token: str) -> list[int]:
    """Every codon a range or list of numbers in `token` names (537-539 -> 537, 538, 539)."""
    out: list[int] = []
    for a, b in re.findall(r"(\d+)(?:[-_](\d+))?", token):
        lo, hi = int(a), int(b) if b else int(a)
        if hi - lo > 40 or hi < lo:                  # a typo such as "ins11546-547" gives no usable range
            continue
        out.extend(range(lo, hi + 1))
    return out


def parse_rule(text: str) -> tuple[dict, list[str]]:
    """One table row's mutation text -> (rule, tokens not applied)."""
    rule: dict = {"classes": [], "hotspots": [], "missense_ranges": [], "inframe_positions": [], "frameshift_positions": []}
    skipped: list[str] = []
    t = text.replace("splice_site", "splice-site")
    t = re.sub(r"\((?:insertion at )?c\.[^)]*\)", "", t)          # NPM1's "(insertion at c.859_860, ...)": the cDNA positions of the one frameshift already named
    if "missense" in t.lower() and re.search(r"p\.?\s*\d+\s*-\s*\d+", t):
        for m in re.findall(r"p\.?\s*(\d+)\s*-\s*(\d+)(?:\s+and\s+(\d+)\s*-\s*(\d+))?", t):
            rule["missense_ranges"].append([int(m[0]), int(m[1])])
            if m[2]:
                rule["missense_ranges"].append([int(m[2]), int(m[3])])
        t = re.sub(r"[^,]*missense[^,(]*(\([^)]*\))?[^,]*", "", t)
    for raw in re.split(r"[,.]\s+|,", t):
        tok = raw.strip()
        if not tok:
            continue
        low = tok.lower()
        if low.startswith("frameshift/nonsense"):
            cls = ["frameshift", "nonsense"] + (["splice"] if "splice" in low else [])
            rest = (low.split("splice-site", 1)[1] if "splice-site" in low else low.split("nonsense", 1)[1]).strip()
            if rest:
                ex = re.match(r"in exon (\d+)-(\d+)$", rest)
                if not ex:
                    skipped.append(f"{tok} (the qualifier '{rest}' names no positions, so the truncating rule is withheld)")
                    continue
                rule["truncating_exons"] = list(range(int(ex.group(1)), int(ex.group(2)) + 1))
            rule["classes"] = sorted(set(rule["classes"]) | set(cls))
            continue
        if low.startswith("frameshift p.") or FS.match(tok):
            rule["frameshift_positions"].append(int(re.search(r"(\d+)fs", tok).group(1)))
            continue
        ex = re.match(r"exon (\d+) or (\d+)$", low)
        if ex:
            rule["truncating_exons"] = [int(ex.group(1)), int(ex.group(2))]
            continue
        tr = re.match(r"truncating c\.(\d+)-(\d+)$", low)
        if tr:
            rule["classes"] = sorted(set(rule["classes"]) | {"frameshift", "nonsense"})
            rule["truncating_protein_range"] = [int(tr.group(1)), int(tr.group(2))]
            rule["note"] = "the table writes 'truncating c.741-791'; read as codons 741-791, the membrane-proximal truncation cluster of CSF3R"
            continue
        hs = HOTSPOT.match(tok)
        if hs:
            ref, pos, alt = hs.group(1), int(hs.group(2)), hs.group(3)
            if alt == ref:
                skipped.append(f"{tok} (synonymous: never a driver)")
                continue
            h = next((x for x in rule["hotspots"] if x["pos"] == pos and x["ref"] == ref), None)
            if h is None:
                rule["hotspots"].append({"pos": pos, "ref": ref, "alts": [alt]})
            elif alt not in h["alts"]:
                h["alts"].append(alt)
            continue
        if INDEL.search(tok) or re.match(r"^[A-Z]+\d+-\d+[A-Z]+$", tok):
            cod = _codons(tok)
            if cod:
                rule["inframe_positions"] = sorted(set(rule["inframe_positions"]) | set(cod))
                continue
        skipped.append(tok)
    if "truncating_exons" in rule and not rule["classes"]:
        rule["classes"] = ["frameshift", "nonsense"]
    return rule, skipped


def build() -> dict:
    lines = [ln for ln in SRC.read_text().splitlines() if ln and not ln.startswith("#")]
    hdr = lines[0].split("\t")
    genes, not_applied = {}, {}
    for ln in lines[1:]:
        row = dict(zip(hdr, ln.split("\t"), strict=False))
        name = row["gene"].strip()
        rule, skipped = parse_rule(row["rule"])
        sym = SYMBOL.get(name, name)
        if rule.get("truncating_exons") and LEGACY_EXON_SHIFT.get(sym):
            k = LEGACY_EXON_SHIFT[sym]
            rule["table_exons"] = rule["truncating_exons"]
            rule["truncating_exons"] = [e + k for e in rule["truncating_exons"]]
            rule["note"] = (f"the table's exon {rule['table_exons'][0]}-{rule['table_exons'][-1]} counts exons without the 3-base exon 3 that today's RefSeq transcript has; "
                            f"read as exons {rule['truncating_exons'][0]}-{rule['truncating_exons'][-1]}, the last two exons")
        rule["accession"] = row["accession"].strip()
        rule["table_name"] = name
        genes[SYMBOL.get(name, name)] = rule
        if skipped:
            not_applied[SYMBOL.get(name, name)] = skipped
    return {"_meta": {"source": "Bick et al., Nature 2020;586:763-768 (PMID 33057201), Supplementary Table 2, transcribed in docs/evidence/chip/BICK2020-SUPPLEMENTARY-TABLE-2.tsv",
                      "min_vaf": 0.02, "built_by": "tools/builders/build_chip_drivers.py"}, "genes": genes, "not_applied": not_applied}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    doc = build()
    g = doc["genes"]
    print(f"{len(g)} genes; hotspot residues {sum(len(r['hotspots']) for r in g.values())}; truncating rules in {sum(1 for r in g.values() if r['classes'])} genes")
    for gene, toks in doc["not_applied"].items():
        print(f"  not applied in {gene}: {toks}")
    if a.write:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
