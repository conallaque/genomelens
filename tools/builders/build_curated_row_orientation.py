# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which strand each curated row's letters are written on, from dbSNP's plus-strand record: `data/curated_row_orientation.tsv` (P1.1, 2026-11-30).

Every row of `data/snp_database.json` gets one status. Where the letters, the site's population frequencies or the gene's strand settle it, the rule below does
(`classify`); every other row carries a verdict in `VERDICTS`, with its reason, and the build fails if one is missing or no longer needed. Inputs:
- dbSNP's GRCh38 plus-strand alleles (`data/rsid_grch38_coordinates.tsv`)
- allele frequencies (`data/curated_site_frequencies.tsv`)
- for the rows the rule needs it for, the gene's strand from the NCBI Variation API refsnp record (columns `gene_orientation`, `refsnp_bytes`, `refsnp_sha256`)

Usage: python3 -m tools.builders.build_curated_row_orientation [--refsnp DIR]   # DIR holds rsNNN.json records; without it the committed orientation columns are kept
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "curated_row_orientation.tsv"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
COMMON = 0.01          # an allele at or above 1% in the committed snapshot is one people carry

#: status -> what it means (the vocabulary the guard checks)
STATUSES = {
    "verified_plus_letters": "the risk letter is a plus-strand allele of the site and its complement is not, so the row can only be written on the plus strand",
    "verified_plus_frequency": "the risk letter and its complement are both registered alleles, but only the risk letter is carried (1% or more, its complement under 1%; or observed while its complement never is)",
    "verified_plus_gene": "the gene is on the plus strand in dbSNP, where its transcript letters are the plus-strand letters",
    "verified_named_allele": "the gene is on the minus strand and the allele the row names (protein change or sentence) gives the plus-strand letter the row holds",
    "complemented": "the row was written in the transcript's letters at a minus-strand gene; both letters were complemented to the plus strand (2026-11-30)",
    "read_as_plus_unconfirmed": "palindromic or doubly registered letters that tier 1 reads as plus strand; nothing in dbSNP or the row confirms it",
    "estimated_held": "the strand cannot be settled and the owner holds the decision; tier 1 shows the frequency-weighted expected count, labeled Estimated",
    "needs_recuration": "the row's rsID, gene or letters do not fit dbSNP's record; tier 1 shows an estimate, or a calculated 0, with the reason",
    "not_assessable": "no single-letter site to orient (dbSNP places no site, the site is an insertion/deletion, or the row's letters are not single bases)",
}

M = "MANE "
VERDICTS: dict[str, tuple[str, str]] = {
    # palindromic rows at minus-strand genes whose named allele settles them
    "rs1042522": ("verified_named_allele", "TP53 Pro72Arg: the Arg allele is plus C (E-182, 2026-11-29)"),
    "rs1056836": ("verified_named_allele", "CYP1B1 L432V: corrected to the plus strand (E-182, 2026-11-29)"),
    "rs16891982": ("verified_named_allele", "SLC45A2 L374F: corrected to the plus strand (E-182, 2026-11-29)"),
    "rs1801028": ("verified_named_allele", "DRD2 S311C: corrected to the plus strand (E-182, 2026-11-29)"),
    "rs41423247": ("verified_named_allele", "NR3C1 BclI: corrected to the plus strand (E-182, 2026-11-29)"),
    "rs20417": ("verified_named_allele", "PTGS2 -765G>C: corrected to the plus strand (E-182, 2026-11-29); the direction of its claim is held for the owner"),
    "rs713598": ("verified_named_allele", "TAS2R38 A49P: corrected to the plus strand (E-182, 2026-11-29)"),
    "rs334": ("verified_named_allele", M + "NM_000518.5:c.20A>T p.Glu7Val (HbS): the T of the transcript is plus A, the row's risk letter"),
    "rs17580": ("verified_named_allele", M + "NM_000295.5:c.863A>T p.Glu288Val (the S allele, legacy Glu264Val): plus A, the row's risk letter"),
    "rs3743930": ("verified_named_allele", M + "NM_000243.3:c.442G>C p.Glu148Gln: plus G, the row's risk letter"),
    "rs1800546": ("verified_named_allele", M + "NM_000035.4:c.448G>C p.Ala150Pro (legacy A149P): plus G, the row's risk letter"),
    "rs67376798": ("verified_named_allele", M + "NM_000110.4:c.2846A>T p.Asp949Val: plus A, the row's risk letter"),
    "rs1800462": ("verified_named_allele", M + "NM_000367.5:c.238G>C p.Ala80Pro (TPMT*2): plus G, the row's risk letter"),
    "rs1135840": ("verified_named_allele", M + "NM_000106.6:c.1457G>C p.Ser486Thr: the Thr allele is plus G, the row's risk letter"),
    "rs523349": ("complemented", M + "NM_000348.4:c.265C>G p.Leu89Val: the row's sentence counts the Leu allele (\"L variant\"), the transcript's C, which is plus G; "
                 "the row held C (the Val allele) and now holds risk G, normal C (`core/snp_registry.py` already said Leu89 = G)"),
    "rs12934922": ("verified_plus_gene", "BCO1 (the current symbol of BCMO1) is on the plus strand in dbSNP; MANE NM_017429.3:c.801A>T p.Arg267Ser is plus T, the row's risk letter"),
    "rs4073": ("verified_plus_gene", "CXCL8 (the current symbol of IL8) is on the plus strand in dbSNP"),
    "rs2032582": ("verified_named_allele", "ABCB1 G2677T/A at a minus-strand gene: the row's normal C is the transcript's common G only on the plus strand, so the row is plus; risk A is 2677T "
                  "(MANE NM_001348946.2:c.2677T, p.Ser893)"),
    # the author holds these
    "rs1265181": ("verified_named_allele", "PSORS1C3 (renamed from CCHCR1), a palindromic pair at a minus-strand gene: the owner chose the replication's risk C (PMID 27073425; 0.064 in controls, the plus-strand minor allele); flagged uncertain on the row (P1.1c)"),
    "rs2070951": ("complemented", "NR3C2 c.-2G>C: the source paper's G allele (van Leeuwen 2010, PMID 20855654) is coding-strand G, plus-strand C; letters complemented (owner, P1.1c)"),
    # palindromic or doubly registered, read as plus, unconfirmed
    "rs121912745": ("read_as_plus_unconfirmed", "SLC4A1 (re-keyed in RC4a from rs121912747, which dbSNP merged into it, with the carrier panel): the risk letter A and its complement T are both registered ALTs and no frequency is committed"),
    "rs2430561": ("read_as_plus_unconfirmed", "IFNG +874A/T, a palindromic pair at a minus-strand gene; the literature's +874 letters are not tied to a strand in the row"),
    "rs6295": ("read_as_plus_unconfirmed", "HTR1A C(-1019)G, a palindromic pair at a minus-strand gene; promoter position with no MANE letter"),
    "rs1333049": ("read_as_plus_unconfirmed", "9p21 CDKN2B-AS1 region, a palindromic pair with no gene in dbSNP; read as GWAS plus-strand letters"),
    "rs9268839": ("read_as_plus_unconfirmed", "HLA-DRB1 region, a palindromic pair with no gene in dbSNP"),
    "rs524952": ("read_as_plus_unconfirmed", "GJD2 region, a palindromic pair with no gene in dbSNP"),
}
#: rows whose rsID, gene or letters do not fit dbSNP (a curation decision for the author, never inferred here)
RECURATE = {
    "rs2304672": "dbSNP places rs2304672 in PER2 (NM_022817.3:c.-12C>G), not PER3",
    "rs9344026": "TERT/CLPTM1L: the risk letter C is not an allele of the site; its complement is the reference",
}
VERDICTS.update({rs: ("needs_recuration", why) for rs, why in RECURATE.items()})
HEADER = ("rsid", "gene", "risk_allele", "normal_allele", "site", "status", "basis", "gene_orientation", "refsnp_bytes", "refsnp_sha256")


def _site(rsid: str, coords: dict) -> tuple[str, list[str]]:
    c = coords.get(rsid)
    if not c or not c["ref"] or len(c["ref"]) != 1:
        return "", []
    alts = [a for a in c["alt"].split(",") if a]
    return (c["ref"].upper(), [a.upper() for a in alts]) if alts and all(len(a) == 1 for a in alts) else ("", [])


def classify(risk: str, normal: str, ref: str, alts: list[str], freq: dict[str, float], orientation: str) -> tuple[str, str] | None:
    """The rule: a status and its basis, or None when only a verdict can settle the row."""
    risk, normal = risk.strip().upper(), normal.strip().upper()
    if not ref or risk not in COMPLEMENT:
        return "not_assessable", "no single-letter site or no single-letter risk allele"
    site = {ref, *alts}
    comp = COMPLEMENT[risk]
    if risk in site and comp not in site:
        return "verified_plus_letters", f"{risk} is an allele of {ref}>{'/'.join(alts)} and {comp} is not"
    if risk in site and freq:
        fr, fc = freq.get(risk, 0.0), freq.get(comp, 0.0)
        palindromic = {risk, normal} == {comp, COMPLEMENT.get(normal, "")}
        if not palindromic and fr >= COMMON and fc < COMMON:
            return "verified_plus_frequency", f"{risk} at {fr:.3f} and {comp} at {fc:.3f}"
        if not palindromic and fr > 0 and fc == 0:
            return "verified_plus_frequency", f"{risk} is observed ({fr:.2g}) and {comp} never is"
    if risk in site and orientation == "plus":
        return "verified_plus_gene", "the gene is on the plus strand in dbSNP"
    return None


def _orientation(record: dict, gene: str) -> str:
    genes: dict[str, str] = {}
    for a in record.get("primary_snapshot_data", {}).get("allele_annotations", []):
        for asm in a.get("assembly_annotation", []):
            for g in asm.get("genes", []):
                genes[g["locus"]] = g["orientation"]
    name = re.split(r"[\s(/]", gene)[0].upper()
    if name in genes:
        return genes[name]
    return "none" if not genes else ("other gene: " + ",".join(f"{k} {v}" for k, v in sorted(genes.items())))


def build(refsnp: Path | None) -> str:
    sys.path.insert(0, str(ROOT))
    from core.tier1 import _site_frequencies
    db = json.loads((ROOT / "data" / "snp_database.json").read_text())
    lines = [ln.rstrip("\n").split("\t") for ln in (ROOT / "data" / "rsid_grch38_coordinates.tsv").read_text().splitlines()]
    coords = {r[0]: dict(zip(lines[0], r, strict=False)) for r in lines[1:]}
    kept = {}
    if OUT.exists():
        for ln in OUT.read_text().splitlines():
            if ln and not ln.startswith(("#", "rsid\t")):
                p = ln.split("\t")
                kept[p[0]] = p[7:10]
    freqs = _site_frequencies()
    rows, notes = [], []
    for rsid, e in db.items():
        risk, normal = str(e.get("risk_allele") or ""), str(e.get("normal_allele") or "")
        ref, alts = _site(rsid, coords)
        freq = freqs.get(rsid, ("", {}))[1]
        orient = ["", "", ""]
        path = refsnp / f"{rsid}.json" if refsnp else None
        needs = rsid in VERDICTS or classify(risk, normal, ref, alts, freq, "") is None
        if needs and path and path.exists():
            raw = path.read_bytes()
            orient = [_orientation(json.loads(raw), str(e.get("gene") or "")), str(len(raw)), hashlib.sha256(raw).hexdigest()]
        elif needs and rsid in kept:
            orient = kept[rsid]
        ruled = classify(risk, normal, ref, alts, freq, orient[0])
        if rsid in VERDICTS:
            if ruled is not None and ruled[0] != "not_assessable" and VERDICTS[rsid][0] != "needs_recuration":   # a row that does not fit dbSNP is re-curated whatever its strand
                notes.append(f"{rsid}: a verdict is listed but the rule settles it ({ruled[0]})")
            status, basis = VERDICTS[rsid]
        elif ruled is None:
            notes.append(f"{rsid}: no rule settles it and no verdict is listed")
            continue
        else:
            status, basis = ruled
        rows.append([rsid, str(e.get("gene") or ""), risk.upper(), normal.upper(), f"{ref}>{'/'.join(alts)}" if ref else "", status, basis, *orient])
    extra = sorted(set(VERDICTS) - set(db))
    notes += [f"{rs}: a verdict is listed for a row the table no longer has" for rs in extra]
    if notes:
        raise SystemExit("cannot build:\n  " + "\n  ".join(notes))
    head = ["# Strand of each curated row's letters against dbSNP's GRCh38 plus-strand record (P1.1, 2026-11-30): one line per row of data/snp_database.json.",
            "# Built by tools/builders/build_curated_row_orientation.py from data/rsid_grch38_coordinates.tsv (dbSNP alleles), data/curated_site_frequencies.tsv (1000 Genomes phase 3 or gnomAD) and,",
            "# where the rule needs the gene's strand, the NCBI Variation API refsnp record (https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/, read 2026-11-30; bytes and SHA-256 per record).",
            "# Statuses: " + "; ".join(f"{k} = {v}" for k, v in STATUSES.items()),
            "\t".join(HEADER)]
    return "\n".join(head + ["\t".join(r) for r in rows]) + "\n"


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--refsnp", type=Path, default=None)
    ap.add_argument("--check", action="store_true", help="exit 1 if the committed table differs from a rebuild")
    a = ap.parse_args(argv)
    text = build(a.refsnp)
    if a.check:
        return 0 if OUT.exists() and OUT.read_text() == text else 1
    OUT.write_text(text)
    from collections import Counter
    print(Counter(ln.split("\t")[5] for ln in text.splitlines() if ln and not ln.startswith(("#", "rsid\t"))))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
