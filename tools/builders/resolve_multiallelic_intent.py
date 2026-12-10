#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Establish which ALT each multiallelic curated row actually intends.

WHY "CORRECT" WAS NOT CORRECT. The reconciliation audit classed 724 assertions
CORRECT, but a large share earned that only because the stored allele is *a*
registered ALT at a multiallelic site. Since 432 of 643 resolved sites are
multiallelic and dbSNP's ALT set is a union of all submissions -- 236 of 651
sites list all three other bases -- membership carries almost no information.

Two confirmed defects sat in exactly that state while looking correct:
rs17879961 is labeled CHEK2 I157T and stores the allele for p.Ile157Ser;
rs1061472 is labeled K832R and stores the one for p.Lys832Thr. Both are real
registered ALTs, so every membership and orientation check passed.

So this tool asks a different question: does per-ALT evidence name the ALT this
row's own label refers to? Answers are INTENT_CONFIRMED, INTENT_MISMATCH (a
live sibling-ALT defect) or INTENT_UNKNOWN. Absence of evidence yields UNKNOWN,
never a pass -- inferring intent from membership is the very mistake being
corrected.

Joins are on (rsid, alt). Reading data/clinvar_named_variants.tsv grouped by
rsID rather than by ALT produced 81 bogus sibling findings in an earlier pass,
because that file holds one row per ALT.

Offline; reads only the cached tables.

    python tools/resolve_multiallelic_intent.py [--report] [--out PATH]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.resolve_multiallelic_intent` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.resolve_multiallelic_intent"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "resolve_multiallelic_intent", _sys.modules[__name__])

import argparse
import csv
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

RECON = ROOT / "data" / "allele_reconciliation.tsv"
DBSNP = ROOT / "data" / "dbsnp_alleles.tsv"
CLINVAR = ROOT / "data" / "clinvar_named_variants.tsv"
OUT = ROOT / "data" / "multiallelic_intent.tsv"

# Priority order requested: clinical consequence before trait interest.
SEVERITY_BY_FIELD = {
    "pathogenic_allele": ("CARRIER", 1),
    "risk_allele": ("PATHOGENIC_OR_RISK", 2),
    "alt": ("CARRIER", 1),
    "derived": ("RISK_SCORE", 4),
    "normal_allele": ("NO_CONSUMER", 9),
}
TRIAGE_RANK = {"RARE_PATHOGENIC": 0, "UNCERTAIN": 1, "COMMON_GWAS": 2}

AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
       "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
       "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V", "Ter": "X"}


CARRIER_COORDS = ROOT / "data" / "carrier_coordinates.tsv"


# ── indel sites: is the stored allele THE ClinVar-named ALT? ───────────────
#
# An indel has several valid spellings, and they do not share a REF anchor: 185delAG is `ACT>A` at 43124027 in the carrier coordinate table (left-aligned
# with one anchor base) and `CTCT>CT` at 43124028 in dbSNP and ClinVar (SPDI form, no anchor). Comparing ALT strings across the two says nothing, which is why
# every indel row used to be INTENT_UNKNOWN. Whether two spellings are the SAME EDIT can be decided from the two records alone, with no reference file: lay the
# two REF spans on one window (they must overlap and agree where they overlap), apply each ALT, and compare the resulting sequence. Equal results are the same
# haplotype, so the same variant however it is anchored; different results are different variants (the sibling ALT 185delAG shares its site with, `CTCTCT`, a
# duplication, comes out different).

def same_indel_event(a: tuple, b: tuple) -> bool | None:
    """True/False: two (chrom, 1-based pos, ref, alt) records are / are not the same edit. None: the records cannot decide it.

    None (never a guess) when the contigs differ, a base is not A/C/G/T (a "-" or symbolic allele), the two REF spans do not overlap, or the two REFs
    disagree about a base they share, because a window the records do not fully determine proves nothing.
    """
    (c1, p1, r1, x1), (c2, p2, r2, x2) = a, b
    if str(c1).lower().removeprefix("chr") != str(c2).lower().removeprefix("chr"):
        return None
    r1, x1, r2, x2 = (str(v).upper() for v in (r1, x1, r2, x2))
    if not all(v and not set(v) - set("ACGT") for v in (r1, x1, r2, x2)):
        return None
    p1, p2 = int(p1), int(p2)
    if p1 + len(r1) <= p2 or p2 + len(r2) <= p1:
        return None
    lo, hi = min(p1, p2), max(p1 + len(r1), p2 + len(r2))
    window: list[str | None] = [None] * (hi - lo)
    for p, r in ((p1, r1), (p2, r2)):
        for i, base in enumerate(r):
            if window[p - lo + i] not in (None, base):
                return None
            window[p - lo + i] = base
    ref = "".join(base or "" for base in window)

    def edited(p: int, r: str, x: str) -> str:
        return ref[:p - lo] + x + ref[p - lo + len(r):]

    return edited(p1, r1, x1) == edited(p2, r2, x2)


def _direction(ref: str, alt: str) -> int:
    """-1 when the allele is shorter than the reference (a deletion), +1 when longer, 0 for a substitution."""
    return (len(alt) > len(ref)) - (len(alt) < len(ref))


def label_direction(label: str) -> int:
    """What a row's own name says about the change: -1 deletion (185delAG, F508del), +1 insertion or duplication (5382insC, c.35dup), 0 when it does not say.

    The keyword must follow a digit, as every legacy and HGVS indel name has it, so an ordinary word that happens to contain "ins" is not read as one.
    """
    m = re.search(r"\d(delins|del|ins|dup)", str(label or ""), re.I)
    return {"del": -1, "ins": 1, "dup": 1}.get(m.group(1).lower(), 0) if m else 0


def _carrier_coordinates() -> dict[str, tuple]:
    out: dict[str, tuple] = {}
    if CARRIER_COORDS.exists():
        with open(CARRIER_COORDS, newline="") as f:
            for parts in csv.reader((ln for ln in f if not ln.startswith("#")), delimiter="\t"):
                if len(parts) >= 5 and parts[0].startswith("rs") and parts[2].isdigit():
                    out[parts[0]] = (parts[1], int(parts[2]), parts[3].upper(), parts[4].upper())
    return out


def _panel_labels() -> dict[str, str]:
    from core.carrier_variants import CARRIER_VARIANTS
    return {e["rsid"]: str(e.get("variant") or "") for e in CARRIER_VARIANTS if e.get("rsid")}


def indel_evidence(*, rsid: str, source: str, field: str, stored: str, stored_ref: str, label: str, ref: str, alts: tuple, named: list[dict],
                   coords: dict[str, tuple]) -> tuple[dict | None, str]:
    """(the ClinVar-named record this row's stored allele IS, basis) at an indel site; (None, "") when nothing establishes it.

    ref and alts are the site's as dbSNP has them; `named` = this rsID's rows of data/clinvar_named_variants.tsv (one per ALT, in the same spelling as dbSNP).

      clinvar_indel_same_event      the stored allele has coordinates (the carrier coordinate table) and, laid against exactly ONE named ClinVar ALT, is the same edit
      clinvar_indel_type_unique_alt the stored allele is a bare "DEL" or "INS" and the site has exactly ONE ALT of that direction, that ALT has a named ClinVar
                                    record, AND the rsID's own coordinate row independently resolves to that same record. A bare type names no allele by itself,
                                    so it is only as good as the coordinate that backs it; "INDEL" says no direction and never resolves

    Either way, a row whose own name says deletion cannot resolve to a duplication (or the reverse): that is a contradiction, left unresolved rather than
    averaged away.
    """
    records = [r for r in named if r.get("clinvar_variation_id") and (r.get("alt") or "").upper() in alts]

    def resolve_coordinate() -> dict | None:
        c = coords.get(rsid)
        if not c:
            return None
        hits = [r for r in records if same_indel_event(c, (r["chrom"], int(r["pos_grch38_1based"]), r["ref"], r["alt"])) is True]
        return hits[0] if len(hits) == 1 else None

    hit, basis = None, ""
    if source == "carrier_coordinates" and field == "alt":
        c = coords.get(rsid)
        if c and c[3] == stored.upper() and c[2] == (stored_ref or "").upper():
            hit, basis = resolve_coordinate(), "clinvar_indel_same_event"
    elif field in ("pathogenic_allele", "risk_allele") and stored.upper() in ("DEL", "INS"):
        want = -1 if stored.upper() == "DEL" else 1
        same_way = [a for a in alts if _direction(ref, a) == want]
        if len(same_way) == 1:
            backed = resolve_coordinate()
            if backed and (backed["alt"] or "").upper() == same_way[0] and _direction(backed["ref"], backed["alt"]) == want:
                hit, basis = backed, "clinvar_indel_type_unique_alt"
    if hit is None:
        return None, ""
    said = label_direction(label)
    if said and said != _direction(hit["ref"], hit["alt"]):
        return None, ""
    return hit, basis


def _rows(p):
    with open(p, newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def _norm(s):
    """Normalize a variant label WITHOUT collapsing a synonymous marker.

    Stripping every non-alphanumeric character makes `H1069=` become `H1069`,
    which then substring-matches `H1069Q` -- so a synonymous, likely-benign
    sibling was accepted as the intended allele of a PATHOGENIC missense row.
    On rs76151636 (ATP7B H1069Q, Wilson disease) that declared a genuinely
    wrong carrier_coordinates row correct: a false negative on a pathogenic
    variant, produced by the validator itself.

    `=` is therefore preserved as the token SYN so the two names cannot
    collide.
    """
    t = str(s or "").replace("=", "SYN")
    return re.sub(r"[^A-Za-z0-9]", "", t).upper()


def _label_tokens(name: str) -> set[str]:
    """Candidate variant tokens inside a curated label, as whole tokens.

    A label like "Z allele (Glu342Lys)" or "*3B (G460A)" carries its variant
    name as a discrete token, so tokenizing and comparing exactly avoids the
    prefix collisions that substring matching invites.
    """
    n = str(name or "").replace("=", "SYN")
    parts = re.split(r"[^A-Za-z0-9]+", n)
    toks = {p.upper() for p in parts if p}
    toks.add(_norm(name))
    return toks


def short_protein(hgvs_p: str) -> str:
    """p.Val726Ala -> V726A, so a curated legacy label can be compared.

    Numbering is NOT reconciled here. Legacy codon numbering is a convention
    (G6PD V68M == V98M, F5 R506Q == R534Q), and treating a numbering
    difference as a mismatch inflated protein mismatches from 14 to 53 in an
    earlier pass. So a numbering-only difference produces no match and the row
    is reported UNKNOWN rather than as a defect.
    """
    m = re.match(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter)", str(hgvs_p or ""))
    if not m:
        return ""
    a, n, b = m.groups()
    if a not in AA3 or b not in AA3:
        return ""
    return f"{AA3[a]}{n}{AA3[b]}"


# ── what kind of evidence a row's own nomenclature demands ─────────────────
#
# The first version of this resolver filtered ClinVar records by pathogenicity:
# benign-only assertions were refused as intent evidence. That is
# CONCEPTUALLY WRONG and was nearly catastrophic. PGx relevance and
# pathogenicity are independent axes, and ClinVar records them SEPARATELY:
#
#   rs1800460  ClinVar 37126  c.460G>A (p.Ala154Thr)  Benign/Likely benign
#              ClinVar 12722  TPMT*3A                 drug response
#   rs3892097  ClinVar 16889  CYP2D6*4                Likely benign; drug response
#
# So the coding record for a real, clinically actionable star allele is benign,
# and the pathogenicity filter suppressed intent for exactly the rows that
# needed it. Both survived only by accident -- TPMT on a trailing "other"
# token, CYP2D6 on "drug response". A star allele classified purely "Benign"
# would have been silently dropped.
#
# The principled discriminator is the ROW'S OWN NAME, which declares what kind
# of variant it means and therefore what evidence can identify it. Nothing
# below consults pathogenicity.

CODING_TOKEN = re.compile(r"\b(?:c\.)?(\d+)([ACGT])\s*>\s*([ACGT])\b", re.I)
LEGACY_CODING = re.compile(r"\b([ACGT])(\d+)([ACGT])\b")
PROTEIN_TOKEN = re.compile(r"\b([A-Z])(\d+)([A-Z])\b")
STAR_TOKEN = re.compile(r"\*\d+[A-Z]?\b")


def name_demands(name: str) -> str:
    """What evidence identifies the variant this row's name refers to.

    coding  -- the name states a nucleotide substitution (G460A, c.1846G>A)
    protein -- the name states an amino-acid substitution (V726A, I157T)
    star    -- the name states a pharmacogenomic haplotype (*4, *3B)
    none    -- a bare tag or rsID; molecular intent is NOT declared, so no
               single ClinVar record can be assumed to be the one meant
    """
    n = str(name or "")
    if STAR_TOKEN.search(n):
        return "star"
    if CODING_TOKEN.search(n) or LEGACY_CODING.search(n):
        return "coding"
    if PROTEIN_TOKEN.search(n):
        return "protein"
    return "none"


def coding_change_of(hgvs_c: str) -> tuple[str, str] | None:
    """(ref_base, alt_base) of a coding substitution, e.g. c.460G>A -> (G, A)."""
    m = re.search(r"(\d+)([ACGT])\s*>\s*([ACGT])", str(hgvs_c or ""), re.I)
    return (m.group(2).upper(), m.group(3).upper()) if m else None


def coding_matches_name(name: str, hgvs_c: str) -> bool:
    """Does the row's own coding nomenclature match this record's HGVS c.?

    Accepts both orders the literature uses: TPMT "*3B (G460A)" writes the
    position between the bases, while HGVS writes c.460G>A. Position and both
    bases must agree, so this cannot match a different substitution.
    """
    cc = coding_change_of(hgvs_c)
    if not cc:
        return False
    m = re.search(r"(\d+)", str(hgvs_c))
    pos = m.group(1) if m else ""
    for rx in (CODING_TOKEN, LEGACY_CODING):
        for hit in rx.finditer(str(name or "")):
            g = hit.groups()
            if rx is CODING_TOKEN:
                p, a, b = g[0], g[1].upper(), g[2].upper()
            else:
                a, p, b = g[0].upper(), g[1], g[2].upper()
            if p == pos and (a, b) == cc:
                return True
    return False


def build():
    truth = {r["rsid"]: r for r in _rows(DBSNP) if r["rsid"].startswith("rs")}
    per_alt: dict[str, list[dict]] = {}
    if CLINVAR.exists():
        for r in _rows(CLINVAR):
            if r.get("rsid"):
                per_alt.setdefault(r["rsid"], []).append(r)
    db = json.loads((ROOT / "data" / "snp_database.json").read_text())
    coords, labels = _carrier_coordinates(), _panel_labels()

    out = []
    for r in _rows(RECON):
        if "CORRECT" not in (r.get("defect_class") or ""):
            continue
        n_alts = r.get("n_alts") or "0"
        if not n_alts.isdigit() or int(n_alts) <= 1:
            continue
        rsid, field = r["rsid"], r["field"]
        t = truth.get(rsid, {})
        stored = (r.get("current_value") or "").upper()
        e = db.get(rsid, {})
        name = str(e.get("name", "") or "")
        if r["source"] in ("carrier", "carrier_coordinates") and labels.get(rsid):
            # A carrier row is the carrier panel's entry and a carrier-coordinate row is the coordinate table's ALT for that same entry; neither has a name of its own, so both are read under the panel's
            # own label for the variant ("G542X"), not under whatever snp_database.json happens to call the rsID (ledger E-057). Most carrier rsIDs have no snp_database entry and so had no name at all,
            # which left every SNV carrier entry with nothing to match a per-ALT ClinVar record against; rs5030849 (PAH R261Q) took the name "IVS12+1G>A" from the other table. The indel step already read the label.
            name = labels[rsid]
        gene = str(e.get("gene", "") or r.get("gene_stored", ""))
        alts = tuple(a.upper() for a in (t.get("alts", "") or "").split(",") if a)
        recs = per_alt.get(rsid, [])

        intended, basis, vid, hp_int = "", "", "", ""
        lbl = _norm(name)
        _indel_site = bool(alts) and any(len(a) != len(t.get("ref", "") or "")
                                         for a in alts)
        # 1. per-ALT ClinVar record whose own short protein name is in the label
        for rec in recs:
            if _indel_site:
                break          # ALT strings are not comparable across anchors
            # EXACT token equality, not substring containment. `H1069` is a
            # prefix of `H1069Q`, so a containment test lets a synonymous
            # sibling impersonate a missense target.
            sp = short_protein(rec.get("hgvs_p", "")) or _norm(rec.get("clinical_name"))
            if sp and _norm(sp) and _norm(sp) in _label_tokens(name):
                intended = (rec.get("alt") or "").upper()
                basis = "clinvar_per_alt_protein_name"
                vid = rec.get("clinvar_variation_id", "")
                hp_int = rec.get("hgvs_p", "")
                break
        # 2. evidence appropriate to what the row's own name declares.
        #
        # Never filtered on pathogenicity -- see name_demands() for why that
        # was wrong. A star-allele row is identified by a PGx assertion or by
        # its coding change; a bare tag declares no molecular intent and so
        # cannot be resolved from a sole sibling record at all.
        demands = name_demands(name)
        if not intended and not _indel_site:
            if demands == "coding":
                for rec in recs:
                    if coding_matches_name(name, rec.get("hgvs_c", "")):
                        intended = (rec.get("alt") or "").upper()
                        basis = "coding_change_named_by_row"
                        vid = rec.get("clinvar_variation_id", "")
                        hp_int = rec.get("hgvs_p", "")
                        break
            elif demands == "star":
                # A star allele is a haplotype, so the identifying record is
                # either the coding change the row names or an explicit
                # pharmacogenomic assertion at that ALT.
                for rec in recs:
                    if coding_matches_name(name, rec.get("hgvs_c", "")):
                        intended = (rec.get("alt") or "").upper()
                        basis = "coding_change_named_by_row"
                        vid = rec.get("clinvar_variation_id", "")
                        hp_int = rec.get("hgvs_p", "")
                        break
                if not intended:
                    # A pharmacogenomic assertion identifies the ALT ONLY when
                    # no sibling is independently documented. Otherwise the
                    # star allele's defining coding change decides, and that
                    # definition is external knowledge which neither the row
                    # name nor a per-ALT join supplies.
                    #
                    # rs4244285 is the case that forced this. CYP2C19 *2 is
                    # canonically c.681G>A, so the stored 'A' is correct -- but
                    # ClinVar attaches "drug response" to the T allele
                    # (c.681G>T) and labels the real *2 record "Likely benign;
                    # other". A sole-assertion rule therefore declared the
                    # correct row a defect. Where two ALTs are both
                    # documented, intent is genuinely unresolved.
                    documented = [x for x in recs
                                  if (x.get("hgvs_c") or x.get("hgvs_p")
                                      or x.get("clinical_classification"))]
                    pgx = [x for x in recs
                           if "drug response" in
                           (x.get("clinical_classification") or "").lower()]
                    if len(pgx) == 1 and len(documented) == 1:
                        intended = (pgx[0].get("alt") or "").upper()
                        basis = "sole_documented_pharmacogenomic_alt"
                        vid = pgx[0].get("clinvar_variation_id", "")
                        hp_int = pgx[0].get("hgvs_p", "")
                    elif len(pgx) >= 1:
                        basis = ("star_allele_definition_not_derivable:"
                                 f"{len(documented)}_documented_alts")
            # demands == "none": a bare tag or rsID-named row. Deliberately
            # unresolvable from siblings -- rs1051730 is a nicotine-dependence
            # tag whose only record is a synonymous p.Tyr215=, and treating
            # that as "the intended allele" made the real stored allele look
            # like a defect.

        # 3. an indel site. The ALT strings are not comparable across anchors (see same_indel_event), but the stored allele can still BE one of the named
        #    ClinVar ALTs: the same edit, or a bare DEL/INS the site gives to exactly one ALT and the rsID's own coordinate backs.
        indel_hit = False
        if _indel_site and not intended and field != "normal_allele":
            hit, how = indel_evidence(rsid=rsid, source=r["source"], field=field, stored=stored, stored_ref=r.get("current_ref_stored", ""),
                                      label=name or labels.get(rsid, ""), ref=t.get("ref", "") or "", alts=alts, named=recs, coords=coords)
            if hit:
                indel_hit, intended, basis = True, (hit.get("alt") or "").upper(), how
                vid, hp_int = hit.get("clinvar_variation_id", ""), hit.get("hgvs_p", "")

        hp_stored = hp_int if indel_hit else next((x.get("hgvs_p", "") for x in recs
                                                   if (x.get("alt") or "").upper() == stored), "")

        # `normal_allele` is a REF-axis field: contractually it holds the
        # plus-strand reference base, not a target ALT. Comparing it against
        # `intended_alt` is a category error, and it manufactured 15 spurious
        # INTENT_MISMATCH rows -- e.g. CYP2C9 *3, whose risk_allele is
        # correctly 'C' while its normal_allele 'A' was reported as a mismatch
        # against that same 'C'. Those rows are marked not-applicable so the
        # table cannot be read as claiming a defect.
        if field == "normal_allele":
            status = "INTENT_NOT_APPLICABLE"
            basis = basis or "ref_axis_field_not_an_alt_target"
        elif not intended:
            status = "INTENT_UNKNOWN"
            if _indel_site and not basis:
                basis = "indel_site_alt_strings_not_comparable"
            elif not basis:
                basis = f"no_evidence_for_{name_demands(name)}_named_row"
        elif intended == stored or indel_hit:
            status = "INTENT_CONFIRMED"
        else:
            status = "INTENT_MISMATCH"

        cls, rank = SEVERITY_BY_FIELD.get(field, ("UNKNOWN", 5))
        if status == "INTENT_NOT_APPLICABLE":
            intended = ""      # nothing was being asked of this field
        _strong = ("clinvar_per_alt_protein_name", "coding_change_named_by_row")
        _weak_prefixes = ("no_evidence_for_", "indel_site_",
                          "star_allele_definition_not_derivable")
        if basis in _strong:
            conf = "HIGH"
        elif not basis or basis.startswith(_weak_prefixes):
            conf = "LOW"
        else:
            conf = "MEDIUM"
        out.append({
            "source": r["source"], "rsid": rsid, "gene": gene,
            "variant_name": name, "field": field, "stored_allele": stored,
            "authoritative_ref": t.get("ref", ""),
            "authoritative_alts": ",".join(alts), "n_alts": n_alts,
            "intended_alt": intended, "intent_basis": basis,
            "hgvs_p_for_stored": hp_stored, "hgvs_p_for_intended": hp_int,
            "clinvar_vid_for_intended": vid,
            "intent_status": status, "confidence": conf,
            "finding_class": cls,
            "triage_population": r.get("triage_population", ""),
            "priority": rank * 10 + TRIAGE_RANK.get(r.get("triage_population"), 3),
            "identity_status": ("IDENTITY_VERIFIED" if status == "INTENT_CONFIRMED"
                                else "IDENTITY_CONFLICT" if status == "INTENT_MISMATCH"
                                else "IDENTITY_PARTIAL"),
            "recommended_action": (
                "none; per-ALT intent confirmed" if status == "INTENT_CONFIRMED"
                else f"re-point to {intended}" if status == "INTENT_MISMATCH"
                else "n/a; REF-axis field, no ALT target"
                if status == "INTENT_NOT_APPLICABLE"
                else "fail closed; per-ALT evidence needed"),
        })
    out.sort(key=lambda x: (x["priority"], x["rsid"]))
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--out", type=Path, default=OUT, help="where to write the table (default: the committed one)")
    a = ap.parse_args()
    rows = build()
    # "\n", not the csv default "\r\n": the committed table has LF line endings, and a rerun must reproduce it
    # byte for byte.
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {a.out}: {len(rows)} rows")
    if a.report:
        import collections
        live = [r for r in rows if r["field"] != "normal_allele"]
        print(f"\nclinically live rows (excluding normal_allele): {len(live)}")
        for label, subset in (("ALL", rows), ("LIVE", live)):
            print(f"\n{label} intent_status:")
            for k, v in collections.Counter(r["intent_status"] for r in subset).most_common():
                print(f"  {v:5d}  {k}")
        print("\nLIVE confidence:")
        for k, v in collections.Counter(r["confidence"] for r in live).most_common():
            print(f"  {v:5d}  {k}")
        mism = [r for r in live if r["intent_status"] == "INTENT_MISMATCH"]
        print(f"\nINTENT_MISMATCH on a live field: {len(mism)}")
        for r in mism:
            print(f"  {r['rsid']:13s} {r['gene']:9s} {r['variant_name'][:16]:18s} "
                  f"{r['field']:18s} stored={r['stored_allele']} "
                  f"({r['hgvs_p_for_stored'] or '?'}) -> intended={r['intended_alt']} "
                  f"({r['hgvs_p_for_intended'] or '?'})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
