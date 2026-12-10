#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Classify every REF_ALT_SWAPPED assertion into a semantic disposition.

WHY NOT JUST SWAP THEM. "Stored REF and ALT look transposed" is a syntactic
observation with at least seven different biological causes, and the remedy
differs for each. Mechanically swapping would corrupt the 151 rows where the
reference base legitimately IS the risk allele, and would silently "fix" a
sibling-ALT error into a different wrong answer.

So each row is classified by the PAIR verifier in core/identity_verify.py,
which reasons about (REF -> ALT) against dbSNP truth plus per-ALT ClinVar
intent -- never single-letter membership, because dbSNP's ALT set is a union of
all submissions and 236 of 651 sites list all three other bases.

The stored PAIR is reconstructed from the two fields of one source: for
snp_database that is (normal_allele, risk_allele). A single letter cannot
distinguish a strand error from a sibling error -- Factor V Leiden degrades
from `strand_representation` to `sibling_alt_error` when only the ALT is
available -- so pairing the fields materially improves the diagnosis.

Offline: reads only the cached dbSNP/ClinVar tables and the reconciliation
table. No network.

    python tools/classify_ref_alt_swaps.py [--report]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.classify_ref_alt_swaps` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.classify_ref_alt_swaps"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "classify_ref_alt_swaps", _sys.modules[__name__])

import argparse
import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from core.identity_verify import PairFinding, Truth, verify  # noqa: E402
from core.variant_identity import SENTINELS  # noqa: E402

RECON = ROOT / "data" / "allele_reconciliation.tsv"
DBSNP = ROOT / "data" / "dbsnp_alleles.tsv"
CLINVAR = ROOT / "data" / "clinvar_named_variants.tsv"
OUT = ROOT / "data" / "ref_alt_swap_classification.tsv"

# PairFinding -> the caller's disposition vocabulary.
DISPOSITION = {
    PairFinding.REF_ALT_SWAPPED: "TRUE_REF_ALT_SWAP",
    PairFinding.REFERENCE_IS_RISK: "REFERENCE_IS_RISK",
    PairFinding.SIBLING_ALT_ERROR: "SIBLING_ALT_ERROR",
    PairFinding.STRAND_REPRESENTATION: "STRAND_REPRESENTATION",
    PairFinding.COORDINATE_MISMATCH: "COORDINATE_ERROR",
    PairFinding.PAIR_EXACT: "REFERENCE_IS_RISK",
    PairFinding.MULTIALLELIC_INTENT_UNKNOWN: "IDENTITY_AMBIGUOUS",
    PairFinding.PALINDROMIC_UNRESOLVABLE: "IDENTITY_AMBIGUOUS",
    PairFinding.SENTINEL: "IDENTITY_AMBIGUOUS",
    PairFinding.INDEL_AS_SINGLE_BASE: "SIBLING_ALT_ERROR",
    PairFinding.ALLELE_EQUALS_REF: "IDENTITY_AMBIGUOUS",
    PairFinding.NOT_A_REGISTERED_PAIR: "IDENTITY_AMBIGUOUS",
    PairFinding.NO_TRUTH: "RETIRE_VARIANT",
}


def _rows(path, **kw):
    with open(path, newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", **kw)


def load_truth() -> dict[str, dict]:
    return {r["rsid"]: r for r in _rows(DBSNP) if r.get("rsid", "").startswith("rs")}


def load_intent() -> dict[tuple[str, str], dict]:
    """Per (rsID, ALT) ClinVar record. Joined on the PAIR, never on rsID.

    Reading this file grouped per-rsID produced 81 bogus sibling findings in an
    earlier pass, because it holds one row per ALT.
    """
    out = {}
    if CLINVAR.exists():
        for r in _rows(CLINVAR):
            if r.get("rsid") and r.get("alt"):
                out[(r["rsid"], r["alt"].upper())] = r
    return out


def _norm(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "", str(s or "")).upper()


def intended_alt_for(rsid: str, label: str, alts: tuple[str, ...],
                     intent: dict) -> tuple[str, str, str]:
    """Which ALT does this row's own label name? Returns (alt, basis, vid).

    Matching is on the ClinVar per-ALT `clinical_name` appearing in the row's
    label. Legacy amino-acid numbering is a CONVENTION, not an error, so a
    numbering-only difference must not be reported as a mismatch -- that
    correction alone cut protein mismatches from 53 to 14 in the audit. This
    function therefore reports no intent rather than a wrong one when the
    names do not match textually.
    """
    lbl = _norm(label)
    if not lbl:
        return ("", "", "")
    for a in alts:
        rec = intent.get((rsid, a.upper()))
        if not rec:
            continue
        cn = _norm(rec.get("clinical_name"))
        if cn and cn in lbl:
            return (a.upper(), "clinvar_per_alt_clinical_name",
                    rec.get("clinvar_variation_id", ""))
    # fall back to a pathogenic/drug-response ALT being the only reported one
    reported = [(a, intent[(rsid, a.upper())])
                for a in alts if (rsid, a.upper()) in intent
                and (intent[(rsid, a.upper())].get("clinical_classification") or "").strip()]
    if len(reported) == 1:
        a, rec = reported[0]
        return (a.upper(), "sole_clinvar_reported_alt",
                rec.get("clinvar_variation_id", ""))
    return ("", "", "")


def build() -> list[dict]:
    """Classify each REF_ALT_SWAPPED assertion on the correct axis.

    THE FINDING THAT SHAPES THIS. All 187 rows are `snp_database.normal_allele`
    -- not one is `risk_allele`. And `normal_allele` has no production
    consumer. So none of these can produce a clinical finding today, and
    routing them through ALT-side logic (which an earlier pass of this script
    did) mislabels 183 of them FALSE_PATHOGENIC.

    Worse, the underlying "defect" is partly a contract ambiguity rather than
    bad data. `normal_allele` is asserted to equal the plus-strand REF by
    tests/unit/test_cftr_panel.py, but in practice it holds the NON-RISK
    allele. For the 151 variants where the reference base legitimately IS the
    risk allele, the non-risk allele IS the alternate -- so `normal_allele`
    holding an ALT is correct and the contract is what is wrong. Deciding that
    contract is a prerequisite to changing any of this data, which is why
    almost nothing here is marked safe for automatic correction.
    """
    truth = load_truth()
    intent = load_intent()
    recon = list(_rows(RECON))
    db = _snp_database()

    targets = [r for r in recon if "REF_ALT_SWAPPED" in (r.get("defect_class") or "")]
    out = []
    for r in targets:
        rsid, src, field = r["rsid"], r["source"], r["field"]
        t = truth.get(rsid)
        e = db.get(rsid, {})
        risk = str(e.get("risk_allele", "") or "").upper()
        norm = str(e.get("normal_allele", "") or "").upper()
        name = str(e.get("name", "") or "")
        gene = str(e.get("gene", "") or r.get("gene_stored", ""))

        tref = (t or {}).get("ref", "").upper()
        alts = tuple(a.upper() for a in (t or {}).get("alts", "").split(",") if a)

        # Per-ALT intent, matched on the row's OWN variant name. The
        # reconciliation table carries no name column, so this comes from
        # snp_database directly -- matching on gene alone yielded LOW
        # confidence for 184 of 187 rows.
        i_alt, i_basis, i_vid = intended_alt_for(rsid, f"{gene} {name}", alts, intent)

        # ── decide the disposition from the PAIR, on the right axis ──
        if t is None or not tref:
            disp, harm, reason = ("RETIRE_VARIANT", "COSMETIC",
                                  "no authoritative GRCh38 placement for this rsID")
        elif field != "normal_allele":
            # Not expected in this population; classify on the ALT axis.
            v = verify(str(r.get("current_value", "")).upper(), _truth_obj(t, alts, i_alt),
                       stored_ref=norm,
                       rare_pathogenic=(r.get("triage_population") == "RARE_PATHOGENIC"))
            disp, harm, reason = (DISPOSITION.get(v.finding, "IDENTITY_AMBIGUOUS"),
                                  v.harm.name, v.reason)
        elif risk == tref and norm in alts:
            # Reference base is the risk allele, alternate is the "normal" one.
            if r.get("triage_population") == "RARE_PATHOGENIC":
                disp, harm, reason = ("TRUE_REF_ALT_SWAP", "FALSE_PATHOGENIC",
                                      f"rare pathogenic row: risk_allele holds the "
                                      f"reference base {tref} and normal_allele holds "
                                      f"the ALT {norm}; the pair is transposed")
            else:
                disp, harm, reason = ("REFERENCE_IS_RISK", "COSMETIC",
                                      f"reference base {tref} is the risk allele and "
                                      f"normal_allele holds the non-risk ALT {norm}; "
                                      f"consistent under a 'non-risk allele' reading "
                                      f"of the field, inconsistent under a "
                                      f"'plus-strand REF' reading -- contract must be "
                                      f"decided before any data change")
        elif norm in alts and risk in alts:
            disp, harm, reason = ("IDENTITY_AMBIGUOUS", "COSMETIC",
                                  f"both fields hold registered ALTs ({norm}, {risk}) "
                                  f"and neither is the REF {tref}; the reference base "
                                  f"appears nowhere, so the pair cannot be recovered "
                                  f"from these two fields alone")
        elif norm not in alts and norm != tref:
            comp = {"A": "T", "T": "A", "C": "G", "G": "C"}.get(norm, "")
            if comp and (comp == tref or comp in alts):
                disp, harm, reason = ("STRAND_REPRESENTATION", "COSMETIC",
                                      f"normal_allele {norm} is not registered but its "
                                      f"complement {comp} is; stored in transcript "
                                      f"orientation")
            else:
                disp, harm, reason = ("IDENTITY_AMBIGUOUS", "COSMETIC",
                                      f"normal_allele {norm} is neither the REF {tref} "
                                      f"nor a registered ALT nor a complement of either")
        else:
            disp, harm, reason = ("IDENTITY_AMBIGUOUS", "COSMETIC",
                                  f"normal_allele {norm} vs REF {tref}, ALTs "
                                  f"{'/'.join(alts)}: no single explanation fits")

        # `normal_allele` has no production consumer, so its harm is bounded
        # regardless of how wrong it is. Any clinical harm at these rsIDs
        # belongs to the paired risk_allele row, which is audited separately.
        if field == "normal_allele" and disp != "TRUE_REF_ALT_SWAP":
            harm = "COSMETIC"

        conf = ("HIGH" if i_basis == "clinvar_per_alt_clinical_name"
                else "MEDIUM" if i_basis else "LOW")
        suggested = tref if disp == "TRUE_REF_ALT_SWAP" else (
            i_alt if disp == "SIBLING_ALT_ERROR" else "")
        # Nothing is auto-correctable while the field contract is undecided.
        safe = "NO"
        out.append({
            "source": src, "rsid": rsid, "gene": gene, "variant_name": name,
            "field": field, "stored_value": str(r.get("current_value", "")).upper(),
            "stored_partner_value": risk if field == "normal_allele" else norm,
            "authoritative_ref": tref, "authoritative_alts": ",".join(alts),
            "n_alts": (t or {}).get("n_alts", ""),
            "intended_alt": i_alt, "intent_basis": i_basis, "clinvar_vid": i_vid,
            "disposition": disp, "confidence": conf, "harm": harm,
            "triage_population": r.get("triage_population", ""),
            "production_consumer": "none" if field == "normal_allele" else "yes",
            "safe_for_automatic_correction": safe,
            "suggested_value": suggested,
            "recommended_action": _action(disp, suggested),
            "note": reason[:300],
        })
    return out


def _snp_database() -> dict:
    import json
    return json.loads((ROOT / "data" / "snp_database.json").read_text())


def _truth_obj(t, alts, intended):
    site_indel = any(len(a) != len(t["ref"]) for a in alts) if alts else False
    return Truth(t["chrom"], int(t["pos_grch38_1based"]), t["ref"].upper(),
                 alts, intended_alt=intended, site_is_indel=site_indel)


def _action(disp: str, suggested: str) -> str:
    return {
        "TRUE_REF_ALT_SWAP": (f"risk_allele must not hold the REF; set it to the "
                              f"intended ALT and put {suggested} in normal_allele"),
        "STRAND_REPRESENTATION": f"replace with plus-strand ALT {suggested}" if suggested else "re-orient to plus strand",
        "SIBLING_ALT_ERROR": f"re-point to intended ALT {suggested}" if suggested else "establish per-ALT intent",
        "REFERENCE_IS_RISK": ("no data change; DEFINE the normal_allele contract "
                              "(plus-strand REF vs non-risk allele) first"),
        "COORDINATE_ERROR": "repair coordinate before judging the allele",
        "IDENTITY_AMBIGUOUS": "leave unresolved; fail closed with reason",
        "RETIRE_VARIANT": "retire or re-point; no authoritative placement",
    }.get(disp, "review")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    rows = build()
    cols = list(rows[0].keys())
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT}: {len(rows)} rows")
    if a.report:
        import collections
        for name, key in (("disposition", "disposition"),
                          ("confidence", "confidence"),
                          ("harm", "harm"),
                          ("safe_for_automatic_correction",
                           "safe_for_automatic_correction")):
            c = collections.Counter(r[key] for r in rows)
            print(f"\n{name}:")
            for k, v in sorted(c.items(), key=lambda kv: -kv[1]):
                print(f"  {v:5d}  {k}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
