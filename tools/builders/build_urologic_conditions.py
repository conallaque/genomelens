# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the urologic conditions of the gene-detection registry from the authored readings and the urologic evidence table.

    python3 -m tools.build_urologic_conditions            # rewrite data/gene_detection/conditions.json (urologic entries only) and data/urologic/section.json
    python3 -m tools.build_urologic_conditions --check    # exit 1 if either file differs from what the readings would produce
    python3 -m tools.build_urologic_conditions --lenient  # skip a reading that does not pass the checker yet (work in progress)

Inputs: `data/urologic/readings/uro_*.json` (the authored, source-checked text and variant filters; see tools/uro_readings.py) and
`data/urologic/gene_disease_evidence.json` (the pre-registered evidence table). Routing is derived from the table by code, never typed:
  AD   one pathogenic variant (or two copies) is consistent with the condition;
  AR   two copies = consistent; two different variants = "may lie on different copies"; one = carrier (insufficient);
  XL   a hemizygous male and a heterozygous female are read separately;
  any other inheritance code names its own readings, each with `when`;
  DOSAGE records are not-assessed entries (the screen reads small variants only).
Every condition is `rules_only` (a pathogenic variant no reading covers is listed, never headlined) and sits in the report section "urologic".
The existing conditions of the registry are carried over untouched.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_urologic_conditions` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_urologic_conditions"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_urologic_conditions", _sys.modules[__name__])

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from tools.builders import uro_readings as U  # noqa: E402

CONDITIONS = ROOT / "data" / "gene_detection" / "conditions.json"
SECTION = ROOT / "data" / "urologic" / "section.json"
SECTION_ID = "urologic"
#: share of the coding exons that must be vouched at adequate depth before a clean negative is printed (when the file shows reference blocks or a callable mask)
MIN_EXON_FRACTION = 0.9
INHERITANCE_WORDS = {"AD": "autosomal dominant", "AR": "autosomal recessive", "XL": "X-linked", "complex": "complex (see the readings)"}
CATEGORY_NAMES = {
    "A": "Structural and developmental (kidney and urinary tract)", "B": "Functional bladder", "C": "Neuro-urologic",
    "D": "Syndromic (urinary involvement is one feature)", "F": "Kidney stones, nephrocalcinosis and renal tubular disease",
    "G": "Hereditary predisposition to urologic cancer",
}
#: existing registry conditions that already read genes of the urologic framework: the section points to them rather than repeating them
SEE_ALSO = (
    ("alport_col4", "Alport syndrome and related COL4A3, COL4A4 and COL4A5 kidney disease"),
    ("adpkd", "Autosomal dominant polycystic kidney disease (PKD1, PKD2)"),
    ("apol1_nephropathy", "APOL1 kidney-disease risk genotype"),
    ("hboc_brca2", "BRCA2 (prostate and other cancer risk)"),
    ("lynch", "Lynch syndrome (urothelial and other cancer risk)"),
    ("mody", "Monogenic diabetes (HNF1A and related genes)"),
)


def plain_name(disease: str) -> str:
    """A reader-facing name for an evidence-table condition: the table's label with its research shorthand (a parenthetical with gene, inheritance code or notes, and
    anything after a dash) cut off. The full label stays in the evidence table; this is only what the page prints."""
    head = re.split(r" \(| - | – | — |; ", disease.strip())[0].strip(" ,;")
    return head if len(head) >= 10 else disease.strip()[:90]


def _pmids(claims: list[str], rows: dict) -> list[str]:
    out: list[str] = []
    for c in claims:
        p = (rows.get(c, {}).get("source_pmid") or "").strip()
        if p and p not in out:
            out.append(p)
    return out


def _sourced(obj: dict | None, rows: dict) -> dict | None:
    if obj is None:
        return None
    out = {"text": obj["text"], "claims": list(obj["claims"]), "pmids": _pmids(obj["claims"], rows)}
    if obj.get("population"):
        out["population"] = obj["population"]
    return out


#: the plain word for each variant class a filter may name; the sentence a reader sees is built from the classes the filter really contains, so it can
#: never claim more (or less) than the filter does
_CLASS_WORDS = (
    (("frameshift_variant",), "frameshift"), (("stop_gained",), "stop-gain"), (("splice_donor_variant", "splice_acceptor_variant"), "splice-site"),
    (("start_lost",), "start-loss"), (("stop_lost",), "stop-loss"), (("missense_variant",), "missense"),
    (("inframe_deletion", "inframe_insertion"), "in-frame deletion or insertion"), (("protein_altering_variant",), "protein-altering"),
)


def _words(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def _filter_sentence(vf: dict, gene: str, short: str) -> str | None:
    """The sentence that tells a reader which variants of the gene this screen reads as the condition, built from the filter itself."""
    basis = vf["basis"]
    cons = set(vf.get("consequence_in") or [])
    if basis in ("lof_only", "missense_only"):
        names = [w for keys, w in _CLASS_WORDS if cons & set(keys)]
        return f"This screen reads only {_words(names)} variants of {gene} as {short}."
    if basis == "allowlist":
        return f"This screen reads only a defined list of variants of {gene} as {short}."
    if basis == "trait_gated":
        extra = f", of the kinds {_words([w for keys, w in _CLASS_WORDS if cons & set(keys)])}" if cons else ""
        return f"This screen reads only variants that ClinVar files under this condition as {short}{extra}."
    return None


def deletions_not_assessed(rec: dict) -> bool:
    """True when a clean small-variant result must never read as a clean result for the condition (PREREGISTRATION section 7).

    That is when a large share of causal alleles are deletions or rearrangements (cnv_dominant true), and also when the share is UNKNOWN: "no cohort figure was
    found" is not "deletions are rare", and a missing figure downgrades the result, it never rounds it up. Only a cohort that shows deletions are rare (false) earns
    the clean sentence. (The dossiers agree: PBX1, NFIA and WFS1 say to treat none-detected as not-assessed; CYP7B1 to treat the share as unknown.)"""
    return rec.get("cnv_dominant") in ("true", "unknown")


def _moderate(text: str, rec: dict) -> str:
    """PREREGISTRATION section 3: a finding on MODERATE evidence is labeled "moderate evidence" in its text. Applied here, once, for every reading, so it never
    depends on each author remembering it; a headline that already says so is left alone."""
    if rec["validity"] != "MODERATE" or "moderate evidence" in text.lower():
        return text
    return text[:-1] + " (moderate evidence)." if text.endswith(".") else text + " (moderate evidence)"


def _rule(cid: str, key: str, rd: dict, requires: list, excludes: list, rows: dict, counts: bool, sex: str | None = None, rec: dict | None = None) -> dict:
    headline = _moderate(rd["headline"], rec) if rec is not None and rd["state"] in ("affected", "risk") else rd["headline"]
    rule = {"id": f"{cid}_{key}", "title": rd["title"], "state": rd["state"], "headline": headline, "counts_as_detected": counts,
            "text": rd["text"], "requires": requires, "excludes": excludes, "claims": list(rd["claims"]), "pmids": _pmids(rd["claims"], rows)}
    if sex:
        rule["sex"] = sex
    return rule


def _without_phase_limit(text: str) -> str | None:
    """The authored two-variant text without its sentence that says a file cannot show which copy each variant is on (None when there is no such sentence, or
    nothing else is left): used when the file's own phasing does show it."""
    sents = U._sentences(text)
    keep = [s for s in sents if not (U.PHASE_TOPIC.search(s) and U.PHASE_LIMIT.search(s))]
    return " ".join(keep) if keep and len(keep) < len(sents) else None


def inheritance_words(rec: dict) -> str:
    """The inheritance a reader sees: the record's own `inheritance_label` where it names one (SLC7A9: recessive in ClinGen, semidominant in Orphanet,
    E-342), else the plain words for its engine class. The genotype rules always follow the class, never this label."""
    return rec.get("inheritance_label") or INHERITANCE_WORDS.get(U.inheritance_class(rec["inheritance"]), str(rec["inheritance"]))

def rules_for(cid: str, rec: dict, rd_all: dict, vf: dict, rows: dict, short: str = "") -> list[dict]:
    gene = rec["gene"].split()[0]
    req = lambda zyg, count=None: U.requirement(vf, gene, zyg, count)  # noqa: E731
    phased = lambda zyg, count=None: dict(req(zyg, count), phase_aware=True)  # noqa: E731
    inh = U.inheritance_class(rec["inheritance"])
    rules: list[dict] = []
    def when_rule(key: str, rd: dict, homo: dict | None) -> dict:
        """A reading that names its own `when` (zygosity, and optionally the sex of the file): the exclusions are derived, so a person is never given two
        contradictory readings: two copies and two different variants outrank one copy."""
        w = rd["when"]
        z = w["zygosity"]
        counts = bool(rd.get("counts_as_detected", rd["state"] in ("affected", "risk")))
        sex = w.get("sex")
        if z == "homozygous":
            rule = _rule(cid, key, rd, [req("homozygous")], [], rows, counts, sex=sex, rec=rec)
        elif z == "two_variants":
            rule = _rule(cid, key, rd, [phased("heterozygous", 2)], [req("homozygous")], rows, counts, sex=sex, rec=rec)
            rule["headline_phased"] = _moderate(f"Two different pathogenic {gene} variants were found, one on each copy of the gene, consistent with {short or gene}.", rec)
            rule["state_phased"] = (homo or rd)["state"]
            stripped = _without_phase_limit(rd["text"])
            if stripped:
                rule["text_phased"] = stripped
        elif z == "heterozygous":
            rule = _rule(cid, key, rd, [phased("heterozygous", 1)], [phased("heterozygous", 2), req("homozygous")], rows, counts, sex=sex, rec=rec)
        else:                                                       # hemizygous
            rule = _rule(cid, key, rd, [req(z)], [], rows, counts, sex=sex, rec=rec)
        return rule

    if inh == "AD":
        # A dominant condition whose feature belongs to one sex (HOXB13: prostate cancer) says so in `affected.when.sex`, and must also name what a file of the other
        # sex is told: a further reading with its own `when`.
        rules.append(_rule(cid, "affected", rd_all["affected"], [req(["heterozygous", "homozygous"])], [], rows, True,
                           sex=(rd_all["affected"].get("when") or {}).get("sex"), rec=rec))
        for key, rd in rd_all.items():
            if key != "affected":
                rules.append(when_rule(key, rd, rd_all["affected"]))
    elif inh == "AR":
        rules.append(_rule(cid, "homozygous", rd_all["affected"], [req("homozygous")], [], rows, True, rec=rec))
        # The two-variant and one-variant readings count COPIES of the gene (`phase_aware`): where the file's phasing puts two variants on different copies, both
        # copies carry a variant (the same state as two copies of one variant); where a read-backed phase set puts them on ONE copy, the other copy is intact
        # and the carrier reading applies. Without phase information nothing changes: two variants "may lie on different copies".
        bi = _rule(cid, "biallelic", rd_all["biallelic_possible"], [phased("heterozygous", 2)], [req("homozygous")], rows, True, rec=rec)
        bi["headline_phased"] = _moderate(f"Two different pathogenic {gene} variants were found, one on each copy of the gene, consistent with {short or gene}.", rec)
        bi["state_phased"] = rd_all["affected"]["state"]
        stripped = _without_phase_limit(rd_all["biallelic_possible"]["text"])
        if stripped:
            bi["text_phased"] = stripped
        rules.append(bi)
        rules.append(_rule(cid, "carrier", rd_all["carrier"], [phased("heterozygous", 1)], [phased("heterozygous", 2), req("homozygous")], rows, False, rec=rec))
    elif inh == "XL":
        rules.append(_rule(cid, "male", rd_all["male"], [req("hemizygous")], [], rows, True, sex="male", rec=rec))
        rules.append(_rule(cid, "female", rd_all["female"], [req(["heterozygous", "homozygous"])], [], rows, True, sex="female", rec=rec))
    else:
        # A condition whose inheritance is not simply dominant, recessive or X-linked (a sex-limited or incompletely penetrant pattern) names its own readings, each
        # with a `when` (see when_rule above).
        homo = next((rd for rd in rd_all.values() if rd["when"]["zygosity"] == "homozygous"), None)
        for key, rd in rd_all.items():
            rules.append(when_rule(key, rd, homo))
    return rules


def condition_entry(rd: dict, rec: dict) -> dict:
    rows = U.evidence_rows(rec["dossier"])
    gene = rec["gene"].split()[0]
    vf = rd["variant_filter"]
    blind = [_sourced(b, rows) for b in rd["blind_spots"]]
    sentence = _filter_sentence(vf, gene, rd["short"])
    if sentence:
        why = vf["why"]
        blind.insert(0, {"text": f"{sentence} {why['text']}", "claims": list(why["claims"]), "pmids": _pmids(why["claims"], rows)})
    nx = rd.get("not_an_explanation_for")
    if nx:
        blind.append(_sourced(nx, rows))
    cnv = deletions_not_assessed(rec)
    headline_none = (f"No pathogenic {gene} small variant was found; deletions and rearrangements were not assessed." if cnv
                     else f"No pathogenic {gene} variant detected.")
    entry = {
        "name": rd["name"], "short": rd["short"], "genes": [gene], "inheritance": inheritance_words(rec),
        "kind": "mendelian", "description": rd["description"]["text"], "headline_none": headline_none, "blind_spots": blind,
        "frequency": _sourced(rd.get("frequency"), rows), "description_claims": list(rd["description"]["claims"]),
        "genotype_rules": rules_for(rd["id"], rec, rd["readings"], vf, rows, rd["short"]),
        "named_variants": [{"gene": gene, "hgvs_c": h} for h in vf.get("hgvs_c", [])] if vf["basis"] == "allowlist" else [],
        "rules_only": True, "section": SECTION_ID, "deletions_not_assessed": cnv, "category": rec["category"], "validity": rec["validity"],
        "min_exon_fraction": MIN_EXON_FRACTION,
    }
    return entry


def load_readings(lenient: bool = False) -> dict[str, dict]:
    """Every reading that passes the checker. A reading that does not stops the build, unless `lenient` (work in progress) skips it with a warning."""
    out = {}
    for p in sorted(U.READINGS_DIR.glob("uro_*.json")):
        try:
            obj = json.loads(p.read_text(encoding="utf-8"))
            problems = U.check_reading(obj)
        except ValueError as e:
            obj, problems = None, [f"unreadable: {e}"]
        if problems:
            if lenient:
                print(f"skipped {p.name}: {problems[0]}", file=sys.stderr)
                continue
            raise SystemExit(f"{p.name}: {problems[:3]}")
        out[obj["id"]] = obj
    return out


def build(lenient: bool = False) -> tuple[dict, dict]:
    """(urologic registry entries, section manifest)."""
    readings = load_readings(lenient)
    by_id = {U.record_id(r): r for r in U.production_records()}
    conds: dict[str, dict] = {}
    dosage: list[dict] = []
    for rid, rec in by_id.items():
        rd = readings.get(rid)
        if rd is None:
            continue
        rows = U.evidence_rows(rec["dossier"])
        if U.inheritance_class(rec["inheritance"]) == "DOSAGE":
            dosage.append({"id": rid, "gene": rec["gene"], "name": rd["name"], "short": rd["short"], "category": rec["category"], "validity": rec["validity"],
                           "description": _sourced(rd["description"], rows), "blind_spots": [_sourced(b, rows) for b in rd["blind_spots"]]})
        else:
            conds[rid] = condition_entry(rd, rec)
    unread = [rid for rid in by_id if rid not in readings]
    research_only = [{"gene": r["gene"], "disease": r["disease"], "name": plain_name(r["disease"]),
                      "inheritance": inheritance_words(r),
                      "category": r["category"], "validity": r["validity"], "reasons": r["route_reasons"]}
                     for r in U.table()["records"] if r["route"] != "production_eligible"]
    section = {"schema": "genomelens-urologic-section/1", "section": SECTION_ID, "category_names": CATEGORY_NAMES,
               "not_assessed": sorted(dosage, key=lambda d: d["id"]), "research_only": research_only,
               "see_also": [{"condition": c, "name": n} for c, n in SEE_ALSO], "records_without_reading": unread}
    return conds, section


def merged(existing: dict, uro: dict) -> dict:
    out = dict(existing)
    out["conditions"] = {k: v for k, v in existing["conditions"].items() if not k.startswith("uro_")}
    out["conditions"].update(uro)
    return out


def main(argv: list[str]) -> int:
    conds, section = build(lenient="--lenient" in argv)
    existing = json.loads(CONDITIONS.read_text(encoding="utf-8"))
    new_text = json.dumps(merged(existing, conds), indent=1)
    sec_text = json.dumps(section, indent=1, sort_keys=True) + "\n"
    if "--check" in argv:
        ok = CONDITIONS.read_text(encoding="utf-8") == new_text and SECTION.read_text(encoding="utf-8") == sec_text
        print("up to date" if ok else "OUT OF DATE: run python3 -m tools.build_urologic_conditions")
        return 0 if ok else 1
    CONDITIONS.write_text(new_text, encoding="utf-8")
    SECTION.parent.mkdir(parents=True, exist_ok=True)
    SECTION.write_text(sec_text, encoding="utf-8")
    print(f"{len(conds)} urologic conditions, {len(section['not_assessed'])} not-assessed entries, {len(section['research_only'])} research-only records; "
          f"{len(section['records_without_reading'])} records still without a reading")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
