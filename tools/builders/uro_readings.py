# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Authored readings for the urologic gene-detection conditions: schema, source checks, and a probe of the vendored ClinVar snapshots.

A READING is the plain-language product text and the variant-class decision for ONE gene-disease record of the urologic evidence table
(`data/urologic/gene_disease_evidence.json`). It lives in `data/urologic/readings/<id>.json`; `tools/build_urologic_conditions.py` turns the
readings into the registry entries the gene-detection engine reads. This module is the gate between the two:

  * every sentence names the evidence rows (`claims`) it rests on, and each claim must belong to the record and exist in the dossier's evidence.csv;
  * every number in a sentence must appear in a cited row (percent and fraction forms are accepted for one another);
  * the variant class that counts as the condition is stated as data (`variant_filter`), with a sourced reason where it is narrower than
    "any pathogenic variant of the gene";
  * the sentences are plain language: no identifiers, no "mutation", no claim ids, sentence and length limits;
  * a condition whose causal alleles are largely deletions says so in its blind spots (PREREGISTRATION section 7).

    python3 -m tools.uro_readings manifest              # the production-eligible records the product reads, with the ids readings must use
    python3 -m tools.uro_readings probe PAX2            # what the vendored ClinVar snapshot holds for a gene (consequence classes, condition names)
    python3 -m tools.uro_readings preview FILE          # which pathogenic ClinVar records a reading's variant_filter counts, by the engine's own matcher
    python3 -m tools.uro_readings check [FILE ...]      # validate readings (default: every file in data/urologic/readings/)
    python3 -m tools.uro_readings review [--check]      # write (or check) docs/research/urologic/READINGS_REVIEW.md, the items for clinical review
"""
from __future__ import annotations
# Restructure Phase 6: `tools.uro_readings` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.uro_readings"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "uro_readings", _sys.modules[__name__])

import csv
import json
import re
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TABLE_PATH = ROOT / "data" / "urologic" / "gene_disease_evidence.json"
READINGS_DIR = ROOT / "data" / "urologic" / "readings"
DOSSIERS = ROOT / "docs" / "research" / "urologic" / "dossiers"
SCHEMA = "genomelens-urologic-reading/1"

#: truncating or splice-site variants; the same set the TTN reading of the registry uses
LOF_SET = ("frameshift_variant", "stop_gained", "splice_donor_variant", "splice_acceptor_variant")
MISSENSE_SET = ("missense_variant", "inframe_deletion", "inframe_insertion", "protein_altering_variant")
CONSEQUENCES = LOF_SET + MISSENSE_SET + ("start_lost", "stop_lost", "splice_region_variant", "synonymous_variant", "stop_retained_variant")
BASES = ("any_plp", "lof_only", "missense_only", "allowlist", "trait_gated")
STATES = ("affected", "risk", "carrier", "none")
ZYGOSITY = ("heterozygous", "homozygous", "hemizygous", "two_variants")

def inheritance_class(code: str) -> str:
    """AD, AR, XL (any X-linked code), DOSAGE, or OTHER (complex, de novo, mitochondrial: the reading names its own keys with `when`)."""
    c = str(code or "").upper()
    if c in ("AD", "AR", "DOSAGE"):
        return c
    return "XL" if c.startswith("XL") or c == "X-LINKED" else "OTHER"


#: readings each inheritance class must carry (key -> default engine meaning). OTHER names its own keys with `when`.
REQUIRED_READINGS = {
    "AD": ("affected",),
    "AR": ("affected", "carrier", "biallelic_possible"),
    "XL": ("male", "female"),
}
LIMITS = {"name": 100, "short": 48, "description": 70, "frequency": 80, "reading": 90, "headline": 30, "blind_spot": 80, "sentence": 50}
BANNED = (
    (re.compile(r"\bmutations?\b", re.I), 'say "variant", not "mutation"'),
    (re.compile(r"PMID|NOT_FOUND|dossier|claim id|production gate|research-only", re.I), "an internal word or identifier"),
    (re.compile(r"\b[Gg]\d+[A-Za-z]*-[A-Za-z0-9]+-\d+\b"), "a claim id in the text"),
    (re.compile(r"\b[A-Z][A-Z0-9]*_[A-Z0-9_]+\b"), "a code identifier with underscores"),
    (re.compile(r"\byou (have|will develop|are affected by)\b", re.I), 'a genotype is "consistent with" a condition; it does not tell a person they have it'),
)
_NUM = re.compile(r"\d+(?:[.,]\d+)*")
PHASE_TOPIC = re.compile(r"cop(y|ies)|phase|opposite|same chromosome|different chromosome", re.I)
PHASE_LIMIT = re.compile(r"cannot|can't|unable|not (possible|able)|does not (show|tell)|do not (show|tell)|unknown|not known|no way", re.I)


# ── loading ────────────────────────────────────────────────────────────────────────────────────────────────────────────
@lru_cache(maxsize=None)
def table() -> dict:
    return json.loads(TABLE_PATH.read_text(encoding="utf-8"))


def production_records() -> list[dict]:
    return [r for r in table()["records"] if r["route"] == "production_eligible"]


def record_id(rec: dict) -> str:
    """The id a reading must use for this record: uro_<gene>, with a fixed suffix where one gene has several production records."""
    gene = rec["gene"].split()[0].lower()
    base = f"uro_{gene}"
    siblings = [r for r in production_records() if r["gene"].split()[0].lower() == gene]
    if len(siblings) == 1:
        return base
    def suffix(r: dict) -> str:
        d = r["disease"].lower()
        return next((sfx for key, sfx in _SUFFIX if key in d), "")

    mine = suffix(rec)
    if sum(1 for r in siblings if suffix(r) == mine) != 1:
        raise KeyError(f"ids of {rec['gene']} records are not unique; extend _SUFFIX")
    return f"{base}_{mine}" if mine else base


#: disease-name fragment -> id suffix, for a gene that has more than one production record (one record per gene keeps the bare id)
_SUFFIX = (("17q12", "17q12"), ("renal coloboma", "rcs"), ("focal segmental", "fsgs7"), ("denys", "dds"), ("wagr", "wagr"))


@lru_cache(maxsize=None)
def evidence_rows(dossier: str) -> dict:
    p = DOSSIERS / dossier / "evidence.csv"
    if not p.exists():
        return {}
    with p.open(newline="", encoding="utf-8") as fh:
        return {row["claim_id"]: row for row in csv.DictReader(fh)}


def _tokens(text: str) -> set[str]:
    return {t.replace(",", "") for t in _NUM.findall(text or "")}


def _row_tokens(row: dict) -> set[str]:
    out: set[str] = set()
    for k in ("statement", "value", "unit", "population", "n", "variant_scope", "caveats"):
        out |= _tokens(row.get(k, ""))
    return out


def _number_ok(tok: str, pct: bool, pool: set[str]) -> bool:
    if tok in pool:
        return True
    try:
        v = float(tok)
    except ValueError:
        return False
    for p in pool:
        try:
            x = float(p)
        except ValueError:
            continue
        if pct and (abs(x * 100 - v) < 1e-6 or abs(x - v * 100) < 1e-6):
            return True
    return False


def _sentences(text: str) -> list[str]:
    return [s for s in re.split(r"(?<=[.!?])\s+", text.strip()) if s]


def _words(text: str) -> int:
    return len(text.split())


# ── checking one text object ───────────────────────────────────────────────────────────────────────────────────────────
def _check_text(path: str, obj, rec: dict, rows: dict, limit_key: str, problems: list[str], *, need_claims: bool = True) -> None:
    if not isinstance(obj, dict) or not isinstance(obj.get("text"), str) or not obj["text"].strip():
        problems.append(f"{path}: needs a non-empty text")
        return
    text = obj["text"]
    if _words(text) > LIMITS[limit_key]:
        problems.append(f"{path}: {_words(text)} words, the limit is {LIMITS[limit_key]}")
    for s in _sentences(text):
        if _words(s) > LIMITS["sentence"]:
            problems.append(f"{path}: a sentence of {_words(s)} words (limit {LIMITS['sentence']}): {s[:60]}...")
    for pat, why in BANNED:
        m = pat.search(text)
        if m:
            problems.append(f"{path}: {why}: '{m.group(0)}'")
    claims = obj.get("claims")
    if need_claims and (not isinstance(claims, list) or not claims):
        problems.append(f"{path}: no claims; a sentence with no supporting evidence row is not proposed")
        return
    claims = claims or []
    pool: set[str] = set()
    for c in claims:
        if c not in set(rec.get("claims") or []):
            problems.append(f"{path}: claim {c} is not one of this record's claims")
        elif c not in rows:
            problems.append(f"{path}: claim {c} has no row in the dossier's evidence.csv")
        else:
            pool |= _row_tokens(rows[c])
    for m in _NUM.finditer(text):
        tok = m.group(0).replace(",", "")
        pct = text[m.end():m.end() + 1] == "%"
        if not _number_ok(tok, pct, pool):
            problems.append(f"{path}: the number {m.group(0)} is not in any cited row")


def check_reading(obj: dict, *, snapshot_check: bool = True) -> list[str]:
    """Problems with one reading; an empty list means it may be built."""
    problems: list[str] = []
    if obj.get("schema") != SCHEMA:
        problems.append(f"schema must be {SCHEMA}")
    rid = obj.get("id", "")
    if not re.fullmatch(r"uro_[a-z0-9_]+", rid or ""):
        problems.append("id must look like uro_<gene>")
    key = obj.get("record") or {}
    hits = [r for r in production_records() if r["gene"] == key.get("gene") and r["disease"] == key.get("disease")]
    if len(hits) != 1:
        return problems + [f"record must name exactly one production-eligible record (gene and disease exactly as in the table); found {len(hits)}"]
    rec = hits[0]
    if rid != record_id(rec):
        problems.append(f"id must be {record_id(rec)} for this record")
    rows = evidence_rows(rec["dossier"])
    if not rows:
        problems.append(f"no evidence.csv found for dossier {rec['dossier']}")
    inh = inheritance_class(rec["inheritance"])

    if inh == "DOSAGE":
        # a dosage-only record is a not-assessed entry: no variant filter, no genotype readings
        for k in ("name", "short"):
            if not obj.get(k):
                problems.append(f"{k} is required")
        _check_text("description", obj.get("description"), rec, rows, "description", problems)
        for i, b in enumerate(obj.get("blind_spots") or []):
            _check_text(f"blind_spots[{i}]", b, rec, rows, "blind_spot", problems)
        if not obj.get("blind_spots"):
            problems.append("a dosage-only entry needs at least one blind_spots item saying why the screen cannot read it")
        if obj.get("readings") or obj.get("variant_filter"):
            problems.append("a dosage-only entry has no readings and no variant_filter")
        return problems

    name, short = obj.get("name", ""), obj.get("short", "")
    if not name or len(name) > LIMITS["name"]:
        problems.append(f"name is required, at most {LIMITS['name']} characters")
    if not short or len(short) > LIMITS["short"]:
        problems.append(f"short is required, at most {LIMITS['short']} characters")
    for pat, why in BANNED[:1] + BANNED[3:4]:
        for fld in (name, short):
            if pat.search(fld):
                problems.append(f"name/short: {why}")
    _check_text("description", obj.get("description"), rec, rows, "description", problems)
    if obj.get("frequency") is not None:
        _check_text("frequency", obj["frequency"], rec, rows, "frequency", problems)
        if not obj["frequency"].get("population"):
            problems.append("frequency needs the population the figure comes from")

    vf = obj.get("variant_filter") or {}
    basis = vf.get("basis")
    if basis not in BASES:
        problems.append(f"variant_filter.basis must be one of {BASES}")
    cons = vf.get("consequence_in") or []
    for c in cons:
        if c not in CONSEQUENCES:
            problems.append(f"variant_filter.consequence_in: unknown consequence {c}")
    if basis == "lof_only" and (not cons or not set(cons) <= set(LOF_SET)):
        problems.append(f"lof_only needs consequence_in within {LOF_SET}")
    if basis == "missense_only" and (not cons or not set(cons) <= set(MISSENSE_SET)):
        problems.append(f"missense_only needs consequence_in within {MISSENSE_SET}")
    if basis == "allowlist" and not vf.get("hgvs_c"):
        problems.append("allowlist needs hgvs_c (c. names on the vendored MANE Select transcript, as the probe prints them)")
    if basis == "trait_gated":
        pats = vf.get("trait_any") or []
        if not pats:
            problems.append("trait_gated needs trait_any (regexes over ClinVar's condition names)")
        for p in pats:
            try:
                re.compile(p)
            except re.error as e:
                problems.append(f"trait_any regex {p!r}: {e}")
    if basis != "any_plp":
        _check_text("variant_filter.why", vf.get("why"), rec, rows, "reading", problems)
    elif vf.get("consequence_in") or vf.get("hgvs_c") or vf.get("trait_any"):
        problems.append("any_plp takes no consequence_in, hgvs_c or trait_any; choose another basis")

    readings = obj.get("readings") or {}
    required = REQUIRED_READINGS.get(inh)
    if required is not None:
        for k in required:
            if k not in readings:
                problems.append(f"readings.{k} is required for inheritance {inh}")
    elif not readings:
        problems.append(f"inheritance {rec['inheritance']}: readings are required, each with its own `when`")
    for k, rd in readings.items():
        p = f"readings.{k}"
        if not isinstance(rd, dict):
            problems.append(f"{p}: must be an object")
            continue
        _check_text(p, rd, rec, rows, "reading", problems)
        if rd.get("state") not in STATES:
            problems.append(f"{p}.state must be one of {STATES}")
        h = rd.get("headline", "")
        if not h or _words(h) > LIMITS["headline"] or not h.rstrip().endswith("."):
            problems.append(f"{p}.headline: a sentence ending in a full stop, at most {LIMITS['headline']} words")
        else:
            for pat, why in BANNED:
                if pat.search(h):
                    problems.append(f"{p}.headline: {why}")
        w = rd.get("when")
        if required is None or k not in required:
            if not isinstance(w, dict) or w.get("zygosity") not in ZYGOSITY:
                problems.append(f"{p}.when.zygosity must be one of {ZYGOSITY}")
        if isinstance(w, dict) and w.get("sex") not in (None, "male", "female"):
            problems.append(f"{p}.when.sex must be male or female")
    # A dominant condition whose feature belongs to one sex (`affected.when.sex`) must also say what a file of the other sex is told, or that person would meet a
    # pathogenic variant the page calls unread.
    if inh == "AD":
        aff_sex = ((readings.get("affected") or {}).get("when") or {}).get("sex")
        if aff_sex and not any(((rd.get("when") or {}).get("sex") not in (None, aff_sex)) for k, rd in readings.items() if k != "affected" and isinstance(rd, dict)):
            problems.append("readings.affected.when.sex limits the reading to one sex: another reading must name what the other sex is told (its own `when`, with the other sex)")
        if not aff_sex and any(k != "affected" for k in readings):
            problems.append("an autosomal dominant reading carries further readings only when readings.affected.when.sex limits it to one sex")
    # PREREGISTRATION section 6: two different pathogenic variants are "biallelic possible, phase not determinable from this callset", never "compound
    # heterozygous confirmed". The text must say the file cannot show which copy each variant is on.
    for k, rd in readings.items():
        two = (inh == "AR" and k == "biallelic_possible") or (isinstance(rd, dict) and (rd.get("when") or {}).get("zygosity") == "two_variants")
        if two and isinstance(rd, dict) and isinstance(rd.get("text"), str):
            if not (PHASE_TOPIC.search(rd["text"]) and PHASE_LIMIT.search(rd["text"])):
                problems.append(f"readings.{k}: two different variants fit the recessive pattern only if they are on different copies of the gene; the text must "
                                "say that one sequencing file cannot show which copy each is on")
            if re.search(r"confirm(ed|s)?\b[^.]*\b(compound|biallelic|both copies)|compound heterozygous", rd["text"], re.I) and not PHASE_LIMIT.search(rd["text"]):
                problems.append(f"readings.{k}: never call it a confirmed compound heterozygous state")
    if inh == "AR" and "carrier" in readings and readings["carrier"].get("state") not in ("carrier", "risk"):
        problems.append('readings.carrier.state must be "carrier" or, where a heterozygous phenotype is cited, "risk"')
    if inh == "AR" and "affected" in readings and readings["affected"].get("state") == "none":
        problems.append("readings.affected.state cannot be none")

    bs = obj.get("blind_spots") or []
    if not bs:
        problems.append("blind_spots needs at least one item (what the screen cannot see)")
    for i, b in enumerate(bs):
        _check_text(f"blind_spots[{i}]", b, rec, rows, "blind_spot", problems)
    if rec.get("cnv_dominant") != "false" and not any(re.search(r"deletion|copy.number|structural|duplication", b.get("text", ""), re.I) for b in bs):
        problems.append("this record's causal alleles may be deletions or rearrangements (cnv_dominant is not false): a blind spot must say so")
    nx = obj.get("not_an_explanation_for")
    if nx is not None:
        _check_text("not_an_explanation_for", nx, rec, rows, "blind_spot", problems)

    if snapshot_check and basis in ("allowlist",) and vf.get("hgvs_c"):
        known = {a["hgvs_c"] for a in _plp_annotations(rec["gene"])}
        for h in vf["hgvs_c"]:
            if h not in known:
                problems.append(f"variant_filter.hgvs_c {h}: not a pathogenic or likely pathogenic (two or more stars) record of {rec['gene']} in the vendored snapshot")
    return problems


# ── the vendored ClinVar snapshot, as the engine will see it ─────────────────────────────────────────────────────────────
@lru_cache(maxsize=None)
def _plp_annotations(gene: str) -> tuple:
    """Every pathogenic or likely pathogenic ClinVar record of two or more review stars in the gene's snapshot, annotated as the engine does."""
    sys.path.insert(0, str(ROOT))
    from risk.clinical_variants import is_pathogenic_sig
    from risk.gene_detection.clinvar_snapshot import load_snapshot
    from risk.gene_detection.detect import load_model
    model, snap = load_model(gene), load_snapshot(gene)
    out = []
    for r in snap.records():
        if not is_pathogenic_sig(r.significance) or r.stars < 2:
            continue
        ann = model.annotate(r.pos, r.ref, r.alt)
        if ann is None:
            continue
        out.append({"chrom": r.chrom, "pos": r.pos, "ref": r.ref, "alt": r.alt,
                    "hgvs_c": ann.hgvs_c, "hgvs_p": ann.hgvs_p, "consequence": ann.consequence, "consequences": ann.consequences,
                    "exon": ann.exon, "location": ann.location,
                    "vcv": r.vcv, "sig": r.significance, "stars": r.stars, "conditions": r.conditions})
    return tuple(out)


def probe(gene: str, top: int = 12) -> str:
    rows = _plp_annotations(gene)
    lines = [f"{gene}: {len(rows)} pathogenic or likely pathogenic ClinVar records with two or more review stars in the vendored snapshot"]
    cons = Counter(r["consequence"] for r in rows)
    lines.append("  by consequence: " + ", ".join(f"{k} {v}" for k, v in cons.most_common()))
    conds = Counter()
    for r in rows:
        for c in {x.strip() for x in re.split(r"[|;]", r["conditions"]) if x.strip()}:
            conds[c] += 1
    lines.append("  ClinVar condition names (records carrying each): " + "; ".join(f"{k} ({v})" for k, v in conds.most_common(top)))
    by_name = Counter(r["hgvs_c"] for r in rows)
    lines.append("  every c. name (use these exact strings in hgvs_c): " + ", ".join(sorted(by_name)[:400]))
    for k in cons:
        ex = [r for r in rows if r["consequence"] == k][:3]
        lines.append(f"  e.g. {k}: " + "; ".join(f"{e['hgvs_c']} {e['hgvs_p']} [{e['vcv']}, {e['stars']} stars, {e['conditions'][:60]}]" for e in ex))
    return "\n".join(lines)


def requirement(vf: dict, gene: str, zygosity: str = "heterozygous", count: int | None = None) -> dict:
    """The engine requirement (risk.gene_detection.detect._req_matches) a reading's variant_filter stands for."""
    req: dict = {"gene": gene, "classification": "P/LP", "zygosity": zygosity}
    if vf.get("consequence_in"):
        req["consequence_in"] = list(vf["consequence_in"])
    if vf.get("hgvs_c"):
        req["hgvs_c"] = list(vf["hgvs_c"])
    if vf.get("trait_any"):
        req["trait_any"] = list(vf["trait_any"])
        if vf.get("trait_unspecified"):
            req["trait_unspecified"] = True
    if count:
        req["count"] = count
    return req


def split_filter(obj: dict) -> tuple[list[dict], list[dict]]:
    """(counted, left out): the gene's pathogenic two-star ClinVar records a reading's variant_filter does and does not count, by the engine's own matcher."""
    from risk.gene_detection.detect import _req_matches
    gene = obj["record"]["gene"].split()[0]
    req = requirement(obj.get("variant_filter") or {"basis": "any_plp"}, gene)
    taken, left = [], []
    for a in _plp_annotations(gene):
        row = {"gene": gene, "hgvs_c": a["hgvs_c"], "zygosity_class": "heterozygous", "pathogenic": True, "consequence": a["consequence"],
               "consequences": list(a["consequences"]), "clinvar": {"conditions": a["conditions"]}}
        (taken if _req_matches(req, row, None) else left).append(a)
    return taken, left


def preview(obj: dict) -> str:
    """Which of the gene's pathogenic (two-star) ClinVar records a reading's variant_filter counts as the condition, by the engine's own matcher."""
    taken, left = split_filter(obj)
    fmt = lambda xs: ", ".join(f"{x['hgvs_c']} ({x['consequence'].replace('_variant', '')})" for x in xs[:60]) + (" ..." if len(xs) > 60 else "")
    return (f"{obj['id']}: the filter counts {len(taken)} of {len(taken) + len(left)} pathogenic two-star records as this condition\n"
            f"  counted : {fmt(taken)}\n  left out: {fmt(left)} (listed in the table, never headlined as this condition)")


REVIEW_PATH = ROOT / "docs" / "research" / "urologic" / "READINGS_REVIEW.md"


def review_document() -> str:
    """The clinician-review document: per condition, the filter and exactly which pathogenic ClinVar records it counts and leaves out, the state the reading gives,
    and the author's judgment calls. Generated from the readings, never typed (python3 -m tools.uro_readings review)."""
    rows = []
    for p in sorted(READINGS_DIR.glob("uro_*.json")):
        obj = json.loads(p.read_text(encoding="utf-8"))
        rec = next((r for r in production_records() if record_id(r) == obj["id"]), None)
        if rec is None:
            continue
        rows.append((obj, rec))
    rows.sort(key=lambda x: (x[1]["category"], x[1]["gene"], x[0]["id"]))
    out = ["# Urologic readings: items for clinical review",
           "",
           "Generated by `python3 -m tools.uro_readings review` from `data/urologic/readings/` (do not edit by hand). Each condition below is a gene-condition pair of the",
           "urologic evidence table that passed the pre-registered gate. A reading decides which pathogenic ClinVar variants of the gene count as the condition and what the",
           "report says about one copy, two copies and two different variants. **Narrowing a filter is always safe (a pathogenic variant it leaves out is still listed, and the",
           "page says it is not one this screen reads as the condition); widening is the risk.** The notes are the authors' own judgment calls, written while reading the",
           "evidence rows; each is a question for a reviewer, not a conclusion.",
           "",
           f"{len(rows)} readings. Counts below are pathogenic or likely pathogenic ClinVar records with two or more review stars in the vendored snapshot (release 2026-09-23).",
           "", "| condition | gene | inheritance | evidence | filter | counted | left out | state |", "|---|---|---|---|---|---|---|---|"]
    details = []
    for obj, rec in rows:
        inh = inheritance_class(rec["inheritance"])
        if inh == "DOSAGE":
            out.append(f"| {obj['name']} | {rec['gene']} | dosage | {rec['validity'].lower()} | not assessed (deletion) | - | - | - |")
            details.append((obj, rec, None, None))
            continue
        taken, left = split_filter(obj)
        vf = obj["variant_filter"]
        states = ", ".join(sorted({f"{k}={v['state']}" for k, v in (obj.get("readings") or {}).items()}))
        out.append(f"| {obj['name']} | {rec['gene']} | {rec['inheritance']} | {rec['validity'].lower()} | {vf['basis']} | {len(taken)} | {len(left)} | {states} |")
        details.append((obj, rec, taken, left))
    out.append("")
    fmt = lambda xs: ", ".join(f"`{x['hgvs_c']}` ({x['hgvs_p'] or x['consequence'].replace('_variant', '')})" for x in xs) or "none"
    for obj, rec, taken, left in details:
        out += [f"## {obj['name']} (`{obj['id']}`)", "",
                f"* Evidence table record: {rec['gene']}, {rec['disease']}; category {rec['category']}; {rec['inheritance']}; {rec['validity']} ({rec['validity_basis']}).",
                f"* Deletions: `cnv_dominant` is {rec['cnv_dominant']} in the table."]
        if taken is not None:
            vf = obj["variant_filter"]
            out.append(f"* Filter: `{vf['basis']}`" + (f" {vf['consequence_in']}" if vf.get("consequence_in") else "") + (f", trait {vf['trait_any']}" if vf.get("trait_any") else "")
                       + (f". Reason given: {vf['why']['text']}" if vf.get("why") else "."))
            out.append(f"* Counts as this condition ({len(taken)}): {fmt(taken)}")
            out.append(f"* Left out, listed but never headlined as this condition ({len(left)}): {fmt(left)}")
        else:
            out.append("* A not-assessed entry: no filter and no genotype reading; the section says why a screen of small variants cannot read it.")
        if obj.get("reviewer_notes"):
            out += ["", "Author's notes for the reviewer:", "", "> " + obj["reviewer_notes"].replace("\n", "\n> "), ""]
        else:
            out.append("")
    return "\n".join(out) + "\n"


def manifest() -> list[dict]:
    out = []
    for r in production_records():
        out.append({"id": record_id(r), "gene": r["gene"], "disease": r["disease"], "inheritance": r["inheritance"], "category": r["category"],
                    "dossier": r["dossier"], "cnv_dominant": r["cnv_dominant"], "single_allele_routing": r["single_allele_routing"],
                    "validity": r["validity"], "n_claims": len(r["claims"]), "evidence_csv": f"docs/research/urologic/dossiers/{r['dossier']}/evidence.csv",
                    "reading_file": f"data/urologic/readings/{record_id(r)}.json"})
    return out


def check_files(paths: list[Path]) -> dict[str, list[str]]:
    result = {}
    for p in paths:
        try:
            obj = json.loads(p.read_text(encoding="utf-8"))
        except (OSError, ValueError) as e:
            result[str(p)] = [f"unreadable: {e}"]
            continue
        result[str(p)] = check_reading(obj)
    return result


def main(argv: list[str]) -> int:
    if not argv or argv[0] not in ("manifest", "probe", "check", "preview", "review"):
        print(__doc__)
        return 2
    cmd, rest = argv[0], argv[1:]
    if cmd == "manifest":
        print(json.dumps(manifest(), indent=1))
        return 0
    if cmd == "probe":
        for g in rest:
            print(probe(g))
        return 0
    if cmd == "preview":
        for f in rest:
            print(preview(json.loads(Path(f).read_text(encoding="utf-8"))))
        return 0
    if cmd == "review":
        text = review_document()
        if "--check" in rest:
            ok = REVIEW_PATH.exists() and REVIEW_PATH.read_text(encoding="utf-8") == text
            print("up to date" if ok else "OUT OF DATE: run python3 -m tools.uro_readings review")
            return 0 if ok else 1
        REVIEW_PATH.write_text(text, encoding="utf-8")
        print(f"wrote {REVIEW_PATH.relative_to(ROOT)}")
        return 0
    paths = [Path(a) for a in rest] or sorted(READINGS_DIR.glob("uro_*.json"))
    bad = 0
    for path, problems in check_files(paths).items():
        print(f"{'OK  ' if not problems else 'FAIL'} {path}")
        for q in problems:
            print("     -", q)
        bad += bool(problems)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
