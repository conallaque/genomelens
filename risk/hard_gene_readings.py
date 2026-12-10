# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The three hard-gene readings from the reads (GBA1/GBAP1, HBA2/HBA1, PMS2/PMS2CL), interpreted for the report and the payload. P1.3, 2026-11-30.

Layer: L2 interpretation. `build(gba, hba, pms2)` takes the in-house readers' calls (`core/gba_reads.py`, `core/hba_reads.py`, `core/pms2_reads.py`, any of them None when the reader did not run) and
returns {"available": bool, "genes": [...]}, one entry per reader that ran. Each entry carries:

* the reading in plain words, under ONE provenance label (`core.provenance_labels`) and its basis. A called copy number is `Calculated from published data`: the program's own reader applied to this
  alignment at the published GRCh38 differences between the two loci, validated on public genomes. A no-call is never a bare refusal (the project's rule of 2026-11-29): it shows the reader's unrounded
  estimate, the two whole numbers it falls between and their weights, labeled `Estimated`, with the panel spread the weights come from. An alignment that could not be read has nothing to estimate from,
  and says that plainly;
* the reader's own statements and screen note, and for PMS2 the standing limit (exons 12 to 15 cannot be read from short reads) every time;
* what public truth covers and what it does not, with the counts read from the validation records in `validation/` (never typed here);
* for a finding, which clinical test confirms it (`confirm_kind`); `pipeline.read_scans.price_read_findings` puts that test's CMS laboratory fee on it (a cost of the next step, never a benefit, never a replaced
  assay).
"""
from __future__ import annotations

import json
import math
import statistics
from functools import cache
from pathlib import Path
from typing import Any

from core import provenance_labels as PL

ROOT = Path(__file__).resolve().parents[1]

#: per reader: the validation record, the title, the clinical-test kind for a copy change, and what public truth does and does not cover (B21 notes; the counts come from the record)
READERS: dict[str, dict[str, Any]] = {
    "GBA": {
        "record": "validation/paralog_panel_gba1_gbap1_2026-11-28.json", "gene": "GBA1", "paralog": "GBAP1",
        "title": "GBA1 and its pseudogene GBAP1 (Gaucher disease; the commonest genetic risk factor for Parkinson's disease)",
        "truth_covers": ["GIAB's v5.0q benchmark holds GBA1 and GBAP1 in full for HG002, a GBA1 wild type: a negative control only."],
        "truth_lacks": ["No genome of the panel is known to carry L444P or a recombinant allele, so the sensitivity for a gene conversion is not shown.",
                        "GIAB's CMRG v1.00 benchmark has no region in GBA1 or GBAP1, and GeT-RM holds no usable GBA material."],
    },
    "HBA": {
        "record": "validation/paralog_panel_hba2_hba1_2026-11-28.json", "gene": "HBA2", "paralog": "HBA1",
        "title": "The alpha-globin genes HBA2 and HBA1 (alpha thalassemia)",
        "truth_covers": ["GIAB's v5.0q benchmark holds HBA2 and HBA1 in full for HG002 and records no structural variant in either, which agrees with four copies but does not state a copy number."],
        "truth_lacks": ["No genome of the panel has laboratory alpha-globin genotyping, so the panel's three-copy and five-copy calls are not confirmed and the sensitivity for a deletion is not shown.",
                        "GeT-RM holds no alpha-thalassemia material, and GIAB's CMRG v1.00 benchmark has no region in either gene.",
                        "The copy number rests on one control window of unique sequence; a deletion at that control would be misread."],
    },
    "PMS2": {
        "record": "validation/paralog_panel_pms2_pms2cl_2026-11-28.json", "gene": "PMS2", "paralog": "PMS2CL",
        "title": "PMS2 and its pseudogene PMS2CL (Lynch syndrome)",
        "truth_covers": [],
        "truth_lacks": ["No public truth exists for this locus: neither GIAB benchmark (CMRG v1.00, v5.0q) holds a base of PMS2 or PMS2CL, so HG002 is reported but cannot be scored.",
                        "No genome of the panel is a known carrier, so the sensitivity for a deletion or duplication of PMS2 is not shown.",
                        "GeT-RM holds no PMS2 material."],
    },
}

#: the reader's quantities, in the order they are estimated when a whole number cannot be called: (engine key of the estimate, engine key of the whole number, words)
_QUANTITIES = (("total_copies_estimate", "total_cn", "copies of the shared sequence (both loci together)"),
               ("gene_copies_estimate", "gene_cn", "copies of {gene}"),
               ("paralog_copies_estimate", "paralog_cn", "copies of {paralog}"))
ESTIMATE_FLAG = "estimated: copy number between whole numbers"
#: what the program already prices for each gene, so a screen finding is never said to have "no model" where one exists for a variant-file call (P1.3: a screen from the reads is not entered in them,
#: which would count the same finding twice against a variant-file call)
MODEL_POINTERS = {
    "GBA": ("not priced from the reads. The carrier panel's GBA L444P contexts (Gaucher disease type 2/3, Parkinson's disease susceptibility) list no known intervention and no "
            "fitted parameter, so the adult carrier model has nothing to enter it in. The pediatric registry does compute a value for a child with Gaucher disease (row ped081, held as "
            "assumption-only), and it is shown, labeled as an estimate, beside any finding that names GBA1; a copy change from this screen is not entered in it"),
    "HBA": ("not priced from the reads. The pediatric registry computes a value for a child with alpha-thalassemia (HbH disease, row ped030), shown labeled as an estimate beside any finding that names "
            "HBA1 or HBA2; this screen's alpha-globin copy number is not yet entered in that model"),
    "PMS2": ("not priced from the reads. GenomeLens's Lynch syndrome row prices a PMS2 variant the variant file calls (surveillance effect, PMID 35809086, Kang 2022); a copy change from this screen "
             "is not entered in it until a clinical test confirms it"),
}
NOT_READ_WORDS = "Nothing was read from this alignment, so there is no count to estimate from."


@cache
def _record(key: str) -> dict:
    return json.loads((ROOT / READERS[key]["record"]).read_text(encoding="utf-8"))


def panel_spread(key: str, quantity: str) -> tuple[float, int] | None:
    """The robust spread (1.4826 x the median absolute deviation) of the public genomes' unrounded estimates of `quantity` in the reader's validation record, and how many genomes it rests on."""
    vals = [float(s[quantity]) for s in _record(key)["per_sample"] if s.get(quantity) is not None]
    if len(vals) < 10:
        return None
    m = statistics.median(vals)
    return round(1.4826 * statistics.median(abs(v - m) for v in vals), 3), len(vals)


def between_whole_numbers(x: float, sd: float) -> dict[str, Any]:
    """The two whole numbers around `x` and their weights: the normal likelihood of the estimate at each, at spread `sd`, with equal prior weight on the two (no population prior is used)."""
    lo = max(0, math.floor(x))
    hi = lo + 1
    sd = max(sd, 0.02)
    w_lo, w_hi = math.exp(-((x - lo) / sd) ** 2 / 2), math.exp(-((hi - x) / sd) ** 2 / 2)
    p_lo = w_lo / (w_lo + w_hi) if (w_lo + w_hi) > 0 else 0.5
    return {"estimate": round(x, 2), "lower": lo, "upper": hi, "p_lower": round(p_lo, 3), "p_upper": round(1 - p_lo, 3), "expected": round(lo * p_lo + hi * (1 - p_lo), 2), "spread": sd}


def _estimates(key: str, pooled: dict) -> list[dict[str, Any]]:
    cfg = READERS[key]
    out = []
    for est_key, cn_key, words in _QUANTITIES:
        x = pooled.get(est_key)
        if x is None or pooled.get(cn_key) is not None:
            continue
        sp = panel_spread(key, est_key)
        if sp is None:
            continue
        sd, n = sp
        e = between_whole_numbers(float(x), sd)
        name = "copies of the alpha-globin gene unit" if (key, est_key) == ("HBA", "total_copies_estimate") else words.format(gene=cfg["gene"], paralog=cfg["paralog"])
        e |= {"quantity": name, "panel_genomes": n,
              "basis": (f"weights from the depth alone: how likely a depth estimate of {e['estimate']:.2f} is at each whole number, at a spread of {sd:.2f} copies (the robust spread of {n} public "
                        f"genomes' estimates in {cfg['record']}); the two numbers are weighed equally beforehand, with no population prior. The reader declined a call because its signals "
                        f"(the depth, and the pooled fraction at the sites where the loci differ) did not settle on one whole number, so these weights use less than the reader had")}
        out.append(e)
    return out


def _l444p_estimate(site: dict) -> dict[str, Any] | None:
    """For a shift at c.1448 the reader cannot call (`possible`, `shifted_not_one_copy`): the copies of the pseudogene's base the pooled fraction implies, on a straight line from the usual fraction (none) to
    the one-copy fraction (one), within 0 to 2."""
    if site.get("status") not in ("possible", "shifted_not_one_copy"):
        return None
    f, e0, e1 = site.get("fraction"), site.get("expected_fraction"), site.get("expected_if_one_gba1_copy_carries_it")
    if f is None or e0 is None or e1 is None or e0 == e1:
        return None
    copies = min(2.0, max(0.0, (e0 - f) / (e0 - e1)))
    return {"copies": round(copies, 2), "basis": (f"on a straight line from the usual pooled fraction {e0:.2f} (no copy) to {e1:.2f} (one GBA1 copy carrying the pseudogene's base), "
                                                    f"the fraction read here, {f:.2f} from {site.get('reads')} reads, sits at {copies:.2f} copies")}


def _limits(key: str) -> dict[str, list[str]]:
    cfg, rec = READERS[key], _record(key)
    s = rec["summary"]
    covers = [*[f"Validated on {s['genomes_read']} public 1000 Genomes 30x genomes (two from each of 26 populations) and HG002: {s['called']} called, {s['no_call']} no-call"
              f"{'' if s['no_call'] == 1 else 's'}, {s['not_assessed']} unreadable ({cfg['record']})."], *cfg["truth_covers"]]
    return {"covers": covers, "does_not_cover": list(cfg["truth_lacks"]) + list(rec.get("limits") or [])}


def _copies_text(key: str, p: dict) -> str:
    cfg = READERS[key]
    if key == "HBA":
        return f"{p['total_cn']} copies of the alpha-globin gene unit ({p['gene_cn']} HBA2-like, {p['paralog_cn']} HBA1-like at the sites read)"
    return f"{cfg['gene']} {p['gene_cn']} {'copy' if p['gene_cn'] == 1 else 'copies'}, {cfg['paralog']} {p['paralog_cn']} {'copy' if p['paralog_cn'] == 1 else 'copies'}"


def _finding_and_test(key: str, status: str, p: dict, extra: dict) -> tuple[list[str], str | None]:
    """What in the reading needs a clinical confirmation, and the confirmation kind (`econ.pathways.testing.test_substitution.HARD_GENE_CONFIRM_CPT`), or ([], None)."""
    found: list[str] = []
    kind = None
    if status == "no_call":
        kind = {"GBA": None, "HBA": "hba", "PMS2": "pms2"}[key]
        est = next(iter(extra.get("estimates") or ()), None)
        if key == "HBA" and est is not None and est["lower"] >= 4:     # between four and five copies: the question is an extra copy
            kind = "hba_dup"
        return ["the copy number this reader could not settle"], kind
    if status != "called":
        return [], None
    tracts = p.get("tracts") or []
    if key == "GBA":
        if p.get("gene_cn") != 2:
            found.append(f"GBA1 {p.get('gene_cn')} copies")
        if any(t.get("direction") == "more_paralog_like" for t in tracts):
            found.append("a GBA1 copy carries pseudogene-like sequence")
            kind = "gba"
        if (extra.get("l444p") or {}).get("status") in ("supported_one_copy", "possible", "shifted_not_one_copy"):
            found.append("a shift at c.1448 (L444P)")
            kind = "gba"
    elif key == "HBA":
        t = p.get("total_cn")
        if t is not None and t != 4:
            found.append(f"{t} copies of the alpha-globin gene unit")
            kind = "hba" if t < 4 else "hba_dup"
    elif key == "PMS2" and p.get("gene_cn") != 2:
        found.append(f"PMS2 {p.get('gene_cn')} {'copy' if p.get('gene_cn') == 1 else 'copies'}")
        kind = "pms2"
    return found, kind


def interpret_one(key: str, reading: dict[str, Any]) -> dict[str, Any]:
    """One reader's entry from its `engine_reading()[key]`. The confirmation's fee is put on later, by `pipeline.read_scans.price_read_findings` (this layer prices nothing)."""
    cfg = READERS[key]
    status, p = reading.get("status"), reading.get("pooled") or {}
    entry: dict[str, Any] = {"key": key, "gene": cfg["gene"], "paralog": cfg["paralog"], "title": cfg["title"], "status": status, "reason": reading.get("reason", ""),
                             "caller": reading.get("caller", ""), "statements": list(reading.get("statements") or []), "screen_note": reading.get("screen_note", ""),
                             "standing_note": None, "estimates": [], "l444p_estimate": None, "limits": _limits(key), "record": cfg["record"]}
    if key == "PMS2":
        from core.pms2_reads import AMBIGUOUS_NOTE
        entry["standing_note"] = AMBIGUOUS_NOTE
        entry["statements"] = [s for s in entry["statements"] if s != AMBIGUOUS_NOTE]
    if status == "called":
        entry["label"] = PL.CALCULATED_FROM_PUBLISHED
        entry["total_cn"] = p.get("total_cn")                    # the copies of the shared sequence, read by the reproductive record (`econ.pathways.reproductive.alpha_globin`)
        entry["reading"] = _copies_text(key, p)
        entry["basis"] = (f"the program's own reader counted this alignment's reads of {cfg['gene']} and {cfg['paralog']} together at {p.get('sites_used')} of {p.get('sites_total')} sites where GRCh38 "
                          f"tells the two apart, and the depth against unique sequence nearby; validated in {cfg['record']}")
        if key == "GBA":
            entry["l444p"] = reading.get("l444p") or {}
            entry["l444p_estimate"] = _l444p_estimate(entry["l444p"])
    elif status == "no_call":
        entry["estimates"] = _estimates(key, p)
        if entry["estimates"]:
            e = entry["estimates"][0]
            entry["label"] = PL.ESTIMATED
            entry["flag"] = ESTIMATE_FLAG
            entry["reading"] = (f"about {e['expected']:.2f} {e['quantity']}: the reader's estimate {e['estimate']:.2f} lies between {e['lower']} ({e['p_lower']:.0%}) and {e['upper']} ({e['p_upper']:.0%})")
            entry["basis"] = e["basis"]
        else:
            entry["label"], entry["reading"], entry["basis"] = None, f"no copy number: {entry['reason']}", ""
        if key == "GBA":
            entry["l444p"] = reading.get("l444p") or {}
    else:
        entry["label"], entry["reading"], entry["basis"] = None, f"not read: {entry['reason'] or 'the alignment could not be read'}. {NOT_READ_WORDS}", ""
    found, kind = _finding_and_test(key, status, p, entry)
    entry["findings"] = found
    entry["model_pointer"] = MODEL_POINTERS[key]
    entry["confirm_kind"] = kind         # econ.pathways.testing.test_substitution.HARD_GENE_CONFIRM_CPT's key, or None
    entry["confirmation"] = None
    return entry


def build(gba=None, hba=None, pms2=None) -> dict[str, Any]:
    """{"available": bool, "genes": [entry, ...]} from the readers' calls (each None when it did not run). `available` is False when none ran."""
    genes = []
    for key, call in (("GBA", gba), ("HBA", hba), ("PMS2", pms2)):
        if call is None:
            continue
        genes.append(interpret_one(key, call.engine_reading()[key]))
    return {"available": bool(genes), "genes": genes}
