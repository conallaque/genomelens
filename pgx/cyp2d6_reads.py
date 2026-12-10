# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A CYP2D6 diplotype called from the reads (core/cyp2d6_cyrius.py) turned into the PGx gene result. 2026-10-20.

WHAT CHANGES. pgx/core.py scores CYP2D6 from five SNVs and two single-base deletions, so it cannot see *5, duplications or the
CYP2D6/2D7 hybrids, and it declares Ultrarapid unreachable. A usable Cyrius call replaces that result: the diplotype is scored with
CPIC's own allele activity values (data/cpic_cc0/cyp2d6_allele_function.json, CC0) and binned with the same Caudle 2020 activity-score
bands pgx/core.py uses, so every downstream consumer (drug recommendations, the PGx economics) reads it unchanged.

RULES.
  * A haplotype's copies add: "*68+*4" is 0.0 + 0.0, "*2x2" is CPIC's own *2x2 value when listed, otherwise 2 x *2.
  * An allele CPIC lists as uncertain or unknown function (activity "n/a"), or one CPIC does not list, gives NO activity score, and the
    result is Indeterminate with that allele named. It is never scored as if it were normal.
  * Several possible diplotypes (Cyrius separates them with ";") are kept only when they all give the same phenotype.
  * A Cyrius no-call or a tool that did not run leaves the SNV-based result exactly as it was.
"""
from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path

from core.provenance_labels import ESTIMATED

TABLE = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0" / "cyp2d6_allele_function.json"
METHOD = "read-based CYP2D6 call (Cyrius, copy number and hybrids resolved)"


@lru_cache(maxsize=1)
def allele_values() -> dict[str, float | None]:
    raw = json.loads(TABLE.read_text())["alleles"]
    out = {}
    for name, v in raw.items():
        try:
            out[name] = float(v.get("activity"))
        except (TypeError, ValueError):
            out[name] = None
    return out


def _copy_value(part: str, vals: dict) -> float | None:
    part = part.strip()
    if part in vals:
        return vals[part]
    m = re.fullmatch(r"(\*\d+)x(\d+)", part)
    if m and vals.get(m.group(1)) is not None:
        return vals[m.group(1)] * int(m.group(2))
    return None


def haplotype_activity(hap: str, vals: dict | None = None) -> tuple[float | None, list[str]]:
    vals = vals if vals is not None else allele_values()
    total, unknown = 0.0, []
    for part in hap.split("+"):
        v = _copy_value(part, vals)
        if v is None:
            unknown.append(part.strip())
        else:
            total += v
    return (None if unknown else total), unknown


def diplotype_activity(dip: str, vals: dict | None = None) -> tuple[float | None, list[str]]:
    haps = dip.split("/")
    if len(haps) != 2:
        return None, [dip]
    scores, unknown = [], []
    for h in haps:
        s, u = haplotype_activity(h, vals)
        scores.append(s)
        unknown += u
    return (None if unknown else round(sum(scores), 4)), unknown


#: What an allele of uncertain or unknown function could contribute per copy: CPIC's activity scale runs from no function (0) to normal function (1.0), so that is the range an estimate spans.
UNCERTAIN_PER_COPY = (0.0, 1.0)
ESTIMATE_SOURCE = ("CPIC CYP2D6 allele function table (data/cpic_cc0/cyp2d6_allele_function.json, CC0) for the known alleles; activity-score bands of Caudle et al., Clin Pharmacol Ther 2020 "
                   "(CPIC CYP2D6 guideline); the uncertain allele's range is the scale's own 0 (no function) to 1.0 (normal function) per copy")


def _bounds(dip: str, vals: dict) -> tuple[float, float, list[str]] | None:
    """(lowest, highest, uncertain alleles) of a diplotype's activity score when each uncertain or unlisted allele may take any value from 0 to 1.0 per copy; None when the diplotype is malformed."""
    haps = dip.split("/")
    if len(haps) != 2:
        return None
    lo = hi = 0.0
    unc: list[str] = []
    for h in haps:
        for part in h.split("+"):
            part = part.strip()
            v = _copy_value(part, vals)
            if v is not None:
                lo += v
                hi += v
                continue
            m = re.fullmatch(r"(\*\d+)x(\d+)", part)
            copies = int(m.group(2)) if m else 1
            unc.append(m.group(1) if m else part)
            lo += UNCERTAIN_PER_COPY[0] * copies
            hi += UNCERTAIN_PER_COPY[1] * copies
    return lo, hi, unc


def uncertain_allele_estimate(options: list[str], gene_def: dict, classify) -> dict:
    """The labeled estimate shown BESIDE CPIC's Indeterminate when an allele of uncertain or unknown function causes it (project decision 2026-12-03, "Show the estimate").

    The activity-score range spans the uncertain allele's possible values and the phenotype under each end is named. CPIC's own assignment (Indeterminate) and its recommendation text are untouched; {} when no
    option holds an uncertain allele."""
    vals = allele_values()
    got = [b for b in (_bounds(d, vals) for d in options) if b]
    if not got or not any(b[2] for b in got):
        return {}
    lo, hi = round(min(b[0] for b in got), 4), round(max(b[1] for b in got), 4)
    unc = sorted({u for b in got for u in b[2]})
    p_lo, p_hi = (re.sub(r"\s*\([A-Z]+\)$", "", classify(x, gene_def["phenotype_bins"])[0]) for x in (lo, hi))
    names = ", ".join(unc)
    ends = f"{p_lo} at {lo:.2f}" if p_lo == p_hi else f"{p_lo} at {lo:.2f} to {p_hi} at {hi:.2f}"
    return {"expected_activity_range": {"low": lo, "high": hi}, "expected_phenotype_range": {"low": p_lo, "high": p_hi},
            "expected_activity_line": (f"Estimated: allele function uncertain per CPIC; not CPIC's assignment. Activity score {lo:.2f} to {hi:.2f} ({names} anywhere from no function to normal function): "
                                       f"{ends}."),
            "expected_activity_label": ESTIMATED,
            "expected_activity_basis": (f"the known allele(s)' CPIC activity values plus 0 to 1.0 per copy for {names}, whose function CPIC lists as uncertain or unknown; "
                                        "the phenotype is named at each end of that range and CPIC does not assign one"),
            "expected_activity_source": ESTIMATE_SOURCE}


def apply_read_call(result: dict, call, gene_def: dict, classify) -> dict:
    """The CYP2D6 gene result rebuilt from a usable read-based call; `result` unchanged when the call is not usable."""
    if call is None or not getattr(call, "usable", False):
        return result
    options = [d.strip() for d in str(call.diplotype).split(";") if d.strip()]
    scored = [(d, *diplotype_activity(d)) for d in options]
    codes = set()
    for d, a, unk in scored:
        codes.add(None if a is None else classify(a, gene_def["phenotype_bins"])[1])
    # THE SNV PANEL'S OWN STATUS LINES DO NOT SURVIVE A READ CALL. They state what a panel of seven single-base sites could not see: unread deletion sites (*3, *6), unresolved structural variation,
    # untyped required sites, the estimate beside an Indeterminate panel result, and a "treat as provisional" confidence. A call made from the reads saw all of that, and a card that still said otherwise
    # contradicted its own phenotype line.
    stale = ("unreachable_phenotypes", "ceiling_disclosure", "incomplete_note", "untyped_required_sites", "expected_activity", "expected_activity_line", "expected_activity_label", "expected_activity_basis",
             "expected_activity_source", "typed_sites_activity", "typed_sites_line", "typed_sites_label", "typed_sites_basis", "coverage_caveat", "phase_caveat")
    base = {k: v for k, v in result.items() if k not in stale}
    tag = (getattr(call, "provenance", None) or {}).get("tag") or "version not recorded"
    base.update(method=METHOD, diplotype=call.diplotype, read_call_filter=call.filter, read_call_tool=call.provenance,
                structural_status="RESOLVED_FROM_READS", structural_unresolved=[], call_status="COMPLETE_FOR_SUPPORTED_ALLELES",
                unread_deletion_sites=[], deletion_site_note="", um_caveat="", confidence="read-based",
                confidence_note=(f"Copy number, CYP2D6/CYP2D7 hybrids and the *3 and *6 single-base deletions were resolved from the sequencing reads by Cyrius {tag} (filter {call.filter or 'none'}); "
                                 "the single-base panel's untyped-site limits do not apply to this call."),
                read_call_statement=(f"Resolved from the reads by Cyrius {tag}: copy number, CYP2D6/CYP2D7 hybrid structures and the *3 and *6 sites (filter {call.filter or 'none'})."),
                snv_based_result={k: result.get(k) for k in ("phenotype", "phenotype_code", "activity_score")})
    if None in codes or len(codes) != 1:
        unknown = sorted({u for _, _, unk in scored for u in unk})
        why = (f"allele(s) of uncertain or unknown function: {', '.join(unknown)}" if unknown
               else f"the possible diplotypes ({'; '.join(options)}) give different phenotypes")
        base.update(indeterminate=True, activity_score=None, phenotype=f"Indeterminate — {why}", phenotype_code="IND",
                    phenotype_class="pheno-indeterminate", drug_recs=gene_def["drug_recs"])
        if unknown:
            base.update(uncertain_allele_estimate(options, gene_def, classify))
        return base
    a = scored[0][1]
    label, code, cls = classify(a, gene_def["phenotype_bins"])
    base.update(indeterminate=False, activity_score=a, phenotype=label, phenotype_code=code, phenotype_class=cls,
                drug_recs=gene_def["drug_recs"])
    return base
