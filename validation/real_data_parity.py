"""Build payload + HTML for every real public sample and check parity.

Used by both the validation run and the real-data parity test, so the
thing asserted in CI is the thing that produced the reported numbers.
"""
from __future__ import annotations

import json
import os
import pathlib
import re
import sys
from html import escape, unescape

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from core.bloodwork_ingest import ingest_bloodwork              # noqa: E402
from report.hormone_html import render_hormone_html             # noqa: E402
from wellness.hormone_genetics import HORMONE_VARIANTS          # noqa: E402
from wellness.hormone_payload import (SUPPRESSED_IN_HTML,       # noqa: E402
                                      build_payload)
from wellness.hormone_reconciliation import reconcile           # noqa: E402
from wellness.phenoage_provenance import phenoage_with_provenance  # noqa: E402

CACHE = pathlib.Path(os.environ.get(
    "GENOMELENS_PUBVAL_CACHE",
    str(pathlib.Path.home() / ".cache" / "genomelens" / "pubval")))

SAMPLES = [
    {"sample_id": "PUBLIC_001", "labs": "health_record.xml", "sex": None,
     "genotypes": {}},
    {"sample_id": "PUBLIC_002", "labs": "c67_doc.xml", "sex": None,
     "genotypes": {}},
    {"sample_id": "PUBLIC_HOLDOUT_001",
     "labs": "scan/PUBLIC_HOLDOUT_001_Health_Summary_Report.pdf",
     "sex": "male", "genotypes": "FIRST_HOLDOUT_RUN"},
    {"sample_id": "PUBLIC_END_TO_END_001", "labs": "c31_directlabs.pdf",
     "sex": "male", "genotypes": "FIRST_END_TO_END_RUN"},
]


def _markers(path: pathlib.Path) -> dict:
    """Markers exactly as the canonical boundary reports them.

    THIS FUNCTION USED TO BE A SECOND IMPLEMENTATION. It chose the reader by
    file extension, resolved labels with its own call to `resolve_marker`,
    and built every `MarkerValue` with `provenance=Provenance.MEASURED`
    hardcoded.

    That last part is the reason this mattered. A parity harness exists to
    check that production preserves provenance -- and this one overwrote
    provenance with a constant before comparing. A document declaring an
    input SYNTHETIC_TEST_INPUT would have been recorded as measured by the
    harness itself, so the check could not have failed however wrong
    production became. A validator that re-implements the semantics it is
    meant to verify agrees with itself.

    It now delegates. Whatever `core.bloodwork_ingest` decides about format
    dispatch, aliases, units, synthetic declarations and provenance is what
    parity is measured against, because that is what production uses.
    """
    ing = ingest_bloodwork(str(path))
    return dict(ing.markers)


def _genotypes(which) -> dict:
    if not which:
        return {}
    root = pathlib.Path(__file__).resolve().parent / which
    if which == "FIRST_HOLDOUT_RUN":
        data = json.loads((root / "genetic_findings.json").read_text())
        return {g["rsid"]: g for g in data}
    data = json.loads((root / "result.json").read_text())
    return data.get("genotypes", {})


def build_one(spec: dict) -> tuple[dict, str]:
    labs = CACHE / spec["labs"]
    markers = _markers(labs)
    genos = _genotypes(spec["genotypes"])
    recon = []
    for var in HORMONE_VARIANTS:
        f = dict(genos.get(var.rsid, {"status": "unresolvable"}))
        f.update({"rsid": var.rsid, "gene": var.gene, "trait": var.trait,
                  "tier": var.tier.value, "studied_sex": var.studied_sex,
                  "expected_direction": var.direction})
        r = reconcile(f, markers, subject_sex=spec["sex"])
        recon.append({"rsid": var.rsid, "trait": var.trait,
                      "state": r["state"], "reason": r.get("reason", ""),
                      "effect_allele": var.effect_allele,
                      "expected_direction": var.direction,
                      "tier": var.tier.value, "sex": var.studied_sex})
    pa = phenoage_with_provenance({}, None)
    payload = build_payload(
        sample_id=spec["sample_id"], markers=markers, genotypes=genos,
        reconciliation=recon, phenoage=pa, subject_sex=spec["sex"],
        limitations=["Public validation sample. Software behaviour only; "
                     "no clinical conclusion is drawn."])
    return payload, render_hormone_html(payload)


def _blocks(html: str, attr: str) -> list[tuple[str, str]]:
    """Every element carrying `attr`, as (key, scope) in document order.

    Scoping is the whole point. A document-wide substring search proves a
    string occurs SOMEWHERE, which is a different claim from the one
    parity needs -- it cannot distinguish rs1->CONCORDANT / rs2->DISCORDANT
    from those two states swapped between the rows, because either way
    both strings are present.

    The scope of a match runs to the START OF THE NEXT match, not to the
    next closing tag. These blocks nest same-tag children, so closing-tag
    matching truncates the scope at the first inner </div> and reports
    every later field as missing.
    """
    hits = list(re.finditer(rf'<\w+[^>]*\b{attr}="([^"]*)"', html))
    out: list[tuple[str, str]] = []
    for i, m in enumerate(hits):
        stop = hits[i + 1].start() if i + 1 < len(hits) else len(html)
        out.append((unescape(m.group(1)), html[m.end():stop]))
    return out


def _by_key(html: str, attr: str) -> dict:
    return dict(_blocks(html, attr))


def parity_failures(payload: dict, html: str) -> list[str]:
    """Every payload claim not carried by the HTML element that owns it."""
    bad: list[str] = []

    def want(value, where: str, scope: str) -> None:
        if value in (None, "", [], {}):
            return
        needle = escape(str(value))
        if needle not in scope and str(value) not in scope:
            bad.append(f"{where}: {value!r} absent from its own element")

    markers = _by_key(html, "data-marker")
    for m in payload["measured_markers"]:
        cid = m["canonical_id"]
        scope = markers.get(cid)
        if scope is None:
            bad.append(f"marker {cid}: no row in the HTML")
            continue
        for k in ("original_label", "value", "unit", "abnormal",
                  "provenance", "reference_low", "reference_high"):
            if k in SUPPRESSED_IN_HTML:
                continue
            want(m[k], f"marker {cid}.{k}", scope)

    genos = _by_key(html, "data-genotype")
    for g in payload["genotypes"]:
        scope = genos.get(g["rsid"])
        if scope is None and any(g[k] for k in ("build", "zygosity")):
            bad.append(f"genotype {g['rsid']}: no row in the HTML")
            continue
        for k in ("build", "coordinate", "ref", "alt", "zygosity",
                  "effect_allele_dose", "evidence"):
            want(g[k], f"genotype {g['rsid']}.{k}", scope or "")

    # One rsID carries several traits, so the pair is the key. Blocks are
    # matched positionally against the payload's own order, then the
    # identity of each is verified rather than assumed.
    recon_blocks = _blocks(html, "data-id")
    trait_blocks = _blocks(html, "data-trait")
    for idx, r in enumerate(payload["reconciliation"]):
        scope = None
        if idx < len(recon_blocks):
            rsid_at, body = recon_blocks[idx]
            trait_at = trait_blocks[idx][0] if idx < len(trait_blocks) else ""
            if rsid_at != r["rsid"] or trait_at != r["trait"]:
                bad.append(
                    f"recon position {idx}: HTML block is "
                    f"{rsid_at}/{trait_at!r} but JSON has "
                    f"{r['rsid']}/{r['trait']!r} -- rows are out of order "
                    f"or mis-attributed")
                continue
            scope = body
        if scope is None:
            bad.append(f"recon {r['rsid']}/{r['trait']}: no block in the HTML")
            continue
        for k in ("state", "reason", "effect_allele", "expected_direction",
                  "evidence_tier", "sex_applicability", "state_meaning",
                  "interpretation_limit"):
            want(r[k], f"recon {r['rsid']}/{r['trait']}.{k}", scope)

    pa = payload["phenoage"]
    want(pa["status"], "phenoage.status", html)
    for mi in pa["missing_inputs"]:
        want(mi, "phenoage.missing_inputs", html)
    want(pa["phenotypic_age"], "phenoage.phenotypic_age", html)
    for t_ in payload["missing_measurements"]:
        want(t_, "missing_measurements", html)
    for r in payload["refusals"]:
        want(r["reason"], f"refusal {r['rsid']}", html)
    for x in payload["limitations"]:
        want(x, "limitations", html)
    return bad


if __name__ == "__main__":
    for spec in SAMPLES:
        payload, html = build_one(spec)
        bad = parity_failures(payload, html)
        print(f"{spec['sample_id']:24} markers={len(payload['measured_markers']):2} "
              f"genotypes={len(payload['genotypes'])} "
              f"recon={len(payload['reconciliation'])} "
              f"parity_failures={len(bad)}")
        for b in bad[:6]:
            print("    ", b)
