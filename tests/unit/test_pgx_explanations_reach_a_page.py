# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every written explanation a PGx result carries is rendered, or allowlisted here with its reason (E-272, E-273).

THE DEFECT CLASS THIS CLOSES. A producer computes a sentence saying why a number is what it is, attaches it to the
result, and no page ever reads it. Twice in one day: E-272, where a CYP2C19 `*17` copy's withdrawn impact left the
card showing a called increased-function allele at 0 beside a score the reader could not reproduce; and E-273, where
TPMT's phase caveat -- "a poor metabolizer cannot be excluded; confirm before a thiopurine is dosed" -- was computed
and never shown, on a dose that differs about tenfold between the two readings. Both were found by hand. This test
finds the next one.

HOW. Every key a PGx result carries whose name ends in a word that means "an explanation" must appear somewhere in
`report/`. A key that genuinely does not belong on a page goes in ALLOWLIST with the reason, so the next person reads
a decision rather than an omission.

SYNTHETIC GENOTYPES ONLY -- the frames below are hand-written to exercise the gene paths; no genome is read.
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pandas as pd
import pytest

import pgx.core as pc

ROOT = Path(__file__).resolve().parents[2]
#: `_line` is included deliberately: a `*_line` key IS the sentence a page is meant to print, and E-272 was
#: exactly such a key going unrendered, so leaving it out would have let the defect that prompted this through.
SUFFIXES = ("_note", "_notes", "_reason", "_basis", "_caveat", "_why", "_explanation", "_disclosure", "_line")

#: A PGx explanation that is deliberately not on a page, and why. Add to this only with a reason a reader would accept.
ALLOWLIST: dict[str, str] = {
    "confidence_note": "rendered through the confidence badge's tooltip and its own text, not by key name",
}

#: Genotypes that exercise the gene paths which attach explanations: a masked copy (E-272), an unresolved phase
#: (E-273), a withheld normal call, an indeterminate gene, and an ordinary call.
CASES: dict[str, dict[str, str]] = {
    "CYP2C19 *2/*17 (a withdrawn copy)": {"rs4244285": "GA", "rs12248560": "CT"},
    "CYP2C19 *1/*1": {"rs4244285": "GG", "rs12248560": "CC"},
    "TPMT unphased pair": {"rs1800460": "CT", "rs1142345": "TC"},
    "TPMT reference": {"rs1800460": "CC", "rs1142345": "TT"},
    "CYP2D6 partial panel": {"rs3892097": "CT", "rs1065852": "GA"},
    "SLCO1B1 decreased": {"rs4149056": "TC", "rs2306283": "AA"},
    "DPYD reference": {"rs3918290": "GG", "rs55886062": "TT", "rs67376798": "TT", "rs56038477": "CC"},
    "nothing typed": {},
}


def _results() -> dict[str, dict]:
    out = {}
    for label, genotypes in CASES.items():
        frame = pd.DataFrame.from_dict({k: {"genotype": v} for k, v in genotypes.items()}, orient="index")
        if frame.empty:
            frame = pd.DataFrame(columns=["genotype"])
        res = pc.analyze_pgx(frame)
        for gene, r in (res.get("per_gene") or {}).items():
            out[f"{label} / {gene}"] = r
    return out


@pytest.fixture(scope="module")
def report_source() -> str:
    files = subprocess.run(["git", "ls-files", "report/*.py", "report/**/*.py"],
                           cwd=ROOT, capture_output=True, text=True).stdout.split()
    assert files, "no report sources found; the guard would pass vacuously"
    return "\n".join((ROOT / f).read_text(encoding="utf-8") for f in files)


def test_every_explanation_a_pgx_result_carries_is_rendered_or_allowlisted(report_source):
    missing: dict[str, set[str]] = {}
    for where, result in _results().items():
        for key, value in result.items():
            if not key.endswith(SUFFIXES) or key in ALLOWLIST or not str(value or "").strip():
                continue
            if not re.search(rf'["\[]{re.escape(key)}["\]]', report_source):
                missing.setdefault(key, set()).add(where)
    assert not missing, (
        "PGx results carry written explanations that no page reads. Render them, or add each to ALLOWLIST with a "
        "reason:\n" + "\n".join(f"  {k}: e.g. {sorted(v)[0]}" for k, v in sorted(missing.items())))


def test_the_guard_would_have_caught_the_two_defects_that_prompted_it():
    # Both keys are live on these results, so the check above is exercised rather than vacuous.
    by_case = _results()
    assert by_case["CYP2C19 *2/*17 (a withdrawn copy) / CYP2C19"]["masked_activity_line"]
    assert by_case["TPMT unphased pair / TPMT"]["phase_caveat"]


def test_the_allowlist_states_a_reason_for_every_entry():
    for key, reason in ALLOWLIST.items():
        assert key.endswith(SUFFIXES) and len(reason) > 20, key
