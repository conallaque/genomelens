# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Generated report text must not name an assay the run did not use.

A 30x whole genome told its reader, repeatedly, that findings were "not
tested on this chip". The wording matters beyond tidiness: in the carrier
and pharmacogenomic sections the reader's next step is whether to order a
confirmatory test, and naming the wrong assay misstates what was already
ruled out.

Three repairs were legitimate and this test allows all three:
  * take the assay from the result dict, stamped by the producer;
  * attribute the limit to the PANEL or the METHOD where that is the real
    constraint ("a 20-marker panel is coarse" is true on either assay);
  * claim no assay at all ("Not tested"), which is never wrong.

What it forbids is a fresh hard-coded chip claim in generated output.
"""
from __future__ import annotations

import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[2]

#: Prose that asserts the run used a consumer array.
_CLAIM = re.compile(r"on this chip|chip-based|consumer chip", re.I)

#: Pinned at what is there now. Lower it when a site is fixed; a rise is a
#: new hard-coded claim and that is what this test exists to catch.
#:
#: The five in `risk/family_planning.py` are each deliberate, and the reason
#: differs per line -- worth stating so nobody "fixes" them blindly:
#:   241  prose inside a docstring explaining this very repair
#:   421  a docstring describing what the module covers
#:   548  SMN1: dosage-based carrier testing, a true statement about chips
#:        whose conclusion (a dosage assay is required) holds on a 30x run
#:   701  BRCA founder variants: same shape, and rewriting it to imply
#:        sequencing covers them risks false reassurance
#:   893  the assay-CONDITIONAL clause, emitted only when the assay IS a
#:        chip -- correct by construction
def _renderer_files():
    from report import renderers
    return [p.relative_to(ROOT).as_posix() for p in renderers.source_files()]


_ALLOWED = {
    **{rel: 0 for rel in _renderer_files()},     # the modules that were report/renderers.py
    "risk/family_planning.py": 5,
}


def _claims(path: pathlib.Path) -> list[str]:
    out = []
    for i, line in enumerate(path.read_text(encoding="utf-8").split("\n"), 1):
        stripped = line.lstrip()
        if stripped.startswith("#"):        # rationale comments are not output
            continue
        if _CLAIM.search(line):
            out.append(f"{path.name}:{i}: {stripped[:100]}")
    return out


def test_generated_report_text_does_not_hard_code_a_chip_assay():
    for rel, allowed in _ALLOWED.items():
        found = _claims(ROOT / rel)
        assert len(found) <= allowed, (
            f"{rel}: {len(found)} hard-coded chip claims, pinned at "
            f"{allowed}:\n  " + "\n  ".join(found))


def test_the_assay_vocabulary_module_is_what_these_modules_use():
    """Anti-vacuity: if nothing imported `core.assay` the pin above could be
    satisfied by deleting the word rather than by describing the run."""
    from core import assay

    assert assay.noun("wgs") == "sequencing"
    assert assay.noun("chip") == "chip"
    assert assay.noun("unknown") == "input data"
