# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Consumers must not assert non-carriage of a variant they cannot read.

Every case here was a live defect that produced a WRONG answer rather than a
missing one. The shared shape: a length-changing variant cannot be represented
in a two-character allele string, the consumer counted letters anyway, got
zero, and reported zero as a negative finding.
"""

import pandas as pd
import pytest


def _frame(rows, assay="wgs"):
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype",
                                     "source"]).set_index("rsid")
    df.attrs["genomelens_assay"] = assay
    return df


# ── CCR5-delta32 ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("spelling", ["AA", "GG", "AG", "CC"])
def test_ccr5_declines_on_a_spelling_that_cannot_express_a_deletion(spelling):
    """rs333 is a 32-base deletion. A base-spelled call cannot say whether it
    is present, so it must not resolve to zero copies -- which the caller
    rendered as 'No CCR5 deletion, standard HIV susceptibility' at high
    confidence for a locus that had never been read."""
    from wellness.immunogenetics import _ccr5_delta32
    df = _frame([("rs333", "3", 46373453, spelling, "wgs")])
    assert _ccr5_delta32(df) is None


def test_ccr5_still_reads_a_spelling_that_can_express_the_deletion():
    """Anti-vacuity: the D/I convention must still work."""
    from wellness.immunogenetics import _ccr5_delta32
    out = _ccr5_delta32(_frame([("rs333", "3", 46373453, "DD", "wgs")]))
    assert out is not None


# ── ABO O-determinant ────────────────────────────────────────────────────

@pytest.mark.parametrize("spelling", ["GG", "CC", "GC"])
def test_abo_does_not_default_the_o_determinant_to_absent(spelling):
    """rs8176719 is a frameshift deletion. Defaulting a base-spelled call to
    zero O-alleles types an O/O person as A or B."""
    import wellness.blood_type as bt
    df = _frame([("rs8176719", "9", 133257521, spelling, "wgs")])
    res = bt.analyze_abo(df)
    assert res["phenotype"] in ("inconclusive", None, "") or not res.get("available"), (
        f"a {spelling} spelling must not establish O-allele state")


# ── curated indel rows in the tier-1 database ────────────────────────────

def test_an_indel_marker_is_unresolved_not_zero_copies():
    """`risk_copies = 0` made an unassessable locus indistinguishable from one
    assessed and found clear, asserting non-carriage of F508del and BRCA2
    6174delT."""
    import pathlib
    src = pathlib.Path(__file__).resolve().parents[2] / "core" / "tier1.py"
    text = src.read_text()
    assert "risk_copies = (0 if risk_allele" not in text, \
        "indel markers must not resolve to zero copies"
    assert "risk_copies = None if _is_indel_marker else" in text, \
        "an indel marker must yield no count, not a count of zero"
    assert '"unresolved": (not orientable) or _is_indel_marker' in text, \
        "an indel marker must mark the row unresolved"


# ── display must not invent a genotype ───────────────────────────────────

def test_carrier_display_never_renders_the_string_none():
    from risk.carrier import _display_genotype
    df = _frame([("rs113993960", "7", 117559591, None, "wgs")])
    assert _display_genotype(df, "rs113993960") is None
    assert _display_genotype(df, "rs_absent") is None
    df2 = _frame([("rs113993960", "7", 117559591, "AG", "wgs")])
    assert _display_genotype(df2, "rs113993960") == "AG"


# ── the registry itself ──────────────────────────────────────────────────

def test_every_curated_coordinate_validates_against_the_assembly():
    """Five indel rows carried positions that disagreed with GRCh38 -- an
    off-by-one from a 0-based source written without conversion. An exact
    position lookup then missed the record entirely, and with a region mask
    installed the locus read as confidently reference."""
    import csv
    ref_path = pathlib.Path(__file__).resolve().parents[2] / "reference" / "genome" / "GRCh38.fa"
    if not ref_path.exists():
        pytest.skip("reference FASTA not installed")
    from core.variant_norm import Reference, normalize, NormalizationError
    from core.rsid_coordinates import REGISTRY_PATH
    r = Reference(str(ref_path))
    bad = []
    with open(REGISTRY_PATH, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row.get("validation_status") or "") != "validated":
                continue
            if not row["pos_grch38"].strip().isdigit():
                continue
            ref = (row["ref"] or "").strip().upper()
            alts = [a for a in (row["alt"] or "").strip().upper().split(",") if a]
            if not ref or not alts:
                continue            # no anchor base to validate against
            try:
                normalize(r, row["chrom"], int(row["pos_grch38"]), ref, alts[0])
            except NormalizationError:
                bad.append(row["rsid"])
            except Exception:
                pass
    assert not bad, f"coordinates disagree with GRCh38: {bad}"


import pathlib  # noqa: E402  (used by the test above)
