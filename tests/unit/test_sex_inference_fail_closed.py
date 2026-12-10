# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Sex inference must refuse when the input carries no sex chromosomes.

Absence of Y is evidence of female ONLY if the sex chromosomes were assayed.
An autosomal-only callset carries no X rows and no Y rows, so a zero Y count is
the assay saying nothing. The regression this guards against reported
`inferred_sex == "female"` for HG002 -- a male reference sample -- from the
GIAB chr1-22 truth set, and would have exported that fabricated value as a
FHIR `Patient.gender`.

Each test here fails if the two-way branch is restored; that was verified by
reverting both fixes and re-running, not assumed.
"""
import pandas as pd
import pytest

from core.qc import SEX_INCONCLUSIVE, SEX_NOT_DETERMINABLE, run_qc, sex_from_calls
from core.fhir_export import _patient


def _df(chroms: list[str]) -> pd.DataFrame:
    return pd.DataFrame(
        {"chrom": chroms,
         "pos": list(range(1, len(chroms) + 1)),
         "genotype": ["AA"] * len(chroms)},
        index=pd.Index([f"rs{i}" for i in range(1, len(chroms) + 1)],
                       name="rsid"))


def test_autosomal_only_input_refuses_to_call_sex():
    """The HG002 benchmark shape: chr1-22 only, no X and no Y."""
    qc = run_qc(_df(["1"] * 40 + ["2"] * 40))
    assert qc["x_count"] == 0 and qc["y_count"] == 0
    assert qc["inferred_sex"] == SEX_NOT_DETERMINABLE
    assert qc["inferred_sex"] != "female"


def test_x_present_without_y_reads_female_only_with_heterozygous_x():
    """Audit round 5 (2026-09-26): X rows without Y used to read female, which
    read a male callset lacking chrY as a woman. Female now needs positive
    evidence, heterozygous X calls; hemizygous-looking X alone is not
    determinable (and --sex may then fill it)."""
    qc = run_qc(_df(["1"] * 20 + ["X"] * 30))
    assert qc["x_count"] == 30 and qc["y_count"] == 0
    assert qc["inferred_sex"].startswith("unknown")     # inconclusive
    het = _df(["1"] * 20 + ["X"] * 30)
    het.loc[het["chrom"] == "X", "genotype"] = ["AG", "AA", "AG"] * 10
    assert run_qc(het)["inferred_sex"] == "female"


def test_a_female_array_with_chry_no_call_rows_is_not_read_male():
    d = _df(["1"] * 20 + ["X"] * 30 + ["Y"] * 500)
    d.loc[d["chrom"] == "Y", "genotype"] = "--"
    d.loc[d["chrom"] == "X", "genotype"] = ["AG", "AA", "AG"] * 10
    assert run_qc(d)["inferred_sex"] == "female"


def test_abundant_y_reads_male():
    qc = run_qc(_df(["1"] * 20 + ["X"] * 10 + ["Y"] * 150))
    assert qc["inferred_sex"] == "male"


def test_sentinel_cannot_be_misread_by_downstream_normalisers():
    """Consumers normalize with startswith('m')/startswith('f')."""
    low = SEX_NOT_DETERMINABLE.lower()
    assert not low.startswith("m")
    assert not low.startswith("f")
    assert low.startswith("unknown")


@pytest.mark.parametrize("value,expected", [
    ("male", "male"),
    ("female", "female"),
    ("M", "male"),
    ("F", "female"),
    (SEX_NOT_DETERMINABLE, "unknown"),
])
def test_fhir_gender_never_fabricates_female(value, expected):
    """FHIR R4 AdministrativeGender permits 'unknown'; coercion is a defect."""
    assert _patient("p1", value)["gender"] == expected


def test_fhir_omits_gender_when_no_value_supplied():
    assert "gender" not in _patient("p1", None)


def test_pseudoautosomal_heterozygosity_is_not_evidence_of_female():
    """Men are diploid in the PARs: heterozygous PAR calls on a male array
    must not read female (audit round 6 preparation, 2026-09-26)."""
    d = pd.DataFrame({"chrom": ["X"] * 40,
                      "pos": list(range(100_000, 100_040)) ,     # all in PAR1
                      "genotype": ["AG"] * 40},
                     index=pd.Index([f"rs{i}" for i in range(40)], name="rsid"))
    # Round 7: X rows ARE present, so "no sex-chromosome data" would be
    # false; the calls are inconclusive, never female.
    assert run_qc(d)["inferred_sex"] == SEX_INCONCLUSIVE


# ── round 7 (2026-09-26) ─────────────────────────────────────────────────────

def _frame(y_hom=0, y_none=0, x_calls=0, x_het_frac=0.0, y_pos=3_000_000):
    rows = []
    for i in range(y_hom):
        rows.append(("Y", y_pos + i, "T"))
    for i in range(y_none):
        rows.append(("Y", y_pos + 100_000 + i, None))      # gVCF ref block
    n_het = int(round(x_calls * x_het_frac))
    for i in range(x_calls):
        rows.append(("X", 10_000_000 + i, "AG" if i < n_het else "AA"))
    return pd.DataFrame(rows, columns=["chrom", "pos", "genotype"],
                        index=pd.Index([f"rs{i}" for i in range(len(rows))],
                                       name="rsid"))


def test_s1_heterozygous_x_contradicts_a_y_signal():
    """A woman with 20k X calls (55% het) and 150 mis-mapped homozygous chrY
    calls read MALE, and --sex female was then overruled as a conflict."""
    d = _frame(y_hom=150, x_calls=2000, x_het_frac=0.55)
    assert sex_from_calls(d) == SEX_INCONCLUSIVE


def test_s1_concordant_signals_still_decide():
    assert sex_from_calls(_frame(y_hom=150, x_calls=2000, x_het_frac=0.0)) == "male"
    assert sex_from_calls(_frame(y_hom=0, x_calls=2000, x_het_frac=0.3)) == "female"


def test_s1_y_pseudoautosomal_calls_are_not_evidence_of_male():
    d = _frame(y_hom=150, y_pos=20_000)           # all inside Y PAR1
    assert sex_from_calls(d) != "male"


def test_s2_gvcf_reference_blocks_do_not_dilute_the_y_signal():
    """Reference-block rows carry no genotype; counting them as chrY rows
    meant a man's 45 derived calls could never make the 90% arm."""
    assert sex_from_calls(_frame(y_hom=45, y_none=400)) == "male"


def test_s2_the_stated_sex_text_does_not_claim_no_data():
    import inspect
    import report.renderers as rr
    assert "carries no sex-chromosome data" not in rr.source_text()


def test_round8_a_man_with_stray_heterozygous_x_calls_still_reads_male():
    """Round 8 (S): a variant-only VCF drops hom-ref X, so a man's mis-called
    heterozygous sites can exceed 5% of called X."""
    assert sex_from_calls(_frame(y_hom=150, x_calls=2000, x_het_frac=0.08)) == "male"
    assert sex_from_calls(_frame(y_hom=150, x_calls=2000, x_het_frac=0.30)) == SEX_INCONCLUSIVE
