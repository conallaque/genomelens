# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The VCF the chip imputation writes for Beagle names the program, not a private project (E-952).

`core.imputation.chip_to_vcf` wrote a `##source=` line naming the developer's own folder, into a file the program hands to another tool. The header names GenomeLens
and the module now, as `core/pharmcat_lift37.py`'s does. Only that line changes: the records, the contig lines and the sample column are what they were, and the imputation cache is
keyed by the input file's hash (`cache_path_for`), not by this temporary file, so no cached result is lost. Synthetic genotypes only.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from core import artifact_emission as ae
from core import imputation

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture()
def emission(tmp_path):
    ae.reset()
    ae.establish(established_by="test_chip_vcf_source_line", private_roots=(tmp_path,))
    yield tmp_path
    ae.reset()


def _chip() -> pd.DataFrame:
    return pd.DataFrame({"chrom": ["1", "2", "X", "3"], "pos": [100, 200, 300, 400], "genotype": ["AG", "CC", "TT", "--"]},
                        index=pd.Index(["rs1", "rs2", "rs3", "rs4"], name="rsid"))


def test_the_source_line_names_the_program_and_no_private_project(emission):
    out = emission / "chip.vcf"
    imputation.chip_to_vcf(_chip(), "S1", out)
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "##fileformat=VCFv4.2"
    assert lines[1].startswith("##source=GenomeLens core/imputation.py")


def test_the_rest_of_the_file_is_what_it_was(emission):
    out = emission / "chip.vcf"
    imputation.chip_to_vcf(_chip(), "S1", out)
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[2:25] == [f"##contig=<ID={c}>" for c in [str(i) for i in range(1, 23)] + ["X"]]
    assert lines[25] == '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
    assert lines[26] == "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"
    records = [ln.split("\t")[:3] for ln in lines[27:]]
    assert records == [["1", "100", "rs1"], ["2", "200", "rs2"], ["X", "300", "rs3"]]       # the no-call is dropped, as before
