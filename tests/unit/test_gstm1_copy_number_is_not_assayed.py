# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A rule that needs a copy number must say so, not evaluate to zero.

`pgx/interactions.py` carried `_dose(snps_df, "rs366631", "DEL")` as a stand-in
for a GSTM1 null call. `_dose` counts a letter inside a two-character genotype
string, so `"AG".count("DEL")` is 0 -- structurally, for every genotype that
exists. The value could only ever be 0 or None, and the compound rule gated on
`>= 1` was dead code that had never fired in any run.

It was benign only by accident. Had the expression worked as intended it would
have asserted a whole-gene deletion from a linked proxy SNP -- a marker that
may be in linkage disequilibrium with the null allele in some populations and
says nothing about copy number in an individual. `core.capabilities` already
records CNVs as UNSUPPORTED. The defect was that this module encoded that fact
as arithmetic instead of consulting it.

The rule is now WITHHELD rather than skipped, because skipping it silently
would read as "no compound risk found" -- a negative nothing supports.
"""

import pathlib

import pandas as pd
import pytest

from core.capabilities import BY_NAME
from pgx import interactions as ix


def _frame(gt):
    df = pd.DataFrame([("rs1801133", "1", 11796321, gt, "wgs", 1)],
                      columns=["rsid", "chrom", "pos", "genotype",
                               "source", "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


@pytest.mark.parametrize("gene", ["GSTM1", "GSTT1"])
def test_copy_number_is_never_a_number(gene):
    cn, why = ix.gene_copy_number(_frame("CT"), gene)
    assert cn is None
    assert gene in why and "not assayed" in why


def test_the_reason_names_the_proxy_as_a_proxy():
    """The failure mode is treating a linked marker as the deletion."""
    _, why = ix.gene_copy_number(_frame("CT"), "GSTM1")
    assert "rs366631" in why
    assert "linked proxy" in why
    assert "cannot establish a deletion" in why


def test_the_reason_is_derived_from_the_capability_layer():
    """Not a sentence someone typed. If CNV support ever changes, this
    changes with it instead of going stale."""
    _, why = ix.gene_copy_number(_frame("CT"), "GSTM1")
    assert BY_NAME["CNVs"].state.value in why


def test_no_dose_call_passes_a_sentinel_where_a_base_belongs():
    """The specific defect, checked structurally.

    A raw text scan was tried first and flagged this file's own docstring,
    which quotes the expression in order to explain it. Prose that describes
    a defect is not the defect. The check walks the AST for a `_dose` call
    whose allele argument is not a single base, which is the thing that
    cannot be reintroduced unnoticed.
    """
    import ast
    tree = ast.parse(pathlib.Path(ix.__file__).read_text())
    bad = []
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name)
                and node.func.id == "_dose"):
            continue
        for arg in node.args[1:]:
            if (isinstance(arg, ast.Constant) and isinstance(arg.value, str)
                    and (len(arg.value) != 1
                         or arg.value.upper() not in "ACGT")
                    and not arg.value.startswith("rs")):
                bad.append(f"line {node.lineno}: _dose(..., {arg.value!r})")
    assert not bad, (
        "a dose call is counting something that is not a base; "
        + "; ".join(bad))


def test_a_rule_needing_a_copy_number_is_withheld_not_skipped():
    """Silence would read as 'no compound risk found'."""
    # plus-strand genotypes: rs1801133 REF G, C677T ALT A (gene on minus)
    r = ix.detect_interactions(_frame("GA"))
    assert r["n_withheld"] == 1
    w = r["withheld"][0]
    assert w["missing_input"] == "GSTM1 copy number"
    assert "copy-number assay" in w["what_would_resolve_it"]


def test_the_withheld_record_carries_what_was_resolved():
    """A partially-answerable rule should show its resolved half, or the
    reader cannot tell a missing input from a missing genome."""
    w = ix.detect_interactions(_frame("AA"))["withheld"][0]
    assert w["resolved_inputs"] == ["rs1801133 (MTHFR C677T) dose 2"]


def test_nothing_is_withheld_when_the_other_input_does_not_qualify():
    """Anti-vacuity in the other direction: a non-carrier does not generate
    a withheld record, or every report would carry one."""
    assert ix.detect_interactions(_frame("GG"))["n_withheld"] == 0


def test_the_compound_finding_still_never_fires():
    """It should not. There is no copy number, and inventing one from the
    proxy is the thing being prevented -- withholding is the fix, not
    making the rule fire."""
    for gt in ("GG", "GA", "AA"):
        titles = {f["title"] for f in ix.detect_interactions(_frame(gt))["findings"]}
        assert not any("Detox Compound" in t for t in titles)


def test_withheld_and_findings_are_separate_keys():
    """Merging not-assessed into evaluated-and-negative manufactures
    reassurance, which is the whole reason for the split."""
    r = ix.detect_interactions(_frame("CT"))
    assert "withheld" in r and "findings" in r
    assert r["withheld"] is not r["findings"]
