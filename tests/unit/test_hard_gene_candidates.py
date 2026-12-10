# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The callers reviewed for GBA, HBA1, HBA2 and PMS2 and refused, with the license text that decided it (route 03, lane B, B15, 2026-11-24).

The two tools that read these genes from sequencing data are Gauchian (Illumina, short reads, GBA) and Paraphase (PacBio, long reads, GBA, HBA1/HBA2, PMS2, SMN). Their license files were read from
the repositories; neither is permissive at any version, so neither is adopted and the genes have no permissive caller. These tests hold the record: what was read, that nothing refused can be
installed or imported by accident, and that a candidate stays refused only while its license says so.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from core.caller_licensing import (
    DEPENDENCIES,
    HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER,
    REFUSED_CANDIDATES,
    LicenceBucket,
    audit,
)
from core.external_callers import ToolRefused, resolve_tool

ROOT = Path(__file__).resolve().parents[2]
DOC = (ROOT / "docs" / "HARD_GENE_CALLERS.md").read_text(encoding="utf-8")


def test_the_two_candidates_are_recorded_with_the_license_files_that_decided_them():
    assert set(REFUSED_CANDIDATES) == {"gauchian", "paraphase"}
    for key, c in REFUSED_CANDIDATES.items():
        assert c.read_on == "2026-11-24" and c.reason and c.genes, key
        assert c.evidence and all(re.fullmatch(r"[0-9a-f]{64}", sha) for _ref, _file, sha in c.evidence), key
    g = REFUSED_CANDIDATES["gauchian"]
    assert (g.version_reviewed, g.license_at_version, g.bucket_at_version) == ("v1.0.2", "GPL-3.0", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS)
    assert (g.license_at_default_branch, g.bucket_at_default_branch) == ("PolyForm Strict 1.0.0", LicenceBucket.RESTRICTED)
    assert {ref for ref, _f, _s in g.evidence} == {"v1.0.2", "master"}
    p = REFUSED_CANDIDATES["paraphase"]
    assert p.bucket_at_version is LicenceBucket.RESTRICTED and "PacBio instrument" in p.reason and "HiFi" in p.reason


def test_a_candidate_stays_refused_only_while_its_license_is_not_permissive():
    """If a tool's license at the version reviewed becomes permissive it must be reviewed again, not left on this list."""
    for key, c in REFUSED_CANDIDATES.items():
        assert c.bucket_at_version is not LicenceBucket.PERMISSIVE, key


def test_nothing_refused_can_be_installed_resolved_or_counted_as_consumed():
    from tools.builders import install_pinned_tool as ip
    for key in REFUSED_CANDIDATES:
        assert key not in DEPENDENCIES and key not in ip.SOURCES, key
        with pytest.raises(ToolRefused):
            resolve_tool(key)
    # the consumed dependencies and their relicensing audit are exactly what they were
    assert audit()["relicensed_after_release"] == 5 and audit()["refused_candidates"] == ["gauchian", "paraphase"]


def test_the_genes_without_a_permissive_caller_are_the_four_and_each_names_candidates_that_were_reviewed():
    assert set(HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER) == {"GBA", "HBA1", "HBA2", "PMS2"}
    for gene, names in HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER.items():
        assert names and set(names) <= set(REFUSED_CANDIDATES), gene
        assert all(gene in REFUSED_CANDIDATES[n].genes for n in names), gene


def test_the_hard_genes_that_do_have_a_permissive_caller_are_not_on_the_list():
    for key in ("cyrius", "t1k", "smn_copy_number_caller"):
        assert DEPENDENCIES[key].bucket_at_pin is LicenceBucket.PERMISSIVE, key
    assert not {"CYP2D6", "SMN1", "SMN2", "HLA-A", "HLA-B", "HLA-C"} & set(HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER)


def test_the_doc_says_what_was_refused_and_why():
    for c in REFUSED_CANDIDATES.values():
        assert c.name in DOC
        for _ref, _file, sha in c.evidence:
            assert sha[:12] in DOC, (c.name, sha)
    assert "no permissive caller" in DOC.lower()
