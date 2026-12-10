# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The validation harness may not become an ungoverned artifact writer.

A directory-level skip was added to `_PRODUCTION_SKIP_DIRS` first and was
wrong. It silenced one provenance write and, with it, every write any
future file under `validation/` might make -- including the one that
matters: a validation harness that runs the pipeline over a genome and
writes a report. That is precisely the emission the boundary exists to
govern, and the skip would have hidden it with no diagnostic at all.

These tests pin the narrower arrangement: `validation/` IS scanned, and
exactly one write in it is excluded, by file, by call, with a reason.
"""
from __future__ import annotations

import pathlib
import re

import pytest

from core import artifact_emission as ae

ROOT = pathlib.Path(__file__).resolve().parents[2]

#: A label naming an analyte, versus one carrying a reading. "Glucose" is
#: a label; "Glucose 96" and "96 mg/dL" are not.
_MEASUREMENT = re.compile(r"\d+\s*(?:\.\d+)?\s*"
                          r"(?:mg/dL|mmol/L|g/dL|K/uL|ng/mL|IU/L|%|$)")


def _looks_like_a_measurement(label: str) -> bool:
    return bool(_MEASUREMENT.search(str(label)))


def test_validation_is_not_skipped_wholesale() -> None:
    """The directory must still be walked."""
    assert "validation" not in ae._PRODUCTION_SKIP_DIRS, (
        "validation/ was added to the skip set. A directory skip exempts "
        "files that do not exist yet, including a future harness that "
        "writes a participant report."
    )


def test_validation_files_are_scanned_as_production() -> None:
    assert ae._is_production_file("validation/build_public_manifest.py")
    assert ae._is_production_file("validation/some_future_harness.py")


def test_the_manifest_write_is_excluded_by_site_not_by_directory() -> None:
    hits = [e for e in ae.EXCLUDED_SITES
            if e.file == "validation/build_public_manifest.py"]
    assert len(hits) == 1, "expected exactly one excluded site in validation/"
    only = hits[0]
    assert only.call == "write_text", (
        "the exclusion must name the call it covers; a '*' call exclusion "
        "would re-open the whole file"
    )
    assert only.reason.strip(), "an exclusion without a reason is a skip"


def test_a_new_raw_write_in_validation_is_a_bypass(tmp_path) -> None:
    """The load-bearing test.

    Plants a harness in a throwaway tree that writes a report the way a
    careless validation script would, and requires the enumeration to
    surface it. If a directory skip is ever reintroduced, this fails.
    """
    (tmp_path / "validation").mkdir()
    (tmp_path / "validation" / "run_holdout.py").write_text(
        "import pathlib\n"
        "def run(genome):\n"
        "    html = '<html>report</html>'\n"
        "    pathlib.Path('/tmp/report.html').write_text(html)\n",
        encoding="utf-8")
    sites = ae.discover_write_sites(tmp_path)
    bypassed = {s["file"] for s in sites["bypasses"]}
    assert "validation/run_holdout.py" in bypassed, (
        "a raw report write under validation/ was not reported as a "
        f"bypass; enumeration returned {sites['bypasses']}"
    )


def test_the_excluded_site_does_not_cover_a_different_file(tmp_path) -> None:
    """The exclusion is keyed to one filename and must not generalize."""
    (tmp_path / "validation").mkdir()
    (tmp_path / "validation" / "build_other_manifest.py").write_text(
        "import pathlib\n"
        "def build():\n"
        "    pathlib.Path('out.json').write_text('{}')\n",
        encoding="utf-8")
    sites = ae.discover_write_sites(tmp_path)
    assert any(s["file"] == "validation/build_other_manifest.py"
               for s in sites["bypasses"]), (
        "a similarly named file inherited the exclusion"
    )


def test_the_real_tree_has_no_validation_bypass() -> None:
    sites = ae.discover_write_sites(ROOT)
    leaked = [s for s in sites["bypasses"]
              if s["file"].startswith("validation/")]
    assert leaked == [], f"ungoverned write(s) under validation/: {leaked}"


def test_the_manifest_carries_no_measurement() -> None:
    """The exclusion's stated justification, enforced rather than asserted.

    The reason given for excluding this write is that the manifest holds
    provenance and no result. If a measured value ever appears in it, the
    justification is void and this fails.
    """
    import json
    path = ROOT / "validation" / "public_pairs_manifest.json"
    if not path.exists():
        pytest.skip("manifest not generated in this tree")
    blob = json.loads(path.read_text())
    for sample in blob.get("samples", []):
        lab = sample.get("bloodwork", {})
        # A marker entry is a LABEL, never a measurement. The previous
        # form of this was `assert ... or True`, which is true for every
        # possible input and proved nothing -- in the file whose purpose
        # is stopping a guard being weakened.
        for marker in lab.get("measured_markers", []):
            assert isinstance(marker, str) and marker.strip(), marker
            assert not _looks_like_a_measurement(marker), (
                f"manifest marker {marker!r} carries a value; this file "
                f"records which analytes were found, not what they were")
        assert "values" not in lab, "manifest gained a values field"
        assert "results" not in lab, "manifest gained a results field"
        for key in ("expected", "expected_findings", "expected_phenoage",
                    "expected_hormones"):
            assert key not in sample, f"manifest gained an expectation: {key}"
