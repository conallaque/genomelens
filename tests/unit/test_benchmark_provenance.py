# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A public benchmark artifact must carry the versions needed to read it.

WHY THIS TEST EXISTS
--------------------
An HG003 canonical total was recorded at $4,127 / 7 standardized findings and a
later run produced $3,588 / 6. The arithmetic reconciled -- $539, one finding --
but nothing in either artifact could say WHY, because neither recorded the
engine commit, the ClinVar distillation date, the coordinate-registry version,
or the CLI flags. "Stale ClinVar" was offered as the probable cause and was
wrong: the ClinVar table was byte-identical in both runs, and the real cause was
the `--callable-regions` flag admitting one more resolved locus.

That was recoverable only because the inputs still existed and the runs could be
repeated. A frozen public benchmark does not get that luxury -- so the versions
travel inside the artifact, and this test is what keeps them there.

It asserts on the artifacts actually on disk rather than on a fresh run, because
the failure mode is a COMMITTED artifact that cannot be interpreted.
"""
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
ARTIFACTS = sorted((ROOT / "artifacts").glob("hg00*/concordance.json"))

# Every field here was needed, in practice, to explain a real number change.
REQUIRED = (
    "engine_commit",
    "engine_tree_dirty",
    "run_utc",
    "truth_vcf",
    "truth_vcf_sha256",
    "confident_bed",
    "confident_bed_sha256",
    "coordinate_registry_sha256",
    "clinvar_tables",
    "flags",
)


def test_there_are_benchmark_artifacts_to_check():
    """Guards against this whole module passing vacuously."""
    assert ARTIFACTS, "no concordance artifacts found under artifacts/"


@pytest.mark.parametrize("path", ARTIFACTS, ids=lambda p: p.parent.name)
def test_the_artifact_records_its_reference_data_versions(path):
    d = json.loads(path.read_text(encoding="utf-8"))
    prov = d.get("reference_data_provenance")
    assert prov, f"{path.parent.name} carries no reference_data_provenance"
    missing = [k for k in REQUIRED if k not in prov]
    assert not missing, f"{path.parent.name} is missing {missing}"


@pytest.mark.parametrize("path", ARTIFACTS, ids=lambda p: p.parent.name)
def test_the_recorded_versions_are_populated_not_placeholders(path):
    """A field present but empty is the same failure wearing a disguise."""
    prov = json.loads(path.read_text(encoding="utf-8"))["reference_data_provenance"]
    assert prov["engine_commit"] and len(prov["engine_commit"]) >= 7
    for k in ("truth_vcf_sha256", "confident_bed_sha256",
              "coordinate_registry_sha256"):
        assert prov[k] and len(prov[k]) == 64, f"{k} is not a sha256"
    assert prov["clinvar_tables"], "no ClinVar table metadata recorded"
    assert "vouch_indels" in prov["flags"], (
        "the flag that explained the $539 drift is not recorded")


@pytest.mark.parametrize("path", ARTIFACTS, ids=lambda p: p.parent.name)
def test_the_clinvar_distillation_date_is_recorded(path):
    """The specific fact that disproved the 'stale ClinVar' explanation."""
    prov = json.loads(path.read_text(encoding="utf-8"))["reference_data_provenance"]
    dated = [m for m in prov["clinvar_tables"].values()
             if isinstance(m, dict) and m.get("distilled")]
    assert dated, "no ClinVar table records a distillation date"


@pytest.mark.parametrize("path", ARTIFACTS, ids=lambda p: p.parent.name)
def test_a_dirty_tree_is_disclosed_rather_than_suppressed(path):
    """Numbers from a dirty tree are not attributable to the commit alone.

    The field must exist and be a bool either way; the point is that a reader
    can tell, not that the tree was clean.
    """
    prov = json.loads(path.read_text(encoding="utf-8"))["reference_data_provenance"]
    assert isinstance(prov["engine_tree_dirty"], bool)
    if prov["engine_tree_dirty"]:
        assert "engine_dirty_paths" in prov


@pytest.mark.parametrize("path", ARTIFACTS, ids=lambda p: p.parent.name)
def test_recorded_paths_are_not_truncated(path):
    """A fixed-width slice of `git status --porcelain` ate the first character
    of every path ("con/..." for "econ/..."). Provenance that is subtly wrong
    is worse than provenance that is absent."""
    prov = json.loads(path.read_text(encoding="utf-8"))["reference_data_provenance"]
    for p in prov.get("engine_dirty_paths", []):
        assert not p.startswith(("con/", "ipeline", "ests/", "rtifacts/")), (
            f"path looks truncated: {p!r}")
