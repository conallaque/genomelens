# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 D-A-206 / H-12: Condition Detection prints the ClinVar release the screen actually read, and the per-gene counts in its prose are
computed from that release, not written into the registry as literal text.

The registry text said "in the ClinVar release used (2026-09-23) BMPR2 has 83, ...": both the date and the counts were literals, so a
ClinVar refresh left them behind, and the section header took its date from the per-gene snapshots only. SYNTHETIC records -- NOT A
REAL PERSON: the screening table below holds two made-up rows built from vendored snapshot records.
"""
from __future__ import annotations

import html as _html
import json
import re
from pathlib import Path

from report.gene_detection_html import build_gene_detection_html
from risk.clinical_variants import is_pathogenic_sig, norm_key
from risk.gene_detection import detect
from risk.gene_detection.clinvar_snapshot import load_snapshot
from tests.unit.test_gene_detection_conditions import _vcf

ROOT = Path(__file__).resolve().parents[2]
SNAP_RELEASE = load_snapshot("BMPR2").release_date


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _bmpr2_plp(n: int):
    recs = [r for r in load_snapshot("BMPR2").records() if r.stars >= 2 and is_pathogenic_sig(r.significance)
            and len(r.ref) == 1 and len(r.alt) == 1]
    return recs[:n]


def _table(recs) -> dict:
    return {norm_key(r.chrom, r.pos, r.ref, r.alt): {"sig": "Pathogenic", "stars": 2, "gene": "BMPR2", "condition": "x", "vc": "single_nucleotide_variant",
                                                    "is_vus": False, "mc": ""} for r in recs}


def _res(tmp_path, monkeypatch, table, meta=None, conds=("pah", "pah_eif2ak4")):
    d = tmp_path / "clinvar"
    d.mkdir()
    if meta is not None:
        (d / "clinvar_plp_grch38.meta.json").write_text(json.dumps(meta))
    monkeypatch.setattr(detect, "CLINVAR_DIR", d)
    vcf = _vcf(tmp_path, (_bmpr2_plp(3)[2], "0/0"))
    return detect.analyze_gene_detection(vcf, "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=table, mask=None, conditions=list(conds))


def test_the_registry_holds_no_literal_release_date_or_count():
    raw = (ROOT / "data" / "gene_detection" / "conditions.json").read_text(encoding="utf-8")
    assert "2026-09-23" not in raw
    assert "BMPR2 has 83" not in raw and "EIF2AK4 has 8 such" not in raw


def test_with_a_screening_table_the_header_and_the_counts_follow_its_release(tmp_path, monkeypatch):
    res = _res(tmp_path, monkeypatch, _table(_bmpr2_plp(2)), {"source_last_modified": "Mon, 16 Nov 2026 22:23:38 GMT"})
    assert res["clinvar_release"] == "2026-11-16"
    blind = " ".join(b["text"] for b in res["conditions"]["pah"]["blind_spots"])
    assert "in the ClinVar release used (2026-11-16) BMPR2 has 2, and TBX4, SMAD9, GDF2, SOX17, ATP13A3, KCNK3, CAV1 and KDR none" in blind
    assert "EIF2AK4 has 0 such variants" in " ".join(b["text"] for b in res["conditions"]["pah_eif2ak4"]["blind_spots"])
    t = _text(build_gene_detection_html(res))
    assert "matched to ClinVar (release of 2026-11-16)" in t
    # the benign and uncertain records come from the per-gene snapshots; when those are from another release, the page says so
    assert f"the others, including the benign and uncertain records, come from the per-gene ClinVar records of {SNAP_RELEASE}" in t


def test_without_a_screening_table_the_snapshot_release_and_counts_print_and_reproduce_the_old_text(tmp_path, monkeypatch):
    res = _res(tmp_path, monkeypatch, None)
    assert res["clinvar_release"] == SNAP_RELEASE
    blind = " ".join(b["text"] for b in res["conditions"]["pah"]["blind_spots"])
    assert (f"in the ClinVar release used ({SNAP_RELEASE}) BMPR2 has 83, TBX4 15, SMAD9 6, GDF2 5, SOX17 2, ATP13A3 2, KCNK3 1, and CAV1 and KDR none"
            in blind)
    assert "EIF2AK4 has 8 such variants" in " ".join(b["text"] for b in res["conditions"]["pah_eif2ak4"]["blind_spots"])
    t = _text(build_gene_detection_html(res))
    assert f"matched to ClinVar (release of {SNAP_RELEASE})" in t and "per-gene ClinVar records of" not in t
    assert not re.search(r"\{(clinvar_release|n_plp|plp_counts)", t)         # no placeholder reaches the page


def test_the_two_row_sample_subset_is_not_taken_for_the_release(tmp_path, monkeypatch):
    """With no ClinVar table installed the loader falls back to a committed two-row sample: its counts would read "none" for every gene and
    it has no release date, so the snapshots' release and counts are used."""
    from risk import clinical_variants as CV
    monkeypatch.setitem(CV._USING_SUBSET, "value", True)
    res = _res(tmp_path, monkeypatch, _table(_bmpr2_plp(2)))
    assert res["clinvar_release"] == SNAP_RELEASE
    assert "BMPR2 has 83" in " ".join(b["text"] for b in res["conditions"]["pah"]["blind_spots"])
