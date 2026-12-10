# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The predicted-variant screen queries every carried SNV on every chromosome; nothing stops it part-way (RC7 D-A-200, 2026-12-02).

THE DEFECT. risk/novel_variants.py stopped querying at `_MAX_CARRIED_SNVS = 3_000_000`, silently and in file order: on a 30x genome
(about 4.5 million carried SNVs) no variant from mid-chr14 on was scored, so chr15-22 and X could never show a predicted-damaging
finding, and the page said nothing. Now there is no cap, and the result and the page say which chromosomes were queried.

THE TEST. One carried SNV on each of chromosomes 1-22 and X; the old cap patched to 5 where it still exists (main) so a small file
reproduces it. The predictors are stand-ins (no table is read). SYNTHETIC ONLY.
"""
from __future__ import annotations

import contextlib
import io
from types import SimpleNamespace

from risk import novel_variants as NV

CHROMS = [str(i) for i in range(1, 23)] + ["X"]


def _vcf(tmp_path):
    p = tmp_path / "s.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 + "".join(f"chr{c}\t1000000\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n" for c in CHROMS))
    return p


def _stub(monkeypatch, tmp_path):
    (tmp_path / "am").mkdir()
    (tmp_path / "am" / "table.tsv.gz").write_text("")
    fake = SimpleNamespace(name="AlphaMissense", axis="missense", license="CC BY 4.0", commercial_ok=True, subdir="am",
                           glob="*.tsv.gz", remote_url="", source="", build="grch38", reject_reason="", coverage=None,
                           resolve=lambda build="": True)
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    monkeypatch.setattr(NV, "_registry", lambda: [fake])
    monkeypatch.setattr(NV, "_attach_coverage", lambda *a, **k: None)
    monkeypatch.setattr(NV, "_score_variant", lambda *a, **k: None)
    monkeypatch.setattr(NV, "_MAX_CARRIED_SNVS", 5, raising=False)     # the old cap, where it still exists


def test_every_chromosome_is_queried_past_the_old_cap(tmp_path, monkeypatch):
    _stub(monkeypatch, tmp_path)
    with contextlib.redirect_stdout(io.StringIO()):
        r = NV.analyze_novel_variants(str(_vcf(tmp_path)), "grch38")
    assert r["n_queried"] == len(CHROMS)
    assert r["chromosomes_scored"] == CHROMS and r["queried_by_chrom"]["X"] == 1


def test_the_page_names_the_chromosomes_queried(tmp_path, monkeypatch):
    from report.pages.clinical import build_novel_variants_html
    _stub(monkeypatch, tmp_path)
    with contextlib.redirect_stdout(io.StringIO()):
        r = NV.analyze_novel_variants(str(_vcf(tmp_path)), "grch38")
    html = build_novel_variants_html(r)
    assert "on 23 chromosomes (1, 2," in html and "X), every carried SNV in the file" in html
