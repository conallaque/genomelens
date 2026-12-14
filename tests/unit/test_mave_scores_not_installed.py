# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""With the MaveDB assay-score pack not installed, the report pages are byte-identical to what they were before the pack existed.

The optional pack (`setup.py --mavedb`, `core/mave_scores.py`, `report/mave_context.py`) adds experimental functional-assay scores beside variants the
program already reports: the ClinVar finding cards, the gene-detection condition blocks and the novel-variant predictor rows. It is optional, so a
machine without it must see no change at all: not a new line, not a new attribute, not a different space.

HOW THIS PROVES IT. `tests/fixtures/mave/baseline_pages.json` (page text kept in JSON, because the repository ignores `.html` and `.txt` files) holds the
pages the three builders produced from the synthetic inputs below BEFORE the pack was added (base commit cab55b3), written by
`python tests/unit/test_mave_scores_not_installed.py --write-baseline` only at that commit. The tests render the same inputs now, with `GENOMELENS_HOME`
pointing at an empty folder and at folders whose pack record is damaged, and require every page to equal its baseline exactly, with and without the
build passed to the clinical-variants page. A later, deliberate change to one of these builders changes its baseline; regenerate the file from the code as
it was before that change and say why.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. One-record files are written here; the findings are made up.
"""
from __future__ import annotations

import copy
import inspect
import json
import pathlib
import sys

import pytest

from report.gene_detection_html import build_gene_detection_html
from report.pages.clinical import build_clinical_variants_html, build_novel_variants_html
from risk.gene_detection import analyze_gene_detection
from risk.novel_variants import (  # imported here, at collection: the module reads the reference folder once, when first imported
    B_ABSENT,
    BUCKET_LABEL,
)

ROOT = pathlib.Path(__file__).resolve().parents[2]
BASELINE_FILE = ROOT / "tests" / "fixtures" / "mave" / "baseline_pages.json"

HDR = ("##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr17,length=83257441>\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
#: BRCA1 c.53T>C p.Met18Thr on NM_007294.4 (GRCh38 chr17:43124044 A>G on the plus strand), pathogenic in the vendored ClinVar snapshot
BRCA1_MISSENSE = "chr17\t43124044\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n"
#: BRCA1 c.54G>A p.Met18Ile (GRCh38 chr17:43124043 C>T), used for the made-up novel-variant row
NOVEL_POS, NOVEL_REF, NOVEL_ALT = 43124043, "C", "T"


def gene_detection_result(tmp: pathlib.Path) -> dict:
    """The gene-detection screen's own result for the BRCA1 condition, from a one-record file holding the missense variant above."""
    vcf = tmp / "t.vcf"
    vcf.write_text(HDR + BRCA1_MISSENSE)
    return analyze_gene_detection(str(vcf), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, conditions=["brca1"])


def _finding(gene: str, category: str, condition: str, chrom: str, pos: int, ref: str, alt: str) -> dict:
    return {"gene": gene, "condition": condition, "stars": 2, "interpretation": "P/LP variant found.", "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
            "significance": "Pathogenic", "zygosity": "het", "inheritance": "AD", "category": category}


def clinical_result() -> dict:
    """A clinical-variants result with two made-up findings: the BRCA1 missense above (GRCh38 coordinates) and an HFE one."""
    buckets = {"actionable": [_finding("BRCA1", "actionable", "hereditary breast and ovarian cancer", "17", 43124044, "A", "G")],
               "carrier": [_finding("HFE", "carrier", "hereditary hemochromatosis", "6", 26092913, "G", "A")]}
    return {"available": True, "buckets": buckets, "n_plp": 2, "n_scanned": 1000, "n_actionable": 1, "n_affected": 0, "n_carrier": 1, "n_xlinked": 0, "vus_in_acmg": [],
            "n_vus_in_acmg": 0, "negative_disclaimer": "x", "disclaimer": "y", "assay_scope": "WGS", "assay_scope_note": "n", "structural": None}


def novel_result(build: str = "grch38") -> dict:
    """A novel-variant result with one made-up predictor row in BRCA1, in the shape `risk.novel_variants` writes."""
    row = {"gene": "BRCA1", "gene_basis": "uniprot_accession", "chrom": "17", "pos": NOVEL_POS, "ref": NOVEL_REF, "alt": NOVEL_ALT, "zygosity": "heterozygous",
           "predictor_strength": "strong predictor signal", "frequency_basis": "no gnomAD record at this position", "interpretation": "made-up row",
           "evidence": "AlphaMissense damaging (0.95); gnomAD: no gnomAD record at this position"}
    return {"available": True, "input_build": build, "bucket_labels": dict(BUCKET_LABEL), "buckets": {B_ABSENT: [row]}, "n_predicted_damaging": 1,
            "n_absent_from_gnomad": 1, "n_queried": 10, "chromosomes_scored": ["17"], "screen_counted": True,
            "predictors_used": [{"name": "AlphaMissense", "license": "CC BY 4.0"}], "negative_disclaimer": "nd", "disclaimer": "d"}


def _clinical(cv: dict, build: str | None) -> str:
    """The clinical-variants page, with the build passed only when the builder takes it (the base commit's builder did not)."""
    if build is not None and "build" in inspect.signature(build_clinical_variants_html).parameters:
        return build_clinical_variants_html(cv, build=build)
    return build_clinical_variants_html(cv)


def render_all(tmp: pathlib.Path, build: str | None = None) -> dict[str, str]:
    """Every baseline page, by name."""
    sub = tmp / "gd"
    sub.mkdir(exist_ok=True)
    return {"gene_detection": build_gene_detection_html(gene_detection_result(sub)),
            "clinical": _clinical(clinical_result(), build),
            "novel_variants": build_novel_variants_html(novel_result())}


def _baseline() -> dict[str, str]:
    return json.loads(BASELINE_FILE.read_text(encoding="utf-8"))["pages"]


@pytest.fixture
def empty_home(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / "reference").mkdir(parents=True)
    monkeypatch.setenv("GENOMELENS_HOME", str(home))
    return home


@pytest.mark.parametrize("build", [None, "grch38", "grch37"])
def test_no_pack_installed_every_page_is_the_page_it_was(tmp_path, empty_home, build):
    got = render_all(tmp_path, build)
    base = _baseline()
    assert sorted(got) == sorted(base)
    for name, html in got.items():
        assert html == base[name], name


def test_a_pack_folder_that_is_empty_or_damaged_is_the_same_as_no_pack(tmp_path, empty_home):
    """A record that is not JSON, a record of another schema, a record naming a missing file, a table with no record and a table whose bytes do not match
    the record each count as not installed, so each leaves every page as it was."""
    from core import mave_scores as MV
    folder = empty_home / "reference" / MV.ROOT_NAME
    cases = [
        {MV.RECORD_NAME: "{not json"},
        {MV.RECORD_NAME: json.dumps({"schema": "something-else/1", "files": []})},
        {MV.RECORD_NAME: json.dumps({"schema": MV.SCHEMA, "files": [{"name": MV.TABLE_NAME, "bytes": 5, "sha256": "0" * 64}], "sets": {}})},
        {MV.TABLE_NAME: "data with no record"},
        {MV.TABLE_NAME: "abcde", MV.RECORD_NAME: json.dumps({"schema": MV.SCHEMA, "files": [{"name": MV.TABLE_NAME, "bytes": 5, "sha256": "0" * 64}], "sets": {}})},
    ]
    base = _baseline()
    for i, files in enumerate(cases):
        for p in folder.glob("*"):
            p.unlink()
        folder.mkdir(parents=True, exist_ok=True)
        for name, text in files.items():
            (folder / name).write_text(text)
        MV.clear_cache()
        got = render_all(tmp_path, "grch38")
        for name, html in got.items():
            assert html == base[name], (i, name)


def test_rendering_never_changes_the_results_it_renders(tmp_path, empty_home):
    """The scores are looked up when the page is written; no key is added to any screen's result."""
    res = gene_detection_result(tmp_path)
    cv, nv = clinical_result(), novel_result()
    before = copy.deepcopy((res, cv, nv))
    build_gene_detection_html(res)
    _clinical(cv, "grch38")
    build_novel_variants_html(nv)
    assert (res, cv, nv) == before


def _write_baseline() -> None:
    import tempfile
    BASELINE_FILE.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as t:
        pages = render_all(pathlib.Path(t))
    what = ("The report pages the gene-detection, clinical-variants and novel-variant builders wrote from the synthetic inputs of "
            "tests/unit/test_mave_scores_not_installed.py at commit cab55b3, before the MaveDB assay-score pack existed. A machine without the pack must still "
            "write exactly these. No real person's data.")
    BASELINE_FILE.write_text(json.dumps({"what": what, "pages": pages}, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    for name, html in pages.items():
        print(f"wrote {name}: {len(html):,} characters")


if __name__ == "__main__":
    if "--write-baseline" not in sys.argv:
        sys.exit("usage: python tests/unit/test_mave_scores_not_installed.py --write-baseline   (only at the commit before the pack)")
    sys.path.insert(0, str(ROOT))
    _write_baseline()
