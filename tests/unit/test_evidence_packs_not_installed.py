# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""With no evidence pack installed, the report pages are byte-identical to what they were before the packs existed.

The optional evidence packs (`setup.py --evidence-packs`, `core/evidence_packs.py`) add gene-level context lines beside findings the program already
reports. They are optional, so a machine without them must see no change at all: not a new line, not a new attribute, not a different space.

HOW THIS PROVES IT. `tests/fixtures/evidence_packs/baseline_pages.json` (page text kept in JSON, because the repository ignores `.html` and `.txt` files) holds the pages the report builders produced from the synthetic inputs below BEFORE
the packs were added (the base commit of the packs work), written by `python tests/unit/test_evidence_packs_not_installed.py --write-baseline`
only at that commit. The tests render the same inputs now, with `GENOMELENS_HOME` pointing at an empty folder, with a folder whose pack records are
damaged, and with a pack folder that has records but no data, and require every page to equal its baseline exactly. A later, deliberate change to
one of these report builders changes its baseline; regenerate the file from the code as it was before that change and say why in the commit.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. The screen's own output is rendered, from a one-record file made here, and a structural-variant file written here.
"""
from __future__ import annotations

import copy
import json
import pathlib
import sys

import pytest

from core import sv_calls as S
from core.sv_calls import SvCall, SvFile
from report.gene_detection_html import build_gene_detection_html
from report.pages.clinical import build_clinical_variants_html
from risk.acmg_structural import SPANS, structural_summary
from risk.gene_detection import analyze_gene_detection

ROOT = pathlib.Path(__file__).resolve().parents[2]
BASELINE_FILE = ROOT / "tests" / "fixtures" / "evidence_packs" / "baseline_pages.json"

HDR = ("##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr17,length=83257441>\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
BRCA1_VARIANT = "chr17\t43124027\t.\tACT\tA\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n"      # c.68_69del, pathogenic in the vendored ClinVar snapshot
SV_HEADER = "##fileformat=VCFv4.2\n##source=DRAGEN CNV\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
SV_WHOLE_BRCA1 = "17\t43000000\tE1\tN\t<DEL>\t30\tPASS\tEND=43200000;SVLEN=200001\tGT:CN\t0/1:1\n"
SV_GAIN_BRCA1 = "17\t43100000\tE2\tN\t<DUP>\t30\tPASS\tEND=43110000;SVLEN=10001\tGT:CN\t0/1:3\n"


def gene_detection_result(tmp: pathlib.Path, with_sv: bool) -> dict:
    """The gene-detection screen's own result for one BRCA1 condition, with a deletion and a gain from a made-up structural-variant file when `with_sv`."""
    vcf = tmp / "t.vcf"
    vcf.write_text(HDR + BRCA1_VARIANT)
    files = None
    if with_sv:
        sv = tmp / "x.sv.vcf"
        sv.write_text(SV_HEADER + SV_WHOLE_BRCA1 + SV_GAIN_BRCA1)
        files = [S.read_sv_vcf(str(sv))]
    return analyze_gene_detection(str(vcf), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, conditions=["brca1"], sv_files=files)


def _finding(gene: str, category: str, condition: str) -> dict:
    return {"gene": gene, "condition": condition, "stars": 2, "interpretation": "P/LP variant found.", "chrom": "1", "pos": 100, "ref": "A", "alt": "G",
            "significance": "Pathogenic", "zygosity": "het", "inheritance": "AD", "category": category}


def clinical_result(with_sv: bool) -> dict:
    """A clinical-variants result with two findings (BRCA1 and HFE), with the span-overlap summary of a made-up whole-gene deletion when `with_sv`."""
    buckets = {"actionable": [_finding("BRCA1", "actionable", "hereditary breast and ovarian cancer")],
               "carrier": [_finding("HFE", "carrier", "hereditary hemochromatosis")]}
    structural = None
    if with_sv:
        lo, hi = SPANS["BRCA1"]["start"], SPANS["BRCA1"]["end"]
        call = SvCall(chrom="17", start=lo - 5000, end=hi + 5000, svtype="DEL", svlen=hi - lo + 10001, cn=1, gt="0/1", filter_pass=True, qual=100.0, imprecise=False, id="MantaDEL:1")
        structural = structural_summary([SvFile(path="/x/NA.sv.vcf.gz", caller="Manta", build_hint=None, calls=[call], n_records=1, n_unreadable=0)])
    return {"available": True, "buckets": buckets, "n_plp": 2, "n_scanned": 1000, "n_actionable": 1, "n_affected": 0, "n_carrier": 1, "n_xlinked": 0, "vus_in_acmg": [], "n_vus_in_acmg": 0,
            "negative_disclaimer": "x", "disclaimer": "y", "assay_scope": "WGS", "assay_scope_note": "n", "structural": structural}


def render_all(tmp: pathlib.Path) -> dict[str, str]:
    """Every baseline page, by name."""
    out: dict[str, str] = {}
    for tag, with_sv in (("plain", False), ("sv", True)):
        sub = tmp / f"gd_{tag}"
        sub.mkdir(exist_ok=True)
        out[f"gene_detection_{tag}"] = build_gene_detection_html(gene_detection_result(sub, with_sv))
        out[f"clinical_{tag}"] = build_clinical_variants_html(clinical_result(with_sv))
    return out


def _baseline() -> dict[str, str]:
    return json.loads(BASELINE_FILE.read_text(encoding="utf-8"))["pages"]


@pytest.fixture
def empty_home(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / "reference").mkdir(parents=True)
    monkeypatch.setenv("GENOMELENS_HOME", str(home))
    return home


@pytest.mark.parametrize("name", ["gene_detection_plain", "gene_detection_sv", "clinical_plain", "clinical_sv"])
def test_no_pack_installed_the_page_is_the_page_it_was(tmp_path, empty_home, name):
    got = render_all(tmp_path)[name]
    assert got == _baseline()[name]


def test_a_pack_folder_that_is_empty_or_damaged_is_the_same_as_no_pack(tmp_path, empty_home):
    """A record with no data, a record that is not JSON, a record naming another pack, and a data file with no record each count as not installed."""
    root = empty_home / "reference" / "evidence_packs"
    for pack in ("clingen_dosage", "clingen_validity", "g2p", "mane", "gencc"):
        (root / pack).mkdir(parents=True)
    (root / "clingen_dosage" / "pack.json").write_text("{not json")
    (root / "g2p" / "pack.json").write_text('{"schema": "genomelens-evidence-pack/1", "pack": "mane", "files": []}')
    (root / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz").write_bytes(b"not a record")
    (root / "gencc" / "gencc_gene_disease.tsv.gz").write_bytes(b"data with no record")
    (root / "clingen_validity" / "pack.json").write_text('{"schema": "genomelens-evidence-pack/1", "pack": "clingen_validity", "files": [{"name": "gone.tsv", "bytes": 5, "sha256": "0"}]}')
    got = render_all(tmp_path)
    for name, html in got.items():
        assert html == _baseline()[name], name


def test_rendering_never_changes_the_result_it_renders(tmp_path, empty_home):
    """The context is looked up when the page is written; no key is added to the screen's result or to the clinical-variants result."""
    res = gene_detection_result(tmp_path, True)
    cv = clinical_result(True)
    before = (copy.deepcopy(res), copy.deepcopy(cv))
    build_gene_detection_html(res)
    build_clinical_variants_html(cv)
    assert (res, cv) == before


def _write_baseline() -> None:
    import tempfile
    BASELINE_FILE.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as t:
        pages = render_all(pathlib.Path(t))
    what = ("The report pages the gene-detection and clinical-variants builders wrote from the synthetic inputs of tests/unit/test_evidence_packs_not_installed.py at commit a4bea23, "
            "before the evidence packs existed. A machine with no pack installed must still write exactly these. No real person's data.")
    BASELINE_FILE.write_text(json.dumps({"what": what, "pages": pages}, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    for name, html in pages.items():
        print(f"wrote {name}: {len(html):,} characters")


if __name__ == "__main__":
    if "--write-baseline" not in sys.argv:
        sys.exit("usage: python tests/unit/test_evidence_packs_not_installed.py --write-baseline   (only at the commit before the packs)")
    sys.path.insert(0, str(ROOT))
    _write_baseline()
