# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""reference/setup_manifest.json is the one record of what a machine has installed, and where (2026-10-30).

It used to hold four fields: the Beagle files, a GRCh37 PGS count, an ancestry marker list that no code reads, and
whether the genome was indexed. The ClinVar release, the predictor tables, the GRCh38 PGS files, the BWA index, the
pinned tools and Java were recorded nowhere, and one test rewrote the file in whatever checkout the suite ran in.
These tests build a reference folder under tmp_path, so nothing here reads or writes a real one, and hold the
inventory to the paths the pipeline itself reads.
"""
from __future__ import annotations

import ast
import gzip
import hashlib
import json
from pathlib import Path

import pytest

import setup as S

ROOT = Path(S.__file__).resolve().parent
IDS = ("PGS000001", "PGS000002")


@pytest.fixture
def ref(tmp_path, monkeypatch):
    """An empty reference folder and tools folder under a home directory in tmp_path, with setup.py and the tool
    resolver pointed at them, and no Java."""
    import core.external_callers as X
    home = tmp_path.resolve()
    monkeypatch.setenv("HOME", str(home))
    r = home / "checkout" / "reference"
    r.mkdir(parents=True)
    for name, path in (("REF_DIR", r), ("BEAGLE_DIR", r / "beagle"), ("PGS_DIR", r / "pgs_scores"),
                       ("ANCESTRY_DIR", r / "ancestry"), ("GENOME_DIR", r / "genome"),
                       ("GENOME_FASTA", r / "genome" / "GRCh38.fa")):
        monkeypatch.setattr(S, name, path)
    monkeypatch.setattr(S, "PGS_CONDITIONS", {i: {"pgs_id": i, "description": i} for i in IDS})
    monkeypatch.setattr(X, "TOOLS_ROOT", home / "tools")
    monkeypatch.setattr(X, "java_home", lambda: None)
    monkeypatch.setattr(S, "_java_runs", lambda: False)
    return r


def _touch(p: Path, data: bytes = b"") -> Path:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(data)
    return p


def _install(ref: Path) -> None:
    """Most things installed: ClinVar GRCh38 only (in a shared store the ClinVar folder links to, as on the real
    machine), the genome with its BWA index, both GRCh37 PGS files and one GRCh38 file, AlphaMissense, and Cyrius."""
    home = ref.parent.parent
    store = home / "store" / "clinvar"
    store.mkdir(parents=True)
    (ref / "clinvar").symlink_to(store)
    with gzip.open(store / "clinvar_plp_grch38.tsv.gz", "wt") as f:
        f.write("#chrom\tpos\tref\talt\tclnsig\tmc\n")
    (store / "clinvar_plp_grch38.meta.json").write_text(json.dumps({
        "source_last_modified": "Mon, 19 Oct 2026 19:29:40 GMT", "distilled": "2026-10-19T16:12:28",
        "rows": 457691, "watch_rows": 5}))
    _touch(store / "clinvar_watch_grch38.tsv.gz")
    for release in ("20261005", "20261012"):
        _touch(store / "archive" / f"clinvar_plp_grch38_{release}.meta.json")
    fasta = _touch(ref / "genome" / "GRCh38.fa", b">1\nACGT\n")
    _touch(Path(str(fasta) + ".fai"), ("1\t248956422\t3\t60\t61\n"
                                       + "".join(f"KI{n}.1\t1000\t0\t60\t61\n" for n in range(193))).encode())
    for suffix in (".bwt", ".pac", ".ann", ".amb", ".sa"):
        _touch(Path(str(fasta) + suffix), b"x")
    for i in IDS:
        _touch(ref / "pgs_scores" / f"{i}_hmPOS_GRCh37.txt.gz", b"x")
    _touch(ref / "pgs_scores" / f"{IDS[0]}_hmPOS_GRCh38.txt.gz", b"x")
    am = _touch(ref / "alphamissense" / "AlphaMissense_hg38.tsv.gz", b"x")
    _touch(Path(str(am) + ".tbi"))
    tool = home / "tools" / "cyrius-v1.1.1"
    lic = _touch(tool / "LICENSE.txt", b"Apache License 2.0\n")
    (tool / "PINNED.json").write_text(json.dumps({
        "key": "cyrius", "tag": "v1.1.1", "licence_file": "LICENSE.txt",
        "licence_sha256": hashlib.sha256(lic.read_bytes()).hexdigest()}))


def _names(inv: dict) -> list[str]:
    return [a.split(" (")[0] for a in inv["absent"]]


def test_the_inventory_records_what_is_installed_and_where(ref):
    _install(ref)
    inv = S.inventory()
    cv = inv["clinvar"]["grch38"]
    assert (cv["release"], cv["rows"], cv["consequence_column"]) == ("Mon, 19 Oct 2026 19:29:40 GMT", 457691, True)
    assert cv["watch_table"]["present"]
    assert inv["clinvar"]["archive"] == {"grch38": {"releases": 2, "oldest": "20261005", "newest": "20261012"}}
    g = inv["genome"]
    assert g["fasta_indexed"] and g["layout"]["matches_expected"]
    assert g["bwa_index"] == {"present": True, "bytes": 5, "missing": []}
    pgs = inv["pgs_catalog"]
    assert (pgs["files_present"], pgs["expected"], pgs["grch38_files_present"]) == (2, 2, 1)
    assert pgs["missing"] == {"grch37": [], "grch38": [IDS[1]]}
    am = inv["predictors"]["AlphaMissense"]["files"]
    assert [(f["file"], f["build"], f["indexed"]) for f in am] == [
        ("reference/alphamissense/AlphaMissense_hg38.tsv.gz", "grch38", True)]
    assert (inv["tools"]["cyrius"]["status"], inv["tools"]["t1k"]["status"]) == ("ready", "not usable")
    assert inv["locations"] == {"alphamissense": "folder in this checkout", "clinvar": "link to ~/store/clinvar",
                                "genome": "folder in this checkout", "pgs_scores": "folder in this checkout"}
    assert _names(inv) == [
        "Beagle jar, panels or maps", f"PGS GRCh38 files {IDS[1]}",
        "ancestry PCA matrix reference/ancestry/kgp_aims.npz", "ClinVar grch37 table", "gnomAD table",
        "REVEL table", "SpliceAI table", "CADD table", "GATK 4.7.0.0", "T1K v1.0.10", "mutserve v2.0.3", "HaploGrep 3 v3.3.2",
        "Haplocheck v1.3.3", "PharmCAT v3.4.0", "ExpansionHunter v5.0.0", "SMNCopyNumberCaller v1.1.2", "Java on the PATH"]


def test_an_empty_reference_folder_names_every_asset_absent(ref):
    inv = S.inventory()
    assert _names(inv) == [
        "Beagle jar, panels or maps", f"PGS GRCh37 files {', '.join(IDS)}", f"PGS GRCh38 files {', '.join(IDS)}",
        "ancestry PCA matrix reference/ancestry/kgp_aims.npz", "GRCh38 genome FASTA or its index",
        "BWA index of the GRCh38 genome", "ClinVar grch38 table", "ClinVar grch37 table", "AlphaMissense table",
        "gnomAD table", "REVEL table", "SpliceAI table", "CADD table", "GATK 4.7.0.0", "Cyrius v1.1.1", "T1K v1.0.10",
        "mutserve v2.0.3", "HaploGrep 3 v3.3.2", "Haplocheck v1.3.3", "PharmCAT v3.4.0", "ExpansionHunter v5.0.0", "SMNCopyNumberCaller v1.1.2", "Java on the PATH"]
    assert inv["clinvar"]["grch38"]["consequence_column"] is False
    assert not any(isinstance(v, dict) and "error" in v for v in inv.values())


def test_a_section_that_fails_is_recorded_and_the_rest_is_written(ref, monkeypatch, tmp_path):
    def broken(absent):
        raise ImportError(f"no module named pysam (looked in {Path.home()})")
    monkeypatch.setattr(S, "_predictors_record", broken)
    out = tmp_path / "manifest.json"
    S.write_manifest(out)
    inv = json.loads(out.read_text())
    assert inv["predictors"] == {"error": "ImportError: no module named pysam (looked in ~)"}
    assert "predictors: not inventoried (ImportError)" in inv["absent"]
    assert inv["clinvar"]["grch38"]["table"] == {"present": False}


def test_the_record_is_the_same_on_every_write_and_names_no_home_directory(ref, tmp_path):
    _install(ref)
    a, b = tmp_path / "a.json", tmp_path / "b.json"
    S.write_manifest(a)
    S.write_manifest(b)
    assert a.read_bytes() == b.read_bytes(), "an unchanged machine writes an unchanged file"
    text = a.read_text()
    assert str(Path.home()) not in text and '"link to ~/store/clinvar"' in text
    assert not list(tmp_path.glob("*.part")), "the record is moved into place, never left half-written"


def test_the_paths_are_the_ones_the_pipeline_reads():
    import ancestry.pca as pca
    import core.fastq_input as fastq
    import core.imputation as imputation
    import risk.clinical_variants as clinical
    import risk.novel_variants as novel
    import risk.pgs_catalog as pgs

    def same(a, b):
        return Path(a).resolve() == Path(b).resolve()
    assert same(S.ANCESTRY_DIR / "kgp_aims.npz", pca.REF_DIR / "kgp_aims.npz")
    assert same(S.BEAGLE_DIR, imputation.BEAGLE_DIR)
    assert same(S.PGS_DIR, pgs.PGS_DIR)
    assert same(S.REF_DIR / "clinvar", clinical.CLINVAR_DIR)
    assert same(S.REF_DIR, novel.REFERENCE_DIR)
    assert same(S.GENOME_FASTA, fastq.DEFAULT_REF)
    assert sorted(i["pgs_id"] for i in S.PGS_CONDITIONS.values()) == sorted(
        i["pgs_id"] for i in pgs.CONDITIONS.values())


def test_every_module_that_runs_a_pinned_tool_is_inventoried():
    from tools.dev.code_metrics import PRODUCT_DIRS
    callers = set()
    for d in PRODUCT_DIRS:
        for p in (ROOT / d).rglob("*.py"):
            src = p.read_text(encoding="utf-8")
            if "resolve_tool" not in src or p.name == "external_callers.py":
                continue
            if any(isinstance(n, ast.Call) and getattr(n.func, "id", getattr(n.func, "attr", None)) == "resolve_tool"
                   for n in ast.walk(ast.parse(src))):
                callers.add(".".join(p.relative_to(ROOT).with_suffix("").parts))
    assert callers == set(S.TOOL_ADAPTERS), "add the new caller to setup.TOOL_ADAPTERS so the manifest records its tool"
