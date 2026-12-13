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
RESEARCH = S.RESEARCH_PGS["cognitive_ability"]["pgs_id"]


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
                       ("ANCESTRY_DIR", r / "ancestry"), ("ARCHAIC_DIR", r / "archaic"), ("GENOME_DIR", r / "genome"),
                       ("GENOME_FASTA", r / "genome" / "GRCh38.fa"), ("GENOME37_FASTA", r / "genome" / "hs37d5.fa")):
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
        "Beagle jar, panels or maps", f"PGS GRCh38 files {IDS[1]}", f"research-only PGS GRCh37 files {RESEARCH}", f"research-only PGS GRCh38 files {RESEARCH}",
        "PGS allele frequencies reference/pgs_af", "ancestry PCA panel reference/ancestry/kgp_pca_panel.npz",
        "archaic-segment table reference/archaic/sprime_grch37.npz", "GRCh37 hs37d5 genome FASTA or its index", "ClinVar grch37 table", "gnomAD table",
        "REVEL table", "SpliceAI table", "CADD table", "GATK 4.7.0.0", "T1K v1.0.10", "mutserve v2.0.3", "HaploGrep 3 v3.3.2",
        "Haplocheck v1.3.3", "PharmCAT v3.4.0", "ExpansionHunter v5.0.0", "SMNCopyNumberCaller v1.1.2", "Java on the PATH"]


def test_an_empty_reference_folder_names_every_asset_absent(ref):
    inv = S.inventory()
    assert _names(inv) == [
        "Beagle jar, panels or maps", f"PGS GRCh37 files {', '.join(IDS)}", f"PGS GRCh38 files {', '.join(IDS)}",
        f"research-only PGS GRCh37 files {RESEARCH}", f"research-only PGS GRCh38 files {RESEARCH}", "PGS allele frequencies reference/pgs_af",
        "ancestry PCA panel reference/ancestry/kgp_pca_panel.npz", "archaic-segment table reference/archaic/sprime_grch37.npz", "GRCh38 genome FASTA or its index",
        "BWA index of the GRCh38 genome", "GRCh37 hs37d5 genome FASTA or its index", "ClinVar grch38 table", "ClinVar grch37 table", "AlphaMissense table",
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
    from ancestry import archaic_pack, pc_panel
    from core.paths import reference_fasta

    def same(a, b):
        return Path(a).resolve() == Path(b).resolve()
    assert same(S.ANCESTRY_DIR / "kgp_aims.npz", pca.REF_DIR / "kgp_aims.npz")
    assert same(S.ANCESTRY_DIR / pc_panel.PANEL_NAME, pc_panel.default_path())       # the panel the ancestry call reads first (the manifest named only the older matrix until 2026-12-13)
    assert same(S.ARCHAIC_DIR / S.ARCHAIC_TABLE_NAME, archaic_pack.default_path())
    assert same(S.GENOME37_FASTA, reference_fasta("grch37"))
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


# ── 2026-12-13: the ancestry panel by its real name, and the packs the flags install ──

def test_the_ancestry_section_names_the_panel_the_pipeline_reads_and_not_only_the_older_matrix(ref):
    from ancestry import pc_panel
    inv = S.inventory()
    assert inv["ancestry"]["pca_matrix"]["file"] == f"reference/ancestry/{pc_panel.PANEL_NAME}" == "reference/ancestry/kgp_pca_panel.npz"
    assert inv["ancestry"]["older_matrix"]["file"] == "reference/ancestry/kgp_aims.npz"
    assert inv["ancestry"]["aims_list"]["file"] == "reference/ancestry/aims_panel.tsv" and not any("aims_panel" in a for a in inv["absent"])
    assert inv["ancestry"]["pca_matrix"]["present"] is False and any("kgp_pca_panel.npz" in a for a in inv["absent"])
    assert not any("kgp_aims" in a for a in inv["absent"]), "nothing builds the older matrix, so its absence is not a gap to name"
    _touch(ref / "ancestry" / pc_panel.PANEL_NAME, b"x" * 7)
    inv = S.inventory()
    assert inv["ancestry"]["pca_matrix"]["present"] is True and inv["ancestry"]["pca_matrix"]["bytes"] == 7
    assert not any("kgp_pca_panel" in a for a in inv["absent"]), "an installed panel is no longer reported as missing"
    assert inv["ancestry"]["older_matrix"]["present"] is False


def test_the_archaic_table_is_recorded_with_what_it_was_built_from(ref, tmp_path):
    import hashlib as _h
    import io as _io
    import tarfile as _t

    import tools.builders.build_sprime_archaic as B
    assert S.inventory()["archaic"]["sprime_table"]["present"] is False
    buf = _io.BytesIO()
    with _t.open(fileobj=buf, mode="w:gz") as tar:
        body = ("CHROM\tPOS\tID\tREF\tALT\tSEGMENT\tALLELE\tSCORE\n" + "".join(f"1\t{1000 + i}\t.\tA\tG\t1\t1\t200000\n" for i in range(5))).encode()
        info = _t.TarInfo("x/chr1.score")
        info.size = len(body)
        tar.addfile(info, _io.BytesIO(body))
    src = tmp_path / "src"
    src.mkdir()
    (src / "AAA_sprime_results.tar.gz").write_bytes(buf.getvalue())
    pins, pops = dict(B.SOURCE_FILES), B.POPULATIONS
    try:
        B.SOURCE_FILES, B.POPULATIONS = {"AAA": (len(buf.getvalue()), _h.sha256(buf.getvalue()).hexdigest())}, ("AAA",)
        assert B.build(src, S.ARCHAIC_DIR, log=lambda m: None) is not None
    finally:
        B.SOURCE_FILES, B.POPULATIONS = pins, pops
    inv = S.inventory()
    t = inv["archaic"]["sprime_table"]
    assert t["present"] is True and t["file"] == "reference/archaic/sprime_grch37.npz" and t["sites"] == 5 and t["regions"] == 1 and t["populations"] == 1
    assert t["source"] == "10.17632/y7hyt83vxr.1" and t["license"] == "CC BY 4.0"
    assert not any("archaic" in a for a in inv["absent"])
    (S.ARCHAIC_DIR / S.ARCHAIC_TABLE_NAME).write_bytes(b"damaged")
    inv = S.inventory()
    assert inv["archaic"]["sprime_table"]["readable"] is False and any("cannot be read" in a for a in inv["absent"])


def test_the_other_packs_the_flags_install_are_recorded_too(ref):
    _touch(ref / "genome" / "hs37d5.fa", b">1\nACGT\n")
    _touch(ref / "genome" / "hs37d5.fa.fai", ("1\t249250621\t3\t60\t61\n" + "".join(f"c{n}\t1000\t0\t60\t61\n" for n in range(85))).encode())
    _touch(ref / "pgs_af" / "PGS000001_af_1kg_EUR.tsv.gz", b"x" * 11)
    _touch(ref / "pgs_scores" / f"{RESEARCH}_hmPOS_GRCh37.txt.gz", b"x")
    inv = S.inventory()
    assert inv["genome37"]["fasta_indexed"] is True and inv["genome37"]["layout"] == {"n_sequences": 86, "chr1_length": 249250621, "matches_expected": True}
    assert inv["pgs_af"]["files_present"] == 1 and inv["pgs_af"]["bytes"] == 11
    assert inv["pgs_catalog"]["research_only"] == {"grch37": {RESEARCH: True}, "grch38": {RESEARCH: False}}
    names = _names(inv)
    assert "GRCh37 hs37d5 genome FASTA or its index" not in names and "PGS allele frequencies reference/pgs_af" not in names
    assert f"research-only PGS GRCh38 files {RESEARCH}" in names and f"research-only PGS GRCh37 files {RESEARCH}" not in names


def test_a_run_writes_the_new_sections_without_naming_a_home_directory(ref, tmp_path):
    out = tmp_path / "m.json"
    S.write_manifest(out)
    written = json.loads(out.read_text())
    assert {"ancestry", "archaic", "genome37", "pgs_af"} <= set(written) and str(Path.home()) not in out.read_text()
