# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A PharmCAT run writes nothing under the tools folder or any other shared store (ledger E-775).

PharmCAT's Java reporter writes `pharmcat.log` into the folder it runs from, and every step ran from the tool's own install folder (run_tool's default), so each
run left a log, with sample-level content on a real genome, in the shared tools folder. Every step now runs from the run's private temporary folder, which is
deleted when the run returns. The preprocessor (a Python script) also wrote its bytecode cache into the tool's `pcat/__pycache__/`; it now runs with
`python -B`."""
from __future__ import annotations

import ast
import hashlib
from pathlib import Path

import pytest

from core import pharmcat_calls as PC

ROOT = Path(__file__).resolve().parents[2]


def test_every_step_of_the_runner_runs_from_the_runs_own_folder():
    tree = ast.parse((ROOT / "core" / "pharmcat_calls.py").read_text())
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call) and getattr(n.func, "id", None) == "run_tool"]
    assert len(calls) >= 9
    missing = [n.lineno for n in calls if not any(k.arg == "cwd" for k in n.keywords)]
    assert not missing, f"run_tool without cwd (it would run in the tool's install folder): lines {missing}"
    src = (ROOT / "core" / "pharmcat_calls.py").read_text()
    assert 'pre_argv = [sys.executable, "-B",' in src, "the preprocessor runs with -B, so Python writes no bytecode cache under the tools folder"


def _snapshot(folder: Path) -> dict[str, str]:
    """Every file under `folder`: its path relative to it and the SHA-256 of its bytes."""
    out = {}
    for f in sorted(p for p in folder.rglob("*") if p.is_file()):
        out[str(f.relative_to(folder))] = hashlib.sha256(f.read_bytes()).hexdigest()
    return out


def _installed():
    try:
        from core.external_callers import java_home, resolve_tool
        from core.paths import reference_dir
        tool = resolve_tool(PC.TOOL_KEY, allow_copyleft=True)
        ok = java_home() is not None and (reference_dir() / "genome" / "GRCh38.fa.fai").is_file()
        return tool if ok else None
    except Exception:
        return None


TOOL = _installed()


@pytest.mark.skipif(TOOL is None, reason="PharmCAT, Java 17 or the GRCh38 reference is not on this machine")
def test_a_real_run_leaves_the_tools_folder_byte_unchanged(tmp_path):
    from core.external_callers import TOOLS_ROOT
    vcf = tmp_path / "one.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr10,length=133797422>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr10\t94981296\trs1057910\tA\tC\t50\tPASS\t.\tGT\t0/1\n")
    work = tmp_path / "work"
    before = _snapshot(TOOLS_ROOT / f"{PC.TOOL_KEY}-{TOOL.tag}")
    r = PC.run_pharmcat(str(vcf), "grch38", work)
    assert r.status == PC.RAN, r.reason
    after = _snapshot(TOOLS_ROOT / f"{PC.TOOL_KEY}-{TOOL.tag}")
    assert after == before, f"written under the tools folder: {sorted(set(after) ^ set(before)) or 'changed bytes'}"
    assert list(work.iterdir()) == [], "the run's private folder is deleted when the run returns, its log with it"
