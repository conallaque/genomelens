# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`GENOMELENS_HOME` outside the checkout (ledger E-792 and E-865, found by a rehearsal of a GRCh37 run on public data, 2026-12-05).

E-792: with the variable naming a folder outside the checkout (the option docs/USAGE.md gives, and the only way an installed copy runs), a run with
the local model on ended at stage 22 with `EmissionDenied: UNPROVEN_DESTINATION_FOR_PERSONAL_ARTIFACT`. Stage 1 declared the report's folder, the
run folders and the imputation cache as private roots and nothing else, and `core.artifact_emission` can only let git vouch for a path inside a
checkout, so `<home>/failed_categories.json` (written by every run that has the model on) was in neither. The home is now a private root when the
operator names it, and only then: a checkout gets no wider boundary.

E-865 (the fix is `test_reference_fasta_setup_home_e865.py`, which stubs the FASTA reader): the checks here read real bases from a four-base FASTA through the
home, for the normalizer and for the read source of each build.

Synthetic paths and a four-base FASTA only. The fresh interpreters read the variable as a real run does (`core.imputation` and
`interpret.legacy.categories` bind their folders at import).
"""
from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

from core import paths

ROOT = Path(__file__).resolve().parents[2]


def _fresh(code: str, **env: str) -> str:
    """Run `code` in a fresh interpreter from the checkout with the home variable as given (and no declared provenance, so the run is UNKNOWN)."""
    base = {k: v for k, v in os.environ.items() if k not in (paths.HOME_ENV, "GENOMELENS_PRIVATE_RUN_DIR", "GENOMELENS_INPUT_PROVENANCE")}
    done = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env={**base, **env}, capture_output=True, text=True, check=True)
    return done.stdout.strip()


# ── E-792: the named home is a private root ────────────────────────────────────────�

def test_a_named_home_is_a_private_root_of_the_run(monkeypatch, tmp_path):
    from pipeline.stages.setup import private_roots_for
    out = tmp_path / "runs" / "report.html"
    home = tmp_path / "genomelens-data"
    monkeypatch.setenv(paths.HOME_ENV, str(home))
    roots = private_roots_for(out)
    assert home in roots and out.parent in roots
    monkeypatch.setenv(paths.HOME_ENV, "~/genomelens-data")
    assert Path.home() / "genomelens-data" in private_roots_for(out)


def test_a_checkout_gets_no_wider_boundary(monkeypatch, tmp_path):
    """No variable: the folders it always had, and not the checkout itself (git vouches for what it ignores there, as before)."""
    from pipeline.stages.setup import private_roots_for
    out = tmp_path / "runs" / "report.html"
    for value in (None, "", "   "):
        if value is None:
            monkeypatch.delenv(paths.HOME_ENV, raising=False)
        else:
            monkeypatch.setenv(paths.HOME_ENV, value)
        roots = private_roots_for(out)
        assert paths.explicit_home() is None
        assert len(roots) == 3 and out.parent in roots
        assert ROOT not in [Path(r).resolve() for r in roots]


_REGRESSION = """
from pathlib import Path
from core import artifact_emission as ae
from pipeline.stages.setup import private_roots_for
out = Path({out!r})
ae.establish(established_by="e792", private_roots=private_roots_for(out))
print(ae.establishment().classification.value)
from interpret.legacy.categories import write_failed_categories, FAILED_CATEGORIES_PATH
write_failed_categories([], model="m", report_path=out, dna_file=None)       # what stage 22 does when the model is on
print(FAILED_CATEGORIES_PATH)
try:
    ae.authorize({elsewhere!r}, writer_id="e792.control", artifact_kind=ae.ArtifactKind.RUN_DIAGNOSTIC)
    print("ALLOWED")
except BaseException as exc:                                                 # EmissionDenied derives from BaseException
    print("DENIED", type(exc).__name__)
"""


def test_the_failed_categories_list_can_be_written_into_a_home_outside_the_checkout(tmp_path):
    """The stage 22 write that crashed the rehearsal's run, in a fresh interpreter, for a run nobody declared (UNKNOWN, treated as personal)."""
    home = tmp_path / "genomelens-data"
    home.mkdir()
    out = tmp_path / "runs" / "report.html"
    out.parent.mkdir()
    elsewhere = ROOT / "core" / "e792_probe.json"      # a tracked folder of the checkout, outside every root, and outside the temp folder (the gate trusts that too); `authorize` decides and writes nothing
    cls, where, control = _fresh(_REGRESSION.format(out=str(out), elsewhere=str(elsewhere)), **{paths.HOME_ENV: str(home)}).splitlines()
    assert cls == "UNKNOWN"
    assert where == str(home / "failed_categories.json")
    assert (home / "failed_categories.json").is_file()
    assert control.startswith("DENIED"), "the gate must still refuse a folder the run has not accounted for"


# ── E-865: the reference FASTA is found through the data home, per build ─────────────────────

def _tiny_fasta(path: Path) -> None:
    import pysam
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(">1\nACGTACGTAC\n")
    pysam.faidx(str(path))


def test_reference_aware_normalization_finds_the_genome_under_the_home(monkeypatch, tmp_path):
    """The default FASTA of `core.variant_norm.Reference` is the home's, looked up when it opens (the message said the FASTA was not found)."""
    from core.variant_norm import Reference, _default_fasta
    fa = tmp_path / "reference" / "genome" / "GRCh38.fa"
    _tiny_fasta(fa)
    monkeypatch.setenv(paths.HOME_ENV, str(tmp_path))
    assert _default_fasta() == str(fa)
    with Reference() as ref:
        assert ref.path == str(fa) and ref.fetch("1", 0, 4) == "ACGT"


def test_a_read_source_finds_the_reference_of_its_build_under_the_home(monkeypatch, tmp_path):
    from core.reads import ReadSource
    _tiny_fasta(tmp_path / "reference" / "genome" / "GRCh38.fa")
    _tiny_fasta(tmp_path / "reference" / "genome" / "hs37d5.fa")
    monkeypatch.setenv(paths.HOME_ENV, str(tmp_path))
    for build in ("grch38", "grch37"):
        fake = SimpleNamespace(build=build, contig_len={"1": 10}, resolve_contig=lambda c: "1")
        assert ReadSource.reference_bases(fake, "1", 0, 4) == "ACGT", build
    other = SimpleNamespace(build="unknown", contig_len={"1": 10}, resolve_contig=lambda c: "1")
    assert ReadSource.reference_bases(other, "1", 0, 4) is None               # an unreadable build is never given a guess


#: `os.path.join(os.path.dirname(...__file__...), "reference", ...)`: the code's own folder joined with data that lives under the home,
#: which `tests/unit/test_genomelens_home.py::_JOIN` (a `SCRIPT_DIR / "reference"` pattern) does not see.
_FILE_JOIN = re.compile(r'os\.path\.join\(\s*(?:os\.path\.dirname\(){1,3}[^"\']*?__file__[^"\']*?\)+\s*,\s*["\']'
                        r'(reference|private_runs|failed_categories\.json|cache)["\']', re.S)

_PRODUCT = ("core", "risk", "pgx", "wellness", "ancestry", "econ", "report", "interpret", "pipeline", "serve", "tools/run")
_ENTRY = ("analyze.py", "cli.py", "genomelens.py", "setup.py")


def test_no_product_module_joins_its_own_file_location_with_the_data_under_the_home():
    assert _FILE_JOIN.search('p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "reference", "genome")')
    assert _FILE_JOIN.search('_X = os.path.join(\n    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),\n    "reference", "genome", "GRCh38.fa")')
    files = [p for d in _PRODUCT for p in (ROOT / d).rglob("*.py")] + [ROOT / f for f in _ENTRY]
    found = [(str(p.relative_to(ROOT)), p.read_text(encoding="utf-8").count("\n", 0, m.start()) + 1)
             for p in files for m in _FILE_JOIN.finditer(p.read_text(encoding="utf-8"))]
    assert not found, found
