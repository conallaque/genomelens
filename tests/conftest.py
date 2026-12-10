# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Shared pytest fixtures.

Every V6 module is designed to be a pure function of its inputs (snps_df,
upstream module results). That makes fixtures simple — we build the inputs
deterministically and reuse them across tests.

Two scopes:
  • `synthetic_snps_df` — small in-memory DataFrame for fast unit tests
  • `fixture_chip_path` — same data on disk in 23andMe-style TSV format, used
                          when a test needs the full parse_dna_file path
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import pandas as pd
import pytest

# Make the project root importable so tests can `import supplements` etc.
PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT))


# ── Artifact emission: the suite declares its own data kind ───────────────
@pytest.fixture(autouse=True)
def _synthetic_emission_classification():
    """Establish SYNTHETIC_PUBLIC for every test, and reset afterwards.

    The emission boundary refuses to write when no privacy
    classification has been established, which is what stops it being
    silently un-wired in production. A test suite building synthetic
    fixtures is the authority on its own data kind, so it declares one
    explicitly rather than being pushed down a private-only path -- the
    classification is passed, not read from the run's input provenance.

    Autouse, so a writer added to a producer later cannot quietly
    acquire a test that never established. Tests that need to exercise
    the UNESTABLISHED path call `artifact_emission.reset()` themselves;
    this fixture is deliberately easy to override in exactly that one
    direction.
    """
    from core import artifact_emission as _ae
    _ae.reset()
    _ae.establish(established_by="tests.conftest",
                  classification=_ae.DataClassification.SYNTHETIC_PUBLIC)
    yield
    _ae.reset()


# ── The build mode is process-wide state: every test gets back what it found ──
@pytest.fixture(autouse=True)
def _restore_the_build_mode_environment():
    """Give `GENOMELENS_BUILD` back as it was found, set or unset, when each test ends (lane B, phase 3; ledger E-041).

    `analyze.main` writes `os.environ["GENOMELENS_BUILD"]` for the whole process when `--licensed-sources` is given ("on" is the personal, non-commercial build, "off" the commercial
    one), and nothing restored it, so every test or second run after it read the other build's drug list: D16's test failed that way and was fixed alone (E-034), and the cause stayed.
    A test that uses `monkeypatch.setenv` already cleans up; one that calls the entry point, or assigns `os.environ` itself, did not. Autouse, so a test added later cannot leak it
    either. It is captured at the start of the test, so a module that pins a build for all its tests (in a module- or class-scoped fixture, which is set up first) keeps it.
    """
    before = os.environ.get("GENOMELENS_BUILD")
    yield
    if before is None:
        os.environ.pop("GENOMELENS_BUILD", None)
    else:
        os.environ["GENOMELENS_BUILD"] = before


# ── Synthetic genotypes ───────────────────────────────────────────────────────
# Hand-picked to exercise every V6 rule + a representative subset of the core
# modules. Genotypes chosen to produce predictable downstream results:
#   • Heterozygous risk for the headline supplement rules
#   • Mixed power/endurance profile (ACTN3 CT, ACE-D)
#   • Slow caffeine metabolizer, ALDH2 wild-type
#   • Below-average vitamin D genotype
#   • One R1b-typical Y marker so y_haplogroup has something to chew on
#
# The keys MUST stay stable — golden-snapshot tests are byte-exact against
# the resulting JSON. If you change a genotype here, you change every snapshot.
#
# Genotypes are GRCh38 PLUS-strand, as every real input is (VCF, array
# exports, reference-block synthesis). A coding-strand letter here let
# coding-strand letters in the rules pass CI while real genomes read 0.

_SYNTHETIC_GENOTYPES: dict[str, dict[str, object]] = {
    # rsid:        (chrom, pos_GRCh37,  genotype)
    # ── V6 supplement rule SNPs ────────────────────────────────────────────
    "rs1801133":  {"chrom": "1",  "pos": 11856378, "genotype": "GA"},   # MTHFR C677T het (plus strand: 677T = A)
    "rs1801131":  {"chrom": "1",  "pos": 11854476, "genotype": "TG"},   # MTHFR A1298C het (plus strand: 1298C = G)
    "rs4680":     {"chrom": "22", "pos": 19951271, "genotype": "AG"},   # COMT Val/Met
    "rs10741657": {"chrom": "11", "pos": 14914878, "genotype": "GG"},   # CYP2R1 (low vit D)
    "rs2282679":  {"chrom": "4",  "pos": 72618323, "genotype": "GG"},   # GC/VDBP (low vit D; plus G)
    "rs2228570":  {"chrom": "12", "pos": 48272895, "genotype": "AA"},   # VDR FokI f/f (plus A)
    "rs602662":   {"chrom": "19", "pos": 49206985, "genotype": "GA"},   # FUT2 (B12 absorption)
    "rs1801198":  {"chrom": "22", "pos": 31019043, "genotype": "GC"},   # TCN2
    "rs855791":   {"chrom": "22", "pos": 37462936, "genotype": "GG"},   # TMPRSS6
    "rs174547":   {"chrom": "11", "pos": 61570783, "genotype": "TC"},   # FADS1 het
    "rs1799941":  {"chrom": "17", "pos":  7533423, "genotype": "GA"},   # SHBG
    "rs1800795":  {"chrom": "7",  "pos": 22766645, "genotype": "GG"},   # IL6 high-CRP het
    "rs1695":     {"chrom": "11", "pos": 67352689, "genotype": "AG"},   # GSTP1
    "rs6721961":  {"chrom": "2",  "pos": 178098964, "genotype": "GT"},  # NRF2
    "rs762551":   {"chrom": "15", "pos": 75041917, "genotype": "AC"},   # CYP1A2 slow-het
    "rs1815739":  {"chrom": "11", "pos": 66328095, "genotype": "CT"},   # ACTN3 R/X
    "rs6265":     {"chrom": "11", "pos": 27679916, "genotype": "CC"},   # BDNF Val/Val (plus C)
    "rs1801260":  {"chrom": "4",  "pos": 56412708, "genotype": "AA"},   # CLOCK 3111T/T (plus A)
    "rs9939609":  {"chrom": "16", "pos": 53820527, "genotype": "AT"},   # FTO
    "rs7903146":  {"chrom": "10", "pos": 114758349, "genotype": "CT"},  # TCF7L2
    "rs429358":   {"chrom": "19", "pos": 45411941, "genotype": "TC"},   # APOE ε4 SNP
    "rs7412":     {"chrom": "19", "pos": 45412079, "genotype": "CC"},   # APOE ε4 SNP
    "rs4988235":  {"chrom": "2",  "pos": 136608646, "genotype": "GA"},  # LCT lactase persistence
    "rs671":      {"chrom": "12", "pos": 112241766, "genotype": "GG"},  # ALDH2 wild-type
    "rs1229984":  {"chrom": "4",  "pos": 100239319, "genotype": "CC"},  # ADH1B Arg48 wild-type (plus C)
    "rs699":      {"chrom": "1",  "pos": 230845794, "genotype": "AG"},  # AGT M235T
    "rs2187668":  {"chrom": "6",  "pos": 32605884, "genotype": "CC"},   # HLA-DQ2.5 tag (neg)
    "rs7454108":  {"chrom": "6",  "pos": 32814869, "genotype": "AA"},   # HLA-DQ8 tag (neg)
    "rs12722":    {"chrom": "9",  "pos": 137721567, "genotype": "TT"},  # COL5A1 protective
    "rs1800012":  {"chrom": "17", "pos": 48275363, "genotype": "CC"},   # COL1A1 Sp1 S/S wild-type (plus C)
    "rs5751876":  {"chrom": "22", "pos": 24827015, "genotype": "TT"},   # ADORA2A
    "rs2032597":  {"chrom": "Y",  "pos": 22719028, "genotype": "T"},    # M9 (haplogroup K)
    "rs9786153":  {"chrom": "Y",  "pos": 13470467, "genotype": "T"},    # R/M207 derived
    "rs9786184":  {"chrom": "Y",  "pos":  2887824, "genotype": "A"},    # R1b-M343 derived
    # ── Carrier-panel anchors ─────────────────────────────────────────────
    "rs1800562":  {"chrom": "6",  "pos": 26093141, "genotype": "GG"},   # HFE C282Y wild-type
    "rs1799945":  {"chrom": "6",  "pos": 26091179, "genotype": "CG"},   # HFE H63D carrier
    "rs6025":     {"chrom": "1",  "pos": 169519049, "genotype": "CC"},  # F5 Leiden wild-type (plus-strand REF C)
    "rs1799963":  {"chrom": "11", "pos": 46761055, "genotype": "GG"},   # F2 prothrombin wild-type
    # ── PGx (CYP2C19 *2 / VKORC1 / TPMT — minimal set) ────────────────────
    "rs4244285":  {"chrom": "10", "pos": 96541616, "genotype": "GA"},   # CYP2C19 *2 het
    "rs9923231":  {"chrom": "16", "pos": 31107689, "genotype": "CT"},   # VKORC1 warfarin
    "rs1142345":  {"chrom": "6",  "pos": 18130918, "genotype": "TT"},   # TPMT *3C wild-type
}


@pytest.fixture(scope="session")
def synthetic_snps_df() -> pd.DataFrame:
    """In-memory DataFrame mirroring the structure of `parse_dna_file` output."""
    rows = []
    for rsid, info in _SYNTHETIC_GENOTYPES.items():
        rows.append({
            "rsid": rsid,
            "chrom": info["chrom"],
            "pos": info["pos"],
            "genotype": info["genotype"],
        })
    df = pd.DataFrame(rows).set_index("rsid")
    return df


@pytest.fixture(scope="session")
def fixture_chip_path(tmp_path_factory) -> Path:
    """
    Synthetic 23andMe-style tab-separated chip file written once per session.
    Use when a test needs to exercise the full parse_dna_file path.
    """
    p = tmp_path_factory.mktemp("chip") / "synthetic_genome.txt"
    lines = ["# This data file generated by synthetic test fixture",
             "# rsid\tchromosome\tposition\tgenotype"]
    for rsid, info in _SYNTHETIC_GENOTYPES.items():
        gt = info["genotype"]
        # Pad single-allele Y entries to 2 chars so consumer parsers don't choke
        if info["chrom"] == "Y" and len(gt) == 1:
            gt = gt + gt
        lines.append(f"{rsid}\t{info['chrom']}\t{info['pos']}\t{gt}")
    p.write_text("\n".join(lines) + "\n")
    return p


# ── Golden-snapshot helpers ──────────────────────────────────────────────────

SNAPSHOT_DIR = Path(__file__).parent / "snapshots"


import re as _re  # noqa: E402  (kept beside the pattern it serves)

# Pattern matches FHIR cross-resource references like "Observation/a7c39…"
# (where the trailing component is a generated UUID hex). The resource type is
# stable and meaningful; the ID after the slash is volatile.
_FHIR_REF_RE = _re.compile(
    r"^(Patient|Observation|DiagnosticReport|Provenance|Bundle|Practitioner|"
    r"Specimen|MolecularSequence|Organization|RiskAssessment)/[A-Za-z0-9-]+$"
)


def _normalize(obj):
    """Make dict/list comparable across runs: drop volatile keys (timestamps,
    UUIDs) and normalize FHIR resource references to their type only."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k in {"id", "fullUrl", "timestamp", "recorded",
                     "occurredDateTime", "effectiveDateTime",
                     "issued", "lastUpdated", "generated"}:
                continue
            # Reference fields: keep the resource type, drop the generated ID
            if k == "reference" and isinstance(v, str) and _FHIR_REF_RE.match(v):
                out[k] = v.split("/")[0] + "/<id>"
                continue
            out[k] = _normalize(v)
        return out
    if isinstance(obj, list):
        return [_normalize(v) for v in obj]
    if isinstance(obj, str) and obj.startswith("urn:uuid:"):
        return "urn:uuid:<volatile>"
    return obj


@pytest.fixture
def assert_snapshot(request):
    """
    Compare a result dict to a JSON snapshot on disk.

    Usage:
        def test_foo(assert_snapshot):
            result = some_function()
            assert_snapshot("test_foo", result)

    Run with `pytest --snapshot-update` to regenerate snapshots intentionally.
    """
    update = request.config.getoption("--snapshot-update", default=False)

    def _compare(name: str, actual: dict) -> None:
        SNAPSHOT_DIR.mkdir(parents=True, exist_ok=True)
        path = SNAPSHOT_DIR / f"{name}.json"
        actual_norm = _normalize(actual)
        if update:
            path.write_text(json.dumps(actual_norm, indent=2, sort_keys=True,
                                       default=str))
            pytest.skip(f"Snapshot updated: {path}")
        if not path.exists():
            # A SELF-CREATED SNAPSHOT COMPARES NOTHING. Writing the current
            # output and returning green means the test passes by definition on
            # any machine lacking the file -- a fresh clone or a CI runner for a
            # snapshot that is deliberately untracked -- so it skips loudly
            # instead, naming the command that creates it.
            #
            # `tests/snapshots/bloodwork_default.json` is the case in point: it
            # is excluded by the `bloodwork*.json` ignore rule that keeps
            # personal laboratory files out of the repository. Keeping that
            # rule and skipping is the right trade; tracking the fixture to
            # satisfy a fresh clone would weaken a privacy boundary.
            pytest.skip(
                f"snapshot {path.name} is not present (it may be deliberately "
                f"untracked); self-creating it here would compare nothing. "
                f"Create it with `pytest --snapshot-update -k {request.node.name}`"
                f" and review it")
        expected = json.loads(path.read_text())
        assert actual_norm == expected, (
            f"Snapshot mismatch for {name}.\n"
            f"  Expected: {path}\n"
            f"  Run `pytest --snapshot-update -k {request.node.name}` to accept "
            f"the new output (and review the diff before committing).\n"
        )

    return _compare


def pytest_addoption(parser):
    parser.addoption(
        "--snapshot-update",
        action="store_true",
        default=False,
        help="Regenerate golden snapshots instead of comparing against them.",
    )

@pytest.fixture(autouse=True)
def _isolate_benefit_identity_registry():
    """The benefit-identity registry is process-global on purpose.

    It accumulates for the life of the process so that two modules which
    never call each other still collide when they disagree about what a
    benefit id means -- which is how the reproductive double-book would have
    been caught. A test suite, however, is one process, and several tests
    legitimately reuse throwaway ids such as `"b:r"` under different
    mechanisms. Isolating per test keeps that from reading as drift.

    Production never resets, so its guarantee is untouched, and
    `test_benefit_identity.py` enumerates every production producer into a
    single fresh registry -- that is the check with teeth.
    """
    from econ.benefit_identity import reset_registry
    reset_registry()
    yield
    reset_registry()



# ── Commercial export: skip tests that need data the release does not ship ──
# tools/build_commercial_release.py writes this file into an export, never
# into the repository, so in the full tree nothing below changes anything.
_EXPORT_SKIPS = Path(__file__).resolve().parent / "commercial_export_skips.json"
_EXPORT = json.loads(_EXPORT_SKIPS.read_text()) if _EXPORT_SKIPS.exists() else {}
collect_ignore = [str(Path(m["path"]).relative_to("tests"))
                  for m in _EXPORT.get("modules", [])]


# ── Test tiers: `pytest -m smoke` / `pytest -m core` (tests/tiers.json, tools/dev/test_tiers.py) ──
# Markers only: a plain `pytest` still collects and runs every test.
_TIERS_FILE = Path(__file__).resolve().parent / "tiers.json"
_TIERS = json.loads(_TIERS_FILE.read_text()) if _TIERS_FILE.exists() else {}
_TIER_FILES = {tier: {f.removeprefix("tests/") for f in _TIERS.get(tier, [])} for tier in ("smoke", "core")}


def _mark_tiers(items):
    root = Path(__file__).resolve().parent
    for item in items:
        try:
            rel = Path(str(item.fspath)).resolve().relative_to(root).as_posix()
        except ValueError:
            continue
        for tier, files in _TIER_FILES.items():
            if rel in files:
                item.add_marker(getattr(pytest.mark, tier))


def _slowest_files_first(config, items):
    """Inside a pytest-xdist worker (`tools/dev/fast_suite.py`), put the files that tests/tiers.json measured as slowest first.

    A worker that has nothing left takes tests from the busiest one, so a three-minute test that starts last would end the run
    three minutes after every other test; started first, it runs beside all the rest. Every worker gets the same order (xdist
    stops a run whose workers collected differently), and a plain `pytest` keeps its own."""
    if not hasattr(config, "workerinput"):
        return
    measured = _TIERS.get("measured", {})
    slow = sorted(_TIERS.get("full_only", []), key=lambda f: -measured.get(f, {}).get("seconds", 0.0))
    place = {f.removeprefix("tests/"): i for i, f in enumerate(slow)}
    root = Path(__file__).resolve().parent

    def where(item):
        try:
            return place.get(Path(str(item.fspath)).resolve().relative_to(root).as_posix(), len(place))
        except ValueError:
            return len(place)
    items.sort(key=where)


def _heavy_first(config, items):
    """Inside a pytest-xdist worker, start the tests of tests/heavy_tests.json at the heads of different workers' shares (`tools/dev/fast_suite.py`,
    `heavy_to_slice_heads`): three tests of minutes each, next to one another, otherwise run one after another on one worker while the rest wait.
    The collection xdist divides is the one left after the tests `-m` dropped, so this runs last (`_HeavyFirst`). A plain `pytest` is untouched."""
    workerinput = getattr(config, "workerinput", None)
    if not workerinput:
        return
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from tools.dev import fast_suite
    heavy = fast_suite.heavy_tests()
    if not heavy:
        return
    by_id = {item.nodeid: item for item in items}
    if len(by_id) != len(items):                                  # an id that is not unique cannot be placed safely: leave the order alone
        return
    order = fast_suite.heavy_to_slice_heads([item.nodeid for item in items], heavy, int(workerinput.get("workercount", 1)))
    items[:] = [by_id[i] for i in order]


def _timeline_line(worker: str, start: float, stop: float, phase: str, node: str = "", value: str = "") -> None:
    path = os.environ.get("GENOMELENS_TIMELINE")
    if path:
        with open(path, "a", encoding="utf-8") as fh:
            fh.write(f"{worker}\t{start:.3f}\t{stop:.3f}\t{phase}\t{node}" + (f"\t{value}" if value else "") + "\n")


def _cpu_seconds() -> float:
    """The CPU time this process and the children it has waited for have used so far (user and system), which does not stretch when the machine is busy."""
    import resource
    own, kids = resource.getrusage(resource.RUSAGE_SELF), resource.getrusage(resource.RUSAGE_CHILDREN)
    return own.ru_utime + own.ru_stime + kids.ru_utime + kids.ru_stime


def _records_timeline(config) -> bool:
    """Only where the work is done: a plain run, or a worker. The controller of an xdist run sees every report again, and would log each test twice."""
    return bool(os.environ.get("GENOMELENS_TIMELINE")) and (hasattr(config, "workerinput") or not getattr(config.option, "numprocesses", None))


def pytest_sessionstart(session):
    """With `GENOMELENS_TIMELINE=<file>`, say when a worker starts (before it collects the suite); see `tools/dev/fast_suite.py timeline`."""
    if _records_timeline(session.config):
        now = time.time()
        _timeline_line(os.environ.get("PYTEST_XDIST_WORKER", "main"), now, now, "session")


def pytest_sessionfinish(session):
    if _records_timeline(session.config):
        now = time.time()
        _timeline_line(os.environ.get("PYTEST_XDIST_WORKER", "main"), now, now, "end")


@pytest.hookimpl(wrapper=True)
def pytest_runtest_protocol(item, nextitem):
    """With `GENOMELENS_TIMELINE=<file>`, one `cpu` line per test: the CPU seconds it used (own process and the children it waited for), setup to teardown. Wall time stretches
    a great deal when the machine is shared and CPU time much less (work moved to slower cores does cost more of it), so the sum is a better measure of what the suite costs, and
    `fast_suite timeline` turns it into an estimate of the time on free cores."""
    if not _records_timeline(item.config):
        return (yield)
    before, start = _cpu_seconds(), time.time()
    try:
        return (yield)
    finally:
        _timeline_line(os.environ.get("PYTEST_XDIST_WORKER", "main"), start, time.time(), "cpu", item.nodeid, f"{_cpu_seconds() - before:.3f}")


def pytest_runtest_logreport(report):
    """With `GENOMELENS_TIMELINE=<file>`, append one line per phase of each test (worker, start, stop, phase, node id) so that `fast_suite timeline <file>`
    can show how a parallel run spent its time, fixtures and teardown included. A report the controller replays (it has a `node`) is not logged again.
    Nothing is written otherwise."""
    if os.environ.get("GENOMELENS_TIMELINE") and not hasattr(report, "node"):
        _timeline_line(os.environ.get("PYTEST_XDIST_WORKER", "main"), report.start, report.stop, report.when, report.nodeid)


class _HeavyFirst:
    """Registered by `pytest_configure`: its hook runs after all others, among them the one that drops the tests `-m` did not select."""

    @pytest.hookimpl(trylast=True)
    def pytest_collection_modifyitems(self, config, items):
        _heavy_first(config, items)


def pytest_configure(config):
    config.pluginmanager.register(_HeavyFirst(), "genomelens-heavy-first")


def pytest_collection_modifyitems(config, items):
    _mark_tiers(items)
    _slowest_files_first(config, items)
    if not _EXPORT:
        return
    need = {t["nodeid"]: t["needs"] for t in _EXPORT.get("tests", [])}
    for item in items:
        asset = need.get(item.nodeid)
        if asset:
            item.add_marker(pytest.mark.skip(
                reason=f"commercial export: needs '{asset}', which this release "
                       f"does not ship (see COMMERCIAL_MANIFEST.json)"))
