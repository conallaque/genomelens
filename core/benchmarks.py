# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Optional external benchmark fixtures: one resolver, three locations, no search.

GenomeLens has two kinds of test data and used to treat them alike, which is
how one deleted file in a Desktop folder silently disabled nine integration
tests while the suite still reported green.

  SMALL SYNTHETIC FIXTURES stay in the repository, committed and versioned
  with the code. Every ordinary unit test uses them. Nothing here applies.

  OPTIONAL EXTERNAL BENCHMARKS do not. A 379 MB 30x whole-genome VCF and
  200 MB of GIAB read slices are machine-local. They are never committed,
  their absence never fails a build, and — the point of this module — their
  presence is CONFIGURED, never DISCOVERED.

THE RESOLUTION RULE. `resolve_public_benchmark` consults exactly three
locations, in order, and then stops:

    1. an explicit `path=` argument
    2. $GENOMELENS_BENCHMARK_DIR
    3. benchmarks/fixtures/   (canonical; already gitignored)

There is no fourth step. An earlier revision of this module globbed
`~/Desktop`, `~/Desktop/*` and `~` for anything matching `*.vcf.gz` or
`*.bam`. That is a crawl of a user's home directory looking for genome files,
and it is now impossible by construction rather than by convention:
`expected_filename` is rejected at manifest load if it contains a path
separator, so resolution cannot address anything outside the directory it was
given. `test_no_resolution_path_escapes_the_benchmark_dir` proves it.

METADATA IS TRACKED, PAYLOAD IS NOT. Manifests live in `data_manifests/*.json`
— benchmark id, expected filename, reference build, checksums, attestation
status. They contain no genomic content and no provider-assigned sample ids.
Payload lives under `benchmarks/fixtures/`, inside the tree `.gitignore`
already excludes because it holds genome-derived output. Nothing is
un-ignored to make this work: the manifest survives the payload being
deleted, which is precisely what failed the first time.

CHECKSUM. A present-but-wrong file is not the benchmark. `resolve_*` verifies
size on every call (free) and sha256 when asked (`verify=True`) or when the
file is small enough to hash cheaply. A mismatch resolves to
CHECKSUM_MISMATCH, never to AVAILABLE.

NO AUTOMATIC DOWNLOAD. Every manifest carries `auto_download: false`, and
nothing in this module fetches. No installer helper ships either: an
installer would need a documented public URL and a published checksum, and
neither benchmark has both — the WGS listing URL was never recorded, and the
GIAB slices are cut locally by scripts rather than downloaded.

    python3 -m core.benchmarks            # what is installed
    python3 -m core.benchmarks --verify   # also check checksums (slow)
"""
from __future__ import annotations

import enum
import hashlib
import json
import os
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

#: The one environment mechanism.
ENV_VAR = "GENOMELENS_BENCHMARK_DIR"

#: Canonical payload directory. Covered by the existing `benchmarks/` rule.
DEFAULT_DIR = ROOT / "benchmarks" / "fixtures"

#: Tracked metadata. Committed; safe fields only.
MANIFEST_DIR = ROOT / "data_manifests"

#: The exact phrase tests skip with, so it is greppable and uniform.
NOT_INSTALLED_REASON = "public benchmark fixture not installed"

#: Hash anything at or below this size without being asked. 32 MB keeps the
#: GIAB slices verified on every run and leaves the 379 MB VCF opt-in.
CHEAP_HASH_BYTES = 32 * 1024 * 1024


class ManifestError(RuntimeError):
    """A manifest is missing or malformed. Never silently ignored."""


class BenchmarkUnavailable(RuntimeError):
    """Raised by `require_public_benchmark`. Names file, location and cost."""


class Availability(enum.Enum):
    """Explicit resolver outcomes. There is no None-means-maybe."""

    AVAILABLE = "available"
    NOT_INSTALLED = "not_installed"
    CHECKSUM_MISMATCH = "checksum_mismatch"
    SIZE_MISMATCH = "size_mismatch"

    @property
    def usable(self) -> bool:
        return self is Availability.AVAILABLE


@dataclass(frozen=True)
class Benchmark:
    """Typed view over one tracked manifest."""

    benchmark_id: str
    title: str
    expected_filename: str
    classification: str
    public_status: str
    reference_build: str
    sample_label: str
    expected_sha256: str
    expected_size_bytes: int | None
    source_note: str
    needed_by: tuple[str, ...]
    substitutable: bool
    auto_download: bool
    manifest_path: Path
    companion_files: tuple[str, ...] = ()


@dataclass(frozen=True)
class Resolution:
    """The explicit unavailable state the caller gets instead of None."""

    benchmark: Benchmark
    availability: Availability
    path: Path | None
    searched: tuple[str, ...]
    detail: str = ""

    @property
    def available(self) -> bool:
        return self.availability.usable

    @property
    def skip_reason(self) -> str:
        """What a pytest skip prints. Uniform phrase, then specifics."""
        if self.available:
            return ""
        b = self.benchmark
        if self.availability is Availability.NOT_INSTALLED:
            return (f"{NOT_INSTALLED_REASON}: {b.benchmark_id} "
                    f"({b.expected_filename}). Looked in "
                    f"{', '.join(self.searched)}. Set ${ENV_VAR} or see "
                    f"`python3 -m core.benchmarks`. Not auto-downloaded, "
                    f"not auto-discovered.")
        return (f"{NOT_INSTALLED_REASON}: {b.benchmark_id} present but "
                f"{self.availability.value} — {self.detail}. A mismatched "
                f"file is not the benchmark.")

    def as_dict(self) -> dict:
        return {"benchmark_id": self.benchmark.benchmark_id,
                "availability": self.availability.value,
                "path": str(self.path) if self.path else None,
                "searched": list(self.searched), "detail": self.detail}


def benchmark_dirs(path: str | Path | None = None) -> list[Path]:
    """The resolution order, as data. Exactly three candidates, then stop."""
    out: list[Path] = []
    if path:
        out.append(Path(path).expanduser())
    env = os.environ.get(ENV_VAR, "").strip()
    if env:
        out.append(Path(env).expanduser())
    out.append(DEFAULT_DIR)
    return out


def _load(p: Path) -> Benchmark:
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as e:
        raise ManifestError(f"{p}: {e}") from e
    for req in ("benchmark_id", "expected_filename", "public_status",
                "classification"):
        if not d.get(req):
            raise ManifestError(f"{p}: missing {req!r}")
    fname = d["expected_filename"]
    # CONTAINMENT. A manifest must not be able to steer resolution out of the
    # directory it is handed. Without this, `../../../Desktop/x.vcf.gz` in a
    # manifest would reintroduce exactly the behavior this module removed.
    if os.path.basename(fname) != fname or fname in (".", ".."):
        raise ManifestError(
            f"{p}: expected_filename {fname!r} must be a bare filename")
    for c in d.get("companion_files", ()):
        if os.path.basename(c) != c:
            raise ManifestError(f"{p}: companion {c!r} must be a filename")
    return Benchmark(
        benchmark_id=d["benchmark_id"], title=d.get("title", ""),
        expected_filename=fname, classification=d["classification"],
        public_status=d["public_status"],
        reference_build=d.get("reference_build", ""),
        sample_label=d.get("sample_label", ""),
        expected_sha256=d.get("expected_sha256", ""),
        expected_size_bytes=d.get("expected_size_bytes"),
        source_note=d.get("source_note", ""),
        needed_by=tuple(d.get("needed_by", ())),
        substitutable=bool(d.get("substitutable", False)),
        auto_download=bool(d.get("auto_download", False)),
        companion_files=tuple(d.get("companion_files", ())),
        manifest_path=p)


def registry() -> dict[str, Benchmark]:
    """Every tracked manifest, keyed by benchmark_id.

    Raises on an empty directory. An empty registry would make every
    benchmark-gated skip guard pass vacuously — the failure mode this
    repository keeps rediscovering in its own audit helpers.
    """
    found = sorted(MANIFEST_DIR.glob("*.json"))
    if not found:
        raise ManifestError(
            f"no benchmark manifests in {MANIFEST_DIR}; the registry cannot "
            f"be empty or every gated test skips with nothing saying why")
    out: dict[str, Benchmark] = {}
    for p in found:
        b = _load(p)
        if b.benchmark_id in out:
            raise ManifestError(f"duplicate benchmark_id {b.benchmark_id!r}")
        out[b.benchmark_id] = b
    return out


def get(benchmark_id: str) -> Benchmark:
    reg = registry()
    if benchmark_id not in reg:
        raise ManifestError(
            f"unknown benchmark {benchmark_id!r}; have {sorted(reg)}")
    return reg[benchmark_id]


def sha256_of(p: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


#: Public statuses this function is willing to call public. A status
#: outside this set means the manifest could not establish public origin
#: from the file itself.
VERIFIABLE_PUBLIC_STATUSES = frozenset({"public_reference_material"})


class UnverifiedPublicProvenance(RuntimeError):
    """This benchmark's public origin is asserted, not established."""


def resolve_public_benchmark(benchmark_id: str, *,
                             path: str | Path | None = None,
                             verify: bool | None = None,
                             allow_unverified_provenance: bool = False
                             ) -> Resolution:
    """Resolve one benchmark to an explicit availability state.

    `verify=None` (default) hashes only files at or below
    `CHEAP_HASH_BYTES`; `True` always hashes; `False` never does. Size is
    always checked, because it is free and catches a truncated download.

    REFUSES a benchmark whose public origin is not established. The
    manifest already recorded the distinction -- `public_status` has
    carried `operator_attested` for `unverified-wgs-30x` since it was written,
    alongside the note that a full header scan found zero public-cohort
    identifiers and that "PGP" appears only in the filename. This function
    read that field only to print it. So a fixture the manifest described
    honestly as unverifiable was served by a function whose NAME asserts it
    is public, to tests whose results were then published.

    A caller that genuinely wants an attested-only fixture must say so with
    `allow_unverified_provenance=True`, which puts the claim at the call
    site where a reader can see it.
    """
    b = get(benchmark_id)
    if (not allow_unverified_provenance
            and b.public_status not in VERIFIABLE_PUBLIC_STATUSES):
        raise UnverifiedPublicProvenance(
            f"{benchmark_id}: public_status is {b.public_status!r}, which "
            f"does not establish public origin. No source URL, accession, "
            f"DOI, consent statement or license is recorded for it. Pass "
            f"allow_unverified_provenance=True to use it anyway, and do "
            f"not describe results derived from it as public.")
    searched: list[str] = []
    hit: Path | None = None
    for d in benchmark_dirs(path):
        candidate = d / b.expected_filename
        searched.append(str(candidate))
        if candidate.is_file():
            hit = candidate
            break
    if hit is None:
        return Resolution(b, Availability.NOT_INSTALLED, None,
                          tuple(searched))

    size = hit.stat().st_size
    if b.expected_size_bytes is not None and size != b.expected_size_bytes:
        return Resolution(
            b, Availability.SIZE_MISMATCH, hit, tuple(searched),
            f"expected {b.expected_size_bytes} bytes, found {size}")

    should_hash = (verify is True or
                   (verify is None and b.expected_sha256
                    and size <= CHEAP_HASH_BYTES))
    if should_hash and b.expected_sha256:
        got = sha256_of(hit)
        if got != b.expected_sha256:
            return Resolution(
                b, Availability.CHECKSUM_MISMATCH, hit, tuple(searched),
                f"expected sha256 {b.expected_sha256}, found {got}")
    return Resolution(b, Availability.AVAILABLE, hit, tuple(searched))


def require_public_benchmark(benchmark_id: str, **kw) -> Path:
    """The path, or raise naming the location, the status and the cost."""
    r = resolve_public_benchmark(benchmark_id, **kw)
    if r.available and r.path is not None:
        return r.path
    b = r.benchmark
    raise BenchmarkUnavailable(
        f"{NOT_INSTALLED_REASON}: {b.benchmark_id}\n"
        f"  state:     {r.availability.value}"
        f"{(' — ' + r.detail) if r.detail else ''}\n"
        f"  file:      {b.expected_filename}\n"
        f"  looked in: " + "\n             ".join(r.searched) + "\n"
        f"  configure: ${ENV_VAR}\n"
        f"  status:    {b.public_status}\n"
        f"  source:    {b.source_note}\n"
        f"  needed by: " + "\n             ".join(b.needed_by))


def status(verify: bool = False) -> list[dict]:
    rows = []
    for bid, b in sorted(registry().items()):
        # An inventory REPORTS public_status; it does not rely on it. Every
        # row carries the field, so a reader sees which entries are merely
        # attested rather than established.
        r = resolve_public_benchmark(bid, verify=verify or None,
                                     allow_unverified_provenance=True)
        rows.append({"benchmark_id": bid, "title": b.title,
                     "filename": b.expected_filename,
                     "classification": b.classification,
                     "public_status": b.public_status,
                     "availability": r.availability.value,
                     "available": r.available,
                     "path": str(r.path) if r.path else None,
                     "searched": list(r.searched), "detail": r.detail,
                     "substitutable": b.substitutable,
                     "auto_download": b.auto_download,
                     "needed_by": list(b.needed_by),
                     "source_note": b.source_note,
                     "manifest": str(b.manifest_path.relative_to(ROOT))})
    return rows


def main() -> None:
    import sys
    do_verify = "--verify" in sys.argv
    print(f"resolution order (stops at the first hit, no filesystem search):")
    for i, d in enumerate(benchmark_dirs(), 1):
        tag = ""
        if i == 1 and os.environ.get(ENV_VAR):
            tag = f"  <- ${ENV_VAR}"
        print(f"  {i}. {d}{tag}")
    print(f"manifests: {MANIFEST_DIR.relative_to(ROOT)}/*.json\n")
    for r in status(verify=do_verify):
        mark = "OK     " if r["available"] else r["availability"].upper()[:7]
        print(f"[{mark}] {r['benchmark_id']}  ({r['public_status']})")
        print(f"          {r['title']}")
        if r["available"]:
            print(f"          {r['path']}")
        else:
            print(f"          {NOT_INSTALLED_REASON}")
            if r["detail"]:
                print(f"          {r['detail']}")
            print(f"          expected: {r['searched'][-1]}")
            print(f"          source:   {r['source_note']}")
            for n in r["needed_by"]:
                print(f"          needed by: {n}")
        print()
    rows = status(verify=False)
    print(f"{sum(1 for r in rows if r['available'])}/{len(rows)} installed")
    print("no benchmark is auto-downloaded; none has a configured installer.")


if __name__ == "__main__":
    main()


# ─── Truthful coverage reporting ─────────────────────────────────────────
#
# `needed_by` names the tests a fixture enables. It was written as a
# promise and read as a fact: `unverified-wgs-30x` advertises nine tests, and
# not one of them can run. The resolver refuses it for unverified
# provenance BEFORE touching the filesystem, so installing the file would
# not help either -- the skip is constant, and its reason reads like an
# environment problem.
#
# A manifest may state what a fixture WOULD enable. It may not present
# that as coverage the suite currently has.

COVERAGE_ACTIVE = "ACTIVE"
COVERAGE_NO_FIXTURE = "SKIPPED_NO_FIXTURE"
COVERAGE_NOT_ELIGIBLE = "SKIPPED_NOT_ELIGIBLE"


def coverage_status(benchmark_id: str, *, path=None) -> tuple[str, str]:
    """(status, reason) for the tests a benchmark claims to enable.

    Eligibility is checked FIRST, because a fixture refused on provenance
    stays refused however many copies of the file are on disk. Reporting
    "not installed" for it would send someone looking for a download that
    cannot fix anything.
    """
    b = get(benchmark_id)
    if b.public_status not in VERIFIABLE_PUBLIC_STATUSES:
        return (COVERAGE_NOT_ELIGIBLE,
                f"public_status is {b.public_status!r}, which does not "
                f"establish public origin; installing the file does not "
                f"change this")
    r = resolve_public_benchmark(benchmark_id, path=path)
    if r.available:
        return COVERAGE_ACTIVE, ""
    return COVERAGE_NO_FIXTURE, r.skip_reason or "fixture not installed"


def coverage_report(*, path=None) -> list[dict]:
    """Every benchmark, its coverage status, and what it claims to enable.

    `claims_live_coverage` is the number this exists to keep honest: it is
    the count of tests a fixture advertises AND can currently deliver.
    """
    rows = []
    for bid, b in sorted(registry().items()):
        status, reason = coverage_status(bid, path=path)
        rows.append({
            "benchmark_id": bid,
            "public_status": b.public_status,
            "coverage_status": status,
            "reason": reason,
            "needed_by": list(b.needed_by),
            "claims_live_coverage": (len(b.needed_by)
                                     if status == COVERAGE_ACTIVE else 0),
            "advertised_but_unavailable": (0 if status == COVERAGE_ACTIVE
                                           else len(b.needed_by)),
        })
    return rows
