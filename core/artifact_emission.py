# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The one place a GenomeLens artifact is allowed to reach a disk.

WHY THIS EXISTS, AND WHY THE PREVIOUS ATTEMPT DID NOT WORK.

An earlier tranche placed a privacy gate at the late write site in
`pipeline.py` and documented `_stamp_html` as "the write chokepoint: one
place, so a page added later cannot miss it". Three things were true of
that arrangement at the same time:

  1. `_stamp_html` is a pure string transformer. It returns
     `html.replace("</body>", tag + "</body>", 1)` and writes nothing,
     so it cannot be a chokepoint for anything.
  2. The two decision helpers in `core/privacy_mode.py` --
     `require_personal_local` and `assert_private_read_allowed` -- had
     zero production callers. The protective default in `active_mode()`
     protects nothing while no writer reads it.
  3. `PrivacyViolation` derives from `RuntimeError`, and 15 of the 20
     write sites in `pipeline.py` sit inside a `try` whose handler is
     `except Exception`. A refusal raised there is caught, logged, and
     the run continues to completion reporting success.

So the failure was not a missing check. It was a check at the wrong
altitude, of the wrong type, in code that a generic handler could
convert into a log line.

WHAT THIS MODULE DOES INSTEAD.

    result generation
      -> privacy classification          (core/input_provenance.py)
      -> artifact-emission authorization (here)
      -> writer                          (emit_* / authorize_external_write)

CLASSIFICATION IS NOT REINVENTED HERE. `core/input_provenance.py`
already declares the run's input kind, is already established on the
production path, and already fails closed: its `treat_as_personal`
returns True for UNKNOWN. This module maps those four kinds onto the
four classifications the emission policy needs and gates on the result.
A second, parallel vocabulary would be a second thing to keep in sync,
and the two would diverge silently.

ABSENCE OF A CLASSIFICATION IS NOT A CLASSIFICATION. `establishment()`
returns None when nothing in this process ever established one. That is
distinguishable from `UNKNOWN`, which is a declared state, and it is the
rule that keeps the boundary from being silently un-wired: a run that
never establishes cannot emit at all. Every other rule here can be
satisfied by a fixture; this one cannot.

WHY `EmissionDenied` DERIVES FROM `BaseException`. `except Exception`
does not catch `BaseException` subclasses -- the same mechanism that
keeps `KeyboardInterrupt` and `SystemExit` from being swallowed by
application error handling. The 15 broad handlers around the existing
write sites therefore do not need to be unwrapped one at a time; they
simply cannot catch a refusal. A bare `except:` WOULD catch it, so the
absence of bare handlers on production paths is asserted separately
rather than assumed (see `audit_handler_shapes`).

WHY DENIAL IS ABOUT DESTINATIONS, NOT ABOUT REFUSING TO RUN. The
mandate is that UNKNOWN fails closed for anything that could contain
genomic or health information. Read as "deny every write", that stops
the pipeline on a default run and the first thing any operator would do
is switch it off. Read as "personal content may only land in a
destination this run has accounted for", it is enforceable, it matches
what `InputProvenance.treat_as_personal` already means, and it catches
the defect that actually mattered: a personal PDF copied to a folder
outside any private root, where `.gitignore` has no reach at all.

WHAT THIS MODULE DOES NOT CLAIM. It does not inspect artifact content.
An artifact's sensitivity is declared by its writer, defaulting to the
protective value, because content inspection that guesses is worse than
a declaration that is checked. And it cannot physically wrap a writer
that hands a path to a subprocess or to a C library --
`authorize_external_write` exists for those, and `emission_audit`
reconciles what was authorized against what is on disk rather than
trusting that the two agree.

FILE MODES (E36, ledger E-324). A run that treats its data as personal writes owner-only: a file this boundary writes is created mode 600 before
its first byte is written (so no other account can read it, not even briefly), and `keep_owner_only` does the same for what a PDF renderer or the
parquet writer wrote afterward. A run of synthetic or public data keeps the system's default modes. The folder a file lands in is the caller's:
`PrivateRunDir.create` makes a run's folders mode 700.
"""
from __future__ import annotations

import os
import subprocess
from contextlib import contextmanager, suppress
from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path

from core import input_provenance as _inprov

REPO_ROOT = Path(__file__).resolve().parent.parent


# ── what kind of data this run produced ──────────────────────────────────
class DataClassification(str, Enum):
    """The run's data kind, as the emission policy needs to see it.

    Derived from `core.input_provenance`, never declared independently.
    """

    #: Purpose-built synthetic genome. No human genome was read.
    SYNTHETIC_PUBLIC = "SYNTHETIC_PUBLIC"
    #: Public reference material, or a genome designated a public
    #: benchmark. Still a real person in the benchmark case, which is
    #: why this is "reference", not "public domain".
    PUBLIC_REFERENCE = "PUBLIC_REFERENCE"
    #: Derived from a real individual's genome or health data.
    PRIVATE_PERSONAL = "PRIVATE_PERSONAL"
    #: Declared, and declared as not known.
    UNKNOWN = "UNKNOWN"

    @property
    def treat_as_personal(self) -> bool:
        """UNKNOWN is handled exactly as PRIVATE_PERSONAL.

        Mirrors `InputProvenance.treat_as_personal`. Downgrading an
        unlabeled genome to public is the failure that cannot be walked
        back.
        """
        return self in (DataClassification.PRIVATE_PERSONAL,
                        DataClassification.UNKNOWN)

    @property
    def may_reach_an_unproven_destination(self) -> bool:
        return not self.treat_as_personal


_PROVENANCE_TO_CLASSIFICATION = {
    _inprov.SYNTHETIC: DataClassification.SYNTHETIC_PUBLIC,
    _inprov.PUBLIC_BENCHMARK: DataClassification.PUBLIC_REFERENCE,
    _inprov.PERSONAL: DataClassification.PRIVATE_PERSONAL,
    _inprov.UNKNOWN: DataClassification.UNKNOWN,
}


def classification_for_provenance_kind(kind: str) -> DataClassification:
    """Map one declared input kind onto one classification.

    An unrecognized kind resolves to UNKNOWN rather than raising,
    because a new provenance kind added upstream must not be able to
    make this boundary permissive by accident.
    """
    return _PROVENANCE_TO_CLASSIFICATION.get(
        str(kind), DataClassification.UNKNOWN)


# ── what the writer says about its own artifact ──────────────────────────
class ArtifactSensitivity(str, Enum):
    """Whether an artifact could carry personal content.

    The default is the protective value. Claiming otherwise requires a
    written rationale, checked at authorization time, so that the claim
    is an argument someone made rather than a keyword someone reached
    for to get past the gate.
    """

    MAY_CONTAIN_GENOMIC_OR_HEALTH = "MAY_CONTAIN_GENOMIC_OR_HEALTH"
    NO_PERSONAL_CONTENT = "NO_PERSONAL_CONTENT"


class ArtifactKind(str, Enum):
    HTML_REPORT = "HTML_REPORT"
    JSON_PAYLOAD = "JSON_PAYLOAD"
    PDF_REPORT = "PDF_REPORT"
    TEXT_RECONCILIATION = "TEXT_RECONCILIATION"
    TABULAR_EXPORT = "TABULAR_EXPORT"
    GENOTYPE_INTERMEDIATE = "GENOTYPE_INTERMEDIATE"
    ALIGNMENT_SLICE = "ALIGNMENT_SLICE"
    ANALYSIS_CACHE = "ANALYSIS_CACHE"
    INTERPRETATION_RUNSTORE = "INTERPRETATION_RUNSTORE"
    CLINICAL_INTERCHANGE = "CLINICAL_INTERCHANGE"
    REFERENCE_DATA = "REFERENCE_DATA"
    RUN_DIAGNOSTIC = "RUN_DIAGNOSTIC"


# ── whether the destination is one this run accounted for ────────────────
class DestinationTrust(str, Enum):
    #: Under a root the run declared as private when it established.
    DECLARED_PRIVATE_ROOT = "DECLARED_PRIVATE_ROOT"
    #: Inside the repository, and git confirms it is ignored.
    REPO_GITIGNORED = "REPO_GITIGNORED"
    #: A process-private temporary directory. `tempfile.mkdtemp` creates
    #: it mode 0700 under a per-user root, so it is private by
    #: construction rather than by convention -- which is more than can
    #: be said for any path inside the repository.
    PROCESS_TEMPORARY = "PROCESS_TEMPORARY"
    #: Outside every private root, exported because the operator asked
    #: for it by name. Permitted, and disclosed in the ledger.
    OPERATOR_ATTESTED_EXPORT = "OPERATOR_ATTESTED_EXPORT"
    #: Nothing establishes that personal content belongs here.
    UNPROVEN = "UNPROVEN"

    @property
    def accounted_for(self) -> bool:
        return self is not DestinationTrust.UNPROVEN


#: Locations that leave the machine by syncing, not by being shared.
#: Membership is recorded on the emission, never used to deny: the
#: operator who asked for a Desktop copy is entitled to one. What they
#: are not entitled to is for the run to stay quiet about it.
_SYNCED_PREFIXES = (
    Path.home() / "Desktop",
    Path.home() / "Documents",
    Path.home() / "Library" / "Mobile Documents",
    Path.home() / "Dropbox",
    Path.home() / "Google Drive",
    Path.home() / "OneDrive",
)


class DenialGround(str, Enum):
    CLASSIFICATION_NOT_ESTABLISHED = "CLASSIFICATION_NOT_ESTABLISHED"
    UNPROVEN_DESTINATION_FOR_PERSONAL_ARTIFACT = (
        "UNPROVEN_DESTINATION_FOR_PERSONAL_ARTIFACT")
    UNARGUED_NON_PERSONAL_CLAIM = "UNARGUED_NON_PERSONAL_CLAIM"
    EMPTY_DESTINATION = "EMPTY_DESTINATION"
    WRITER_NOT_IDENTIFIED = "WRITER_NOT_IDENTIFIED"


class EmissionDenied(BaseException):
    """A refusal to put this artifact in this place.

    Derives from `BaseException` so that `except Exception` -- which
    wraps 15 of the 20 write sites in `pipeline.py` -- cannot convert it
    into a log line and a successful-looking run. A bare `except:` still
    would, which is why `audit_handler_shapes` asserts there are none on
    production paths instead of assuming it.
    """

    def __init__(self, ground: DenialGround, message: str, *,
                 writer_id: str = "", destination: str = "",
                 classification: DataClassification | None = None,
                 trust: DestinationTrust | None = None) -> None:
        self.ground = ground
        self.writer_id = writer_id
        self.destination = destination
        self.classification = classification
        self.trust = trust
        super().__init__(
            f"{ground.value}: {message}"
            + (f" [writer={writer_id}]" if writer_id else "")
            + (f" [dest={destination}]" if destination else ""))

    def as_dict(self) -> dict:
        return {"ground": self.ground.value, "writer_id": self.writer_id,
                "destination": self.destination,
                "classification": (self.classification.value
                                   if self.classification else None),
                "trust": self.trust.value if self.trust else None,
                "message": str(self)}


# ── establishment: once per run, before the first artifact ───────────────
@dataclass(frozen=True)
class Establishment:
    """The classification this process is operating under."""

    classification: DataClassification
    established_by: str
    provenance_kind: str
    private_roots: tuple[Path, ...] = ()

    def as_dict(self) -> dict:
        return {"classification": self.classification.value,
                "established_by": self.established_by,
                "provenance_kind": self.provenance_kind,
                "private_roots": [str(p) for p in self.private_roots]}


_ESTABLISHED: Establishment | None = None


def establish(*, established_by: str,
              private_roots: tuple[Path, ...] | list[Path] = (),
              classification: DataClassification | None = None,
              ) -> Establishment:
    """Record the classification this process emits under.

    `classification=None` reads it from the run's declared input
    provenance, which is the production path. Passing one explicitly is
    for callers that are the authority on their own data kind -- a
    synthetic-fixture harness, for instance, which must not be forced
    down a private-only path.
    """
    global _ESTABLISHED
    prov = _inprov.current()
    cls = (classification if classification is not None
           else classification_for_provenance_kind(prov.kind))
    roots = tuple(Path(p).resolve() for p in private_roots if str(p))
    _ESTABLISHED = Establishment(
        classification=cls, established_by=str(established_by or "unstated"),
        provenance_kind=prov.kind, private_roots=roots)
    return _ESTABLISHED


def establishment() -> Establishment | None:
    """The current establishment, or None if there has never been one.

    None is NOT `UNKNOWN`. `UNKNOWN` is a declared state that says the
    input kind was not known; None says nothing in this process ever
    consulted the question. The first is a fact about the data, the
    second is a wiring defect, and conflating them is how a boundary
    ends up permitting everything by default.
    """
    return _ESTABLISHED


def reset() -> None:
    """Forget the establishment and the ledger. For test isolation."""
    global _ESTABLISHED
    _ESTABLISHED = None
    _LEDGER.clear()
    _DENIALS.clear()


# ── destination trust ────────────────────────────────────────────────────
def _normalize(dest: Path | str) -> Path:
    """Absolute, symlink-resolved, so two spellings of one place match.

    On this platform `/var` is a symlink to `/private/var`, which is
    where every process-temporary path lives. Comparing a resolved root
    against an unresolved destination silently fails to match, and the
    failure direction is a refusal -- so the first run of the boundary
    denied its own temporary directory.
    """
    p = Path(dest).expanduser()
    p = p if p.is_absolute() else (Path.cwd() / p)
    try:
        return p.resolve()
    except (OSError, RuntimeError):
        return Path(os.path.normpath(str(p)))


def _under(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
        return True
    except ValueError:
        return False


def _git_says_ignored(path: Path) -> bool:
    """Ask git, once, whether it would ignore this path.

    A failure to ask is not a yes. If git cannot answer, the
    destination is not proven private and the caller falls through to
    UNPROVEN.
    """
    try:
        rel = _normalize(path).relative_to(REPO_ROOT)
    except ValueError:
        return False
    try:
        r = subprocess.run(["git", "check-ignore", "-q", str(rel)],
                           cwd=REPO_ROOT, capture_output=True, timeout=20)
    except (OSError, subprocess.SubprocessError):
        return False
    return r.returncode == 0


def destination_trust(dest: Path | str, *, attested_export: bool = False,
                      ) -> DestinationTrust:
    """Classify a destination without writing to it."""
    est = establishment()
    p = _normalize(dest)
    roots = est.private_roots if est else ()
    for root in roots:
        if _under(p, _normalize(root)):
            return DestinationTrust.DECLARED_PRIVATE_ROOT
    if _git_says_ignored(p):
        return DestinationTrust.REPO_GITIGNORED
    import tempfile
    if _under(p, _normalize(tempfile.gettempdir())):
        return DestinationTrust.PROCESS_TEMPORARY
    if attested_export:
        return DestinationTrust.OPERATOR_ATTESTED_EXPORT
    return DestinationTrust.UNPROVEN


def is_cloud_synced(dest: Path | str) -> bool:
    p = _normalize(dest)
    return any(_under(p, _normalize(pre)) for pre in _SYNCED_PREFIXES
               if pre.exists())


# ── the ledger ───────────────────────────────────────────────────────────
@dataclass(frozen=True)
class EmissionRecord:
    writer_id: str
    path: str
    artifact_kind: str
    classification: str
    sensitivity: str
    trust: str
    cloud_synced: bool
    rationale: str = ""
    wrapped_by_boundary: bool = True
    bytes_written: int | None = None

    def as_dict(self) -> dict:
        return {"writer_id": self.writer_id, "path": self.path,
                "artifact_kind": self.artifact_kind,
                "classification": self.classification,
                "sensitivity": self.sensitivity, "trust": self.trust,
                "cloud_synced": self.cloud_synced,
                "rationale": self.rationale,
                "wrapped_by_boundary": self.wrapped_by_boundary,
                "bytes_written": self.bytes_written}


_LEDGER: list[EmissionRecord] = []
_DENIALS: list[dict] = []


def emission_records() -> tuple[EmissionRecord, ...]:
    return tuple(_LEDGER)


def denial_records() -> tuple[dict, ...]:
    return tuple(_DENIALS)


# ── authorization ────────────────────────────────────────────────────────
@dataclass(frozen=True)
class AuthorizedDestination:
    """A destination that has passed the policy.

    Carrying the decision on the object rather than returning a bare
    boolean is what lets `emission_audit` reconcile what was authorized
    against what is on disk. A boolean leaves nothing to reconcile.
    """

    path: Path
    writer_id: str
    artifact_kind: ArtifactKind
    classification: DataClassification
    sensitivity: ArtifactSensitivity
    trust: DestinationTrust
    cloud_synced: bool
    rationale: str = ""


def authorize(dest: Path | str, *, writer_id: str, artifact_kind: ArtifactKind,
              sensitivity: ArtifactSensitivity =
              ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH,
              rationale: str = "", attested_export: bool = False,
              wrapped_by_boundary: bool = True) -> AuthorizedDestination:
    """Decide whether this artifact may be written to this destination.

    Raises `EmissionDenied` -- a `BaseException` -- when it may not.
    """
    dest_s = str(dest or "").strip()
    if not dest_s:
        _deny(DenialGround.EMPTY_DESTINATION, "no destination given",
              writer_id=writer_id)
    if not str(writer_id or "").strip():
        _deny(DenialGround.WRITER_NOT_IDENTIFIED,
              "every emission must name its writer", destination=dest_s)

    est = establishment()
    if est is None:
        _deny(DenialGround.CLASSIFICATION_NOT_ESTABLISHED,
              "no privacy classification was established in this process, so "
              "nothing is known about what this artifact contains. Call "
              "core.artifact_emission.establish() before producing artifacts",
              writer_id=writer_id, destination=dest_s)

    if (sensitivity is ArtifactSensitivity.NO_PERSONAL_CONTENT
            and not str(rationale or "").strip()):
        _deny(DenialGround.UNARGUED_NON_PERSONAL_CLAIM,
              "claiming an artifact carries no personal content requires a "
              "stated rationale", writer_id=writer_id, destination=dest_s,
              classification=est.classification)

    trust = destination_trust(dest_s, attested_export=attested_export)
    could_be_personal = (
        est.classification.treat_as_personal
        and sensitivity is ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
    if could_be_personal and not trust.accounted_for:
        _deny(DenialGround.UNPROVEN_DESTINATION_FOR_PERSONAL_ARTIFACT,
              f"this run is classified {est.classification.value} and this "
              f"artifact may contain genomic or health information, but "
              f"nothing establishes that {dest_s} is a private destination: "
              f"it is outside every declared private root and git does not "
              f"report it as ignored",
              writer_id=writer_id, destination=dest_s,
              classification=est.classification, trust=trust)

    p = _normalize(dest_s)
    synced = is_cloud_synced(p)
    _LEDGER.append(EmissionRecord(
        writer_id=str(writer_id), path=str(p),
        artifact_kind=artifact_kind.value,
        classification=est.classification.value,
        sensitivity=sensitivity.value, trust=trust.value,
        cloud_synced=synced, rationale=str(rationale or ""),
        wrapped_by_boundary=wrapped_by_boundary))
    return AuthorizedDestination(
        path=p, writer_id=str(writer_id), artifact_kind=artifact_kind,
        classification=est.classification, sensitivity=sensitivity,
        trust=trust, cloud_synced=synced, rationale=str(rationale or ""))


def _deny(ground: DenialGround, message: str, **kw) -> None:
    exc = EmissionDenied(ground, message, **kw)
    _DENIALS.append(exc.as_dict())
    raise exc


# ── the writers every production site routes through ─────────────────────
def _finish(auth: AuthorizedDestination, n: int) -> Path:
    """Replace the reserved ledger row with one that knows the size."""
    for i in range(len(_LEDGER) - 1, -1, -1):
        r = _LEDGER[i]
        if r.path == str(auth.path) and r.bytes_written is None:
            _LEDGER[i] = EmissionRecord(
                **{**r.as_dict(), "bytes_written": int(n)})
            break
    return auth.path


def _owner_only(auth: AuthorizedDestination) -> bool:
    """Whether this artifact is written owner-only: the run treats its data as personal and the writer says the artifact may carry it (the same
    test `authorize` used to require an accounted-for destination)."""
    return auth.classification.treat_as_personal and auth.sensitivity is ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH


def _reserve(auth: AuthorizedDestination) -> None:
    """Make the destination's folder and, for a project-only artifact, the file itself mode 600 before any byte is written to it.

    `touch` creates the file at most 600 (the umask only narrows it) and `chmod` makes it exactly 600, which also narrows a file that already
    existed wider. A filesystem that holds no modes is left as it is: the data is no worse off there."""
    auth.path.parent.mkdir(parents=True, exist_ok=True)
    if _owner_only(auth):
        with suppress(OSError):
            auth.path.touch(mode=0o600, exist_ok=True)
            os.chmod(auth.path, 0o600)


def keep_owner_only(path: Path | str) -> None:
    """After something other than Python has written `path` (a PDF renderer, the parquet writer): make it mode 600 when this run treats its data as
    personal. The writers that hand a path to another program cannot be wrapped (see `authorize_external_write`), so this is called once they finish.
    A run with no establishment, or of synthetic or public data, leaves the file as it is."""
    est = establishment()
    if est is not None and est.classification.treat_as_personal:
        with suppress(OSError):
            os.chmod(path, 0o600)


def emit_text(dest: Path | str, text: str, *, encoding: str = "utf-8",
              **kw) -> Path:
    auth = authorize(dest, **kw)
    _reserve(auth)
    if auth.path.suffix.lower() in (".html", ".htm"):      # every page carries the research-use statement (core/use_statement.py, E-983)
        # the narrative page's header also carries the AI warning (core/ai_warning.py, E-985)
        from core.ai_warning import add_to_narrative
        from core.use_statement import add_to_html
        text = add_to_narrative(add_to_html(text))
    auth.path.write_text(text, encoding=encoding)
    return _finish(auth, len(text))


def emit_bytes(dest: Path | str, data: bytes, **kw) -> Path:
    auth = authorize(dest, **kw)
    _reserve(auth)
    auth.path.write_bytes(data)
    return _finish(auth, len(data))


def emit_json(dest: Path | str, obj, *, indent: int = 2, default=None,
              **kw) -> Path:
    import json
    text = json.dumps(obj, indent=indent, default=default)
    return emit_text(dest, text, **kw)


@contextmanager
def open_for_write(dest: Path | str, mode: str = "w", *,
                   encoding: str | None = "utf-8", **kw):
    """Authorize, then yield a file handle, for streaming writers.

    `json.dump`, a per-chromosome VCF split and a pysam BAM all want a
    handle rather than a finished string. They get one, after the same
    decision.
    """
    auth = authorize(dest, **kw)
    _reserve(auth)
    enc = None if "b" in mode else encoding
    fh = open(auth.path, mode, encoding=enc)   # noqa: SIM115
    try:
        yield fh
    finally:
        fh.close()
        try:
            _finish(auth, auth.path.stat().st_size)
        except OSError:
            _finish(auth, 0)


def authorized_open(dest: Path | str, mode: str = "w", *,
                    encoding: str | None = "utf-8", **kw):
    """Authorize, then return a bare handle the caller closes itself.

    `open_for_write` covers the ordinary case. This exists for the one
    writer that holds a pool of handles open across a loop -- a
    per-chromosome VCF split, where a with-block cannot express a
    lifetime that spans the iteration. The decision is identical; only
    the closing is the caller's.
    """
    auth = authorize(dest, **kw)
    _reserve(auth)
    enc = None if "b" in mode else encoding
    return open(auth.path, mode, encoding=enc)   # noqa: SIM115


def emit_copy(src: Path | str, dest: Path | str, **kw) -> Path:
    """Copy an existing artifact to a second destination.

    A copy is an emission. The PDF export offers to place a finished
    report on the operator's Desktop, which is outside every private
    root and outside `.gitignore`'s reach entirely, so the copy is a
    decision even though the bytes already exist.
    """
    import shutil
    auth = authorize(dest, **kw)
    _reserve(auth)
    shutil.copy2(str(src), str(auth.path))
    if _owner_only(auth):       # copy2 copies the source's mode too, which may be wider
        with suppress(OSError):
            os.chmod(auth.path, 0o600)
    try:
        return _finish(auth, auth.path.stat().st_size)
    except OSError:
        return _finish(auth, 0)


def authorize_external_write(dest: Path | str, **kw) -> Path:
    """Authorize a path that something other than Python will write.

    Chrome's `--print-to-pdf`, WeasyPrint's `write_pdf`, pysam and
    bcftools all take a destination and write it themselves. The policy
    decision is identical; only the wrapping is impossible. The record
    is marked `wrapped_by_boundary=False` so that
    `emission_audit` reconciles these against the filesystem rather
    than trusting that the caller wrote where it said it would.
    """
    kw.setdefault("wrapped_by_boundary", False)
    return authorize(dest, **kw).path


# ── the audit, which must be able to recount its own subject ─────────────
#
# A count that is a hand-maintained constant is a docstring. Everything
# below re-derives the writer set from the tree at the moment it is
# asked, so `discovered` cannot silently drift away from the code the
# way a checked-in number does.

#: Call shapes that put bytes on a disk. `write_pdf` is here because
#: the first enumeration of this repository omitted it and therefore
#: missed both production PDF emissions.
_WRITE_ATTRS = frozenset({
    "write_text", "write_bytes",
    "to_csv", "to_json", "to_excel", "to_parquet", "to_pickle",
    "to_feather", "to_hdf", "to_html",
    "write_pdf", "savefig", "imsave",
    "write", "writelines", "writerow", "writerows", "dump",
    "copy2", "copyfile", "move",
})
_WRITE_FUNCS = frozenset({"open"})

#: Call shapes that mean an emission went through this boundary.
_EMISSION_CALLS = frozenset({
    "emit_text", "emit_bytes", "emit_json", "emit_copy",
    "open_for_write", "authorized_open",
    "authorize_external_write", "authorize",
})

#: Calls that write through a handle rather than to a path. A `.write`
#: on a handle this boundary opened is governed; the same call on a
#: handle from a bare `open` is not, and the two are indistinguishable
#: unless the handle is traced back to where it was bound.
_HANDLE_WRITE_CALLS = frozenset({
    "write", "writelines", "writerow", "writerows", "dump",
})

_PRODUCTION_SKIP_DIRS = frozenset({
    ".claude", "tests", "tools", "benchmarks", "scripts", "build", ".git",
    "__pycache__", "node_modules", ".venv", "venv", "dist", "docs",
})


@dataclass(frozen=True)
class DeclaredExternalWriter:
    """A writer that takes a path and writes it outside Python's reach.

    A subprocess argument string is not reliably detectable by AST, so
    these are declared. `audit_external_writer_registry` then checks
    each declaration still describes real code, which is the part that
    stops the list going stale.
    """

    file: str
    func: str
    marker: str
    note: str


#: Declared because AST cannot see them. Each is verified against the
#: source by `audit_external_writer_registry`.
EXTERNAL_WRITER_SITES: tuple[DeclaredExternalWriter, ...] = (
    DeclaredExternalWriter(
        "core/pdf_export.py", "html_to_pdf", "write_pdf",
        "WeasyPrint renders and writes the PDF itself."),
    DeclaredExternalWriter(
        "core/pdf_export.py", "html_to_pdf_chrome", "--print-to-pdf",
        "Headless Chrome is handed the destination as an argv entry."),
    DeclaredExternalWriter(
        "core/imputation.py", "save_cache", "to_parquet",
        "pyarrow writes the parquet cache itself."),
    DeclaredExternalWriter(
        "core/pdf_export.py", "html_to_pdf_playwright", "page.pdf",
        "Playwright's Chromium writes the PDF itself."),
    DeclaredExternalWriter(
        "core/imputation.py", "_run_beagle_for_chrom", "subprocess.run",
        "Beagle and bcftools write their own output files into the "
        "imputation workspace."),
)


@dataclass(frozen=True)
class ExcludedSite:
    """One write site deliberately outside the policy, with the reason.

    Scoped to a specific CALL and not just a function. The first
    version of this list excluded `chip_to_vcf` because the function
    opens with a `DataFrame.copy()`, and thereby excused the seven real
    disk writes in the same function. An exclusion that widens to its
    enclosing function is an escape hatch, not an exclusion.
    """

    file: str
    func: str
    call: str
    reason: str


#: Write sites deliberately outside the emission policy, each with the
#: reason. Forcing a setup-time or test-only writer to establish a
#: privacy classification would push public reference data down a
#: private-only path, which the mandate rules out explicitly.
EXCLUDED_SITES: tuple[ExcludedSite, ...] = (
    ExcludedSite("core/artifact_emission.py", "*", "*",
                 "the boundary's own implementation"),
    ExcludedSite("ancestry/pca.py", "_try_full_pca", "savefig",
                 "the savefig target is an io.BytesIO, not a disk path; "
                 "the figure reaches the report base64-encoded"),
    ExcludedSite("core/reads.py", "extract_region", "write",
                 "not production reachable: the only caller is "
                 "tests/unit/test_reads_layer.py:281"),
    ExcludedSite("core/read_slices.py", "_slice_part", "write",
                 "writes reads into a private temporary slice for a pinned caller, inside a TemporaryDirectory outside iCloud "
                 "(refuse_synced_folder); the slice is deleted when the call returns and never reaches the report or its folder"),
    ExcludedSite("core/read_slices.py", "write_fastq", "open",
                 "the same temporary slice written as FASTQ for T1K, in the same private temporary folder, deleted with it"),
    ExcludedSite("core/read_slices.py", "write_fastq", "write",
                 "the same temporary slice written as FASTQ for T1K, in the same private temporary folder, deleted with it"),
    ExcludedSite("core/pharmcat_calls.py", "chr_named_reference", "write_text",
                 "a .fai index renaming the shared GRCh38 reference's contigs for PharmCAT (public coordinates, nothing about the genome), beside a symlink in the "
                 "private temporary folder of the PharmCAT run, deleted with it"),
    ExcludedSite("core/pharmcat_calls.py", "run_pharmcat", "write_text",
                 "a stub of the colorama module PharmCAT's preprocessor imports only to color its messages (no genome data), in the private temporary folder "
                 "of the run, deleted with it"),
    ExcludedSite("core/pharmcat_calls.py", "_slice_lifted", "write_text",
                 "for a GRCh37 file, the list of PharmCAT's positions on GRCh37 and the GRCh38 VCF of the genotypes read there, which PharmCAT reads, in the "
                 "private temporary folder of the run, deleted with it; neither reaches the report or its folder"),
    ExcludedSite("core/cyp2d6_cyrius.py", "call_cyp2d6", "write_text",
                 "Cyrius's one-line manifest naming the temporary slice, in the same private temporary folder, deleted with it"),
    ExcludedSite("core/chip_reads.py", "call_chip", "write_text",
                 "Mutect2's target BED (the public coordinates of the clonal-hematopoiesis genes' coding exons, nothing about the genome), "
                 "in the same private temporary folder as the slice, deleted with it"),
    ExcludedSite("core/repeat_eh.py", "call_repeats", "write_text",
                 "ExpansionHunter's variant catalog (the pinned tool's own public loci and the one this repository adds, HOXD13: coordinates and repeat motifs, "
                 "nothing about the genome), written beside the temporary slice in the same private temporary folder outside iCloud (refuse_synced_folder), "
                 "deleted with it"),
    ExcludedSite("risk/roh_hmm.py", "_run_bcftools", "open",
                 "writes the genotyped ROH markers as a scratch VCF for bcftools roh, inside a private tempfile.mkdtemp folder (mode 0700, "
                 "outside the repository and every person's output); the folder and bcftools' own roh.txt in it are deleted when the call "
                 "returns, and only the parsed runs reach the report"),
    ExcludedSite("risk/roh_hmm.py", "_run_bcftools", "write",
                 "the same scratch VCF for bcftools roh, in the same private temporary folder, deleted with it"),
    ExcludedSite("core/external_callers.py", "write_marker", "write_text",
                 "writes the install marker (tool key, tag, license checksum) inside the tools folder, outside every person's output; "
                 "it records nothing about a genome"),
    ExcludedSite("core/snp_registry.py", "dump_json", "write_text",
                 "not production reachable: zero non-test callers"),
    ExcludedSite("risk/variant_watch.py", "archive_table", "copy2",
                 "setup-time only (setup.py setup_clinvar, before the weekly refresh overwrites the table); copies a PUBLIC ClinVar "
                 "reference table and its sidecar into reference/clinvar/archive, never a genome-derived artifact"),
    ExcludedSite("risk/clinical_variants.py", "distill_clinvar_vcf", "open",
                 "setup-time only (setup.py:376); the artifact is a "
                 "derivative of the public ClinVar VCF with no personal "
                 "content, and forcing it to establish a privacy "
                 "classification would push public reference data down a "
                 "private-only path"),
    ExcludedSite("risk/clinical_variants.py", "distill_clinvar_vcf", "write",
                 "setup-time only (setup.py:376); see the `open` exclusion "
                 "above"),
    ExcludedSite("core/evidence_packs.py", "distill_g2p", "writerow",
                 "builds the slim public table in memory before it is written; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "distill_g2p", "writerows",
                 "builds the slim public table in memory before it is written; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "distill_g2p", "open",
                 "setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "distill_g2p", "write",
                 "see the `open` exclusion above"),
    ExcludedSite("core/evidence_packs.py", "distill_gencc", "writerow",
                 "builds the slim public table in memory before it is written; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "distill_gencc", "writerows",
                 "builds the slim public table in memory before it is written; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "distill_gencc", "open",
                 "setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "distill_gencc", "write",
                 "see the `open` exclusion above"),
    ExcludedSite("core/evidence_packs.py", "_write_record", "write_text",
                 "writes the pack's provenance record (source URL, version, retrieval date, size, SHA-256) beside the pack; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "install_bundled", "write_text",
                 "writes the provenance record of the display switch for the bundled ClinGen extract; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "install_downloaded", "write_bytes",
                 "moves the verified public file into its pack folder; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen, Gene2Phenotype, GenCC or MANE) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "_write_slim_gz", "open",
                 "writes the slim public table of a second-wave evidence pack (the one writer of ClinGen actionability, CIViC and regional missense constraint tables); setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen clinical actionability, CIViC or the gnomAD regional missense constraint table) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "_write_slim_gz", "write",
                 "see the `open` exclusion above: the same slim public table, written through a gzip handle"),
    ExcludedSite("core/evidence_packs.py", "_write_slim_gz", "writerow",
                 "builds the slim public table's header in memory before it is written; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen clinical actionability, CIViC or the gnomAD regional missense constraint table) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/evidence_packs.py", "_write_slim_gz", "writerows",
                 "builds the slim public table's rows in memory before they are written; setup-time only (setup.py --evidence-packs); the table is a distillation of a PUBLIC reference file (ClinGen clinical actionability, CIViC or the gnomAD regional missense constraint table) with no personal content, written into reference/evidence_packs and never a genome-derived artifact"),
    ExcludedSite("core/mave_scores.py", "write_pack", "writerow",
                 "builds the slim public score table in memory before it is written; setup-time only (setup.py --mavedb, through tools/builders/build_mavedb_pack.py); the table is a distillation of PUBLIC MaveDB score sets (CC0 or CC BY 4.0) with no personal content, written into reference/mavedb and never a genome-derived artifact"),
    ExcludedSite("core/mave_scores.py", "write_pack", "writerows",
                 "builds the slim public score table in memory before it is written; setup-time only (setup.py --mavedb, through tools/builders/build_mavedb_pack.py); the table is a distillation of PUBLIC MaveDB score sets (CC0 or CC BY 4.0) with no personal content, written into reference/mavedb and never a genome-derived artifact"),
    ExcludedSite("core/mave_scores.py", "write_pack", "open",
                 "writes the gzip score table into the pack's staging folder; setup-time only (setup.py --mavedb, through tools/builders/build_mavedb_pack.py); the table is a distillation of PUBLIC MaveDB score sets (CC0 or CC BY 4.0) with no personal content, written into reference/mavedb and never a genome-derived artifact"),
    ExcludedSite("core/mave_scores.py", "write_pack", "write",
                 "see the `open` exclusion above"),
    ExcludedSite("core/mave_scores.py", "write_pack", "write_text",
                 "writes the pack's provenance record (each score set's URN, license as read on the install day, publication and counts, the MANE accessions used, size and SHA-256 of the table); setup-time only (setup.py --mavedb); no personal content, written into reference/mavedb and never a genome-derived artifact"),
    # A DIRECTORY SKIP WAS TRIED FIRST AND WAS WRONG. Adding "validation" to
    # _PRODUCTION_SKIP_DIRS silenced this one write and every write any
    # future file in that directory might make -- including, specifically, a
    # validation harness that runs the pipeline over a genome and writes a
    # report. That is the exact emission this boundary exists to govern, and
    # a directory skip would have hidden it with no diagnostic. Narrowed to
    # the single site.
    ExcludedSite("validation/build_public_manifest.py", "*", "write_text",
                 "not production reachable: zero importers outside "
                 "validation/, no caller from pipeline.py, and the artifact "
                 "is a provenance manifest of PUBLIC dataset file names, "
                 "hashes, URLs and licenses. It carries no measurement and "
                 "no result about any person -- manifest_entry() has no "
                 "field one could be written into. The destination is a "
                 "required argument, so it cannot write to an implicit "
                 "location. Any OTHER write site in validation/ is still a "
                 "bypass and still fails."),
    # The package build (2026-11-23). pip runs these two hooks to build GenomeLens itself; no run reaches them.
    ExcludedSite("build_backend/genomelens_build.py", "build_wheel", "open",
                 "build-time only: pip calls build_wheel to write the wheel into the folder pip names. The archive "
                 "holds the source files git tracks under the build's include list (packaged_files refuses symbolic "
                 "links) and the build record, never a genome, a lab file or a result"),
    ExcludedSite("build_backend/genomelens_build.py", "build_sdist", "open",
                 "build-time only: pip calls build_sdist to write the source archive into the folder pip names. It "
                 "holds the same tracked source files and the build record, never a genome, a lab file or a result"),
    # The macOS app build and its proof (2026-11-24): developer tooling in packaging/, which no run reaches.
    ExcludedSite("packaging/macos/build_app.py", "build", "write_bytes",
                 "distribution tooling a developer runs to build the macOS app (2026-11-24): it writes only into the "
                 "build folder it is given (the app, its zip, its checksum and its record), from the pinned Python and "
                 "the locked wheels; no run, server or report reaches it (nothing imports it) and it reads no genome, "
                 "lab file or result"),
    ExcludedSite("packaging/macos/build_app.py", "build", "copyfile",
                 "distribution tooling a developer runs to build the macOS app (2026-11-24): it writes only into the "
                 "build folder it is given (the app, its zip, its checksum and its record), from the pinned Python and "
                 "the locked wheels; no run, server or report reaches it (nothing imports it) and it reads no genome, "
                 "lab file or result"),
    ExcludedSite("packaging/macos/build_app.py", "build", "write_text",
                 "distribution tooling a developer runs to build the macOS app (2026-11-24): it writes only into the "
                 "build folder it is given (the app, its zip, its checksum and its record), from the pinned Python and "
                 "the locked wheels; no run, server or report reaches it (nothing imports it) and it reads no genome, "
                 "lab file or result"),
    ExcludedSite("packaging/macos/build_app.py", "build", "write",
                 "distribution tooling a developer runs to build the macOS app (2026-11-24): it writes only into the "
                 "build folder it is given (the app, its zip, its checksum and its record), from the pinned Python and "
                 "the locked wheels; no run, server or report reaches it (nothing imports it) and it reads no genome, "
                 "lab file or result"),
    ExcludedSite("packaging/macos/build_app.py", "stage_python_licenses", "copyfile",
                 "distribution tooling (2026-11-24): copies the license texts of the libraries inside the app's Python, "
                 "and an index of them, into the app being built; public texts only"),
    ExcludedSite("packaging/macos/build_app.py", "stage_python_licenses", "write_text",
                 "distribution tooling (2026-11-24): copies the license texts of the libraries inside the app's Python, "
                 "and an index of them, into the app being built; public texts only"),
    ExcludedSite("packaging/macos/prove_app.py", "main", "write_text",
                 "distribution tooling (2026-11-24): records the proof of a built app (`proof.json`) in the work folder "
                 "the developer names; the only genome it runs is the committed synthetic one, and its outputs stay in "
                 "that folder"),
    # The local run store and server (2026-11-23). Moved from tools/run/web.py, which the tools/ directory skip had hidden
    # from this audit. The analysis itself runs as its own analyze.py process under this boundary; these are the
    # server's own files. Every one is under the runs root, which serve/runs.py::runs_root refuses when it is
    # cloud-synced or when git would track it, in folders created owner-only (0o700).
    ExcludedSite("serve/runs.py", "save", "write_text",
                 "the run record (run.json) of one run, in that run's own folder: its input file names and paths, the "
                 "options, the command, the times, the stage reached and the exit code. Personal metadata, kept beside "
                 "the reports the analysis writes into the same run folder; never a report or a result"),
    ExcludedSite("serve/runs.py", "_run", "open",
                 "opens the run's console log (output/run.log) in that run's own folder: its first line is the command, "
                 "and the analysis process then writes its own console output into it, which can name findings. It "
                 "sits in the same owner-only output/ folder as the reports the analysis writes under this boundary"),
    ExcludedSite("serve/runs.py", "_run", "write",
                 "the first line of the run's console log (the command, input paths included); see the `open` "
                 "exclusion above"),
    ExcludedSite("serve/runs.py", "acquire", "write",
                 "the server's lock file (web/.server.lock), created 0o600 with O_EXCL: the server's process id, so a "
                 "second server refuses the same runs folder. Nothing about a genome"),
    ExcludedSite("serve/runs.py", "_token", "write",
                 "the runs folder's access key (web/.session-token), random, created 0o600 with O_EXCL: what a page or "
                 "program on this machine must send to use the server. Nothing about a genome"),
    ExcludedSite("serve/api.py", "_send", "write",
                 "the HTTP response, written to the socket (wfile) of a server bound to 127.0.0.1, never to a disk path"),
    ExcludedSite("serve/api.py", "log_message", "write",
                 "one line per request to the server's standard error (the method, the path without its query, the "
                 "status), never to a disk path, never a body or a key"),
    # Lane A's and Lane B's sites, found by the merge (batch 1, 2026-11-24): none was written to a disk path by a program that
    # reaches a person's folder without the boundary; each is named with what it is.
    ExcludedSite("econ/program/payer_budget.py", "csv_text", "writerow",
                 "builds the budget analysis's CSV in an io.StringIO and returns the text; nothing reaches a disk here. The only "
                 "writer of the file is tools/release/build_tier1_panel_budget.py, a developer tool outside production; the "
                 "figures are the model's own and name no genome"),
    ExcludedSite("econ/program/tier1_panel.py", "csv_text", "writerows",
                 "builds the program sheet's CSV in an io.StringIO and returns the text; nothing reaches a disk here. The only "
                 "writer of the file is a developer tool outside production; the figures are the published ones and name no genome"),
    ExcludedSite("risk/variant_watch.py", "carried", "write",
                 "gzips a carried allele into an in-memory io.BytesIO; the bytes reach the run folder only through "
                 "pipeline/common.py::_write_carried, which writes them with emit_bytes as a private genotype intermediate"),
    ExcludedSite("risk/variant_watch.py", "_flush", "write",
                 "gzips a readable interval into an in-memory io.BytesIO; the bytes reach the run folder only through "
                 "pipeline/common.py::_write_carried, which writes them with emit_bytes as a private genotype intermediate"),
    ExcludedSite("core/smn_calls.py", "call_smn", "write_text",
                 "SMNCopyNumberCaller's one-line manifest naming the temporary slice, in the same private temporary folder "
                 "(under a work folder that refuses a synced location), deleted with it"),
    ExcludedSite("core/germline_calls.py", "_call_contig", "write_text",
                 "two small files in the private work folder of one contig, which refuses a synced location: the target BED "
                 "(the public coordinates the caller was asked to cover, nothing about the genome) inside the contig's "
                 "temporary folder, deleted with it; and the request sidecar beside the finished GVCF, which holds only the "
                 "digest of the request that made it (so an interrupted run can tell a finished contig from a changed "
                 "request). The GVCF itself is written by the pinned caller into that folder, and the module is not yet "
                 "called by a run"),
    ExcludedSite("core/germline_calls.py", "_finish", "write_text",
                 "the run record of the germline GVCF (status of each contig, the tool's name and tag, notes) in the same "
                 "private work folder: no genotype and no read. The module is not yet called by a run"),
    ExcludedSite("risk/predictor_coverage.py", "_save", "dump",
                 "the position index of a downloaded predictor table, written beside the table in the reference folder "
                 "(<table>.coverage.json, as the table's own .tbi sits there): the contigs and the runs of positions the "
                 "public table has rows for, with the table's size and modification time. Read from the table alone, "
                 "never from a genome, a lab file or a result; written whole to a temporary file and renamed into place"),
)


def _callee(call) -> str:
    import ast
    f = call.func
    if isinstance(f, ast.Attribute):
        return f.attr
    if isinstance(f, ast.Name):
        return f.id
    return ""


def _handle_is_boundary_owned(call, handles: set[str]) -> bool:
    """Is this write going through a handle this boundary opened?

    Covers both `fh.write(...)` and `json.dump(obj, fh)`, because the
    second is how the largest JSON artifact in the pipeline is written
    and an enumeration that misses it reports a bypass that is not one.
    """
    import ast
    f = call.func
    if isinstance(f, ast.Attribute):
        base = f.value
        if isinstance(base, ast.Name) and base.id in handles:
            return True
        if (isinstance(base, ast.Subscript)
                and isinstance(base.value, ast.Name)
                and base.value.id in handles):
            return True
    for a in list(call.args) + [k.value for k in call.keywords]:
        if isinstance(a, ast.Name) and a.id in handles:
            return True
        if (isinstance(a, ast.Subscript) and isinstance(a.value, ast.Name)
                and a.value.id in handles):
            return True
    return False


def _is_production_file(rel: str) -> bool:
    parts = Path(rel).parts
    return not any(p in _PRODUCTION_SKIP_DIRS for p in parts) \
        and rel != "setup.py"


def _excluded(rel: str, func: str | None, call: str) -> str:
    for e in EXCLUDED_SITES:
        if (e.file == rel
                and e.func in ("*", func)
                and e.call in ("*", call)):
            return e.reason
    return ""


def discover_write_sites(root: Path | str | None = None) -> dict:
    """Re-enumerate every artifact-emission site in the production tree.

    Returns `{"governed": [...], "bypasses": [...], "excluded": [...]}`
    where a bypass is a raw write in a production module that neither
    routes through this boundary nor carries a stated exclusion.
    """
    import ast

    base = Path(root or REPO_ROOT)
    governed: list[dict] = []
    bypasses: list[dict] = []
    excluded: list[dict] = []

    for dirpath, dirnames, filenames in os.walk(base):
        dirnames[:] = [d for d in dirnames
                       if d not in _PRODUCTION_SKIP_DIRS]
        for fn in sorted(filenames):
            if not fn.endswith(".py"):
                continue
            path = Path(dirpath) / fn
            rel = str(path.relative_to(base))
            if not _is_production_file(rel):
                continue
            try:
                tree = ast.parse(path.read_text(encoding="utf-8"))
            except (OSError, SyntaxError, UnicodeDecodeError):
                continue
            # Handles this boundary opened. A `.write` on one of these
            # is governed: the decision happened when the handle was
            # bound, which is the only place it can happen for a
            # streaming writer.
            boundary_handles: set[str] = set()
            for node in ast.walk(tree):
                ctx = None
                if isinstance(node, ast.With):
                    for item in node.items:
                        if (isinstance(item.context_expr, ast.Call)
                                and _callee(item.context_expr) in
                                ("open_for_write", "authorized_open")
                                and isinstance(item.optional_vars, ast.Name)):
                            boundary_handles.add(item.optional_vars.id)
                elif isinstance(node, ast.Assign):
                    ctx = node.value
                    if (isinstance(ctx, ast.Call)
                            and _callee(ctx) == "authorized_open"):
                        for t in node.targets:
                            if isinstance(t, ast.Name):
                                boundary_handles.add(t.id)
                            elif isinstance(t, ast.Subscript):
                                sub = t.value
                                if isinstance(sub, ast.Name):
                                    boundary_handles.add(sub.id)

            # Functions declared as external writers, which authorize a
            # path and then hand it to a subprocess or a C library.
            declared_external = {w.func for w in EXTERNAL_WRITER_SITES
                                 if w.file == rel}
            authorizing_funcs: set[str] = set()

            fnames: dict[int, str | None] = {}

            def _walk(node, cur):
                if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    cur = node.name
                fnames[id(node)] = cur
                for ch in ast.iter_child_nodes(node):
                    _walk(ch, cur)

            _walk(tree, None)
            for node in ast.walk(tree):
                if (isinstance(node, ast.Call)
                        and _callee(node) == "authorize_external_write"):
                    authorizing_funcs.add(fnames.get(id(node)))
            for node in ast.walk(tree):
                if not isinstance(node, ast.Call):
                    continue
                name = None
                if isinstance(node.func, ast.Attribute):
                    name = node.func.attr
                elif isinstance(node.func, ast.Name):
                    name = node.func.id
                if name is None:
                    continue
                site = {"file": rel, "line": node.lineno,
                        "func": fnames.get(id(node)), "call": name}
                if name in _EMISSION_CALLS:
                    # The boundary calling itself is machinery, not a
                    # governed production writer. Counting it would
                    # inflate `governed` by the size of this module.
                    if rel != "core/artifact_emission.py":
                        governed.append(site)
                    continue
                if name not in _WRITE_ATTRS and name not in _WRITE_FUNCS:
                    continue
                if name in _HANDLE_WRITE_CALLS and _handle_is_boundary_owned(
                        node, boundary_handles):
                    governed.append({**site, "via": "boundary handle"})
                    continue
                if (site["func"] in declared_external
                        and site["func"] in authorizing_funcs):
                    governed.append({**site, "via": "authorized external"})
                    continue
                if name == "open":
                    mode = ""
                    for a in node.args[1:2]:
                        if isinstance(a, ast.Constant):
                            mode = str(a.value)
                    for kw in node.keywords:
                        if kw.arg == "mode" and isinstance(kw.value,
                                                           ast.Constant):
                            mode = str(kw.value.value)
                    if not any(c in mode for c in "wax+"):
                        continue
                reason = _excluded(rel, site["func"], name)
                if reason:
                    excluded.append({**site, "reason": reason})
                else:
                    bypasses.append(site)

    for w in EXTERNAL_WRITER_SITES:
        governed.append({"file": w.file, "line": 0, "func": w.func,
                         "call": "external:" + w.marker})
    return {"governed": governed, "bypasses": bypasses,
            "excluded": excluded}


def audit_handler_shapes(root: Path | str | None = None) -> dict:
    """Assert that no handler shape can swallow a `BaseException`.

    `except Exception` cannot catch `EmissionDenied`, which is the whole
    point. A bare `except:` can, and so can `except BaseException`. This
    looks for both, plus `contextlib.suppress`, which is a handler
    wearing a with-statement.
    """
    import ast

    base = Path(root or REPO_ROOT)
    bare: list[dict] = []
    base_exc: list[dict] = []
    suppressors: list[dict] = []
    for dirpath, dirnames, filenames in os.walk(base):
        dirnames[:] = [d for d in dirnames if d not in _PRODUCTION_SKIP_DIRS]
        for fn in sorted(filenames):
            if not fn.endswith(".py"):
                continue
            path = Path(dirpath) / fn
            rel = str(path.relative_to(base))
            if not _is_production_file(rel):
                continue
            try:
                tree = ast.parse(path.read_text(encoding="utf-8"))
            except (OSError, SyntaxError, UnicodeDecodeError):
                continue
            for node in ast.walk(tree):
                if isinstance(node, ast.ExceptHandler):
                    if node.type is None:
                        bare.append({"file": rel, "line": node.lineno})
                    elif "BaseException" in ast.unparse(node.type):
                        base_exc.append({"file": rel, "line": node.lineno})
                elif isinstance(node, ast.With):
                    for item in node.items:
                        s = ast.unparse(item.context_expr)
                        if "suppress" in s:
                            suppressors.append({"file": rel,
                                                "line": node.lineno,
                                                "expr": s})
    return {"bare_handlers": bare, "base_exception_handlers": base_exc,
            "suppressors": suppressors}


def audit_external_writer_registry(root: Path | str | None = None) -> dict:
    """Check every declared external writer still describes real code."""
    base = Path(root or REPO_ROOT)
    stale: list[dict] = []
    ok: list[str] = []
    for w in EXTERNAL_WRITER_SITES:
        p = base / w.file
        if not p.exists():
            stale.append({**w.__dict__, "why": "file missing"})
            continue
        src = p.read_text(encoding="utf-8")
        if f"def {w.func}(" not in src:
            stale.append({**w.__dict__, "why": "function missing"})
        elif w.marker not in src:
            stale.append({**w.__dict__, "why": "marker missing"})
        else:
            ok.append(f"{w.file}::{w.func}")
    return {"declared": len(EXTERNAL_WRITER_SITES), "verified": ok,
            "stale": stale}


def emission_audit(root: Path | str | None = None) -> dict:
    """The counts the release gate requires, each recomputed on demand."""
    sites = discover_write_sites(root)
    handlers = audit_handler_shapes(root)
    registry = audit_external_writer_registry(root)
    governed_files = sorted({s["file"] for s in sites["governed"]})
    n_gov = len(sites["governed"])
    n_byp = len(sites["bypasses"])

    # A record whose bytes this boundary did not write is reconciled
    # against the filesystem rather than trusted.
    unwrapped = [r for r in _LEDGER if not r.wrapped_by_boundary]
    unwrapped_missing = [r.path for r in unwrapped
                         if not Path(r.path).exists()]

    unknown_allow = [r.as_dict() for r in _LEDGER
                     if r.classification == DataClassification.UNKNOWN.value
                     and r.trust == DestinationTrust.UNPROVEN.value]
    return {
        "writers_discovered": n_gov + n_byp,
        "writers_governed_by_emission_policy": n_gov,
        "bypasses": n_byp,
        "bypass_sites": sites["bypasses"],
        "excluded_sites": len(sites["excluded"]),
        "excluded_detail": sites["excluded"],
        "governed_files": governed_files,
        "swallowed_privacy_denials": len(handlers["bare_handlers"])
                                     + len(handlers["base_exception_handlers"]),
        "handler_shapes": handlers,
        "unknown_classification_allow_paths": len(unknown_allow),
        "unknown_classification_allow_detail": unknown_allow,
        "external_writer_registry": registry,
        "emissions_recorded": len(_LEDGER),
        "emissions_not_wrapped_by_boundary": len(unwrapped),
        "unwrapped_authorized_paths_absent_on_disk": unwrapped_missing,
        "cloud_synced_emissions": [r.as_dict() for r in _LEDGER
                                   if r.cloud_synced],
        "establishment": (establishment().as_dict()
                          if establishment() else None),
    }
