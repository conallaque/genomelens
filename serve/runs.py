# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local run store and runner: one private folder per run, one analysis process at a time.

Layer: L5 entry, beside `cli` (whose parser it reads). Moved here from `tools/run/web.py` (2026-11-22, milestone C7), so
the product's own server (`genomelens serve`, `serve/api.py`) and the local web page (`tools/run/web.py`, which imports
these names back) share one run store, and the product never imports `tools/`.

A run is a folder `<runs root>/web/<run id>/` holding `run.json` (its files and what each is used as, the options, the
command, the times, the exit code and the stage it reached), `inputs/` and `output/` (the reports and `run.log`), with
owner-only permissions. The runs root is `core.personal_run.run_root()`, and a runs root that is cloud-synced or that git
would track is refused. Each run is one worker process (`serve/worker.py`, which runs `analyze.main`; process-wide
state in the pipeline forces a process per run), started in its own process group so it can be canceled whole; the
runner reads its log for the stage it has reached.
"""
from __future__ import annotations

import argparse
import contextlib
import datetime as _dt
import json
import os
import queue
import re
import secrets
import shlex
import shutil
import signal
import subprocess
import sys
import threading
import time
import urllib.parse
from pathlib import Path

#: The checkout the runs are made with: each run is `analyze.py` from here.
ROOT = Path(__file__).resolve().parents[1]


#: The files the pipeline reads, by parser destination. Each is filled by a dropped file or a typed path.
FILE_ROLES: dict[str, str] = {
    "dna_file": "Genome",
    "bam": "Aligned reads (BAM/CRAM)",
    "fastq_r2": "FASTQ second-read file",
    "reference": "Reference FASTA (CRAM only)",
    "bloodwork": "Bloodwork",
    "cnv_vcf": "Copy-number calls (CNV VCF)",
    "sv_vcf": "Structural-variant calls (SV VCF)",
    "smn_calls": "SMN caller output",
    "hla_typing": "HLA typing (JSON)",
    "copy_number": "Copy-number result (JSON)",
    "callable_regions": "Callable regions (BED)",
    "compare_genome": "Second person's genome",
    "compare": "Earlier results (tier1_results.json)",
}


#: An index file (.tbi, .bai, ...): kept beside the file it indexes, which is where the pipeline looks for it.
COMPANION = "companion"


#: The form, section by section: (parser destination, label). Everything else about a field comes from the parser.
SECTIONS: list[tuple[str, list[tuple[str, str]]]] = [
    ("About you", [("age", "Age"), ("sex", "Sex"), ("weight_kg", "Weight"), ("height_cm", "Height"),
                   ("latitude", "Latitude"), ("ancestry", "Ancestry (self-reported)")]),
    ("Medicines", [("medications", "Medications to review"), ("current_drugs", "Drugs you take now"),
                   ("planned_drugs", "Drugs you will start soon")]),
    ("What you already know", [("already_known", "Findings you already know")]),
    ("AI interpretation", [("model", "AI model"), ("no_module_ai", "Skip per-module AI notes"),
                           ("narrative", "Narrative report")]),
    ("Reports", [("report_mode", "How much of the main report"), ("pdf", "PDF copies"), ("carrier_report", "Carrier report"),
                 ("emergency_card", "Emergency card"), ("fhir", "FHIR export")]),
    ("About your files", [("assay_scope", "What the VCF covers"), ("assume_build", "Genome build"),
                          ("sample", "Sample in a multi-sample VCF"), ("callable_regions_assembly", "BED assembly"),
                          ("callable_regions_source", "BED source label"),
                          ("callable_regions_vouch_indels", "BED vouches for indels")]),
    ("Sequencing reads (FASTQ, or a BAM alone)", [("genes_only", "Screened genes only"), ("threads", "Threads"),
                                  ("sample_name", "Sample name"), ("work_dir", "Work folder")]),
    ("Advanced", [("licensed_sources", "Licensed data sources"), ("commercial_safe", "Commercial predictors only"),
                  ("seed", "Random seed"), ("impute", "Impute with Beagle"), ("impute_min_r2", "Imputation cutoff (R²)"),
                  ("age_source", "Age is an assumption because"), ("sex_source", "Published source of sex (URL)")]),
]


#: Options that one field sets together: the AI model field sends either --model=NAME (which turns the AI on) or --no-ai.
COVERED_BY = {"no_ai": "model", "ai": "model"}


#: Options the page does not offer, and why.
EXCLUDED: dict[str, str] = {
    "help": "prints the command-line help",
    "output": "set by the server: each run writes into its own private folder",
    "chat": "opens an interactive chat in the terminal after the run; a web page cannot drive it",
    "retry_failed": "patches the report named in the repository-root failed_categories.json, not a run folder",
    "pdf_desktop": "copies the PDF to ~/Desktop, which may be synced to a cloud service",
}


_RUN_ID = re.compile(r"^web-\d{8}-\d{6}-[0-9a-f]{6}$")


_UNSAFE_CHARS = re.compile(r"[^A-Za-z0-9._+-]")


_FASTQ = re.compile(r"\.(fq|fastq)(\.gz)?$", re.I)


_SECOND_READ = re.compile(r"(_R2[._]|\.2\.(fq|fastq)|_2\.(fq|fastq)|\.R2\.)", re.I)


_GENOME_SUFFIXES = (".vcf", ".vcf.gz", ".vcf.bgz", ".gvcf", ".gvcf.gz", ".txt", ".txt.gz", ".csv", ".csv.gz",
                    ".tsv", ".tsv.gz", ".zip")


_INDEX_SUFFIXES = (".tbi", ".csi", ".bai", ".crai", ".fai", ".gzi")


_TERMINAL = ("succeeded", "failed", "canceled", "interrupted")


#: The line `pipeline.run_pipeline` writes to the log as each stage starts: "Stage 5 of 29: what it does".
_STAGE_LINE = re.compile(rb"Stage (\d+) of (\d+): ([^\r\n]*)")


#: How often a running run's log is read for its stage.
_POLL = 0.5


#: The saved snapshot an earlier run keeps beside its tier1_results.json: the comparison reads it to say which changes
#: are ClinVar's own reclassifications (pipeline/stages/dashboard.py).
_WATCH = "variant_watch.json"


class UnsafeRunRoot(RuntimeError):
    """The runs folder would put personal files where they could leave the machine or be committed."""


class ServerBusy(RuntimeError):
    """Another server is using this runs folder."""


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:                     # it exists, under another user
        return True
    return True


class RootLock:
    """One server or batch per runs folder: `<runs root>/web/.server.lock` holds the process id of the one using it.

    Two servers on one folder would each mark the other's running run as interrupted when they start, and would run two
    analyses at once. A second server or batch (`serve/batch.py`) is refused while the first is alive; a lock whose
    process has gone is taken over."""

    def __init__(self, web: Path):
        self.path = web / ".server.lock"
        self.held = False

    def holder(self) -> int | None:
        try:
            return int(self.path.read_text().strip())
        except (OSError, ValueError):
            return None

    def acquire(self) -> None:
        for _ in range(3):
            try:
                fd = os.open(self.path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
            except FileExistsError:
                pid = self.holder()
                if pid is not None and pid != os.getpid() and _alive(pid):
                    raise ServerBusy(f"another GenomeLens server or batch (process {pid}) is using {self.path.parent}; "
                                     "stop it first, or give this one another runs folder") from None
                self.path.unlink(missing_ok=True)   # its process has gone (or is this one): take it over
                continue
            with os.fdopen(fd, "w") as fh:
                fh.write(f"{os.getpid()}\n")
            self.held = True
            return
        raise ServerBusy(f"could not take the lock of {self.path.parent}")

    def release(self) -> None:
        if self.held and self.holder() == os.getpid():
            self.path.unlink(missing_ok=True)
        self.held = False


class InputError(ValueError):
    """A request the page should show to the user as it is."""


def parser_actions() -> dict[str, list[argparse.Action]]:
    """Every option of the pipeline's parser by destination, in the parser's order (two flags can share one)."""
    import cli
    out: dict[str, list[argparse.Action]] = {}
    for action in cli.build_parser()._actions:
        out.setdefault(action.dest, []).append(action)
    return out


def field_kind(actions: list[argparse.Action]) -> str:
    """How the page shows an option: flag (checkbox), toggle (checkbox, on by default), choice, number or text."""
    if len(actions) == 2:
        return "toggle"
    a = actions[0]
    if isinstance(a, argparse._StoreTrueAction):
        return "flag"
    if a.choices:
        return "choice"
    return "number" if a.type is not None else "text"


def form_dests() -> set[str]:
    return {dest for _, fields in SECTIONS for dest, _ in fields}


def suggest_role(name: str, taken: set[str]) -> str:
    """What a file most likely is, from its name. Only a suggestion: the page lets the user change it."""
    n = name.lower()
    if n.endswith(_INDEX_SUFFIXES):
        return COMPANION
    if n.endswith((".bam", ".cram")):
        return "bam"
    for ends, role in (((".cnv.vcf", ".cnv.vcf.gz"), "cnv_vcf"), ((".sv.vcf", ".sv.vcf.gz"), "sv_vcf"),
                       ((".smn.tsv", ".targeted.json"), "smn_calls"), ((".bed", ".bed.gz"), "callable_regions"),
                       ((".fa", ".fasta", ".fa.gz", ".fasta.gz", ".fna"), "reference"), ((".pdf", ".xml"), "bloodwork")):
        if n.endswith(ends):
            return role if role not in taken else ""
    if n.endswith(".json"):
        if _WATCH.removesuffix(".json") in n:     # an earlier run's snapshot: kept beside its tier1_results.json
            return COMPANION
        role = ("compare" if "tier1_results" in n else "hla_typing" if "hla" in n
                else "copy_number" if ("copy" in n or "cnv" in n) else "bloodwork")
        return role if role not in taken else ""
    if _FASTQ.search(n):
        role = "fastq_r2" if _SECOND_READ.search(n) else "dna_file"
        return role if role not in taken else ""
    if n.endswith(_GENOME_SUFFIXES):
        return next((r for r in ("dna_file", "compare_genome") if r not in taken), "")
    return ""


def _field_tokens(dest: str, actions: list[argparse.Action], value) -> list[str]:
    """The argument tokens one form value sets. A value goes in the same token as its flag (`--flag=value`), so a
    value that begins with a dash cannot be read as another option."""
    if dest == "model":
        return [f"--model={str(value).strip()}"] if value and str(value).strip() else ["--no-ai"]
    kind = field_kind(actions)
    if kind == "toggle":
        return [] if value in (None, True) else ["--no-emergency-card"]
    if kind == "flag":
        return [actions[0].option_strings[0]] if value is True else []
    text = "" if value is None or value is False else str(value).strip()
    return [f"{actions[0].option_strings[0]}={text}"] if text else []


def compare_warnings(inputs: dict[str, dict]) -> list[str]:
    """What the comparison will miss: earlier results with no `variant_watch.json` beside them (an upload of
    tier1_results.json alone, say) are compared without saying which changes are ClinVar's own reclassifications."""
    missed = "so the comparison will not say which changes are ClinVar's own reclassifications"
    out = []
    for name, item in inputs.items():
        if item.get("role") != "compare" or (Path(str(item.get("path", ""))).parent / _WATCH).is_file():
            continue
        if item.get("source") == "earlier run":       # nothing to add: that run never saved one
            out.append(f"The earlier run saved no {_WATCH} (a run without ClinVar data, or one made before the variant "
                       f"watch began on 2026-10-19, does not), {missed}.")
        else:
            out.append(f"{name}: its {_WATCH} is not beside it, {missed}. Choose the earlier run instead, give its "
                       f"path, or add its {_WATCH}.")
    return out


def main_input_name(inputs: dict[str, dict]) -> str:
    """The name of a run's main input: its genome file, else an alignment given alone (variants are called from it)."""
    for role in ("dna_file", "bam"):
        found = next((n for n, i in inputs.items() if i.get("role") == role), "")
        if found:
            return found
    return ""


def reads_warnings(argv: list[str], options: dict) -> list[str]:
    """What a run from an alignment alone should know before it starts: variants are called from the reads first."""
    from core.fastq_input import is_alignment
    if not argv or not is_alignment(argv[0]):
        return []
    if options.get("genes_only") is True:
        return ["Variants are called from the alignment first, over the screened gene spans only (minutes); "
                "genome-wide results (polygenic scores, most wellness panels) will have nothing to read."]
    return ["Variants are called from the alignment first, over the whole genome: that takes hours. "
            "\"Screened genes only\" under Sequencing reads takes minutes and reads only those genes."]


def build_argv(inputs: dict[str, dict], options: dict, output: Path) -> tuple[list[str], list[str]]:
    """The `analyze.py` arguments for a run's files and form values, and the problems that stop it from starting.

    `inputs` maps each file's name to {"path", "role"}. Options follow the parser's order, so the same form always
    gives the same command."""
    errors: list[str] = []
    by_role: dict[str, tuple[str, str]] = {}
    for name, item in inputs.items():
        role = item.get("role") or ""
        if role == COMPANION:
            continue
        if role not in FILE_ROLES:
            errors.append(f"{name}: choose what this file is, or remove it.")
        elif role in by_role:
            errors.append(f"Two files are marked {FILE_ROLES[role]}: {by_role[role][0]} and {name}.")
        else:
            by_role[role] = (name, str(item["path"]))
    if "dna_file" not in by_role and "bam" in by_role:
        # an alignment alone is the main input: the pipeline calls variants from it first (`analyze.py`, lane B's B4)
        by_role["dna_file"] = by_role.pop("bam")
    if "dna_file" not in by_role:
        errors.append("Add a genome file (a chip export, a VCF, FASTQ reads or an aligned BAM/CRAM): the analysis needs "
                      "one.")
    unknown = sorted(set(options) - form_dests())
    if unknown:
        errors.append(f"Unknown options: {', '.join(unknown)}.")
    argv = [by_role["dna_file"][1]] if "dna_file" in by_role else []
    shown = form_dests()
    for dest, actions in parser_actions().items():
        if dest in by_role and dest != "dna_file":
            argv.append(f"{actions[0].option_strings[0]}={by_role[dest][1]}")
        elif dest in shown:
            argv += _field_tokens(dest, actions, options.get(dest))
    argv.append(f"--output={output}")
    return argv, errors


class _ParserError(Exception):
    pass


def check_argv(argv: list[str]) -> list[str]:
    """Parse the arguments with the pipeline's own parser; its range and choice checks are the page's. Also the one
    contradiction `analyze.main` refuses after parsing."""
    import cli
    parser = cli.build_parser()

    def fail(message: str):
        raise _ParserError(message)
    parser.error = fail                                         # type: ignore[method-assign]
    try:
        args = parser.parse_args(argv)
    except _ParserError as e:
        return [str(e)]
    if args.licensed_sources == "on" and args.commercial_safe:
        return ["Licensed sources on and commercially licensed predictors only contradict each other: choose one."]
    return []


def display_command(argv: list[str]) -> str:
    return shlex.join(["python3", "analyze.py", *argv])


def worker_command(argv: list[str]) -> list[str]:
    """How a run's process is started: the worker entry point of this same program (`serve/worker.py`, C10), never a
    script path. A bundled desktop app's executable is the program's own entry point, which takes `worker`; anywhere else
    this interpreter runs the module, from the run's working folder (this checkout, or the installed tree)."""
    if getattr(sys, "frozen", False):
        return [sys.executable, "worker", *argv]
    return [sys.executable, "-m", "serve.worker", *argv]


def run_command(argv: list[str]) -> list[str]:
    """The process a run starts: the worker (`worker_command`), kept awake on a Mac."""
    base = worker_command(argv)
    caffeinate = shutil.which("caffeinate")
    return [caffeinate, "-im", *base] if caffeinate else base


def run_env() -> dict[str, str]:
    """Unbuffered, so the log the page shows keeps up; no bytecode files left in the checkout."""
    return dict(os.environ, PYTHONUNBUFFERED="1", PYTHONDONTWRITEBYTECODE="1")


def _ignored_by_git(path: Path) -> bool:
    """True when `git add` could not stage `path`: it is outside every repository, or the repository ignores it.

    A folder with no `.git` above it is outside every repository, so git is not asked, and need not be installed: the first container run of the Linux proof (2026-11-26, E-207) found the server
    dead on `FileNotFoundError: 'git'`, and on a Mac without the command line tools `git` is a stub that opens an installer window. Inside a repository, git is asked; if it cannot be run the answer
    is "not ignored", so that a run which could be committed is refused, not allowed."""
    probe_dir = next((p for p in (path, *path.parents) if p.is_dir()), Path("/"))
    if not any((p / ".git").exists() for p in (probe_dir, *probe_dir.parents)):      # a folder, or the file a linked worktree has
        return True
    try:
        top = subprocess.run(["git", "-C", str(probe_dir), "rev-parse", "--show-toplevel"],
                             capture_output=True, text=True, timeout=20)
        if top.returncode != 0:
            return True
        done = subprocess.run(["git", "-C", top.stdout.strip(), "check-ignore", "-q", str(path)],
                              capture_output=True, timeout=20)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return done.returncode == 0


def runs_root(override: str | None = None) -> Path:
    """The private runs root (`core.personal_run.run_root`), refused when it syncs to a cloud or git would track it."""
    from core.artifact_emission import is_cloud_synced
    from core.personal_run import run_root
    root = run_root(override).expanduser().resolve()
    if is_cloud_synced(root):
        raise UnsafeRunRoot(f"{root} is in a cloud-synced folder (Desktop, Documents, iCloud Drive and the like); "
                            "personal files must not be written there. Choose another folder with --runs-dir.")
    if not _ignored_by_git(root / "web" / "probe.json"):
        raise UnsafeRunRoot(f"{root} is inside a git repository that does not ignore it (or git cannot be run to check), so a run could be committed. "
                            "Use private_runs/ or a folder outside the repository.")
    return root


def safe_name(raw: str) -> str:
    """A file name that cannot leave the folder it is written to; compound suffixes (.vcf.gz, .bam.bai) survive."""
    base = str(raw or "").replace("\\", "/").rsplit("/", 1)[-1]
    base = _UNSAFE_CHARS.sub("_", base).lstrip(".")[:180]
    return "" if base in ("", ".", "..") else base


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


def _code_version() -> str:
    """The code's short commit (`core.build_stamp.code_commit`): git's answer in a checkout, the built commit in an
    installed copy, else "unknown"."""
    from core.build_stamp import code_commit
    return code_commit()[0]


class RunStore:
    """The runs under `<root>/web/`: one folder each, described by its `run.json`."""

    def __init__(self, root: Path):
        from core.personal_run import ensure_private_folder
        self.root = root
        self.web = root / "web"
        ensure_private_folder(root)                                  # owner-only, not the 755 that `mkdir(parents=True)` gives a missing parent (ledger E-948)
        ensure_private_folder(self.web)
        self.lock = threading.RLock()
        self.uploading: set[tuple[str, str]] = set()
        self.token = self._token()
        self.version = _code_version()

    def _token(self) -> str:
        """The session key, kept in the runs folder so a restart does not sign the browser out."""
        path = self.web / ".session-token"
        try:
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        except FileExistsError:
            token = path.read_text().strip()
            if len(token) >= 32:
                return token
            path.unlink()
            fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        token = secrets.token_urlsafe(32)
        with os.fdopen(fd, "w") as fh:
            fh.write(token)
        return token

    def folder(self, run_id: str) -> Path:
        if not _RUN_ID.match(run_id or "") or not (self.web / run_id / "run.json").is_file():
            raise KeyError(run_id)
        return self.web / run_id

    def read(self, run_id: str) -> dict:
        return json.loads((self.folder(run_id) / "run.json").read_text())

    def save(self, run: dict) -> None:
        path = self.web / run["id"] / "run.json"
        part = path.with_name(".run.json.part")
        part.write_text(json.dumps(run, indent=2))
        os.replace(part, path)

    def create(self) -> dict:
        run_id = f"web-{_dt.datetime.now():%Y%m%d-%H%M%S}-{secrets.token_hex(3)}"
        folder = self.web / run_id
        for sub in ("inputs", "output"):
            (folder / sub).mkdir(parents=True, mode=0o700)
        run = {"id": run_id, "state": "draft", "created": _now(), "inputs": {}, "options": {}, "argv": [],
               "command": "", "checkout": str(ROOT), "code_version": self.version, "python": sys.executable}
        self.save(run)
        return run

    def again(self, run_id: str, report_mode: str | None = None, compare: bool = True) -> dict:
        """A new draft run with the files and the options of an earlier one, ready to run again (changed first, if the person likes).

        Nothing is copied: a file that was uploaded to the earlier run is used where it is, in that run's own `inputs/` folder, and a file given by its path keeps that path, so the new
        run's folder holds no second copy of a large file. A file that is no longer there is left out and named in `skipped`. The earlier run's own comparison input (an even earlier run)
        is not carried over: with `compare` the new run compares with the run it repeats, as the page's "Compare with an earlier run" does, and a run without results has none to compare with.
        `report_mode` changes how much of the main report the new run writes (the only option a run again is most often given); the earlier run's record is never changed."""
        from core.report_modes import MODES
        if report_mode is not None and report_mode not in MODES:
            raise InputError(f"Choose a report mode from: {', '.join(MODES)}.")
        with self.lock:
            old = self.read(run_id)
            if old.get("state") not in _TERMINAL:
                raise InputError("Run again once that run has finished.")
            folder = self.folder(run_id)
            run = self.create()
            inputs: dict[str, dict] = {}
            skipped: list[str] = []
            for name, item in (old.get("inputs") or {}).items():
                if item.get("source") == "earlier run":
                    continue
                if item.get("source") == "upload":
                    path = folder / "inputs" / name
                    new = {**item, "source": "path", "path": str(path), "from_run": run_id}
                else:
                    path = Path(str(item.get("path", "")))
                    new = dict(item)
                if not path.is_file():
                    skipped.append(name)
                    continue
                new["size"] = path.stat().st_size
                inputs[name] = new
            options = json.loads(json.dumps(old.get("options") or {}))
            if report_mode is not None:
                options["report_mode"] = report_mode
            run.update(inputs=inputs, options=options, compare_run=run_id if compare and self.has_results(run_id) else None, again_of=run_id)
            self.save(run)
            return {**run, "skipped": skipped}

    def all(self) -> list[dict]:
        runs = []
        for p in sorted(self.web.glob("web-*/run.json"), reverse=True):
            try:
                runs.append(json.loads(p.read_text()))
            except (OSError, ValueError):
                continue
        return runs

    def claim(self) -> RootLock:
        """Take this runs folder for one server (see `RootLock`); raises `ServerBusy` while another server holds it."""
        lock = RootLock(self.web)
        lock.acquire()
        return lock

    def mark_interrupted(self) -> None:
        """Runs left queued or running by a server that stopped did not finish."""
        with self.lock:
            for run in self.all():
                if run.get("state") in ("queued", "running"):
                    run.update(state="interrupted", finished=_now())
                    self.save(run)

    def outputs(self, run_id: str) -> list[dict]:
        out = self.folder(run_id) / "output"
        files = [p for p in out.iterdir() if p.is_file() and not p.name.startswith(".")]
        order = {".html": 1, ".pdf": 2}
        files.sort(key=lambda p: (p.name != "report.html", order.get(p.suffix, 3), p.name))
        return [{"name": p.name, "size": p.stat().st_size, "url": f"/runs/{run_id}/{urllib.parse.quote(p.name)}"}
                for p in files]

    def earlier_results(self, earlier_id: str, run_id: str) -> Path:
        """The `tier1_results.json` of an earlier run of this server, to compare a new run with. Used where it is, so the
        run's `variant_watch.json` beside it is found too (an uploaded copy loses it)."""
        if not isinstance(earlier_id, str) or not _RUN_ID.fullmatch(earlier_id) or earlier_id == run_id:
            raise InputError("Choose one of the earlier runs listed.")
        try:
            path = self.folder(earlier_id) / "output" / "tier1_results.json"
        except KeyError:
            raise InputError("That earlier run is no longer here.") from None
        if not path.is_file():
            raise InputError("That earlier run has no results to compare with.")
        return path

    def has_results(self, run_id: str) -> bool:
        return (self.folder(run_id) / "output" / "tier1_results.json").is_file()

    def log_tail(self, run_id: str, max_bytes: int = 65536) -> str:
        path = self.folder(run_id) / "output" / "run.log"
        if not path.is_file():
            return ""
        with path.open("rb") as fh:
            fh.seek(max(0, path.stat().st_size - max_bytes))
            return fh.read().decode("utf-8", errors="replace")

    def add_path(self, run_id: str, raw: str) -> dict:
        """Use a file where it is: checked, never copied and never read here."""
        text = str(raw or "").strip()
        if any(ch in text for ch in "*?["):
            raise InputError("Give one file's full path, not a pattern.")
        path = Path(text).expanduser()
        if not path.is_absolute():
            raise InputError("Give the file's full path (it starts with / or ~).")
        if not path.is_file():
            raise InputError(f"{path} is not a file on this Mac." if not path.exists() else f"{path} is a folder; give the file.")
        if not os.access(path, os.R_OK) or path.stat().st_size == 0:
            raise InputError(f"{path} cannot be read, or is empty.")
        notes = []
        from core.personal_run import NEEDS_INDEX, _suffix_of
        needs = NEEDS_INDEX.get(_suffix_of(path), ())
        if needs and not any(Path(str(path) + ext).exists() for ext in needs):
            notes.append(f"No index ({' or '.join(needs)}) beside it; the pipeline may need one.")
        return self.record_input(run_id, path.name, {"source": "path", "path": str(path), "size": path.stat().st_size,
                                                     "notes": notes})

    def check_new_input(self, run_id: str, name: str) -> dict:
        run = self.read(run_id)
        if run["state"] != "draft":
            raise InputError("This run has already started; start a new run to change its files.")
        if name in run["inputs"] or (run_id, name) in self.uploading:
            raise InputError(f"A file named {name} is already in this run. Remove it first.")
        return run

    def reserve_upload(self, run_id: str, name: str) -> None:
        """Hold a name while its bytes arrive, so two uploads cannot write the same file."""
        with self.lock:
            self.check_new_input(run_id, name)
            self.uploading.add((run_id, name))

    def record_input(self, run_id: str, name: str, item: dict) -> dict:
        with self.lock:
            self.uploading.discard((run_id, name))
            run = self.check_new_input(run_id, name)
            item["role"] = suggest_role(name, {i.get("role") for i in run["inputs"].values()})
            item["added"] = _now()
            run["inputs"][name] = item
            self.save(run)
            return {"name": name, **item}

    def remove_input(self, run_id: str, name: str) -> None:
        with self.lock:
            run = self.read(run_id)
            if run["state"] != "draft":
                raise InputError("This run has already started; its files stay as they were.")
            item = run["inputs"].pop(name, None)
            if item is None:
                raise InputError(f"{name} is not in this run.")
            if item.get("source") == "upload":
                (self.folder(run_id) / "inputs" / name).unlink(missing_ok=True)
            self.save(run)

    def prepare(self, run_id: str, roles: dict, options: dict,
                compare_run: str | None = None) -> tuple[dict, list[str], list[str], list[str]]:
        """Apply the page's roles, options and earlier-run choice to a draft run; return it with its arguments, their
        problems, and warnings that do not stop it."""
        run = self.read(run_id)
        inputs = {name: dict(item, role=roles.get(name, item.get("role", ""))) for name, item in run["inputs"].items()}
        if compare_run:
            earlier = self.earlier_results(compare_run, run_id)
            inputs[f"earlier run {compare_run}"] = {"source": "earlier run", "path": str(earlier), "role": "compare"}
        output = self.folder(run_id) / "output" / "report.html"
        argv, errors = build_argv(inputs, options, output)
        errors = errors or check_argv(argv)
        return dict(run, inputs=inputs, options=options, compare_run=compare_run or None), argv, errors, \
            compare_warnings(inputs) + reads_warnings(argv, options)


class Runner:
    """Runs queued runs one after another, each as its own process group so it can be canceled whole."""

    def __init__(self, store: RunStore):
        self.store = store
        self.waiting: queue.Queue[str | None] = queue.Queue()
        self.proc: subprocess.Popen | None = None
        self.current: str | None = None
        self.thread = threading.Thread(target=self._loop, name="genomelens-runner", daemon=True)
        self.thread.start()

    def submit(self, run_id: str) -> None:
        self.waiting.put(run_id)

    def _loop(self) -> None:
        while (run_id := self.waiting.get()) is not None:
            try:
                self._run(run_id)
            except Exception as e:                              # a run that cannot start is recorded, not lost
                with self.store.lock:
                    run = self.store.read(run_id)
                    run.update(state="failed", finished=_now(), error=f"{type(e).__name__}: {e}")
                    self.store.save(run)

    def _run(self, run_id: str) -> None:
        with self.store.lock:
            run = self.store.read(run_id)
            if run["state"] != "queued":
                return
            log_path = self.store.folder(run_id) / "output" / "run.log"
            command = run_command(run["argv"])
            with open(log_path, "ab") as log:            # `open`, so the emission audit sees this write
                log.write(f"$ {shlex.join(command)}\n".encode())
                log.flush()
                self.proc = subprocess.Popen(command, cwd=str(ROOT), stdout=log,
                                             stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=run_env(),
                                             start_new_session=True)
            self.current = run_id
            run.update(state="running", started=_now(), pid=self.proc.pid)
            self.store.save(run)
        code = self._watch(run_id, self.proc, log_path)
        with self.store.lock:
            run = self.store.read(run_id)
            state = "canceled" if run.get("cancel_requested") else "succeeded" if code == 0 else "failed"
            run.update(state=state, exit_code=code, finished=_now())
            self.store.save(run)
            self.proc, self.current = None, None

    def _watch(self, run_id: str, proc: subprocess.Popen, log_path: Path) -> int:
        """Wait for a run's process, recording in its run.json the last stage its log has reached (`progress`), so the
        page shows how far a run got, and a stopped run keeps where it stopped."""
        offset, carry, last = 0, b"", None
        while True:
            code = proc.poll()
            try:
                with log_path.open("rb") as fh:
                    fh.seek(offset)
                    chunk = fh.read()
            except OSError:
                chunk = b""
            offset += len(chunk)
            data = carry + chunk
            cut = len(data) if code is not None else data.rfind(b"\n") + 1     # whole lines, until the process ends
            found, carry = stage_of(data[:cut]), data[cut:]
            if found and found != last:
                last = found
                with self.store.lock:
                    run = self.store.read(run_id)
                    run["progress"] = found
                    self.store.save(run)
            if code is not None:
                return code
            time.sleep(_POLL)

    def cancel(self, run_id: str) -> None:
        with self.store.lock:
            run = self.store.read(run_id)
            if run["state"] == "queued":
                run.update(state="canceled", finished=_now())
                self.store.save(run)
                return
            if run["state"] != "running" or self.current != run_id or self.proc is None:
                raise InputError("This run is not running.")
            run["cancel_requested"] = True
            self.store.save(run)
            proc = self.proc
        _stop_group(proc)

    def stop(self) -> None:
        """Stop the running analysis, if any, when the server stops: it would otherwise go on with no page."""
        if self.proc is not None and self.current is not None:
            with contextlib.suppress(InputError, KeyError):
                self.cancel(self.current)
        self.waiting.put(None)


def _stop_group(proc: subprocess.Popen, grace: float = 10.0) -> None:
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(proc.pid, sig)
        except ProcessLookupError:
            return
        try:
            proc.wait(timeout=grace)
            return
        except subprocess.TimeoutExpired:
            continue


def stage_of(log: bytes) -> dict | None:
    """The last stage a piece of a run's log reached, as {"stage", "of", "title"}, or None when it names none."""
    found = _STAGE_LINE.findall(log)
    if not found:
        return None
    n, of, title = found[-1]
    return {"stage": int(n), "of": int(of), "title": title.decode("utf-8", errors="replace").strip()}
