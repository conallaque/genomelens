# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The positions a tabix-indexed predictor table holds rows for, kept as sorted runs, so the novel-variant screen skips the table for a position it cannot hold.

Layer: L2 risk (a helper of `risk/novel_variants.py`). The missense predictors' tables (AlphaMissense, REVEL) cover coding sequence only, so about 99% of the variants a
whole genome carries lie outside them, and each of those still costs a tabix fetch that returns nothing: with up to 3 million carried variants that was most of pipeline
stage 13 (measured 2026-11-27: 97% of the fetches were empty, at about 50 microseconds each). The positions a table holds are read from it once (a scan of every row, one
contig per process) and kept as runs in a sidecar next to the table (`<table>.coverage.json`, as `<table>.tbi` sits next to it). Every position the table has a row for lies
inside a run, so a position inside no run has no row, and the screen's answer for it is the one the fetch gives: nothing. A position inside a run is fetched as before.

The runs also cover a gap of up to `MERGE_GAP` positions between two rows. The missense tables have no row for a position where no change alters the protein (most third
codon positions), so exact runs are short: on chromosomes 21 and 22, AlphaMissense has 177,370 of them, and 5,862 when gaps of up to 30 positions are joined, which then cover
1.21 times as many positions as the table has rows for. A position in such a gap is fetched, finds nothing, and is answered as it always was.

EXACT OR NOTHING. The index is used only for a table whose tabix index is the generic one with a single 1-based position column; only when it was made from this very table
(the size and modification time of the table and of its index file are saved with it); and a sidecar that is missing, stale, unreadable or half written is ignored, so the
screen fetches as it always did. A table too large to scan (a whole-genome CADD table covers nearly every position anyway) is not indexed. The sidecar holds reference data
only, the positions of a public table: nothing of a person's. It is written whole and renamed into place, so no reader sees part of it.
"""
from __future__ import annotations

import bisect
import gzip
import json
import os
import struct
import subprocess
import sys
import tempfile
import time
from array import array
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

try:                                    # optional, like the screen itself
    import pysam
except ImportError:                     # pragma: no cover - exercised where pysam is absent
    pysam = None                        # type: ignore[assignment]

FORMAT = 1
#: Positions without a row that a run may span between two rows (see the module docstring). Any value gives an index that never skips a position the table has a row for.
MERGE_GAP = 30
#: A table bigger than this is not scanned: the scan reads every row, and a table this large (a whole-genome CADD table) holds a row at nearly every position, so the index
#: would skip next to nothing.
MAX_BUILD_BYTES = 2 * 1024 ** 3
#: A build another process started is left alone for this long; after it the lock is taken as abandoned.
LOCK_STALE_SECONDS = 1800
#: Most processes the scan uses (one contig each).
MAX_WORKERS = 8


def sidecar(table: str | os.PathLike) -> Path:
    """Where the index of `table` is kept: next to it."""
    return Path(str(table) + ".coverage.json")


class CoverageIndex:
    """Sorted, separate runs of positions for each contig, under the contig's name in the table: a position the table has a row for is in one."""

    def __init__(self, runs: dict[str, tuple[array, array]]):
        self.runs = runs

    def contains(self, contig: str, pos: int) -> bool:
        run = self.runs.get(contig)
        if run is None:
            return False
        starts, ends = run
        i = bisect.bisect_right(starts, pos) - 1
        return i >= 0 and pos <= ends[i]

    @property
    def n_runs(self) -> int:
        return sum(len(starts) for starts, _ends in self.runs.values())

    @property
    def n_covered(self) -> int:
        """The positions the runs cover (the table's positions and the gaps joined between them)."""
        return sum(e - s + 1 for starts, ends in self.runs.values() for s, e in zip(starts, ends, strict=True))


def index_position_column(table: str | os.PathLike) -> int | None:
    """The 0-based column that carries a row's position, when the table's tabix index is the generic one (1-based, one position per row); None for any other index."""
    try:
        with gzip.open(str(table) + ".tbi", "rb") as handle:
            head = handle.read(36)
    except (OSError, EOFError):
        return None
    if len(head) < 36 or head[:4] != b"TBI\x01":
        return None
    _n_ref, preset, _col_seq, col_beg, col_end, _meta, line_skip, _l_nm = struct.unpack("<8i", head[4:36])
    if preset != 0 or col_beg != col_end or col_beg < 1 or line_skip != 0:
        return None                     # a VCF or SAM preset, a zero-based one, an interval per row, or skipped lines: not read here
    return col_beg - 1


def signature(table: str | os.PathLike) -> dict[str, list[int]]:
    """Size and modification time (ns) of the table and of its index file: a table that was downloaded again does not match the index made from the old one."""
    out = {}
    for name, path in (("table", str(table)), ("index", str(table) + ".tbi")):
        stat = os.stat(path)
        out[name] = [stat.st_size, stat.st_mtime_ns]
    return out


def load(table: str | os.PathLike) -> CoverageIndex | None:
    """The saved index of this table, or None when there is none, it was made from another table or another copy of it, or it cannot be read."""
    try:
        data = json.loads(sidecar(table).read_text(encoding="utf-8"))
        if not isinstance(data, dict) or data.get("format") != FORMAT or data.get("signature") != signature(table):
            return None
        runs = {}
        for contig, (starts, ends) in data["runs"].items():
            starts, ends = array("I", starts), array("I", ends)
            if not _well_formed(starts, ends):
                return None
            runs[str(contig)] = (starts, ends)
    except (OSError, ValueError, KeyError, TypeError, AttributeError, OverflowError):
        return None
    return CoverageIndex(runs)


def _well_formed(starts: array, ends: array) -> bool:
    """Runs that each start no later than they end and come one after another with a gap between: what a lookup by bisection needs to be right."""
    if len(starts) != len(ends):
        return False
    return all(s <= e for s, e in zip(starts, ends, strict=True)) and all(ends[i] < starts[i + 1] for i in range(len(starts) - 1))


def _scan_contig(job: tuple[str, str, int, int]) -> tuple[str, list[int], list[int]]:
    """The runs of one contig of the table: consecutive rows less than `gap` + 2 positions apart share a run (a function of the module, so that a process can run it)."""
    table, contig, column, gap = job
    handle = pysam.TabixFile(table)
    starts: list[int] = []
    ends: list[int] = []
    start = prev = -1
    try:
        for row in handle.fetch(contig):
            pos = int(row.split("\t", column + 1)[column])
            if prev == -1:
                start = pos
            elif pos != prev:
                if pos < prev:
                    raise ValueError(f"{contig}: the rows are not in position order")
                if pos - prev - 1 > gap:
                    starts.append(start)
                    ends.append(prev)
                    start = pos
            prev = pos
        if prev != -1:
            starts.append(start)
            ends.append(prev)
    finally:
        handle.close()
    return contig, starts, ends


#: What a scanning process runs: this module is loaded from its file (it needs nothing but pysam), one contig is scanned, and the runs are printed as JSON. A process
#: of its own, started fresh, rather than a worker of the calling program: a worker started by `multiprocessing` runs the calling program's own `__main__` again, which
#: fails for a program run from standard input or a prompt (and costs the import of everything the program imports, for each worker).
_SCAN_PROCESS = (
    "import importlib.util, json, sys\n"
    "spec = importlib.util.spec_from_file_location('_predictor_coverage_scan', sys.argv[1])\n"
    "module = importlib.util.module_from_spec(spec)\n"
    "spec.loader.exec_module(module)\n"
    "_contig, starts, ends = module._scan_contig((sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])))\n"
    "json.dump([starts, ends], sys.stdout)\n")


def _scan_contig_in_process(job: tuple[str, str, int, int]) -> tuple[str, list[int], list[int]]:
    """`_scan_contig`, run by a process of its own (see `_SCAN_PROCESS`); a failure of the process raises."""
    table, contig, column, gap = job
    done = subprocess.run([sys.executable, "-I", "-c", _SCAN_PROCESS, os.path.abspath(__file__), table, contig, str(column), str(gap)],
                          capture_output=True, text=True, check=True)
    starts, ends = json.loads(done.stdout)
    return contig, starts, ends


def _save(path: Path, data: dict) -> None:
    """Write the index whole and rename it into place."""
    handle, temporary = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
    try:
        with os.fdopen(handle, "w", encoding="utf-8") as out:
            json.dump(data, out, separators=(",", ":"))
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)     # nothing left to remove once it was renamed into place


def _take_lock(lock: Path) -> bool:
    """Create the lock file; False when another process holds it (one that is older than LOCK_STALE_SECONDS is taken as abandoned and replaced)."""
    for attempt in (0, 1):
        try:
            os.close(os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
            return True
        except FileExistsError:
            try:
                if attempt or time.time() - lock.stat().st_mtime < LOCK_STALE_SECONDS:
                    return False
                lock.unlink()
            except OSError:
                return False
        except OSError:
            return False
    return False


def build(table: str | os.PathLike, workers: int | None = None, log: Callable[[str], None] | None = None, gap: int = MERGE_GAP) -> CoverageIndex | None:
    """Read the positions of every row of the table, one contig per process, save them next to it and return the index; None when the table cannot be indexed this way,
    when another process is building it, or when the folder cannot be written (the screen then fetches as before)."""
    say = log or (lambda *_a, **_k: None)
    table = str(table)
    column = index_position_column(table) if pysam is not None else None
    if column is None:
        return None
    try:
        if os.path.getsize(table) > MAX_BUILD_BYTES:
            return None
    except OSError:
        return None
    path = sidecar(table)
    lock = path.with_suffix(".building")
    if not _take_lock(lock):
        return None                     # another process is building it: this run does not wait
    started = time.time()
    try:
        handle = pysam.TabixFile(table)
        contigs = list(handle.contigs)
        handle.close()
        jobs = [(table, contig, column, gap) for contig in contigs]
        n_workers = max(1, min(len(jobs), workers or max(1, (os.cpu_count() or 2) - 1), MAX_WORKERS))
        with ThreadPoolExecutor(max_workers=n_workers) as pool:        # threads only wait for the scanning processes
            parts = list(pool.map(_scan_contig_in_process, jobs))
        _save(path, {"format": FORMAT, "table": Path(table).name, "signature": signature(table), "merge_gap": gap,
                     "runs": {contig: [starts, ends] for contig, starts, ends in parts}})
        index = CoverageIndex({contig: (array("I", starts), array("I", ends)) for contig, starts, ends in parts})
        say(f"  Predictor positions for {Path(table).name}: {index.n_covered:,} positions covered in {index.n_runs:,} runs, read in {time.time() - started:.0f} s")
        return index
    except (OSError, ValueError, OverflowError, subprocess.SubprocessError) as exc:   # a table that cannot be read whole, a folder that cannot be written, a process that died
        detail = (getattr(exc, "stderr", None) or str(exc)).strip().splitlines()[-1:] or [""]
        say(f"  Predictor positions for {Path(table).name} not built ({type(exc).__name__}: {detail[0][:200]}); the table is fetched position by position")
        return None
    finally:
        lock.unlink(missing_ok=True)


def get(table: str | os.PathLike, build_if_missing: bool = False, workers: int | None = None,
        log: Callable[[str], None] | None = None) -> CoverageIndex | None:
    """The saved index of the table; made first when it is missing and `build_if_missing`."""
    if not os.path.exists(str(table)):
        return None
    index = load(table)
    if index is None and build_if_missing:
        index = build(table, workers, log)
    return index
