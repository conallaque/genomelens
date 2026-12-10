# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The worker entry point: one analysis in its own process, started by the run store's runner (C10, 2026-11-23).

    python -m serve.worker <the analyze.py arguments>      a checkout or an installed copy
    <the desktop app> worker <the arguments>               a bundled app, through `genomelens.py worker`

Layer: L5 entry, beside `serve/runs.py`, whose runner starts it (`worker_command`). Until C10 the runner started
`sys.executable <checkout>/analyze.py`, which a bundled desktop app cannot do: its executable is the app itself, with no
separate Python and no script path to hand it. The worker is reached the same way in every form of the program: by
module where there is a Python, and by the `worker` command of the program's own entry point (`genomelens.py`) where the
executable is the app (`sys.frozen`). Still one process per analysis, as before: the pipeline keeps process-wide state.

It runs `analyze.main` on the arguments as given. A finished run exits 0; a run the pipeline stops exits with the
pipeline's own code (a refusal is 2), because `analyze.main`'s `SystemExit` is left to end the process, so the runner
records the same states it did.
"""
from __future__ import annotations

import sys


def main(argv: list[str] | None = None) -> int:
    """Run one analysis (`analyze.main`) on `argv`, default the process's own arguments; 0 when it finishes."""
    import analyze
    analyze.main(argv=list(sys.argv[1:] if argv is None else argv))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
