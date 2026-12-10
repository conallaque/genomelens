# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/run/fastq_to_bam.py` (restructure Phase 7).

This alias keeps `tools.fastq_to_bam` working: it is the same module object as `tools.run.fastq_to_bam`, so imports, attributes and
`mock.patch("tools.fastq_to_bam.<name>")` all reach the moved code. `python -m tools.fastq_to_bam` and `python tools/fastq_to_bam.py` still run it.
New code should use `tools.run.fastq_to_bam`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.run.fastq_to_bam", run_name="__main__", alter_sys=True)
else:
    from tools.run import fastq_to_bam as _moved

    sys.modules[__name__] = _moved
