# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Facts the docs state about the code match the code: the counts quoted in ARCHITECTURE.md
(`python -m tools.dev.doc_counts`) and its list of the files a run writes (the golden record's names)."""
import re
from pathlib import Path

from tools.dev import doc_counts, golden

ROOT = Path(__file__).resolve().parents[2]


def test_the_counts_in_the_docs_are_current():
    assert doc_counts.main(["--check"]) == 0, "stale: run `python -m tools.dev.doc_counts`"


def test_architecture_names_every_file_a_run_writes():
    text = (ROOT / "ARCHITECTURE.md").read_text(encoding="utf-8")
    section = re.search(r"### What a run writes\n(.*?)\n#", text, re.S).group(1)
    missing = sorted(name for name in golden.read_record() if f"`{name}`" not in section)
    assert not missing, f"ARCHITECTURE.md 'What a run writes' does not name: {missing}"
