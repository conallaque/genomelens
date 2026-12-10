#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""List the license of every runtime dependency in requirements.txt.

Reads the metadata of the packages installed in this environment (nothing is
downloaded), so run it in the environment the release is built from. Flags
copyleft licenses (GPL, LGPL, AGPL, MPL), which carry obligations a buyer has
to review: they do not forbid commercial use, but they attach terms to
distribution.

usage: python3 tools/dependency_licences.py [--out FILE.md]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.dependency_licences` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.dependency_licences"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "dependency_licences", _sys.modules[__name__])

import argparse
import re
import sys
from importlib import metadata
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
COPYLEFT = re.compile(r"\b(A?GPL|LGPL|GNU (Affero |Lesser )?General Public|MPL|Mozilla Public)\b", re.I)


def _licence(dist: metadata.Distribution) -> str:
    m = dist.metadata
    expr = m.get("License-Expression")
    if expr:
        return expr
    classifiers = [c.split("::")[-1].strip() for c in m.get_all("Classifier") or []
                   if c.startswith("License ::")]
    if classifiers:
        return "; ".join(classifiers)
    lic = (m.get("License") or "").strip()
    return lic.splitlines()[0][:80] if lic else "UNKNOWN"


def inventory(req: Path) -> list[dict]:
    rows = []
    for line in req.read_text().splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        name = re.split(r"[<>=!~\[ ;]", line, maxsplit=1)[0]
        try:
            dist = metadata.distribution(name)
            lic, ver = _licence(dist), dist.version
        except metadata.PackageNotFoundError:
            lic, ver = "NOT INSTALLED", ""
        rows.append({"package": name, "pinned": line, "installed": ver, "licence": lic,
                     "copyleft": bool(COPYLEFT.search(lic))})
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--out", type=Path)
    a = ap.parse_args()
    rows = inventory(ROOT / "requirements.txt")
    lines = ["# Runtime dependency licenses", "",
             "Read from installed package metadata; transitive dependencies are not listed.", "",
             "| Package | Requirement | Installed | License | Review |",
             "|---|---|---|---|---|"]
    for r in rows:
        flag = "copyleft: review" if r["copyleft"] else ("check" if r["licence"] in ("UNKNOWN", "NOT INSTALLED") else "")
        lines.append(f"| {r['package']} | `{r['pinned']}` | {r['installed']} | {r['licence']} | {flag} |")
    text = "\n".join(lines) + "\n"
    if a.out:
        a.out.write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
