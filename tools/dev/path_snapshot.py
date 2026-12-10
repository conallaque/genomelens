# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Snapshot of the file paths every `econ` module computes at import time (restructure Phase 5).

Layer: outside the product (developer tooling). A module that moves down a directory must still point at the same
files: `ROOT`, data files, registries. This imports every `econ` module under its original name and records each
module-level `str` or `Path` attribute that points inside the repository; `--compare` fails if any changed.

    python -m tools.dev.path_snapshot --record FILE
    python -m tools.dev.path_snapshot --compare FILE
"""
from __future__ import annotations

import argparse
import importlib
import json
from pathlib import Path, PurePath

ROOT = Path(__file__).resolve().parents[2]


def econ_modules() -> list[str]:
    """Dotted names of every econ module as it was named before Phase 5 (old files still exist, as aliases)."""
    out = []
    for p in sorted((ROOT / "econ").rglob("*.py")):
        if "__pycache__" in p.parts:
            continue
        name = ".".join(p.relative_to(ROOT).with_suffix("").parts)
        out.append(name[:-len(".__init__")] if name.endswith(".__init__") else name)
    return out


def snapshot(names) -> dict[str, dict[str, str]]:
    root = str(ROOT)
    out = {}
    for name in names:
        try:
            mod = importlib.import_module(name)
        except Exception as e:                       # pragma: no cover - recorded, not hidden
            out[name] = {"<import error>": repr(e)}
            continue
        attrs = {}
        for key, value in sorted(vars(mod).items()):
            if isinstance(value, (str, PurePath)) and root in str(value) and not key.startswith("__"):
                attrs[key] = str(value)
        if attrs:
            out[name] = attrs
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--record", type=Path)
    g.add_argument("--compare", type=Path)
    args = ap.parse_args(argv)
    if args.record:
        data = snapshot(econ_modules())
        args.record.write_text(json.dumps(data, indent=1, sort_keys=True))
        print(f"recorded {sum(len(v) for v in data.values())} paths in {len(data)} modules")
        return 0
    want = json.loads(args.compare.read_text())
    have = snapshot(list(want))
    bad = [(m, k, v, have.get(m, {}).get(k)) for m, kv in want.items() for k, v in kv.items()
           if have.get(m, {}).get(k) != v]
    for m, k, v, h in bad:
        print(f"CHANGED {m}.{k}: {v} -> {h}")
    print("paths unchanged" if not bad else f"{len(bad)} paths changed")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
