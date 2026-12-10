# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Download the two npm packages the documentation site ships inside itself, and check them (milestone C14, 2026-11-23).

Layer: outside the product (developer tooling), standard library only. Run once from the repository root:

    python -m tools.docs.fetch_vendor [--dir build/docs-vendor]

It fetches each package of `tools/docs/vendored.json` from the public npm registry (no account, no key), refuses a tarball whose
SHA-512 differs from the integrity value pinned there, and unpacks it as data (no script of the package is run) into
`DIR/<package>/package/`, where `tools/docs/build_site.py` looks. A folder that is already unpacked and still matches the pins is
left alone, and nothing is fetched. This is the only network use of the documentation tools; the site they build uses none.
"""
from __future__ import annotations

import argparse
import base64
import hashlib
import io
import json
import shutil
import sys
import tarfile
import urllib.request
from pathlib import Path

PINS = Path(__file__).with_name("vendored.json")
DEFAULT_DIR = Path(__file__).resolve().parents[2] / "build" / "docs-vendor"
TIMEOUT_SECONDS = 120
MAX_BYTES = 20_000_000


class VendorError(RuntimeError):
    """A package could not be fetched, or is not the pinned one."""


def packages() -> dict[str, dict]:
    return {k: v for k, v in json.loads(PINS.read_text()).items() if not k.startswith("_")}


def integrity(data: bytes) -> str:
    """npm's integrity value for a tarball: `sha512-` and the base64 of its SHA-512."""
    return "sha512-" + base64.b64encode(hashlib.sha512(data).digest()).decode()


def files_match(folder: Path, pin: dict) -> bool:
    """The unpacked package in `folder` holds each file the build uses, with its pinned SHA-256."""
    return all((folder / name).is_file() and hashlib.sha256((folder / name).read_bytes()).hexdigest() == digest
               for name, digest in pin["files"].items())


def unpack(data: bytes, pin: dict, folder: Path) -> None:
    """Unpack a verified tarball into `folder` (npm tarballs hold one top folder, `package/`). Raises VendorError."""
    if integrity(data) != pin["tarball_integrity"]:
        raise VendorError(f"the downloaded tarball does not match the pinned integrity value {pin['tarball_integrity'][:24]}...")
    shutil.rmtree(folder, ignore_errors=True)
    folder.parent.mkdir(parents=True, exist_ok=True)
    try:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
            tar.extractall(folder.parent, filter="data")       # "data": no links out of the folder, no special files, no absolute paths
    except (tarfile.TarError, OSError) as e:
        raise VendorError(f"the tarball cannot be unpacked safely: {e}") from e
    if not files_match(folder, pin):
        raise VendorError(f"{folder} does not hold the pinned files")


def fetch(url: str) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "genomelens-docs-build"})
    with urllib.request.urlopen(request, timeout=TIMEOUT_SECONDS) as response:   # nosec: a fixed https address from the pins
        data = response.read(MAX_BYTES + 1)
    if len(data) > MAX_BYTES:
        raise VendorError(f"{url} is larger than {MAX_BYTES:,} bytes")
    return data


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dir", type=Path, default=DEFAULT_DIR)
    args = ap.parse_args(argv)
    try:
        for name, pin in packages().items():
            folder = args.dir / name / "package"
            if files_match(folder, pin):
                print(f"{name} {pin['version']}: already in {folder}")
                continue
            unpack(fetch(pin["tarball"]), pin, folder)
            print(f"{name} {pin['version']}: fetched, checked against the pinned integrity value, unpacked into {folder}")
    except (VendorError, OSError) as e:
        print(f"fetch stopped: {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
