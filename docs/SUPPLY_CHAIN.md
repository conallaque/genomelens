# Supply chain: the locked environment, its licenses, its SBOM and its vulnerability scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

What the program runs on, written down so that it can be reproduced, read by a lawyer and checked by a security team.

| File | What it is |
|---|---|
| `requirements.txt` | The audited pins: the versions the test suite last passed on. |
| `requirements.lock` | Those pins and everything they pull in, 33 packages, each with the SHA-256 of every file of that version, for every platform. Made by `uv pip compile --universal --generate-hashes --no-build`; the exact command is its first line. Wheels only: no package is built from source. |
| `THIRD_PARTY_NOTICES.md` | The license of each locked package and its license files, written from the wheels themselves. |
| `validation/supply_chain/licenses.json` | The same, as data: declared license, its class, which copyleft licenses the license files mention. |
| `validation/supply_chain/license_review.json` | What a person has read and accepted, and what was left out. |
| `validation/supply_chain/sbom.cdx.json` | A CycloneDX 1.6 software bill of materials of an environment installed from the lock. Reproducible: no random serial number, a fixed timestamp. |
| `validation/supply_chain/vulnerability_scan_<date>.json` | `pip-audit`'s result for the lock, with the lock's SHA-256 it was run on. |
| `validation/supply_chain/advisory_review.json` | For each advisory the scan reported: does it apply here, and what to do. |

## Install exactly the locked environment

```bash
python3 -m venv .venv
.venv/bin/pip install --require-hashes --only-binary :all: --no-deps -r requirements.lock
```

`--require-hashes` makes pip refuse any file whose SHA-256 is not in the lock, and `--only-binary :all:` refuses to run a
build script. Then install the program itself on top (`pip install --no-deps .`, or the wheel `python -m pip wheel . --no-deps`
builds). On a machine with no internet, download the wheels once with the same flags (`pip download -d wheels ...`) and
install with `--no-index --find-links wheels`.

## The license policy (decision D-034: nothing the product cannot carry)

A package's declared license is `permissive`, `review` or `denied`.

- **Denied**: GPL, AGPL, PolyForm, SSPL, Business Source, non-commercial terms. A denied license in the lock fails the check.
  It is reported, not added: `validation/supply_chain/license_review.json` lists what was considered and left out
  (PyMuPDF, the GPL-3.0 PLINK and bcftools builds, and the callers under GPL or PolyForm terms, which are separate programs
  the person installs).
- **Review**: weak copyleft (MPL, LGPL, EPL, CDDL). It needs a reviewed reason. Today: `certifi` (MPL-2.0, used unmodified).
- **Mentions**: a wheel can bundle other people's libraries under their own terms, so a license FILE that mentions a copyleft
  license needs an acknowledgment too. Today eight packages: numpy and scipy bundle the GCC runtime under the GPL with the GCC
  exception and libquadmath under the LGPL; pysam's bcftools is MIT or GPL and is MIT here because no GSL is linked (checked on
  the wheel's compiled modules); the rest are false positives (a Python license history table, an Apache exception, XZ
  command-line tools that do not ship). Each is in `license_review.json` with its reason and the version it was read for.

**For a bundled application** (a macOS app that carries these wheels): the LGPL notice for libquadmath and a way to replace
that library belong on the release checklist, and `THIRD_PARTY_NOTICES.md` must ship with the app.

## Check it, offline

```bash
python -m tools.dev.supply_chain check
```

It fails when: a pin of `requirements.txt` is missing from the lock or at another version; a locked package has no license
record, notice section or SBOM entry; a license is denied or unknown, or a review license or copyleft mention has no
acknowledgment; the recorded scan was run on another version of the lock, does not cover a package, or reported an advisory
nobody reviewed. `tests/unit/test_supply_chain.py` runs it, with a broken copy of each record to show each check bites.

## Refresh it (needs the network; allow about 150 MB; do it with a person's yes)

1. Change a pin in `requirements.txt`, then `uv pip compile requirements.txt --universal --generate-hashes --python-version 3.12 --no-build -o requirements.lock`.
2. `pip download --only-binary :all: --require-hashes --no-deps -d wheels -r requirements.lock`, then
   `python -m tools.dev.supply_chain build wheels` (rewrites `licenses.json` and `THIRD_PARTY_NOTICES.md`; every wheel is checked against the lock).
3. Install the lock into a venv made with `--without-pip`, then `SOURCE_DATE_EPOCH=<a fixed date> cyclonedx-py environment --sv 1.6 --of JSON --pyproject pyproject.toml --output-reproducible -o validation/supply_chain/sbom.cdx.json <venv>/bin/python`.
4. `pip-audit -r requirements.lock --no-deps --disable-pip --format json`, wrap the output with the tool's name and version, the date and the lock's SHA-256 (see the committed record), and review each advisory in `advisory_review.json`.
5. `python -m tools.dev.supply_chain check`.

The tools themselves (`uv`, `pip-audit`, `cyclonedx-bom`) are installed in a scratch virtual environment, never in the shared
Python; all are Apache-2.0 or MIT, with two weak-copyleft MPL-2.0 helpers (`certifi`, `fqdn`) that are not distributed.

## The scan of 2026-11-23

33 packages audited, one advisory: `requests` 2.32.5, PYSEC-2026-2275 (CVE-2026-25645), fixed in 2.33.0. It concerns only
code that calls `requests.utils.extract_zipped_paths()`; the program never does, so it is not affected. The audited pin stays
until the next audit, when it moves to 2.33.0 and the suite is re-run (`advisory_review.json`).

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
