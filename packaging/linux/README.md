# GenomeLens for Linux: a recipe (proved in a Debian arm64 container; not yet on x86-64 or a real Linux machine)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

This is the macOS build (`packaging/macos/`, `docs/DISTRIBUTION.md`) translated, written from how that build works. It cannot run on
the Mac this project is built on, so it is proved in a Linux container (`prove_in_container.sh`); the record below says how far that has gone, and
the first person to run it on a real Linux machine should expect to fix details and record them here.

## Record

- **2026-11-26, 01:28, the first run** (Docker 29.4.0 on the Mac, a Debian 12 `bookworm-slim` arm64 container from the public image
  `sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e`, 4 CPUs and 6 GB). The pinned Python 3.13.18 archive unpacked and ran, the 33 wheels
  of `requirements.lock` downloaded and installed with `--require-hashes`, and then pip refused the product wheel ("Invalid wheel filename"): the script had
  mounted it as `/in/product.whl`, and pip reads a wheel's name, version and tags from its file name. Fixed (the wheel keeps its name; both scripts refuse a name pip
  would refuse, before anything runs).
- **2026-11-26, 03:47, the second run: the proof passed** (the same image and limits; the product wheel `dna_analysis_tool-2.0.0rc1`, built from main at batch 2 plus the fixes of this branch). The app folder built (824 MB). `prove_app.py --launcher` then showed:
  the worker on the committed synthetic genome reached stage 29 of 29 in 9.0 seconds with 29 outputs; a job queued through the typed client succeeded (stage 29 of 29, 7.8 seconds) and gave a `genomelens_partner_v2.0` record; and the page answered (78,766 bytes) with its
  reference-data card. The code-signature check has no meaning outside a macOS bundle and was skipped. What the two runs found: the wheel's file name (E-205), and that the server asked git whether the runs folder
  was inside a repository, so it could not start on a machine without git (E-207; on a Mac without the command line tools `git` is a stub that opens an installer window). It took 67 seconds, Docker included.
- **Not shown by either run:** x86-64 Linux, a glibc older than Debian 12's (2.36), a desktop session (the launcher starts the page; opening a browser is the person's), packaging as a `tar.gz` or an AppImage, and signing. Those are for the first person who ships it.
  The logs of the run are in `build-notes/lane-c-scratch/c20-linux-proof/keep/` (not in the repository).


1. **Python.** The pinned python-build-standalone archive for the target (`x86_64-unknown-linux-gnu` or `aarch64-unknown-linux-gnu`,
   `install_only_stripped`), pinned by address and SHA-256 in a `pins.json` as `packaging/macos/pins.json` does. Build on the oldest
   distribution you mean to support: wheels and Python link against that system's glibc.
2. **Packages.** On a machine of that architecture, `pip download --require-hashes --only-binary :all: -r requirements.lock -d wheelhouse`, then
   `pip install --target <app>/python/lib/python3.13/site-packages --no-index --no-deps --only-binary :all: --require-hashes -r requirements.lock`
   (or the same with `--platform manylinux_2_28_x86_64` and the other cross-install flags), then the product wheel.
3. **Launcher.** A shell script is enough on Linux: it finds `python/bin/python3.13` beside itself, sets `GENOMELENS_HOME`
   (default `${XDG_DATA_HOME:-$HOME/.local/share}/genomelens`) and `PYTHONPYCACHEPREFIX` (under `${XDG_CACHE_HOME:-$HOME/.cache}`), unsets
   `PYTHONHOME` and `PYTHONPATH`, and `exec`s `python -m genomelens "$@"` (`web` with no argument).
4. **Package.** A `tar.gz` with a SHA-256 file; or an AppImage (its runtime is MIT) holding the same folder, with a `.desktop` entry.
5. **Signing.** None is needed to run it. A detached GPG signature of the SHA-256 file is the usual way to let people verify a download.
6. **Prove it** with the same two checks as `packaging/macos/prove_app.py`: `genomelens worker <synthetic genome> --no-ai ...` reaches stage 29 of 29,
   and a job submitted through `serve/client.py` gives a version 2.0 record.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
