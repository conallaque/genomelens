# GenomeLens for Windows: a recipe (not built or tested here)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

This is the macOS build (`packaging/macos/`, `docs/DISTRIBUTION.md`) translated, written from how that build works. It could not be run on
the Mac this project is built on; the first person to run it should expect to fix details and record them here.

1. **Python.** The project's pinned address and SHA-256 for Windows, from the same python-build-standalone release as the macOS one
   (`cpython-3.13.<n>+<release>-x86_64-pc-windows-msvc-install_only_stripped.tar.gz`; its `SHA256SUMS` is in the release). Pin it in a
   `pins.json` beside the build script, as `packaging/macos/pins.json` does, and refuse any archive that does not match.
2. **Packages.** `pip download --require-hashes --only-binary :all: -r requirements.lock -d wheelhouse` on a Windows machine (the lock is
   universal: it holds the hashes of the Windows wheels), then `pip install --target <app>\python\Lib\site-packages --no-index --no-deps
   --only-binary :all: --platform win_amd64 --python-version 3.13 --implementation cp --abi cp313 --require-hashes -r requirements.lock`, then the
   product wheel. `pysam` has no Windows wheel: a Windows app has no whole-genome read path until it does (`docs/FASTQ_INPUT.md`).
3. **Launcher.** A small program that finds `python\python.exe` beside itself, sets `GENOMELENS_HOME` (default `%LOCALAPPDATA%\GenomeLens`)
   and `PYTHONPYCACHEPREFIX`, clears `PYTHONHOME` and `PYTHONPATH`, and runs `python -m genomelens <arguments>` (`web` with none), as
   `packaging/macos/launcher.c` does.
4. **Package.** A zip of the folder, with a SHA-256 file; or an installer made with Inno Setup (its license permits this use).
5. **Signing.** An unsigned `.exe` makes Windows SmartScreen warn; an Authenticode certificate removes the warning over time. That
   certificate, and an extended-validation one for an immediate effect, are the project's to buy; nothing here needs one.
6. **Prove it** with the same two checks as `packaging/macos/prove_app.py`: `GenomeLens worker <synthetic genome> --no-ai ...` reaches stage 29 of 29,
   and a job submitted through `serve/client.py` gives a version 2.0 record.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
