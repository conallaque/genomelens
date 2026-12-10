> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

GenomeLens.app (unsigned build)
================================

This copy of GenomeLens is NOT signed with an Apple Developer ID and is NOT notarized. It is "ad-hoc signed" (an identity-less
signature that Apple silicon needs in order to run any program), so macOS shows a warning the first time you open an app that
came from a download. That is expected. The SHA-256 file next to this download says what it should be; check it before you open it.

Check the download
------------------
    shasum -a 256 GenomeLens-<version>-macos-arm64.zip        # must equal the number in the .sha256 file

Open it the first time (either way)
-----------------------------------
1. Unzip, and move GenomeLens.app to Applications (or anywhere).
2. EITHER right-click (or Control-click) GenomeLens.app, choose Open, and choose Open again in the box that appears.
   On macOS 15 and later, if the box has no Open button: open System Settings > Privacy & Security, scroll to the message about
   GenomeLens, and choose "Open Anyway".
3. OR clear the download mark once, in Terminal, and open it as usual:
       xattr -dr com.apple.quarantine /Applications/GenomeLens.app

Use it
------
Opening the app starts GenomeLens's local page in your browser. Everything runs on this Mac; nothing is sent anywhere. Your results
and settings are kept in  ~/Library/Application Support/GenomeLens  (and nowhere inside the app). Quit it from the Dock.
The reference data (ClinVar, gnomAD and the rest) is not inside the app: the page offers to download it, and says how large
each piece is first. If you already have it on this Mac, choose "I already have this data" on that card and give the folder: the app only
reads from it and never writes into it. In Terminal the same program runs as  /Applications/GenomeLens.app/Contents/MacOS/GenomeLens <command>
(try --help); commands are web, serve, worker, setup and the rest of `genomelens --help`.

Needs a Mac with Apple silicon (M1 or later) and macOS 14 or later.
The licenses of everything inside are in THIRD_PARTY_NOTICES.md and the folder licenses/ (Contents/Resources); the texts of the
libraries inside the app's own Python are in licenses/python/.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
