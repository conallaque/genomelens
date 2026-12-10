# Scheduling the ClinVar refresh, the re-check and the "what changed" pages

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

`python -m risk.reanalysis_service --runs DIR [DIR ...]` refreshes ClinVar with the existing `setup.setup_clinvar`, re-checks every saved run under the named
folders against the new release without reading a genome (`risk/reanalysis.py`, which since B8 also sees the alleles a run carried that ClinVar had not
classified), and writes a "what changed" page in each run folder: `what_changed.html`, with `reanalysis_history.json` beside it as its memory. The re-check's own
`reanalysis.json` and `reanalysis.html` are written as before. The templates here run it weekly, on Mondays at 09:00, the time of the current job.

`python -m risk.clinvar_refresh` is the refresh and re-check without the history and the page; `--module risk.clinvar_refresh` renders the templates for it.

Nothing in this folder installs anything. Installing a job is the project's step.

## What the job sends

Nothing about any run leaves the machine. The one network use is the download of the public ClinVar file (a plain fetch of NCBI's file, as `setup.py --clinvar` does today),
and `--no-refresh` skips even that. The pages load nothing from anywhere. The job's log gets counts only: no run's name, gene or variant. The history and the pages hold findings
from a genome, so they are written as private files, ignored by git and refused by the privacy guard.

## How it differs from the current job

The current job (`com.genomelens.clinvar`) runs `python3 setup.py --clinvar`. This entry point:

- runs the same refresh, unchanged;
- puts a timestamp on every log line;
- does not rewrite `reference/setup_manifest.json` (`setup.py`'s own command line does, after every run);
- re-checks the saved runs after a successful refresh, reading the current tables once per genome build;
- remembers, per run folder, what each check reported, so the page says what is NEW since the last check and what is no longer different, not just the whole list again.

Run both and ClinVar is refreshed twice a week, so retire the old job when the new one is installed.

## Rendering

```
python -m tools.scheduling.render launchd --runs ~/path/to/runs.nosync --out ~/scheduling-out.nosync
python -m tools.scheduling.render systemd --runs ~/path/to/runs.nosync --out ~/scheduling-out.nosync
```

`--repo` (the checkout the job runs in, default this one), `--python` and `--log` are optional. Run folders hold the
findings of whoever's genome was read, so keep them, the log and the rendered files in folders that do not sync to the
cloud (a name ending in `.nosync`).

## Installing (macOS, launchd)

```
cp ~/scheduling-out.nosync/com.genomelens.clinvar-refresh.plist ~/Library/LaunchAgents/
launchctl bootstrap gui/$(id -u) ~/Library/LaunchAgents/com.genomelens.clinvar-refresh.plist
```

Retiring the old job: `launchctl bootout gui/$(id -u)/com.genomelens.clinvar`, then move its plist out of
`~/Library/LaunchAgents`.

## Installing (Linux, systemd user units)

```
cp ~/scheduling-out.nosync/genomelens-clinvar-refresh.service ~/scheduling-out.nosync/genomelens-clinvar-refresh.timer ~/.config/systemd/user/
systemctl --user daemon-reload
systemctl --user enable --now genomelens-clinvar-refresh.timer
```

## Checking it by hand first

```
python -m risk.reanalysis_service --no-refresh --runs ~/path/to/runs.nosync
```

re-checks the saved runs against the tables as they are and writes the pages, without downloading anything (no network is used at all). Open
`what_changed.html` in a run folder to see it. Running it twice against the same release changes nothing: the second check adds no line to the history.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
