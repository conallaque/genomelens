# Privacy policy for contributors

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](DISCLAIMER.md) and [LICENSE](LICENSE) Sections 18–20.

**Personal genomic, medical, bloodwork and runtime report data must never be
committed to GenomeLens — including to a private remote.**

## No repository is approved storage

A repository, public or private, is cloneable, backed up and mirrored by its host, and
its objects survive a force-push: rewriting history removes the refs, not the data. There is no
repository in this project where personal health data belongs.

## What must never be committed

- genome files: VCF, BCF, gVCF, BAM, CRAM, FASTQ
- consumer-genotype exports (provider raw downloads)
- bloodwork exports: PDF, JSON or CSV from a laboratory or portal
- clinical documents: lab result PDFs, health summaries, patient records
- generated reports — a rendered report **contains the findings**, so it is
  as disclosing as the input
- anything under a personal run directory

## Where personal data lives instead

On the operator's own machine, supplied at runtime:

    --bloodwork PATH
    --age N

Runtime inputs and outputs belong outside the working tree. `.gitignore`
covers the common locations, but the durable rule is: **do not point a
personal run at a directory inside the repository.**

The data a run needs or makes lives in one folder, `GENOMELENS_HOME`: the
downloaded reference data, the private run folders and the imputation cache,
which holds the genotypes imputed for a person. Unset, that folder is the
checkout itself (`reference/`, `private_runs/`, `cache/`), and `.gitignore`
keeps all three out of `git add -A`. What a run writes, where each file lands and how to remove it are in the operator's sheet, [Data handling](docs/DATA_HANDLING.md).

## Network use during analysis

GenomeLens itself makes no network connection during analysis; the optional local AI runs through Ollama, a separate application, which may contact its own servers (for example to check for updates or model information) under Ollama's own settings and terms. See Ollama's documentation for its settings.

What else can open a connection, and when:

- **With the AI on**, GenomeLens talks to the Ollama program on this machine over the loopback address (`localhost:11434`).
  If you point it at a model endpoint by name (`OLLAMA_HOST`, `GENOMELENS_MODEL_ENDPOINT`), the name is looked up (a DNS
  query) unless it is a known loopback name, and a non-local endpoint is refused.
- **Reference downloads** (`setup.py`, and the web interface's setup page after you confirm) fetch public reference data.
  They are setup steps, not analysis, and send none of your data.
- **The separate reanalysis tool** (`risk/reanalysis_service.py`) refreshes ClinVar by downloading it unless told not to.
  It is not part of `analyze.py`.

### Optional: run with the device offline

As of December 9, 2026, an optional step can keep a run, including the optional Ollama AI interpretation, from sending anything off your device: disconnect the device from every network before the run (turn off Wi-Fi, unplug any network cable, or use airplane mode where your device has one), and reconnect only after the run has finished. With no network connection, no program on the device, GenomeLens and Ollama included, can reach outside servers during the run.

Before you go offline, finish anything that needs the internet: install the Python packages, run any reference downloads you want, and download the Ollama model you plan to use (`ollama pull <model>`). The core report needs no downloads.

This step is optional and is yours to take. It does not change the license: GenomeLens is provided as is, without warranty (LICENSE Sections 18–19). GenomeLens does not control Ollama, your operating system or other software, and makes no promise about what any of them does once the device is back online.

To stay local while connected, Ollama provides a setting that turns off its cloud features (`OLLAMA_NO_CLOUD=1`, as Ollama describes it as of December 9, 2026), and GenomeLens refuses a model that runs in Ollama's cloud.

## Test fixtures must be synthetic

Development fixtures go in `tests/fixtures/synthetic/` and must be invented
or drawn from a public benchmark with recorded provenance.

A fixture built from real values and *labeled* synthetic is still personal
data. So is one built from real values that were rounded or nudged. If a
test needs a specific number, compute it from the invented fixture rather
than starting from a real result.

## The guard

    git config core.hooksPath .githooks      # once, per clone

`tools/dev/privacy_guard.py` refuses staged paths matching personal-runtime
directories, lab and provider export shapes, genomic file types outside the
approved fixture directory, the imputation cache, and every page and data
file a run writes.

It matches **structure only**. It contains no ages, no laboratory values, no
names, no identifiers — a detector assembled from someone's private data is
a copy of that data, and would need updating with more of it every time
their values changed.

Run it directly at any time:

    python3 -m tools.privacy_guard --all

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
