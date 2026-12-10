# Optional external benchmark fixtures

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Resolver: `core/benchmarks.py` · Manifests: `data_manifests/*.json` ·
Payload: `benchmarks/fixtures/` (gitignored) ·
Status: `python3 -m core.benchmarks [--verify]`

## Two kinds of test data, kept apart

| | small synthetic fixtures | optional external benchmarks |
|---|---|---|
| location | in the repository | `benchmarks/fixtures/` |
| committed | yes | **never** |
| size | KB | 4 MB – 379 MB |
| absence | a build failure | an explicit skip |
| discovery | n/a | **configured, never searched for** |

Conflating them is what broke: the WGS path was a literal
`~/Desktop/unverified-wgs-30x.snp-indel.genome.vcf.gz`, the file was deleted, and
nine integration tests went from passing to skipping while the suite total
stayed the same size. Nothing announced it.

## Resolution order — three locations, then stop

```
1. explicit  resolve_public_benchmark(id, path=...)
2. env       $GENOMELENS_BENCHMARK_DIR
3. canonical benchmarks/fixtures/
```

There is no fourth step. An intermediate revision globbed `~/Desktop`,
`~/Desktop/*` and `~` for `*.vcf.gz` and `*.bam` — a crawl of a home
directory for genome files. That is now impossible rather than merely absent:
`_load()` rejects any `expected_filename` that is not a bare filename, so a
manifest cannot steer resolution outside the directory it is handed.
`test_no_resolution_path_escapes_the_benchmark_dir` and
`test_a_manifest_cannot_point_outside_its_directory` hold the line.

## Metadata is tracked; payload is not

Manifests live in `data_manifests/`, **outside every ignored tree**.
Deliberately not under `benchmarks/`, which `.gitignore` excludes because it
holds genome-*derived* run output — an un-ignore exception inside that tree is
how something eventually slips through. No new `!` rule was added anywhere.

Tracked fields are metadata only: `benchmark_id`, `expected_filename`,
`public_status`, `reference_build`, `expected_sha256` / `expected_md5`,
`expected_size_bytes`, `source_note`, `needed_by`. **No genomic content and no
provider-assigned sample id** — the WGS file's per-customer id stays in the
gitignored run manifest, asserted by
`test_no_manifest_tracks_a_provider_sample_id`.

## A mismatched file is not the benchmark

Size is checked on every resolution (free, catches a truncated copy). sha256
is checked when asked (`verify=True`) or automatically for files ≤ 32 MB, so
the two GIAB slices are verified on every run and the 379 MB VCF is opt-in.
A mismatch resolves to `SIZE_MISMATCH` / `CHECKSUM_MISMATCH`, never to
`AVAILABLE`.

## The three benchmarks

| benchmark_id | status | build | verified |
|---|---|---|---|
| `unverified-wgs-30x` | **operator_attested** | GRCh38.p13 | not installed |
| `giab-hg002-slices` | public_reference_material | GRCh38 | sha256 OK |
| `giab-hg002-carrier` | public_reference_material | GRCh38 | sha256 OK |

### The WGS attestation caveat

Its public status is **attested by the operator from an external listing, and
is not verifiable from the file.** Carried forward from
`benchmarks/2026-09-10-wgs-run-01/MANIFEST.md`, which recorded that a full VCF
header scan found **zero** public-cohort identifiers — no PGP, Harvard,
"Personal Genome", `huXXXXXX`, openhumans, Coriell, GIAB, `NA#####`, `HG00#`,
consent statement, accession or DOI. **"PGP" appears only in the filename, not
in the file.** The only in-file provenance is the sequencing provider
(a commercial sequencing provider, 30x) and an opaque per-customer sample id.

Consequence: any public release of results derived from this genome rests on
that listing, not on in-file evidence. Prefer aggregate benchmark metrics over
per-variant findings in anything published.

Its public status could not be established, so the tests that read its
per-locus values are withheld from this release and no value from it is published.

## No installer, and why

`auto_download: false` on all three, and nothing in the module fetches. No
`tools/install_public_benchmark` ships either, because an installer needs a
documented public URL **and** a published checksum, and neither benchmark has
both:

* `unverified-wgs-30x` — the listing URL was never recorded and is not guessed
  here. The recorded sha256 is a *local* measurement from run 01, which proves
  a restored file is byte-identical to the one measured against; it is not a
  publisher-published checksum.
* `giab-hg002-*` — cut locally from the 300x BAM by `slice*.py`, kept beside
  the payload. Regenerate rather than download.

## Currently skipped, and why

1 skip: `unverified-wgs-30x` is refused for unverified provenance. The eight tests that
read its per-locus values are withheld from this release.

| test | fixture | resolver outcome | status |
|---|---|---|---|
| `test_reads_layer::test_real_unrelated_pair_is_called_a_mismatch` | unverified-wgs-30x + giab-hg002-slices | REFUSED (unverified provenance) | SKIP |
| `test_reads_layer::test_real_slice_*` ×4 | giab-hg002-slices | AVAILABLE, sha256 OK | PASS |
| `…::test_reads_separate_a_real_negative_from_an_unsequenced_position` | giab-hg002-carrier | AVAILABLE, sha256 OK | PASS |
| `…::test_the_gate_flags_the_locus_with_a_real_pseudogene` | giab-hg002-slices | AVAILABLE, sha256 OK | PASS |

The unverified genome is not restorable from this release: its checksum is not
published, and the resolver refuses it for unverified provenance.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
