#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Refuse to commit personal medical, genomic or runtime material.

WHY THIS EXISTS. On 2026-09-23 personal health values were found in
committed test fixtures and had to be purged from local history and from a
private remote's branches and tags. The force-push does not erase the
objects; GitHub retains them until it garbage-collects. The cost of the
mistake is therefore not "revert the commit" -- it is a support request and
an indefinite window where the data is addressable by SHA.

A PRIVATE REMOTE IS NOT APPROVED STORAGE for personal health data. It is
cloneable, backed up, cached by the host, and its history survives a
rewrite. "It's only the private repo" was the reasoning that allowed this,
and it was wrong.

WHAT THIS CHECKS, AND WHAT IT DELIBERATELY DOES NOT
----------------------------------------------------
It matches STRUCTURE: paths a personal run writes to, filename shapes a lab
or sequencing provider exports, and genomic file types outside the one
approved fixture location.

It contains NO personal values. No age, no laboratory result, no name, no
identifier. A detector built from someone's private data is a copy of that
data wearing a different hat, and it would have to be updated -- with more
private data -- every time the person's values changed. Structure does not
have that problem and generalizes to the next contributor.

    python3 -m tools.privacy_guard              # check staged files
    python3 -m tools.privacy_guard --all        # check every tracked file
    python3 -m tools.privacy_guard PATH [...]   # check specific paths
"""
from __future__ import annotations
# Restructure Phase 6: `tools.privacy_guard` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.privacy_guard"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "privacy_guard", _sys.modules[__name__])

import argparse
import re
import subprocess
import sys

#: The ONE place genomic- or panel-shaped fixtures may be committed.
#: Everything in it must be invented or from a public benchmark with
#: recorded provenance.
APPROVED_FIXTURE_DIRS = ("tests/fixtures/synthetic/",)

#: Public benchmark output that is deliberately committed so a reader can
#: verify the pipeline runs. Narrow on purpose: one directory, one filename
#: shape.
PUBLIC_ARTIFACT_ALLOW = (
    re.compile(r"^artifacts/public-benchmarks/[^/]+/report-public\.(html|pdf)$"),
    re.compile(r"^validation/PARITY_ARTIFACTS/PUBLIC_[^/]+$"),
    # One public 1000 Genomes DRAGEN gVCF slice (HG00096, ABO exons only, ~9 KB;
    # tests/fixtures/public_dragen/PROVENANCE.md). Exact path: real DRAGEN
    # output is what exposed the B/O bug a synthetic fixture missed.
    re.compile(r"^tests/fixtures/public_dragen/HG00096_ABO\.snp-indel\.genome\.vcf\.gz$"),
    # One public GIAB HG006 v4.2.1 benchmark slice (ABO region only, ~63 KB; tests/fixtures/abo_mask/PROVENANCE.md). Exact path: the real
    # benchmark VCF with its own confident regions is what showed the ABO tile counting sites its table printed as missing.
    re.compile(r"^tests/fixtures/abo_mask/HG006_ABO_region\.vcf$"),
    # One SYNTHETIC chr22 gVCF (RC7 G2; tests/fixtures/gvcf_blocks/PROVENANCE.md, written by make_fixture.py beside it). Exact path.
    re.compile(r"^tests/fixtures/gvcf_blocks/synthetic_chr22\.g\.vcf\.gz$"),
    # The four PDFs of the synthetic demonstration (results/README.md): a made-up person's reports, rendered from inputs declared
    # synthetic (GENOMELENS_INPUT_PROVENANCE=synthetic), so a reader can see what a run produces. Exact paths: any other report-like
    # file in results/, or one of these names anywhere else, is still refused.
    re.compile(r"^results/(Synthetic chip report|Synthetic sequencing report|Chip vs sequencing and pediatric demo|"
               r"Synthetic biological age page)\.pdf$"),
)

#: (regex, why) — matched against the repo-relative path.
RULES: tuple[tuple[re.Pattern, str], ...] = (
    (re.compile(r"(^|/)genomelens-(runs|inputs)/"),
     "a personal run directory: these hold real inputs and rendered findings"),
    # The private run folders `.gitignore` names under "Private run outputs" (`tests/structure/test_private_folders_agree_e23.py` keeps the two lists equal): `private_runs/` (core/personal_run.py, under the data home),
    # `analysis_runs/` (the interpretation run store's usual root, `interpret/runstore.py`: a model's readings of a person's findings) and `.genomelens_runs/`. Everything in one belongs to a genome's run,
    # whatever the file is called. The name rules below list what the pipeline writes; a file nobody has listed (the local web page's `run.log`, whose first line is the command with the input's path) is covered by the folder.
    (re.compile(r"(^|/)(private_runs|analysis_runs|\.genomelens_runs)/"),
     "a private run store: everything in it belongs to a genome's run"),
    (re.compile(r"(?i)(^|/)[^/]*bloodwork[^/]*\.(pdf|json|csv)$"),
     "a bloodwork export"),
    (re.compile(r"(?i)(^|/)[^/]*(lab[_ -]?result|health[_ -]?summary|"
                r"patient)[^/]*\.pdf$"),
     "a clinical document export"),
    (re.compile(r"(?i)(^|/)[^/]*(23andme|ancestrydna|myheritage)[^/]*\."
                r"(txt|csv|zip)$"),
     "a consumer-genotype provider export"),
    (re.compile(r"(?i)(^|/)genome_[^/]*\.(txt|zip)$"),
     "a raw genotype download"),
    (re.compile(r"\.(vcf|bcf|bam|cram|gvcf|fastq|fq)(\.(gz|bgz|bz2))?$"),
     "a genomic data file outside the approved fixture location"),
    # `report-public` is included DELIBERATELY. Without it nothing matched
    # that name at all, so the narrow public allowance above was doing no
    # work -- a personal report renamed `report-public.html` and parked
    # outside artifacts/public-benchmarks/ sailed through. Catching it here
    # and exempting it there is what makes the allowlist load-bearing.
    (re.compile(r"(?i)(^|/)(report|report-public|narrative_report|"
                r"carrier_report|bloodwork|longevity|personalized_plan)"
                r"\.(html|pdf)$"),
     "a generated report: a rendered report contains the findings themselves"),
    # Every other page and data file a run writes beside its report. Each
    # holds the findings of whoever's genome was read, wherever the output
    # path points. tests/structure/test_run_outputs_stay_private.py keeps
    # these lists in step with the files the pipeline writes.
    (re.compile(r"(?i)(^|/)(ancient_dna|economic_analysis|"
                r"economic_genomics_summary|economic_heor_dossier|"
                r"economic_payer_brief|economic_report|economics|"
                r"economics-findings-first|economics-public|emergency_card|"
                r"exercise|genome_comparison|nutrition|partner_summary|pgx_pharmacist_list|pgx_wallet_card|reanalysis|start_here|what_changed|"
                r"supplements|uncertainty|validation|clinician_packet)\.(html|pdf)$"),
     "a generated page: it shows the findings of the genome it was run on"),
    (re.compile(r"(?i)(^|/)(allergy|keratoconus|variant_watch|gene_detection|"
                r"fhir_bundle|changelog|economics-payload|partner_batch|partner_export(?:_v2)?|reanalysis|reanalysis_history|tier1_results)"
                r"\.json$|(^|/)economics-(reconciliation|validation)\.txt$"),
     "a run's data file: it holds the findings of the genome it was run on"),
    # The list of categories whose AI step failed (`core.paths.failed_categories_path()`, under the data home): it keeps the path of the report and of the genome file the run read, and a path can carry a name.
    (re.compile(r"(?i)(^|/)failed_categories\.json$"),
     "the failed-categories list: it keeps the paths of the report and of the genome file the run read"),
    # The imputation cache (core/imputation.py::cache_path_for): the genotypes imputed for a person, outside the run's folder, one file for each input file's hash.
    (re.compile(r"(?i)(^|/)imputed_[0-9a-f]+\.parquet$"),
     "the imputation cache: the imputed genotypes of the genome it was run on, as sensitive as the genome"),
    (re.compile(r"(?i)(^|/)(carried_variants\.tsv|readable_intervals\.bed)(\.gz)?$"),
     "what a re-check reads in place of the genome: every allele a person carries, as sensitive as the genome"),
    # The run index and its manifest (stage 29, report/run_index.py): they name every file a person's run wrote.
    (re.compile(r"(?i)(^|/)(run_index\.(html|pdf)|run_manifest\.json)$"),
     "a run's index: it lists the files of the genome's run"),
)


def _approved(path: str) -> bool:
    if any(path.startswith(d) for d in APPROVED_FIXTURE_DIRS):
        return True
    return any(p.match(path) for p in PUBLIC_ARTIFACT_ALLOW)


def check(paths) -> list[tuple[str, str]]:
    """Paths that must not be committed, each with the reason."""
    out = []
    for p in paths:
        p = p.strip()
        if not p or _approved(p):
            continue
        for rx, why in RULES:
            if rx.search(p):
                out.append((p, why))
                break
    return out


def _staged() -> list[str]:
    r = subprocess.run(["git", "diff", "--cached", "--name-only",
                        "--diff-filter=ACMR"],
                       capture_output=True, text=True)
    return [x for x in r.stdout.splitlines() if x.strip()]


def _tracked() -> list[str]:
    r = subprocess.run(["git", "ls-files"], capture_output=True, text=True)
    return [x for x in r.stdout.splitlines() if x.strip()]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("paths", nargs="*", help="paths to check (default: staged)")
    ap.add_argument("--all", action="store_true",
                    help="check every tracked file instead of the staged set")
    ns = ap.parse_args(argv)

    paths = ns.paths or (_tracked() if ns.all else _staged())
    bad = check(paths)
    if not bad:
        print(f"privacy guard: {len(paths)} path(s) checked, none refused")
        return 0

    print("PRIVACY GUARD: refusing these paths\n", file=sys.stderr)
    for p, why in bad:
        print(f"  {p}\n      {why}", file=sys.stderr)
    print("\nA private remote is not approved storage for personal health or\n"
          "genomic data: its objects survive a force-push and are retained by\n"
          "the host until it garbage-collects.\n\n"
          f"Synthetic fixtures belong in {APPROVED_FIXTURE_DIRS[0]} with\n"
          "invented values. If a path above is genuinely synthetic or public,\n"
          "move it there or add it to PUBLIC_ARTIFACT_ALLOW deliberately.",
          file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
