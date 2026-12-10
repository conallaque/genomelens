# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Refuse a VCF the engine would otherwise misread, before any analysis.

THREE SILENT BEHAVIORS THIS REPLACES (audit 2026-10-01):
  * a multi-sample VCF analyzed its FIRST sample without a word (every reader
    takes column 10), so a family or cohort file was read as one person;
  * a sites-only VCF (no sample column) produced ClinVar findings with
    zygosity "unknown", priced as if a genotype had been measured;
  * the assay scope of a VCF was never declared, so an excerpt looked like a
    genome.

`inspect_vcf` reads the header only. `single_sample_view` writes a one-sample
copy to a directory the caller chooses (never beside the input).
"""
from __future__ import annotations

import gzip
import os
from dataclasses import dataclass, field

ASSAY_SCOPES = ("WGS", "WES", "PANEL", "VCF_EXCERPT", "UNKNOWN")


class VcfPreflightError(ValueError):
    """The input cannot be analyzed as one person's genotypes."""


@dataclass(frozen=True)
class VcfShape:
    n_samples: int
    samples: tuple[str, ...] = field(default_factory=tuple)

    @property
    def sites_only(self) -> bool:
        return self.n_samples == 0


def _open(path: str):
    return gzip.open(path, "rt", errors="ignore") if str(path).lower().endswith(
        (".gz", ".bgz")) else open(path, "rt", errors="ignore")


def inspect_vcf(path: str) -> VcfShape:
    """Sample columns from the #CHROM header line."""
    with _open(path) as fh:
        for line in fh:
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                samples = tuple(cols[9:]) if len(cols) > 9 else ()
                return VcfShape(len(samples), samples)
            if not line.startswith("#"):
                break
    raise VcfPreflightError("no #CHROM header line: not a VCF with a column header")


def check(path: str, sample: str | None = None) -> VcfShape:
    """The shape of an acceptable input, or an explicit refusal."""
    shape = inspect_vcf(path)
    if shape.sites_only:
        raise VcfPreflightError(
            "SITES-ONLY VCF: the file has no sample column, so it holds no "
            "genotypes for any person. Variants from it would be reported with "
            "unknown zygosity and valued as if measured. Supply a single-sample "
            "VCF.")
    if shape.n_samples > 1 and not sample:
        raise VcfPreflightError(
            f"MULTI-SAMPLE VCF ({shape.n_samples} samples: "
            f"{', '.join(shape.samples[:6])}{'...' if shape.n_samples > 6 else ''}). "
            "Analyzing the first sample silently is refused. Choose one with "
            "--sample NAME, or supply a single-sample VCF.")
    if sample and sample not in shape.samples:
        raise VcfPreflightError(
            f"--sample {sample!r} is not in this VCF "
            f"(samples: {', '.join(shape.samples)})")
    return shape


def single_sample_view(path: str, sample: str, out_dir: str) -> str:
    """Write a copy of `path` carrying only `sample`, into `out_dir`.

    The copy is a plain-text VCF (not bgzipped) so that no index is written
    next to anything; the caller owns `out_dir` and decides its privacy."""
    shape = inspect_vcf(path)
    idx = shape.samples.index(sample)
    from core.artifact_emission import ArtifactKind, open_for_write
    out = os.path.join(out_dir, "single_sample.vcf")
    # through the emission boundary: this is genotype data, so the destination
    # is authorized against the run's privacy classification like any artifact
    with _open(path) as src, open_for_write(
            out, "w", writer_id="vcf_preflight.single_sample",
            artifact_kind=ArtifactKind.GENOTYPE_INTERMEDIATE) as dst:
        for line in src:
            if line.startswith("##"):
                dst.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                dst.write("##genomelens_single_sample_extract=" + sample + "\n")
            dst.write("\t".join(cols[:9] + [cols[9 + idx]]) + "\n")
    return out
