# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reference panel for the principal-component model: its file, its SNP table, and a person's genotypes at its SNPs (X1, 2026-11-27).

Layer: ancestry. The file is built offline by `tools/builders/build_kgp_pca_panel.py` from the PGS Catalog's 1000 Genomes reference panel (the unrelated samples of the 1000 Genomes high-coverage release) and
installed at `reference/ancestry/kgp_pca_panel.npz`. It holds individual-level genotypes of reference participants, so it stays untracked in `reference/` and out of a commercial export
(`core/data_licence.py`), like the other reference data. Without it nothing here answers and the ancestry path is what it was.

WHAT IS IN THE FILE (all arrays; `meta` is a JSON string):
    chrom (int8), pos37 (int32, 0 where the SNP has no GRCh37 position), pos38 (int32), ref and alt (the GRCh38 forward-strand alleles), rsid (text, empty where the reference carries none),
    alt_freq (float32, in the unrelated reference), genotypes (int8, samples by SNPs: ALT counts), samples, superpop, pop (one per sample), and
    prs_* arrays: the reference's genotypes at the polygenic panels' SNPs, in the same sample order (`risk/prs_calibration.py`).
    The decomposition is NOT stored: it is recomputed on load from the matrix (a Gram matrix of a few thousand samples, about a second), so the file cannot hold a decomposition that does not match its matrix.

THE SNPS were chosen once, offline: biallelic SNVs on the autosomes, ALT frequency of at least 5%, called in at least 99% of the unrelated samples, outside the long-range linkage disequilibrium regions, pruned for linkage
disequilibrium, and NOT A/T or C/G: such a SNP's two letters are each other's complement, so a file that reports the other strand cannot be told apart and it is dropped, not guessed.

READING A PERSON. `dosage_from_frame` takes the program's genotype frame (rows with `chrom`, `pos` and `genotype`; a chip or a whole-genome file read to its rows) and returns the ALT count at each panel SNP, NaN where the
person was not read. Where a letter pair is not made of the panel's two alleles, its complement is tried (a file on the other strand); where that does not fit either the SNP is left unread. A SNP is never
filled from the reference.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ancestry import pc_model as M
from core.paths import reference_dir
from core.variant_norm import bare_chrom

PANEL_NAME = "kgp_pca_panel.npz"
_COMP = str.maketrans("ACGT", "TGCA")


def default_path() -> Path:
    return reference_dir() / "ancestry" / PANEL_NAME


@dataclass
class PcPanel:
    """The panel as read from its file."""
    meta: dict[str, Any]
    chrom: np.ndarray
    pos37: np.ndarray
    pos38: np.ndarray
    ref: np.ndarray
    alt: np.ndarray
    rsid: np.ndarray
    alt_freq: np.ndarray
    genotypes: np.ndarray                          # (n, m) int8; negative = missing
    samples: np.ndarray
    superpop: np.ndarray
    pop: np.ndarray
    prs: dict[str, np.ndarray] = field(default_factory=dict)
    _model: M.PcModel | None = field(default=None, repr=False)

    @property
    def n_snps(self) -> int:
        return len(self.chrom)

    @property
    def n_samples(self) -> int:
        return len(self.samples)

    def model(self, n_pcs: int = 20) -> M.PcModel:
        """The decomposition of the stored matrix (computed once per panel object)."""
        if self._model is None or self._model.n_pcs != min(n_pcs, self.n_samples - 1):
            g = self.genotypes.astype(np.float64)
            g[self.genotypes < 0] = np.nan
            self._model = M.fit(g, self.superpop, n_pcs=n_pcs, alt_freq=self.alt_freq.astype(np.float64))
            stored = self.meta.get("shrinkage")
            if stored:                                     # measured by the held-out test and written by the builder
                k = self._model.n_pcs
                self._model.shrinkage = np.array((list(stored) + [1.0] * k)[:k], dtype=np.float64)
        return self._model

    def position_table(self, build: str) -> pd.DataFrame:
        """The panel's SNPs as (chrom, pos, ref, alt, index) in a build's own coordinates ("grch37" or "grch38"); a SNP with no position in the build is left out."""
        pos = self.pos37 if str(build).lower() in ("grch37", "hg19", "b37") else self.pos38
        keep = pos > 0
        return pd.DataFrame({"chrom": self.chrom[keep].astype(int), "pos": pos[keep].astype(int), "ref": self.ref[keep], "alt": self.alt[keep], "index": np.flatnonzero(keep)})


def save(panel: PcPanel, path: Path) -> None:
    arrays: dict[str, Any] = dict(chrom=panel.chrom, pos37=panel.pos37, pos38=panel.pos38, ref=panel.ref, alt=panel.alt, rsid=panel.rsid, alt_freq=panel.alt_freq,
                                  genotypes=panel.genotypes, samples=panel.samples, superpop=panel.superpop, pop=panel.pop, meta=np.array(json.dumps(panel.meta, sort_keys=True)))
    arrays.update({f"prs_{k}": v for k, v in panel.prs.items()})
    np.savez_compressed(path, **arrays)


_CACHE: dict[tuple[str, int], PcPanel] = {}


def load(path: Path | None = None) -> PcPanel | None:
    """The installed panel, or None when there is none (the ancestry path then does what it did before). Cached per file and modification time."""
    p = Path(path) if path else default_path()
    if not p.exists():
        return None
    key = (str(p), p.stat().st_mtime_ns)
    if key not in _CACHE:
        with np.load(p, allow_pickle=False) as z:
            prs = {k[4:]: z[k] for k in z.files if k.startswith("prs_")}
            _CACHE.clear()
            _CACHE[key] = PcPanel(meta=json.loads(str(z["meta"])), chrom=z["chrom"], pos37=z["pos37"], pos38=z["pos38"], ref=z["ref"], alt=z["alt"], rsid=z["rsid"],
                                  alt_freq=z["alt_freq"], genotypes=z["genotypes"], samples=z["samples"], superpop=z["superpop"], pop=z["pop"], prs=prs)
    return _CACHE[key]


def _autosome_number(c: Any) -> int | None:
    """An autosome's number from any chromosome label (the repository's one normalizer, `core.variant_norm.bare_chrom`), or None."""
    s = str(bare_chrom(c))
    return int(s) if s.isdigit() and 1 <= int(s) <= 22 else None


def alt_count(genotype: Any, ref: str, alt: str) -> float:
    """The number of ALT alleles in a genotype's letters (one or two), NaN when there is no call or the letters are not the SNP's alleles on either strand."""
    g = str(genotype or "").upper().replace("/", "").replace("|", "").replace("-", "").strip()
    if not g or any(c not in "ACGT" for c in g) or len(g) > 2:
        return float("nan")
    letters = set(g)
    if letters <= {ref, alt}:
        return float(sum(c == alt for c in g)) * (2.0 / len(g))
    flipped = g.translate(_COMP)
    if set(flipped) <= {ref, alt}:
        return float(sum(c == alt for c in flipped)) * (2.0 / len(flipped))
    return float("nan")


def dosage_from_frame(panel: PcPanel, snps_df: pd.DataFrame, build: str) -> np.ndarray:
    """ALT counts at the panel's SNPs for one person: the frame's rows matched by chromosome and position in the file's own build. NaN where the person was not read.

    A row that is a gVCF reference block (`source` containing "refblock", no genotype) with a recorded `ref_base` is a read of homozygous reference when that base is the panel's reference allele."""
    out = np.full(panel.n_snps, np.nan)
    cols = getattr(snps_df, "columns", ())
    if "chrom" not in cols or "pos" not in cols or len(snps_df) == 0:
        return out
    tab = panel.position_table(build)
    frame = pd.DataFrame({"chrom": snps_df["chrom"].map(_autosome_number), "pos": pd.to_numeric(snps_df["pos"], errors="coerce"),
                          "genotype": snps_df["genotype"] if "genotype" in cols else None,
                          "source": snps_df["source"].astype(str) if "source" in cols else "", "ref_base": snps_df["ref_base"] if "ref_base" in cols else None})
    frame = frame.dropna(subset=["chrom", "pos"])
    frame["chrom"] = frame["chrom"].astype(int)
    frame["pos"] = frame["pos"].astype(int)
    frame = frame.drop_duplicates(subset=["chrom", "pos"], keep="first")
    joined = tab.merge(frame, on=["chrom", "pos"], how="inner")
    for r in joined.itertuples(index=False):
        gt = r.genotype
        if gt is None or (isinstance(gt, float) and np.isnan(gt)) or str(gt).strip() in ("", "--", "nan", "None"):
            if "refblock" in str(r.source).lower() and str(r.ref_base or "").upper() == r.ref:
                out[r.index] = 0.0
            continue
        out[r.index] = alt_count(gt, r.ref, r.alt)
    return out
