# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run every section analyser against the SAME biology in two representations.

WHAT THIS ISOLATES. A section that produces output from an array export and
nothing from a whole genome has failed for one of two reasons, and they are
not equally acceptable:

  * a real limitation -- the locus is a repeat expansion, the input is not
    genomic, the science does not support the claim;
  * the old function expects a chip genotype object.

The second is an implementation defect, and the master specification is
explicit that it is never a permanent explanation. Telling them apart needs
the same biology presented twice, which is what this module builds: one
array frame, and one block-compressed frame carrying identical calls, where
homozygous-reference loci are silence inside a reference block rather than
explicit rows.

WHY NOT A REAL WGS FILE. A different genome would confound representation
with content: a section could fall silent because the second sample lacks
the variant, which says nothing about parity. Holding the biology fixed and
varying only the encoding is the only comparison that answers the question.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.wgs_parity` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.wgs_parity"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "wgs_parity", _sys.modules[__name__])

import importlib
from dataclasses import dataclass

import pandas as pd

#: (module, callable). Every analyser that takes a genotype frame.
SECTIONS: tuple[tuple[str, str], ...] = (
    ("wellness.blood_type", "analyze_abo"),
    ("wellness.blood_type", "analyze_rhd"),
    ("wellness.blood_type", "analyze_secretor_status"),
    ("wellness.core", "analyze_wellness"),
    ("wellness.detox", "analyze_detox"),
    ("wellness.exercise", "analyze_exercise"),
    ("wellness.gut_health", "analyze_gut_health"),
    ("wellness.metal_oxidative", "analyze_metal_oxidative"),
    ("wellness.nutrition", "analyze_nutrition"),
    # These two take a base_result as well. Passed as {} by the runner --
    # see `_call`. Omitting them because the signature differs would be the
    # harness declining to test the modules most likely to have drifted.
    ("wellness.nutrition_advanced", "analyze_advanced_nutrition"),
    ("wellness.exercise_advanced", "analyze_advanced_exercise"),
    ("wellness.genetic_age", "analyze_genetic_age"),
    ("wellness.urologic", "analyze_urologic"),
    ("risk.carrier", "analyze_carriers"),
    ("risk.traits", "predict_traits"),
    ("risk.mendelian_randomization", "analyze_mr"),
    ("risk.phewas", "analyze_phewas"),
    ("risk.pgs_catalog", "analyze_expanded_pgs"),
    ("pgx.core", "analyze_pgx"),
    ("pgx.hla", "analyze_hla"),
    ("pgx.interactions", "detect_interactions"),
    ("ancestry.deep", "analyze_neanderthal"),
    ("ancestry.deep", "analyze_ancient_populations"),
    ("ancestry.deep", "analyze_north_south_europe"),
)


def as_block_compressed(chip: pd.DataFrame,
                        ref_base: str = "G") -> pd.DataFrame:
    """Re-present an array frame the way a block-compressed callset would.

    Homozygous-reference calls become REFBLOCK rows with no genotype string:
    silence inside a reference block, which is what a gVCF actually carries.
    Non-reference calls stay explicit. The biology is unchanged; only the
    encoding differs, which is the whole point.
    """
    out = chip.copy()
    gt = out["genotype"].astype(str)
    hom_ref = gt.str.len().eq(2) & gt.str[0].eq(gt.str[1])
    out["alt_dosage"] = 0
    out.loc[~hom_ref, "alt_dosage"] = 1
    out.loc[hom_ref, "genotype"] = None
    out.loc[hom_ref, "source"] = "wgs_refblock"
    out.loc[~hom_ref, "source"] = "wgs"
    out.attrs["genomelens_assay"] = "wgs"
    return out


def as_variant_only(chip: pd.DataFrame) -> pd.DataFrame:
    """Re-present an array frame the way a VARIANT-ONLY callset carries it.

    The block-compressed form above keeps a row for every locus. A plain VCF
    -- a DeepVariant or GATK call set, a GIAB benchmark truth set -- keeps
    none for homozygous reference: those loci are silence, and the only
    evidence they were read is a producer-vouched callable-region mask. Every
    homozygous-reference row is therefore DROPPED here, so a module that
    opens with `if rsid not in snps_df.index` cannot see them. That is the
    representation the block-compressed frame cannot reproduce, and the one
    that hid 423 of 814 curated loci from the wellness and risk modules until
    this transform existed to catch it.
    """
    out = chip.copy()
    gt = out["genotype"].astype(str)
    hom_ref = gt.str.len().eq(2) & gt.str[0].eq(gt.str[1])
    out = out.loc[~hom_ref].copy()
    out["alt_dosage"] = 1
    out["source"] = "wgs"
    out.attrs["genomelens_assay"] = "wgs"
    out.attrs["build"] = "grch38"
    return out


def whole_genome_mask():
    """A mask that vouches for every autosome, for the variant-only frame."""
    from core.callable_regions import CallableRegionMask
    return CallableRegionMask.from_intervals(
        [(str(c), 0, 300_000_000) for c in range(1, 23)],
        name="parity: whole autosome", assembly="GRCh38")


@dataclass(frozen=True)
class SectionParity:
    module: str
    func: str
    chip_produced: bool
    wgs_produced: bool
    chip_error: str = ""
    wgs_error: str = ""

    @property
    def status(self) -> str:
        if self.wgs_error and not self.chip_error:
            return "WGS_ERROR"
        if self.chip_produced and not self.wgs_produced:
            return "LOST_ON_WGS"
        if self.wgs_produced and not self.chip_produced:
            return "GAINED_ON_WGS"
        if self.chip_produced and self.wgs_produced:
            return "BOTH"
        return "NEITHER"


def _nonempty(result) -> bool:
    """Whether a section produced anything a reader would see."""
    if result is None:
        return False
    if isinstance(result, dict):
        if result.get("available") is False:
            return False
        return any(v not in (None, "", [], {}, 0) for v in result.values())
    if isinstance(result, (list, tuple)):
        return bool(result)
    return bool(result)


#: Layered analysers and the base analyser whose output they consume.
#: Passing {} made them raise KeyError identically on both representations,
#: which LOOKS like parity and is actually the harness declining to test
#: two of the modules most likely to have drifted.
_BASE_FOR = {
    "analyze_advanced_nutrition": ("wellness.nutrition", "analyze_nutrition"),
    "analyze_advanced_exercise": ("wellness.exercise", "analyze_exercise"),
}


def _call(fn, frame):
    """Invoke an analyser whatever its arity, with a REAL base result."""
    import inspect
    n = len([p for p in inspect.signature(fn).parameters.values()
             if p.default is inspect.Parameter.empty
             and p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)])
    if n <= 1:
        return fn(frame)
    base_ref = _BASE_FOR.get(fn.__name__)
    if base_ref is not None:
        base_fn = getattr(importlib.import_module(base_ref[0]), base_ref[1])
        return fn(frame, base_fn(frame))
    return fn(frame, *[{}] * (n - 1))


def run(chip: pd.DataFrame, *, representation: str = "block"
        ) -> list[SectionParity]:
    """Run every section on the array frame and on a WGS re-presentation.

    `representation` is "block" (reference blocks, no mask) or "variant_only"
    (hom-ref rows dropped, a whole-autosome callable-region mask installed).
    """
    if representation not in ("block", "variant_only"):
        raise ValueError(representation)
    from core.callable_regions import use_mask
    wgs = (as_block_compressed(chip) if representation == "block"
           else as_variant_only(chip))
    mask = whole_genome_mask() if representation == "variant_only" else None
    rows: list[SectionParity] = []
    for mod_name, func_name in SECTIONS:
        try:
            fn = getattr(importlib.import_module(mod_name), func_name)
        except (ImportError, AttributeError) as exc:
            rows.append(SectionParity(mod_name, func_name, False, False,
                                      f"unavailable: {exc}", ""))
            continue
        c_ok = w_ok = False
        c_err = w_err = ""
        try:
            with use_mask(None):
                c_ok = _nonempty(_call(fn, chip))
        except Exception as exc:
            c_err = f"{type(exc).__name__}: {exc}"[:160]
        try:
            with use_mask(mask):
                w_ok = _nonempty(_call(fn, wgs))
        except Exception as exc:
            w_err = f"{type(exc).__name__}: {exc}"[:160]
        rows.append(SectionParity(mod_name, func_name, c_ok, w_ok,
                                  c_err, w_err))
    return rows
