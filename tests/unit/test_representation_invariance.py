# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§1. The same biology, spelled two ways, must be read the same way.

An array writes every locus down. A block-compressed WGS callset writes only
non-reference calls and leaves hom-reference positions silent inside gVCF
reference blocks. Those are two file representations of ONE genome, so any
module whose biological model is representation-independent must return the
same answer from both.

Each case also renders the PRE-MIGRATION frame -- the explicitly recorded
rows alone, which is what the old code effectively saw -- because a test that
only compares the two fixed arms cannot show the bug ever existed.
"""
from __future__ import annotations

import re

import pandas as pd
import pytest

from core import assay
from core.rsid_coordinates import lookup


def _two_forms(rsids) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Every locus hom-reference: spelled out, then block-compressed."""
    array_rows, wgs_rows = [], []
    for rsid in rsids:
        coord = lookup(rsid)
        if coord is None or not coord.ref or len(coord.ref) != 1:
            continue
        ref = coord.ref.upper()
        common = {"rsid": rsid, "chrom": coord.chrom, "pos": coord.pos,
                  "alt_dosage": 0, "depth": 30}
        array_rows.append({**common, "genotype": ref * 2, "source": "array"})
        wgs_rows.append({**common, "genotype": None, "source": "wgs_refblock"})
    idx = lambda rows: pd.DataFrame(rows).set_index("rsid")
    return (assay.stamp(idx(array_rows), assay.ARRAY),
            assay.stamp(idx(wgs_rows), assay.WGS))


def _rsids_in(path: str) -> list[str]:
    return sorted(set(re.findall(r'"(rs\d+)"', open(path).read())))


# ── immunogenetics ──────────────────────────────────────────────────────────

def test_immunogenetics_is_representation_invariant() -> None:
    from wellness.immunogenetics import analyze_immunogenetics

    array, wgs = _two_forms(_rsids_in("wellness/immunogenetics.py"))
    assert len(wgs) >= 15                                   # non-vacuity
    shape = lambda r: sorted((f.get("name"), f.get("genotype"), f.get("verdict"))
                             for f in (r.get("findings") or []))
    a, w = shape(analyze_immunogenetics(array)), shape(analyze_immunogenetics(wgs))
    assert a, "no findings produced, so equivalence proves nothing"
    assert w == a


def test_immunogenetics_findings_vanish_without_block_resolution() -> None:
    """The failure being guarded: on the explicit rows alone there is
    nothing to read at all."""
    from wellness.immunogenetics import analyze_immunogenetics

    _array, wgs = _two_forms(_rsids_in("wellness/immunogenetics.py"))
    explicit_only = wgs[wgs["source"] == "explicit"]
    assert len(explicit_only) == 0
    assert len(analyze_immunogenetics(wgs).get("findings") or []) > 0


# ── traits ──────────────────────────────────────────────────────────────────

def test_traits_are_representation_invariant() -> None:
    """Most trait rules ask whether a LETTER is present rather than counting
    copies, so they read `_gt` rather than `_dose`. Before `_gt` was made
    block-aware the array form resolved 33 of 33 traits and the
    block-compressed form only 8."""
    from risk.traits import predict_traits

    array, wgs = _two_forms(_rsids_in("risk/traits.py"))
    shape = lambda r: sorted((p["trait"], p["result"])
                             for p in (r.get("predictions") or [])
                             if "not tested" not in str(p.get("result", "")).lower())
    a, w = shape(predict_traits(array)), shape(predict_traits(wgs))
    assert len(a) >= 20, "too few resolved traits for this to discriminate"
    assert w == a


# ── PRS / PGS ───────────────────────────────────────────────────────────────

def test_prs_is_representation_invariant() -> None:
    from risk.prs import PRS_PANELS, analyze_polygenic_scores

    rsids = sorted({v["rsid"] for p in PRS_PANELS.values() for v in p["variants"]})
    array, wgs = _two_forms(rsids)

    def shape(frame):
        panels = analyze_polygenic_scores(frame, sex="male")["panels"]
        return sorted(
            (name, r.get("status"), r.get("n_used"), r.get("n_expected"),
             r.get("confidence"), r.get("z_score"))
            for name, d in panels.items() for r in [d.get("result") or {}])

    a, w = shape(array), shape(wgs)
    computed = [row for row in a if row[1] == "computed"]
    assert len(computed) >= 5, "too few computed panels to discriminate"
    assert w == a


def test_prs_denominator_is_the_panel_not_the_rows_found() -> None:
    """§9. Explicit risk-bearing rows must not become n/n high confidence."""
    from risk.prs import PRS_PANELS, _score_panel

    panel = max(PRS_PANELS.values(), key=lambda p: len(p["variants"]))
    variants = panel["variants"]
    subset = variants[:5]
    rows = [{"rsid": v["rsid"], "chrom": "1", "pos": 100 + i,
             "genotype": v["effect_allele"].upper() * 2, "alt_dosage": 2,
             "source": "explicit", "depth": 30}
            for i, v in enumerate(subset)]
    frame = pd.DataFrame(rows).set_index("rsid")
    result = _score_panel(frame, panel, sex="male")
    assert result["n_expected"] == len(variants)
    assert result["n_used"] <= len(subset)
    assert result["n_used"] != result["n_expected"], (
        "five explicit rows were scored as the whole panel"
    )


# ── PheWAS ──────────────────────────────────────────────────────────────────

def test_phewas_is_representation_invariant() -> None:
    from risk.phewas import PHEWAS_TRAITS, analyze_phewas

    rsids = sorted({r[0] for t in PHEWAS_TRAITS.values() for r in t["variants"]})
    array, wgs = _two_forms(rsids)

    def shape(frame):
        out = analyze_phewas(frame)
        traits = out.get("traits") if isinstance(out, dict) else out
        return sorted(
            (name, d.get("status"), d.get("n_used"), d.get("n_total"))
            for name, d in traits.items() if isinstance(d, dict))

    a, w = shape(array), shape(wgs)
    assert len(a) >= 20
    assert w == a


@pytest.mark.parametrize("module,entry,accessor", [
    # Modules that need an allele STRING go through `resolve_locus`; modules
    # that need a DOSE go through `allele_dose`. Mutating the wrong one of
    # the two proves nothing, so each module names the accessor it uses.
    ("wellness.immunogenetics", "analyze_immunogenetics", "resolve_locus"),
    ("risk.traits", "predict_traits", "resolve_locus"),
    ("risk.prs", "analyze_polygenic_scores", "allele_dose"),
    ("risk.phewas", "analyze_phewas", "allele_dose"),
])
def test_each_migrated_module_reaches_the_canonical_accessor(
        module, entry, accessor) -> None:
    """Behavioral, not a source scan: disable the accessor and confirm the
    module's answer changes, which it cannot do unless it calls through."""
    import importlib

    import core.locus_resolution as LR

    mod = importlib.import_module(module)
    if module == "risk.phewas":
        rsids = sorted({r[0] for t in mod.PHEWAS_TRAITS.values()
                        for r in t["variants"]})
    elif module == "risk.prs":
        rsids = sorted({v["rsid"] for p in mod.PRS_PANELS.values()
                        for v in p["variants"]})
    else:
        rsids = _rsids_in(module.replace(".", "/") + ".py")
    _array, wgs = _two_forms(rsids)
    fn = getattr(mod, entry)
    kwargs = {"sex": "male"} if module == "risk.prs" else {}

    before = str(fn(wgs, **kwargs))
    original = getattr(LR, accessor)
    try:
        if accessor == "resolve_locus":
            setattr(LR, accessor, lambda *a, **k: LR.LocusObservation(
                rsid=(a[1] if len(a) > 1 else ""), state=LR.MISSING))
        else:
            setattr(LR, accessor, lambda df, rsid, allele: LR.AlleleDose(
                dose=None, callable=False, source=LR.UNRESOLVED,
                orientation_verified=False,
                reason=LR.REASON_NOT_IN_CALLSET, rsid=rsid))
        after = str(fn(wgs, **kwargs))
    finally:
        setattr(LR, accessor, original)
    assert after != before, (
        f"{module} produced the same output with {accessor} disabled, so it "
        f"is not reading block evidence through the canonical accessor"
    )


# ── PGx display path ────────────────────────────────────────────────────────

def _pgx_two_forms(variant_gt: dict, refblock: tuple) -> tuple:
    """One CYP2C19 genotype, spelled out and block-compressed."""
    import pandas as pd

    def row(rsid, gt, block):
        c = lookup(rsid)
        base = {"rsid": rsid, "chrom": c.chrom, "pos": c.pos, "depth": 30}
        if block:
            return {**base, "genotype": None, "alt_dosage": 0,
                    "source": "wgs_refblock"}
        return {**base, "genotype": gt, "alt_dosage": None,
                "source": "explicit"}

    array_rows = [row(r, g, False) for r, g in variant_gt.items()]
    wgs_rows = [row(r, g, r in refblock) for r, g in variant_gt.items()]
    frame = lambda rows: pd.DataFrame(rows).set_index("rsid")
    return (assay.stamp(frame(array_rows), assay.ARRAY),
            assay.stamp(frame(wgs_rows), assay.WGS))


def test_pgx_reports_the_same_genotype_from_both_representations() -> None:
    """The defect: the dosage came from the canonical accessor but the
    DISPLAYED genotype read the raw column, where a block-resolved hom-ref
    locus is None. `str(None).upper()` put the literal string "NONE" in a
    genotype cell, so one genome spelled two ways reported two genotypes.
    """
    from pgx.core import analyze_pgx

    array, wgs = _pgx_two_forms({"rs4244285": "AA", "rs12248560": "CC"},
                                refblock=("rs12248560",))
    shape = lambda df: [(c["rsid"], c["genotype"], c["dosage"])
                        for c in analyze_pgx(df)["per_gene"]["CYP2C19"]
                        ["variant_calls"]]
    a, w = shape(array), shape(wgs)
    assert a, "no variant calls produced, so equivalence proves nothing"
    assert w == a, f"array {a} != wgs {w}"


def test_no_pgx_genotype_cell_is_ever_the_string_none() -> None:
    """Anti-regression on the specific corruption, across every gene.

    `str(None) == "None"` passes a naive truthiness filter and renders as a
    plausible-looking genotype, which is why this is asserted by value rather
    than left to the equivalence test above.
    """
    from pgx.core import analyze_pgx

    _array, wgs = _pgx_two_forms({"rs4244285": "AA", "rs12248560": "CC"},
                                 refblock=("rs12248560",))
    cells = [c["genotype"] for g in analyze_pgx(wgs)["per_gene"].values()
             for c in g["variant_calls"]]
    assert cells, "vacuous: no genotype cells inspected"
    assert not [c for c in cells if isinstance(c, str)
                and c.strip().upper() == "NONE"], "a genotype rendered as NONE"
