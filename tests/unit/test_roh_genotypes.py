# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Backbone genotyping: the layer that makes ROH possible on a WGS callset.

The defect this exists to prevent is not subtle and it is not hypothetical:
treating "no variant row here" as "homozygous reference here" manufactures
homozygosity preferentially in badly-sequenced regions, so F_ROH comes out
HIGHEST for the WORST data. These tests pin the three-way resolution --
measured, derived-under-a-mask, missing -- and the refusal that follows from
having no mask at all.
"""

import pandas as pd
import pytest

from core.callable_regions import CallableRegionMask
from core.marker_provenance import Provenance
from core.roh_genotypes import _DERIVED, _MEASURED
from core.roh_genotypes import genotype_backbone

BACKBONE = [{"chrom": "22", "pos": p, "ref": "A", "alt": "G", "af": 0.3}
            for p in (1_000_000, 2_000_000, 3_000_000, 4_000_000)]


def _mask(intervals, **kw):
    import tempfile
    import os
    fd, path = tempfile.mkstemp(suffix=".bed")
    with os.fdopen(fd, "w") as fh:
        for lo, hi in intervals:
            fh.write(f"22\t{lo}\t{hi}\n")
    return CallableRegionMask.from_bed(path, name="t", assembly="GRCh38", **kw)


def _variants(rows):
    return pd.DataFrame(rows, columns=["chrom", "pos", "genotype"])


# ── the three-way resolution ──────────────────────────────────────────────
def test_a_variant_row_is_measured():
    g = genotype_backbone(BACKBONE, _variants([("22", 1_000_000, "AG")]))
    m = g.frame[g.frame["pos"] == 1_000_000].iloc[0]
    assert m["genotype"] == "AG"
    assert m["provenance"] == Provenance.MEASURED.value


def test_absence_inside_the_mask_is_derived_hom_ref():
    """Inside a region the producer vouches for, absence is a positive
    assertion of reference -- that is what the region file MEANS."""
    g = genotype_backbone(BACKBONE, _variants([]),
                          mask=_mask([(0, 5_000_000)]))
    assert g.n_derived_hom_ref == 4
    assert set(g.frame["genotype"]) == {"AA"}
    assert set(g.frame["provenance"]) == {Provenance.DERIVED.value}


def test_absence_outside_the_mask_is_missing_not_homozygous():
    """THE ONE THAT MATTERS. An unlooked-at position must not become a
    confident homozygous call, or F_ROH rises with poor coverage."""
    g = genotype_backbone(BACKBONE, _variants([]),
                          mask=_mask([(0, 2_500_000)]))
    assert g.n_derived_hom_ref == 2, "only the covered positions"
    assert g.n_missing == 2
    assert len(g.frame) == 2, (
        "missing positions must be ABSENT from the frame, not present as "
        "homozygous rows")
    assert set(g.frame["pos"]) == {1_000_000, 2_000_000}


def test_with_no_mask_nothing_is_derived():
    """No evidence, no derived calls. The caller learns the run is not
    assessable instead of receiving a confident zero."""
    g = genotype_backbone(BACKBONE, _variants([("22", 1_000_000, "AG")]))
    assert g.n_measured == 1
    assert g.n_derived_hom_ref == 0
    assert g.n_missing == 3
    assert g.callable_fraction == 0.25


def test_a_measured_variant_beats_the_mask():
    """A mask says 'confident calls here', not 'reference here'. Where a
    variant WAS called, that call wins."""
    g = genotype_backbone(BACKBONE, _variants([("22", 2_000_000, "GG")]),
                          mask=_mask([(0, 5_000_000)]))
    row = g.frame[g.frame["pos"] == 2_000_000].iloc[0]
    assert row["genotype"] == "GG"
    assert row["provenance"] == Provenance.MEASURED.value
    assert g.n_measured == 1 and g.n_derived_hom_ref == 3


# ── the accounting has to add up ──────────────────────────────────────────
def test_the_counts_partition_the_backbone():
    g = genotype_backbone(BACKBONE, _variants([("22", 1_000_000, "AG")]),
                          mask=_mask([(0, 2_500_000)]))
    assert g.n_measured + g.n_derived_hom_ref + g.n_missing == g.n_backbone
    assert g.n_backbone == len(BACKBONE)
    assert len(g.frame) == g.n_genotyped


def test_chr_prefixes_do_not_split_a_position():
    """`chr22` and `22` are the same chromosome. Matching on the raw string
    would leave every position unmatched and silently derive or drop it."""
    g = genotype_backbone(BACKBONE, _variants([("chr22", 1_000_000, "AG")]))
    assert g.n_measured == 1, "chr-prefixed variant failed to match"


def test_a_frame_without_position_columns_raises():
    """Silently treating every row as absent is the failure mode; an
    exception is the only safe response."""
    with pytest.raises(ValueError, match="silently"):
        genotype_backbone(BACKBONE, pd.DataFrame({"genotype": ["AG"]}))


# ── end to end: the thing that was impossible before ──────────────────────
def test_a_variant_only_callset_plus_a_mask_yields_a_real_f_roh():
    """A variant-only WGS callset fed straight to `detect_roh` produces an
    empty frame and F_ROH 0.0000 with no algorithm having run. Resolved
    against a callable mask it produces an actual measurement.
    """
    from risk.roh import detect_roh, was_assessed

    import random
    rng = random.Random(7)
    backbone = [{"chrom": "22", "pos": 10_000_000 + i * 15_000,
                 "ref": "A", "alt": "G", "af": 0.3} for i in range(2000)]
    # Outside the planted run, genotypes follow Hardy-Weinberg at AF 0.3 --
    # 42% het, 9% hom-alt, 49% hom-ref. An all-het background would be
    # unrealistic AND would trip the variant-only guard in `detect_roh`,
    # because a frame that het IS indistinguishable from a variant list.
    rows = []
    for m in backbone:
        if 20_000_000 <= m["pos"] <= 30_000_000:
            continue                      # planted run: no variant rows
        r = rng.random()
        if r < 0.42:
            rows.append(("22", m["pos"], "AG"))
        elif r < 0.51:
            rows.append(("22", m["pos"], "GG"))
        # else hom-ref: absent from a variant-only callset, by construction

    bare = detect_roh(pd.DataFrame(
        [{"chrom": c, "pos": p, "genotype": g} for c, p, g in rows]))

    g = genotype_backbone(backbone, _variants(rows),
                          mask=_mask([(10_000_000, 41_000_000)]))
    dense = detect_roh(g.frame)

    assert g.n_derived_hom_ref > 600, (
        f"the planted run should resolve to derived hom-ref calls, got "
        f"{g.n_derived_hom_ref}")
    assert was_assessed(dense), "ROH still not assessable after densifying"
    assert dense["n_runs"] >= 1, "the planted 10 Mb run was not recovered"
    longest = max(r["length_mb"] for r in dense["runs"])
    assert longest > 8.0, f"planted 10 Mb run came back as {longest:.1f} Mb"
    # And the variant-only input genuinely could not do this.
    assert dense["n_runs"] > bare["n_runs"], (
        "densifying must add signal the variant-only frame did not have")


# ── the refusal that replaces the false negative ──────────────────────────
def test_a_variant_only_frame_is_refused_not_scanned():
    """Before this guard, a variant-only frame with plenty of rows scanned
    cleanly and returned `none_detected` / F_ROH 0.0000 for a genome carrying
    a 10 Mb run. The `scanned_mb <= 0` refusal never fired, because the frame
    was not too small -- it was structurally incapable of showing a run.
    """
    import random
    from risk.roh import detect_roh, was_assessed
    rng = random.Random(7)
    rows = []
    for i in range(2000):
        r = rng.random()
        if r < 0.42:
            rows.append({"chrom": "22", "pos": 10_000_000 + i * 15_000,
                         "genotype": "AG"})
        elif r < 0.51:
            rows.append({"chrom": "22", "pos": 10_000_000 + i * 15_000,
                         "genotype": "GG"})
    res = detect_roh(pd.DataFrame(rows))
    assert not was_assessed(res), "a variant-only frame was scanned as if genotyped"
    assert res["parameters"]["reason"] == "variant_only_callset"
    assert res["context_tier"] == "unavailable"
    assert "not zero" in res["population_context"]
    assert "backbone" in res["population_context"], (
        "the refusal should name the remedy, not just decline")


def test_a_genuinely_genotyped_frame_is_not_refused():
    """Vacuity guard. The threshold is derived (genotyped >= 0.50 hom under
    HWE, variant-only <= 0.33) but a guard that refused real data would be
    worse than the defect it replaces."""
    import random
    from risk.roh import detect_roh, VARIANT_ONLY_HOM_FRACTION
    rng = random.Random(11)
    rows = []
    for i in range(2000):
        r = rng.random()
        gt = "AG" if r < 0.42 else ("GG" if r < 0.51 else "AA")
        rows.append({"chrom": "22", "pos": 10_000_000 + i * 15_000,
                     "genotype": gt})
    res = detect_roh(pd.DataFrame(rows))
    assert res.get("parameters", {}).get("reason") != "variant_only_callset"
    assert VARIANT_ONLY_HOM_FRACTION < 0.50, (
        "the threshold must sit below the Hardy-Weinberg floor for a "
        "genotyped frame, or real data gets refused")
    assert VARIANT_ONLY_HOM_FRACTION > 0.33, (
        "and above the ceiling for a variant-only file, or the defect stays")


def test_a_variant_only_chromosome_hides_inside_a_genotyped_average():
    """The guard must be PER CHROMOSOME.

    A frame assembled from mixed sources -- an array for most of the genome,
    a variant-only merge for one chromosome -- averages out. Measured: chr1
    at 0.667 hom and chr7 at 0.285 give a whole-frame 0.476, which clears a
    genome-wide 0.40 threshold while chr7 remains structurally unable to
    show a run. Each chromosome earns its own place in the denominator.
    """
    import random
    from risk.roh import detect_roh
    rng = random.Random(5)
    rows = [{"chrom": "1", "pos": 1_000_000 + i * 10_000,
             "genotype": "AG" if i % 3 == 0 else "AA"} for i in range(1500)]
    rows += [{"chrom": "7", "pos": 1_000_000 + i * 10_000,
              "genotype": "AG" if rng.random() < 0.7 else "GG"}
             for i in range(1500)]
    res = detect_roh(pd.DataFrame(rows))
    assert res["skipped_variant_only"] == ["7"], (
        "the variant-only chromosome was scanned as if genotyped")
    assert res["denominator_complete"] is False


def test_a_fully_genotyped_frame_reports_a_complete_denominator():
    """Vacuity guard for the test above."""
    from risk.roh import detect_roh
    rows = [{"chrom": "1", "pos": 1_000_000 + i * 10_000,
             "genotype": "AG" if i % 3 == 0 else "AA"} for i in range(1500)]
    res = detect_roh(pd.DataFrame(rows))
    assert res["skipped_variant_only"] == []
    assert res["denominator_complete"] is True
    assert res["scanned_autosomal_mb"] > 0


def test_the_scanned_denominator_is_reported_on_the_normal_path():
    """F_ROH divides by the whole autosome, so a consumer that cannot see how
    much was actually scanned cannot tell a real zero from a thin one."""
    from risk.roh import detect_roh
    rows = [{"chrom": "1", "pos": 1_000_000 + i * 10_000,
             "genotype": "AG" if i % 3 == 0 else "AA"} for i in range(1500)]
    res = detect_roh(pd.DataFrame(rows))
    for key in ("scanned_autosomal_mb", "denominator_complete",
                "skipped_variant_only"):
        assert key in res, f"{key} missing from a normally-scanned result"


def test_the_literal_provenance_labels_match_the_shared_enum():
    """`core/roh_genotypes.py` writes "measured"/"derived" as literals rather
    than importing `core.marker_provenance`, because that module sits inside
    the hormone subsystem's declared boundary with one permitted production
    consumer. The duplication is deliberate; this test is what keeps it
    honest. A test may import what production may not.
    """
    assert _MEASURED == Provenance.MEASURED.value
    assert _DERIVED == Provenance.DERIVED.value


def test_production_does_not_import_the_bounded_module():
    """The boundary is the point. If a later edit reintroduces the import,
    this fails here rather than in the architecture test three files away.
    """
    from pathlib import Path
    src = Path(__file__).resolve().parent.parent.parent / "core" / "roh_genotypes.py"
    text = src.read_text()
    assert "import core.marker_provenance" not in text
    assert "from core.marker_provenance" not in text


# ── genome-wide, against the committed backbone ───────────────────────────
def _autosomal_backbone():
    import sys
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent.parent
    sys.path.insert(0, str(root / "tools"))
    from build_roh_backbone import load_backbone
    out = []
    for c in [str(i) for i in range(1, 23)]:
        out += load_backbone(c)
    return out


def test_the_committed_backbone_covers_every_autosome():
    bb = _autosomal_backbone()
    assert len({m["chrom"] for m in bb}) == 22
    assert len(bb) > 150_000, f"backbone shrank to {len(bb):,} markers"
    assert all(0.10 < m["af"] < 0.90 for m in bb), (
        "a marker outside the declared AF band would be dropped by "
        "bcftools roh without saying so")


def test_a_genome_wide_variant_only_callset_is_refused():
    """The guard must hold at 168k markers, not just in a 2k fixture."""
    import random
    from risk.roh import detect_roh, was_assessed
    bb = _autosomal_backbone()
    rng = random.Random(1)
    rows = []
    for m in bb[::10]:                       # subsample: the ratio is what matters
        p = m["af"]
        r = rng.random()
        if r < 2 * p * (1 - p):
            rows.append({"chrom": m["chrom"], "pos": m["pos"],
                         "genotype": f"{m['ref']}{m['alt']}"})
        elif r < 2 * p * (1 - p) + p * p:
            rows.append({"chrom": m["chrom"], "pos": m["pos"],
                         "genotype": f"{m['alt']}{m['alt']}"})
    res = detect_roh(pd.DataFrame(rows))
    assert not was_assessed(res)
    assert res["parameters"]["reason"] == "variant_only_callset"


def test_a_run_is_split_at_a_centromere_rather_than_asserted_across_it():
    """NOT A DEFECT, and worth pinning so nobody 'fixes' it.

    chr4's centromere leaves a 2.10 Mb gap in the backbone at 49.7-51.8 Mb,
    because the region carries no common SNVs. A 25 Mb homozygous run
    planted across it comes back as two segments of 13.27 and 9.78 Mb.
    Those plus the 2.10 Mb gap account for the whole run. Reporting one
    contiguous 25 Mb segment would assert homozygosity across 2 Mb where
    nothing was genotyped, which is the same claim the variant-only guard
    exists to refuse.
    """
    bb = [m for m in _autosomal_backbone() if m["chrom"] == "4"]
    gaps = [(b["pos"] - a["pos"]) / 1e6 for a, b in zip(bb, bb[1:])]
    big = [g for g in gaps if g > 1.0]
    assert big, "chr4 has no >1 Mb marker gap; the centromere should make one"
    assert max(big) > 2.0, f"largest chr4 gap is only {max(big):.2f} Mb"
    from risk.roh import MAX_GAP_MB
    assert MAX_GAP_MB <= max(big), (
        "the detector would bridge the centromere gap and assert "
        "homozygosity across an ungenotyped region")
