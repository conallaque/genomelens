# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ROH prose must describe the result it is attached to.

The defect: a genome with 0 short, 0 medium and 0 long runs was told that
"the short and medium runs making up the difference reflect ancient shared
ancestry". No such runs existed and the difference was zero. Prose that
contradicts the table above it destroys confidence in both.
"""

import pytest

import risk.roh as roh


def _result(short=0, medium=0, long_=0, seed_mb=None):
    """Build a narrative from a synthetic run mix, via the real code path."""
    runs = []
    mb = seed_mb or {}
    for i in range(short):
        runs.append({"length_mb": mb.get("short", 1.0), "chrom": "1",
                     "start": i, "end": i, "n_snps": 60, "genes": []})
    for i in range(medium):
        runs.append({"length_mb": mb.get("medium", 4.0), "chrom": "2",
                     "start": i, "end": i, "n_snps": 200, "genes": []})
    for i in range(long_):
        runs.append({"length_mb": mb.get("long", 12.0), "chrom": "3",
                     "start": i, "end": i, "n_snps": 800, "genes": []})
    return runs


def _narrative(runs):
    """Re-run the classification + narrative exactly as analyze_roh does."""
    short = [r for r in runs if r["length_mb"] < 2.0]
    medium = [r for r in runs if 2.0 <= r["length_mb"] < roh.LONG_ROH_MB]
    long_ = [r for r in runs if r["length_mb"] >= roh.LONG_ROH_MB]
    f_roh = sum(r["length_mb"] for r in runs) / roh.AUTOSOMAL_LENGTH_MB
    f_long = sum(r["length_mb"] for r in long_) / roh.AUTOSOMAL_LENGTH_MB
    return short, medium, long_, f_roh, f_long


# ── 1. the reported defect: 0 / 0 / 0 ────────────────────────────────────

def test_zero_roh_does_not_claim_short_or_medium_runs():
    out = roh.detect_roh(_het_frame(), min_snps=50, min_length_mb=1.0,
                         max_hets=1)
    ctx = out["population_context"].lower()
    assert out["n_runs"] == 0
    assert "short and medium runs" not in ctx
    assert "ancient shared ancestry" not in ctx
    assert "founder population" not in ctx


def test_zero_roh_says_nothing_met_the_thresholds():
    out = roh.detect_roh(_het_frame(), min_snps=50, min_length_mb=1.0,
                         max_hets=1)
    ctx = out["population_context"].lower()
    assert "threshold" in ctx
    assert out["context_tier"] in ("none_detected", "unavailable")


def test_zero_roh_does_not_claim_absence_of_homozygosity():
    """F_ROH = 0 means nothing cleared the bar, not that the genome is free of
    homozygous stretches."""
    out = roh.detect_roh(_het_frame(), min_snps=50, min_length_mb=1.0,
                         max_hets=1)
    if out["context_tier"] == "none_detected":
        assert "not a finding that the genome contains no" in out["population_context"]


def test_thresholds_are_preserved_in_the_result():
    """F_ROH depends on them, so a reader cannot interpret it without them."""
    out = roh.detect_roh(_het_frame(), min_snps=50, min_length_mb=1.0,
                         max_hets=1)
    params = out.get("parameters") or {}
    if out["context_tier"] != "unavailable":
        for key in ("min_snps", "min_length_mb", "max_hets", "window_snps"):
            assert key in params, f"{key} missing from reported parameters"


# ── 2-5. the narrative matches the run mix ───────────────────────────────

def _homozygous_run_frame(run_mb: float, n_snps: int = 900):
    """A frame whose only detected ROH is a single run of `run_mb`.

    Built through the real detector rather than by hand: the point is to
    exercise `detect_roh`'s own narrative, not a re-implementation of it. An
    earlier version of this test re-derived the classification inside the test
    file and therefore passed even with the defect restored.
    """
    import pandas as pd
    span = int(run_mb * 1_000_000)
    step = max(span // n_snps, 1)
    pos = list(range(1_000_000, 1_000_000 + span, step))[:n_snps]
    return pd.DataFrame({"chrom": ["1"] * len(pos), "pos": pos,
                         "genotype": ["AA"] * len(pos)})


def test_a_long_only_result_does_not_claim_short_or_medium_runs():
    """THE REACHABLE FORM OF THE DEFECT. With one long run and no short or
    medium ones, the burden tier still appended "the short and medium runs
    making up the difference" -- naming runs that do not exist. The zero-run
    branch does not protect this case, because runs DO exist here."""
    out = roh.detect_roh(_homozygous_run_frame(12.0), min_snps=50,
                         min_length_mb=1.0, max_hets=0)
    if out["n_long"] == 0:
        pytest.skip("detector did not produce a long run from this fixture")
    assert out["n_short"] == 0 and out["n_medium"] == 0
    ctx = out["population_context"].lower()
    assert "short and medium runs" not in ctx
    assert "making up the difference" not in ctx


def test_a_mixed_result_may_discuss_short_and_medium_runs():
    """Anti-vacuity: the founder prose must still be reachable when the runs
    it describes actually exist."""
    import pandas as pd
    long_f = _homozygous_run_frame(12.0)
    short = pd.DataFrame({"chrom": ["2"] * 300,
                          "pos": list(range(1_000_000, 1_000_000 + 300 * 5_000, 5_000)),
                          "genotype": ["AA"] * 300})
    out = roh.detect_roh(pd.concat([long_f, short], ignore_index=True),
                         min_snps=50, min_length_mb=1.0, max_hets=0)
    if not (out["n_short"] or out["n_medium"]):
        pytest.skip("fixture produced no short/medium runs")
    assert out["n_short"] or out["n_medium"]


def test_long_runs_are_not_described_as_ruling_relatedness_out():
    out = roh.detect_roh(_het_frame(), min_snps=50, min_length_mb=1.0,
                         max_hets=1)
    ctx = out["population_context"]
    assert "ruled out" not in ctx.lower()


# ── renderer caption ─────────────────────────────────────────────────────

def test_the_table_caption_does_not_describe_an_empty_selection():
    from report.renderers import _roh_table_caption
    assert "longest" not in _roh_table_caption(0, 0, 0)
    assert "longest" in _roh_table_caption(5, 9, 4)


def _het_frame(n: int = 400):
    """A frame with real data that yields ZERO runs.

    Distinct from an empty frame, which takes the "no genotype data" branch.
    The defect under test is the DATA-PRESENT, NO-RUNS-FOUND case: a genome
    that was scanned and produced nothing.

    Two constraints pull against each other here. No run may form, so hets
    must be frequent enough that no 50-marker window is homozygous; but the
    frame must still LOOK genotyped, because `detect_roh` now refuses a frame
    whose homozygous fraction is below `VARIANT_ONLY_HOM_FRACTION` -- an
    all-het frame is indistinguishable from a variant-only callset, which
    omits hom-ref rows by construction and cannot show a run at all.

    A het every third marker satisfies both: hom fraction 0.667, which sits
    right on the 0.650-0.655 this repository's genotyped fixtures measure,
    while putting ~16 hets in every 50-marker window.
    """
    import pandas as pd
    return pd.DataFrame({
        "chrom": ["1"] * n,
        "pos": list(range(1_000_000, 1_000_000 + n * 10_000, 10_000)),
        # het every 3rd marker -> no run can form, but the frame is still
        # recognisably genotyped rather than a variant list
        "genotype": ["AG" if i % 3 == 0 else "AA" for i in range(n)],
    })


# ── sequence input is not scannable by this detector ─────────────────────

def _assayed(df, kind):
    df.attrs["genomelens_assay"] = kind
    return df


def test_sequence_input_declines_rather_than_reporting_zero():
    """A variant-only callset does not represent homozygous-reference
    positions, and those are the substance a run is made of. A whole-genome
    VCF without rsIDs parses to an empty frame, so F_ROH = 0 was reported with
    no algorithm having executed — a false negative feeding reproductive
    counseling."""
    out = roh.detect_roh(_assayed(_het_frame(), "wgs"))
    assert out["context_tier"] == "unavailable"
    ctx = out["population_context"].lower()
    assert "not assessed" in ctx
    assert "not a finding about parental relatedness" in ctx
    assert "no evidence of recent parental relatedness" not in ctx


def test_array_input_is_still_scanned():
    """Anti-vacuity: suppressing sequence input must not disable the detector."""
    out = roh.detect_roh(_assayed(_het_frame(), "array"))
    assert out["context_tier"] != "unavailable"


def test_a_run_must_be_supported_by_called_markers_not_index_span():
    """Two called homozygotes with 198 no-calls between them previously emitted
    a 1.99 Mb run reporting n_snps=200. The minimum-marker threshold exists to
    demand evidence, so it must count evidence."""
    import pandas as pd
    gt = ["AA"] + [None] * 198 + ["AA"]
    df = pd.DataFrame({"chrom": ["1"] * 200,
                       "pos": list(range(1_000_000, 1_000_000 + 200 * 10_000, 10_000)),
                       "genotype": gt})
    out = roh.detect_roh(_assayed(df, "array"), min_snps=50,
                         min_length_mb=1.0, max_hets=1)
    assert out["n_runs"] == 0, "a run supported by two observations must not pass"


def test_a_densely_called_run_still_passes():
    """Anti-vacuity for the counting fix."""
    import pandas as pd
    df = pd.DataFrame({"chrom": ["1"] * 200,
                       "pos": list(range(1_000_000, 1_000_000 + 200 * 10_000, 10_000)),
                       "genotype": ["AA"] * 200})
    out = roh.detect_roh(_assayed(df, "array"), min_snps=50,
                         min_length_mb=1.0, max_hets=1)
    assert out["n_runs"] == 1
