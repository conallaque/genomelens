# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Provenance, orientation and anti-leak guarantees for the hormone pathway.

NO PERSONAL VALUE APPEARS IN THIS FILE. Every number below is invented for
the test. That is not a stylistic preference: a fixture carrying a real
result would make the blind evaluation unreconstructable, and would let the
engine be tuned to an individual without anyone noticing.
"""
from __future__ import annotations

import pathlib
import re
import subprocess

import pytest

from core.marker_provenance import (CLINICAL_ORIGINS, MarkerValue, Provenance,
                                    ProvenanceViolation, partition,
                                    predicted_marker, to_legacy_dict)
from wellness.hormone_genetics import (HormoneVariant, OrientationUnresolved,
                                       Tier, find_hormone_variants)
from wellness.hormone_markers import (classify_provenance, detect_assay_method,
                                      resolve_marker)
from wellness.hormone_reconciliation import detect_patterns, reconcile

REPO = pathlib.Path(__file__).resolve().parents[2]


def _m(cid, val, unit, prov=Provenance.MEASURED, lo=None, hi=None, **kw):
    return MarkerValue(cid, cid, val, unit, prov, reference_low=lo,
                       reference_high=hi, **kw)


# ── §5 alias discovery ───────────────────────────────────────────────────

@pytest.mark.parametrize("label,expect", [
    ("Total Testosterone", "testosterone_total"),
    ("Testosterone, Total", "testosterone_total"),
    ("TESTOSTERONE", "testosterone_total"),
    ("testosterone.", "testosterone_total"),
    ("Free Testosterone", "testosterone_free"),
    ("Free Testosterone(Direct)", "testosterone_free"),
    ("Testosterone Free", "testosterone_free"),
    ("Sex Hormone Binding Globulin (SHBG)", "shbg"),
    ("SHBG", "shbg"),
    ("Estradiol, E2", "estradiol"),
    ("Luteinizing Hormone", "lh"),
    ("Follicle-Stimulating Hormone", "fsh"),
    ("Prolactin", "prolactin"),
    ("DHEA-Sulfate", "dhea_s"),
    ("Vitamin D, 25-OH", None),
    ("", None),
])
def test_alias_resolution(label, expect):
    assert resolve_marker(label) == expect


def test_free_testosterone_beats_the_bare_testosterone_alias():
    """The collision that matters: "free testosterone" contains
    "testosterone", so a shortest-match resolver silently files free T as
    total T and every downstream comparison is against the wrong interval."""
    assert resolve_marker("Free Testosterone, Direct") == "testosterone_free"


# ── §4 / §B content-based provenance ─────────────────────────────────────

def test_an_explicit_declaration_makes_a_value_synthetic():
    p, ev = classify_provenance(
        "The values on this page are SYNTHETIC test inputs and are not part "
        "of the original medical record.")
    assert p is Provenance.SYNTHETIC_TEST_INPUT
    assert "SYNTHETIC" in ev


@pytest.mark.parametrize("context", [
    "Appendix B - additional results",          # position
    "Results                 540      (264-916)",  # no lab header
    "Marker  100  (50-150)",                    # suspiciously round
    "Page 7 of 9",                              # page number
])
def test_appearance_and_position_never_imply_synthetic(context):
    """§B: a value is synthetic when the document SAYS so. Not when it sits
    on an appended page, lacks a familiar header, or looks artificial."""
    assert classify_provenance(context)[0] is Provenance.MEASURED


def test_assay_method_is_preserved_when_stated():
    assert detect_assay_method("Free Testosterone, Equilibrium Dialysis") \
        == "equilibrium dialysis"
    assert detect_assay_method("Free Testosterone (Direct)") == "direct"
    assert detect_assay_method("Free Testosterone") == ""


# ── §C compatibility boundary ────────────────────────────────────────────

def test_the_legacy_projection_requires_an_explicit_allowlist():
    ms = [_m("testosterone_total", 500.0, "ng/dL"),
          _m("crp", 1.0, "mg/L", Provenance.SYNTHETIC_TEST_INPUT)]
    assert to_legacy_dict(ms) == {"testosterone_total": 500.0}
    both = to_legacy_dict(ms, allow=CLINICAL_ORIGINS | {Provenance.SYNTHETIC_TEST_INPUT})
    assert set(both) == {"testosterone_total", "crp"}


def test_unknown_provenance_is_not_promoted_to_measured():
    """§B: absent evidence, origin is UNKNOWN -- and UNKNOWN is excluded
    from clinical projection rather than being treated as a measurement."""
    ms = [_m("shbg", 40.0, "nmol/L", Provenance.UNKNOWN)]
    assert to_legacy_dict(ms) == {}


# ── §F genetics may never become a laboratory value ──────────────────────

def test_a_genetic_prediction_carries_no_number():
    g = predicted_marker("shbg", "higher", source="rsTEST")
    assert g.value is None and g.provenance is Provenance.GENETIC_PREDICTION
    assert any("expected_direction=higher" in n for n in g.notes)


def test_a_genetic_prediction_can_never_be_projected_as_a_value():
    """Illegal under ANY allowlist. Not a policy flag -- a raise."""
    g = predicted_marker("shbg", "higher", source="rsTEST")
    assert to_legacy_dict([g]) == {}
    with pytest.raises(ProvenanceViolation):
        to_legacy_dict([g], allow={Provenance.MEASURED,
                                   Provenance.GENETIC_PREDICTION})


def test_a_missing_marker_cannot_be_filled_from_genotype():
    """Missing SHBG must not become estimated SHBG."""
    ms = [_m("testosterone_total", 500.0, "ng/dL"),
          predicted_marker("shbg", "higher", source="rsTEST")]
    flat = to_legacy_dict(ms)
    assert "shbg" not in flat, "a genotype filled in a missing laboratory value"


def test_missing_values_are_not_filled_with_population_averages():
    import json
    import tempfile
    from wellness import bloodwork as bw
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as fh:
        json.dump({"ldl": 120, "hdl": 55}, fh)
        path = fh.name
    loaded = bw.load_bloodwork(path)
    pathlib.Path(path).unlink()
    for absent in ("testosterone", "shbg", "estradiol"):
        assert absent not in loaded, f"{absent} was invented"


# ── §7 orientation safeguards ────────────────────────────────────────────

def _variant(**kw):
    base = dict(rsid="rsX", gene="G", build="GRCh38", ref="G", alt="A",
                effect_allele="A", trait="serum SHBG", direction="higher",
                tier=Tier.B, studied_sex="male", studied_population="European",
                evidence_type="GWAS", source="fixture")
    base.update(kw)
    return HormoneVariant(**base)


@pytest.mark.parametrize("kw,why", [
    (dict(effect_allele="T"), "effect allele outside REF/ALT"),
    (dict(ref="A", alt="T"), "palindromic A/T"),
    (dict(ref="C", alt="G", effect_allele="C"), "palindromic C/G"),
    (dict(build=""), "no genome build"),
])
def test_unresolvable_orientation_fails_closed(kw, why):
    with pytest.raises(OrientationUnresolved):
        _variant(**kw)


def test_a_no_call_is_not_homozygous_reference():
    """Returning 0 for a no-call would report 'no effect allele' for a locus
    that was never assayed -- a negative result manufactured from absence."""
    v = _variant()
    assert v.dose("AA") == 2 and v.dose("GA") == 1 and v.dose("GG") == 0
    for bad in ("--", "", "NN", "II", "A", "AT"):
        assert v.dose(bad) is None, f"{bad!r} was read as a genotype"


def test_an_unassayed_locus_is_not_reported_as_a_finding():
    import pandas as pd
    df = pd.DataFrame({"genotype": ["AA"]}, index=["rsSOMETHINGELSE"])
    assert find_hormone_variants(df, registry=(_variant(),)) == []


# ── §9 reconciliation ────────────────────────────────────────────────────

_FIND = {"rsid": "rsX", "gene": "SHBG", "trait": "serum SHBG",
         "expected_direction": "higher", "tier": "B",
         "status": "interpreted", "effect_allele_dose": 1}


def test_a_normal_measured_value_is_never_called_discordant():
    """§9's explicit instruction. A population-level directional prior is
    entirely compatible with an in-range individual value, and reporting
    that as discordance would reinterpret a normal result as abnormal."""
    r = reconcile(_FIND, {"shbg": _m("shbg", 40.0, "nmol/L", lo=20.0, hi=60.0)})
    assert r["state"] == "PARTIALLY_CONCORDANT"


def test_an_unmeasured_marker_is_unresolved_not_concordant():
    r = reconcile(_FIND, {})
    assert r["state"] == "UNRESOLVED"
    assert "does NOT establish a value" in r["reason"]


def test_a_synthetic_value_cannot_settle_a_reconciliation():
    r = reconcile(_FIND, {"shbg": _m("shbg", 75.0, "nmol/L",
                                     Provenance.SYNTHETIC_TEST_INPUT,
                                     lo=20.0, hi=60.0)})
    assert r["state"] == "UNRESOLVED"


def test_zero_effect_alleles_predicts_nothing():
    r = reconcile({**_FIND, "effect_allele_dose": 0}, {})
    assert r["state"] == "INSUFFICIENT_EVIDENCE"


def test_no_source_range_means_unresolved_not_normal():
    """§H: without the laboratory's own interval, high/low is not
    establishable and must not default to 'within range'."""
    r = reconcile(_FIND, {"shbg": _m("shbg", 40.0, "nmol/L")})
    assert r["state"] == "UNRESOLVED"


# ── §10 patterns ─────────────────────────────────────────────────────────

def test_normal_total_with_low_free_is_detected_and_flags_missing_shbg():
    pats = detect_patterns({
        "testosterone_total": _m("testosterone_total", 500.0, "ng/dL",
                                 lo=264.0, hi=916.0),
        "testosterone_free": _m("testosterone_free", 4.0, "pg/mL",
                                lo=8.7, hi=25.1)})
    names = {p["pattern"] for p in pats}
    assert "total_normal_free_low" in names
    assert "binding_protein_not_measured" in names
    hit = next(p for p in pats if p["pattern"] == "total_normal_free_low")
    assert "shbg" in hit["missing_information"]
    assert hit["confidence"] == "low"


def test_no_pattern_is_invented_from_an_empty_panel():
    assert detect_patterns({}) == []


# ── §19 / §A anti-leak and filename independence ─────────────────────────

_PERSONAL_SHAPES = (
    re.compile(r"\b[A-Z]{4}\d{4}\b"),                       # provider sample-id shape
    re.compile(r"\d+x-WGS|Sequencing_com", re.IGNORECASE),     # provider genome file name
    re.compile(r"\b[A-Z][a-z]+[A-Z][a-z]+-[A-Z0-9]{6,}"),       # Name-ID file-name prefix
)


def _local_personal_tokens() -> list[str]:
    """Real personal file names stay out of the repository. An operator may list them, one per
    line, in the untracked `<git common dir>/info/personal-tokens`; they are then checked too."""
    try:
        common = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--path-format=absolute",
                                 "--git-common-dir"], capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return []
    path = pathlib.Path(common, "info", "personal-tokens")
    if not path.is_file():
        return []
    return [t.strip() for t in path.read_text().splitlines() if t.strip() and not t.startswith("#")]


def test_the_personal_shapes_are_not_vacuous():
    assert _PERSONAL_SHAPES[0].search("ABCD1234")
    assert _PERSONAL_SHAPES[1].search("sample-30x-WGS-Sequencing_com.vcf.gz")
    assert _PERSONAL_SHAPES[2].search("JaneDoe-ABC123XYZ.vcf.gz")


def test_production_logic_does_not_branch_on_a_filename_or_a_person():
    """§A: the personal filename is an opaque path. Nothing may key on it."""
    tokens = _local_personal_tokens()
    for mod in ("core/marker_provenance.py", "wellness/hormone_markers.py",
                "wellness/hormone_genetics.py",
                "wellness/hormone_reconciliation.py"):
        text = (REPO / mod).read_text()
        for rx in _PERSONAL_SHAPES:
            m = rx.search(text)
            assert not m, f"{mod} carries a personal-identifier-shaped literal {m.group(0)!r}"
        for token in tokens:
            assert token not in text, f"{mod} references a listed personal token"


def test_the_same_content_under_a_different_name_classifies_identically():
    """§A: renaming the input must not change the analytical result."""
    body = ("Testosterone, Total    500 ng/dL   (264-916)\n"
            "These values are SYNTHETIC test inputs.")
    a = classify_provenance(body)
    b = classify_provenance(body)     # identical content, notional rename
    assert a == b
    # and a name-shaped string in the text changes nothing
    c = classify_provenance(body + "\nFile: LAB_PANEL_EXAMPLE.pdf")
    assert c[0] is a[0]


def test_partition_reports_what_the_analysis_is_standing_on():
    ms = [_m("testosterone_total", 500.0, "ng/dL"),
          _m("crp", 1.0, "mg/L", Provenance.SYNTHETIC_TEST_INPUT),
          predicted_marker("shbg", "higher", source="rsX")]
    p = partition(ms)
    assert p["measured"] == ["testosterone_total"]
    assert p["synthetic_test_input"] == ["crp"]
    assert p["genetic_prediction"] == ["shbg"]


# ── §M the mixed-provenance document ─────────────────────────────────────

_MEASURED_PAGE = (
    "COMPREHENSIVE PANEL\n"
    "Testosterone, Total    512  ng/dL   (264-916)\n"
    "SHBG                    38  nmol/L  (16-55)\n")

_SYNTHETIC_PAGE = (
    "APPENDIX\n"
    "The following are SYNTHETIC test inputs and are NOT A MEASURED "
    "LABORATORY RESULT.\n"
    "Estradiol               29  pg/mL   (7.6-42.6)\n"
    "Prolactin               11  ng/mL   (4.0-15.2)\n")


def _by_id(rows):
    return {r.canonical_id: r for r in rows}


def test_identical_looking_tables_are_separated_by_their_declarations():
    """Both pages carry the same shape of numeric table. Only one says it
    is synthetic, and that sentence is the entire basis for the split."""
    from wellness.hormone_markers import classify_document
    rows = _by_id(classify_document([_MEASURED_PAGE, _SYNTHETIC_PAGE],
                                    source_file="a.pdf"))
    assert rows["testosterone_total"].provenance is Provenance.MEASURED
    assert rows["shbg"].provenance is Provenance.MEASURED
    assert rows["estradiol"].provenance is Provenance.SYNTHETIC_TEST_INPUT
    assert rows["prolactin"].provenance is Provenance.SYNTHETIC_TEST_INPUT
    assert "SYNTHETIC" in rows["estradiol"].provenance_evidence


@pytest.mark.parametrize("name", ["a.pdf", "LAB_PANEL_EXAMPLE.pdf",
                                  "patient_smith_2026.pdf", ""])
def test_renaming_the_file_changes_nothing(name):
    from wellness.hormone_markers import classify_document
    rows = _by_id(classify_document([_MEASURED_PAGE, _SYNTHETIC_PAGE],
                                    source_file=name))
    assert rows["testosterone_total"].provenance is Provenance.MEASURED
    assert rows["estradiol"].provenance is Provenance.SYNTHETIC_TEST_INPUT


def test_reordering_the_pages_changes_nothing():
    """Provenance follows the declaration, not the position. Putting the
    synthetic page first must not contaminate the measured one."""
    from wellness.hormone_markers import classify_document
    fwd = _by_id(classify_document([_MEASURED_PAGE, _SYNTHETIC_PAGE]))
    rev = _by_id(classify_document([_SYNTHETIC_PAGE, _MEASURED_PAGE]))
    for cid in ("testosterone_total", "shbg", "estradiol", "prolactin"):
        assert fwd[cid].provenance is rev[cid].provenance


def test_changing_values_and_ranges_changes_nothing_about_provenance():
    from wellness.hormone_markers import classify_document
    altered = _SYNTHETIC_PAGE.replace("29", "9999").replace("(7.6-42.6)", "(1-2)")
    rows = _by_id(classify_document([_MEASURED_PAGE, altered]))
    assert rows["estradiol"].provenance is Provenance.SYNTHETIC_TEST_INPUT
    assert rows["testosterone_total"].provenance is Provenance.MEASURED


def test_the_synthetic_page_cannot_reach_a_clinical_projection():
    from wellness.hormone_markers import classify_document
    rows = classify_document([_MEASURED_PAGE, _SYNTHETIC_PAGE])
    flat = to_legacy_dict(rows)
    assert set(flat) == {"testosterone_total", "shbg"}
    assert "estradiol" not in flat and "prolactin" not in flat


def test_the_source_reference_interval_is_kept_not_overwritten():
    """§H: the laboratory's own interval is authoritative."""
    from wellness.hormone_markers import classify_document
    rows = _by_id(classify_document([_MEASURED_PAGE]))
    tt = rows["testosterone_total"]
    assert (tt.reference_low, tt.reference_high) == (264.0, 916.0)
    assert tt.laboratory_status() == "within_source_range"


# ── §D PhenoAge provenance policy ────────────────────────────────────────

# Round, invented numbers. These are provenance tests -- what matters is
# WHERE a value came from, never what it is -- so the panel is deliberately
# fictional rather than anything resembling a real draw.
_PA = {"albumin": 4.0, "creatinine": 1.0, "fasting_glucose": 100, "crp": 2.0,
       "lymphocyte_pct": 30, "mcv": 90, "rdw": 14.0, "alp": 80, "wbc": 6.0}


def _panel(overrides=None, drop=()):
    o = overrides or {}
    return {k: _m(k, v, "", o.get(k, Provenance.MEASURED))
            for k, v in _PA.items() if k not in drop}


def test_phenoage_from_measured_inputs_is_reported_as_measured():
    from wellness.phenoage_provenance import PHENOAGE_MEASURED, phenoage_with_provenance
    r = phenoage_with_provenance(_panel(), 40)
    assert r["status"] == PHENOAGE_MEASURED
    assert r["synthetic_input_dependent"] is False
    assert all(i["provenance"] == "measured" for i in r["inputs"])


def test_phenoage_touched_by_a_synthetic_input_is_never_a_biological_age():
    """§D: it may be computed to exercise the pipeline. It may not be shown
    as a measurement of this person."""
    from wellness.phenoage_provenance import PHENOAGE_TEST_MODE, phenoage_with_provenance
    r = phenoage_with_provenance(
        _panel({"crp": Provenance.SYNTHETIC_TEST_INPUT}), 40)
    assert r["status"] == PHENOAGE_TEST_MODE
    assert r["synthetic_input_dependent"] is True
    assert r["synthetic_inputs"] == ["crp"]
    assert "SYNTHETIC_INPUT_DEPENDENT" in r["note"]
    assert r["phenotypic_age"] is not None      # computed, but flagged


def test_a_missing_input_yields_unavailable_not_an_estimate():
    from wellness.phenoage_provenance import PHENOAGE_UNAVAILABLE, phenoage_with_provenance
    r = phenoage_with_provenance(_panel(drop=("rdw",)), 40)
    assert r["status"] == PHENOAGE_UNAVAILABLE
    assert r["phenotypic_age"] is None and "rdw" in r["missing_inputs"]


def test_unknown_provenance_does_not_silently_feed_phenoage():
    from wellness.phenoage_provenance import PHENOAGE_UNAVAILABLE, phenoage_with_provenance
    r = phenoage_with_provenance(_panel({"crp": Provenance.UNKNOWN}), 40)
    assert r["status"] == PHENOAGE_UNAVAILABLE


def test_no_hormone_or_genotype_can_enter_the_levine_calculation():
    """§2 / §E: the input set is exactly Levine's nine plus age."""
    from wellness.phenoage_provenance import PHENOAGE_INPUTS
    ids = {cid for cid, _ in PHENOAGE_INPUTS}
    assert len(ids) == 9
    for banned in ("testosterone_total", "testosterone_free", "shbg",
                   "estradiol", "lh", "fsh", "prolactin", "dhea_s"):
        assert banned not in ids
    # and adding a hormone to the panel must not change the number
    from wellness.phenoage_provenance import phenoage_with_provenance
    base = phenoage_with_provenance(_panel(), 40)["phenotypic_age"]
    withT = dict(_panel())
    withT["testosterone_total"] = _m("testosterone_total", 500.0, "ng/dL")
    assert phenoage_with_provenance(withT, 40)["phenotypic_age"] == base


# ── §11 endocrine context is qualitative only ────────────────────────────

def test_endocrine_context_emits_no_adjusted_age():
    from wellness.endocrine_context import endocrine_context
    from wellness.phenoage_provenance import phenoage_with_provenance
    pa = phenoage_with_provenance(_panel(), 40)
    ctx = endocrine_context(pa, {"measured_markers": ["testosterone_total"],
                                 "notable_findings": [], "reconciliations": []})
    assert set(ctx) == {"status", "interpretation", "supporting_evidence",
                        "limitations"}
    blob = repr(ctx).lower()
    for banned in ("adjusted_phenoage", "adjusted_age", "hormone_bonus",
                   "corrected_age"):
        assert banned not in blob


def test_endocrine_context_reports_insufficient_when_nothing_is_measured():
    from wellness.endocrine_context import (INSUFFICIENT_INFORMATION,
                                            endocrine_context)
    from wellness.phenoage_provenance import phenoage_with_provenance
    pa = phenoage_with_provenance(_panel(), 40)
    ctx = endocrine_context(pa, {"measured_markers": []})
    assert ctx["status"] == INSUFFICIENT_INFORMATION
