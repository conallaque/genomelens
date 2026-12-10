# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P1.3 (2026-11-30): the GBA1, HBA2 and PMS2 readers in the report (risk/hard_gene_readings.py, pipeline/read_scans.py::run_hard_gene_scans, report/pages/read_scans.py).

SYNTHETIC alignments only (built from each pair's own site table by tests/unit/test_paralog_pooled.py::make_alignment). Pinned here: every reading carries one provenance label and its basis; a no-call
shows an estimate between two whole numbers with its weights, never a bare refusal; an unreadable alignment, a GRCh37 alignment and a failed reader say so; PMS2's standing limit shows every time; the
limits quote the validation records' own counts; a finding names its confirmation test and fee, which is never a replaced assay.
"""
from __future__ import annotations

import json
import math
import pathlib
import statistics
from types import SimpleNamespace

import pytest

from core import gba_reads as G
from core import hba_reads as H
from core import paralog_pooled as P
from core import pms2_reads as M
from core import provenance_labels as PL
from econ.pathways import read_scan_value as V
from econ.pathways.testing import test_substitution as TS
from pipeline import read_scans as RS
from report.pages.read_scans import render_read_scans_section
from risk import hard_gene_readings as R
from risk import read_findings as RF

pysam = pytest.importorskip("pysam")
from tests.unit.test_paralog_pooled import make_alignment  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[2]
PAIRS = {"GBA": P.load_pair(G.PAIR_KEY), "HBA": P.load_pair(H.PAIR_KEY), "PMS2": P.load_pair(M.PAIR_KEY)}
MODS = {"GBA": G, "HBA": H, "PMS2": M}


def _call(tmp_path: pathlib.Path, key: str, **kw):
    pair = PAIRS[key]
    return MODS[key].interpret(P.read_pair(make_alignment(tmp_path / f"{key}.bam", pair, **kw), pair))


def _entry(tmp_path, key, **kw) -> dict:
    """One reader's entry as the pipeline makes it: interpreted, then priced (`price_read_findings` puts the confirmation's fee on, the pipeline layer's job)."""
    (g,) = RS.price_read_findings({"available": True, "hard_genes": R.build(**{key.lower(): _call(tmp_path, key, **kw)})})["hard_genes"]["genes"]
    return g


def test_normal_readings_are_labeled_calculated_with_their_basis_and_carry_no_finding(tmp_path):
    for key, kw in (("GBA", {"depth": 60.0}), ("HBA", {}), ("PMS2", {})):
        g = _entry(tmp_path, key, **kw)
        assert g["status"] == "called" and g["label"] == PL.CALCULATED_FROM_PUBLISHED, key
        assert "sites where GRCh38" in g["basis"] and g["record"] in g["basis"]
        assert not g["findings"] and g["confirmation"] is None
    assert _entry(tmp_path, "HBA")["reading"].startswith("4 copies of the alpha-globin gene unit")


def test_pms2_always_carries_the_exon_12_to_15_limit_once_and_apart_from_the_statements(tmp_path):
    g = _entry(tmp_path, "PMS2")
    assert g["standing_note"] == M.AMBIGUOUS_NOTE and M.AMBIGUOUS_NOTE not in g["statements"]
    html = render_read_scans_section(RF.build(None, None, None, pms2_scan=_call(tmp_path, "PMS2")))
    assert html.count("PMS2 exons 12 to 15 cannot be read by short reads") == 1


def test_a_no_call_is_an_estimate_between_two_whole_numbers_never_a_bare_refusal(tmp_path):
    g = _entry(tmp_path, "HBA", c_gene=1.5, c_par=2.0)
    assert g["status"] == "no_call" and g["label"] == PL.ESTIMATED and g["flag"] == R.ESTIMATE_FLAG
    (e,) = [x for x in g["estimates"] if x["quantity"] == "copies of the alpha-globin gene unit"]
    assert e["upper"] == e["lower"] + 1 and e["lower"] <= e["estimate"] <= e["upper"]
    assert math.isclose(e["p_lower"] + e["p_upper"], 1.0, abs_tol=1e-3)
    assert math.isclose(e["expected"], e["lower"] * e["p_lower"] + e["upper"] * e["p_upper"], abs_tol=0.01)
    assert R.READERS["HBA"]["record"] in g["basis"] and "no population prior" in g["basis"]
    assert "weights from the depth alone" in g["basis"] and "did not settle on one whole number" in g["basis"]
    assert g["reading"].startswith("about ") and f"between {e['lower']}" in g["reading"]
    assert any("not a negative result" in s for s in g["statements"])
    assert g["confirmation"]["cpt"] == "81257"


def test_the_weights_are_the_normal_likelihood_at_the_panel_spread():
    e = R.between_whole_numbers(4.47, 0.208)
    w4, w5 = math.exp(-((0.47 / 0.208) ** 2) / 2), math.exp(-((0.53 / 0.208) ** 2) / 2)
    assert math.isclose(e["p_lower"], w4 / (w4 + w5), abs_tol=1e-3) and (e["lower"], e["upper"]) == (4, 5)
    assert R.between_whole_numbers(2.0, 0.1)["p_lower"] == 1.0


def test_the_panel_spread_is_read_from_the_validation_record_not_typed():
    rec = json.loads((ROOT / R.READERS["HBA"]["record"]).read_text())
    vals = [s["total_copies_estimate"] for s in rec["per_sample"] if s.get("total_copies_estimate") is not None]
    m = statistics.median(vals)
    sd, n = R.panel_spread("HBA", "total_copies_estimate")
    assert n == len(vals) == 52 and math.isclose(sd, 1.4826 * statistics.median(abs(v - m) for v in vals), abs_tol=1e-3)
    assert 0.18 < sd < 0.24                    # docs/HARD_GENE_CALLERS.md: the depth over 1.7 kb has a spread of about 0.2 copies


@pytest.mark.parametrize("key", ["GBA", "HBA", "PMS2"])
def test_the_limits_quote_the_validation_records_counts(key):
    s = json.loads((ROOT / R.READERS[key]["record"]).read_text())["summary"]
    lim = R._limits(key)
    assert f"{s['genomes_read']} public 1000 Genomes" in lim["covers"][0] and f"{s['called']} called, {s['no_call']} no-call" in lim["covers"][0]
    assert lim["does_not_cover"]
    if key == "PMS2":
        assert any("No public truth exists for this locus" in t for t in lim["does_not_cover"]) and len(lim["covers"]) == 1
    if key == "HBA":
        assert any("not confirmed" in t for t in lim["does_not_cover"])
    if key == "GBA":
        assert any("sensitivity for a gene conversion is not shown" in t for t in lim["does_not_cover"])


def test_three_alpha_globin_copies_are_a_finding_with_its_confirmation_and_a_no_model_value_entry(tmp_path):
    rf = RS.price_read_findings(RF.build(None, None, None, hba_scan=_call(tmp_path, "HBA", c_gene=1, c_par=2)))
    (g,) = rf["hard_genes"]["genes"]
    assert g["findings"] == ["3 copies of the alpha-globin gene unit"]
    assert g["confirmation"]["cpt"] == "81257" and g["confirmation"]["rate_usd"] == 102.26
    (v,) = [e for e in V.value_read_findings(rf)["entries"] if e["scan"] == "hard_genes"]
    assert v["state"] == V.pv.NO_MODEL_YET and v["projected_value"] is None and v["gene"] == "HBA2"


def test_a_missing_pms2_copy_and_a_supported_l444p_name_their_confirmation(tmp_path):
    assert _entry(tmp_path, "PMS2", c_gene=1, c_par=2)["confirmation"]["cpt"] == "81319"
    idx = next(i for i, s in enumerate(PAIRS["GBA"].sites) if s.site_id == G.L444P_SITE_ID)
    g = _entry(tmp_path, "GBA", depth=80.0, convert={idx: 1})
    assert "a shift at c.1448 (L444P)" in g["findings"] and g["confirmation"]["cpt"] == "81251"


def test_a_weak_l444p_shift_is_estimated_from_the_fraction():
    e = R._l444p_estimate({"status": "possible", "fraction": 0.40, "expected_fraction": 0.50, "expected_if_one_gba1_copy_carries_it": 0.25, "reads": 120})
    assert e["copies"] == 0.4 and "0.40 from 120 reads" in e["basis"]
    assert R._l444p_estimate({"status": "not_supported"}) is None


def test_the_confirmation_codes_are_never_claimed_as_replaced_assays():
    codes = set(TS.HARD_GENE_CONFIRM_CPT.values())
    assert codes.isdisjoint(t.cpt for t in TS.SUBSTITUTED_TESTS)
    assert codes <= set(TS.read_assay_rates()["codes"])


def _args(bam="x.bam"):
    return SimpleNamespace(bam=bam, reference=None)


def test_an_unknown_build_is_not_read_and_says_why(monkeypatch):
    def boom(*a, **k):
        raise AssertionError("a reader ran on an alignment of unknown build")
    for mod, fn in ((G, "call_gba"), (H, "call_hba"), (M, "call_pms2")):
        monkeypatch.setattr(mod, fn, boom)
    out = RS.run_hard_gene_scans(_args(), SimpleNamespace(build="unknown"), lambda _m: None)
    assert {k: c.status for k, c in out.items()} == {"gba_scan": "not_assessed", "hba_scan": "not_assessed", "pms2_scan": "not_assessed"}
    assert all("could not be read from its header" in c.reason for c in out.values())
    html = render_read_scans_section(RF.build(None, None, None, out["gba_scan"], out["hba_scan"], out["pms2_scan"]))
    assert html.count(R.NOT_READ_WORDS) == 3 and "prov-label" not in html


def test_a_grch37_alignment_is_read_with_the_lifted_site_tables(monkeypatch, tmp_path):
    seen = {}
    def mk(name):
        c = _call(tmp_path, name)
        def f(*a, **k):
            seen[name] = k.get("build")
            return c
        return f
    for mod, fn, nm in ((G, "call_gba", "GBA"), (H, "call_hba", "HBA"), (M, "call_pms2", "PMS2")):
        monkeypatch.setattr(mod, fn, mk(nm))
    out = RS.run_hard_gene_scans(_args(), SimpleNamespace(build="grch37"), lambda _m: None)
    assert seen == {"GBA": "grch37", "HBA": "grch37", "PMS2": "grch37"} and all(c.status == "called" for c in out.values())


def test_a_grch37_reader_with_no_lifted_table_is_labeled_not_run_never_read_at_grch38_positions(monkeypatch):
    def nope(*a, **k):
        raise KeyError("GBA1_GBAP1")
    monkeypatch.setattr(G, "call_gba", nope)
    out = RS.run_hard_gene_scans(_args(), SimpleNamespace(build="grch37"), lambda _m: None)
    assert out["gba_scan"].status == "not_assessed" and "no GRCh37 site table" in out["gba_scan"].reason


def test_the_grch37_site_tables_are_lifted_and_never_the_grch38_positions():
    from core import paralog_pooled as P
    for key in ("GBA1_GBAP1", "HBA2_HBA1", "PMS2_PMS2CL"):
        a, b = P.load_pair(key), P.load_pair(key, build="grch37")
        assert b.reference_build == "GRCh37" and a.reference_build == "GRCh38"
        assert 0 < len(b.sites) <= len(a.sites) and b.gene_window != a.gene_window
        assert {s.gene_pos for s in b.sites}.isdisjoint({s.gene_pos for s in a.sites})
    import pytest
    with pytest.raises(KeyError):
        P.load_pair("GBA1_GBAP1", build="hg19-unknown")


def test_a_failed_reader_is_not_assessed_and_the_others_still_run(monkeypatch, tmp_path):
    hba = _call(tmp_path, "HBA")
    def boom(*a, **k):
        raise RuntimeError("synthetic failure")
    monkeypatch.setattr(G, "call_gba", boom)
    monkeypatch.setattr(H, "call_hba", lambda *a, **k: hba)
    monkeypatch.setattr(M, "call_pms2", lambda *a, **k: _call(tmp_path, "PMS2"))
    logs: list[str] = []
    out = RS.run_hard_gene_scans(_args(), SimpleNamespace(build="grch38"), logs.append)
    assert out["gba_scan"].status == "not_assessed" and "RuntimeError" in out["gba_scan"].reason
    assert out["hba_scan"] is hba and out["pms2_scan"].status == "called"
    assert any("WARNING: the GBA1 and GBAP1 reader failed" in m for m in logs)


def test_run_read_scans_carries_the_readers_into_the_report(monkeypatch, tmp_path):
    for name in ("run_repeat_scan", "run_mito_scan", "run_chip_scan", "run_smn_scan"):
        monkeypatch.setattr(RS, name, lambda *a, **k: None)
    calls = {"GBA": _call(tmp_path, "GBA", depth=60.0), "HBA": _call(tmp_path, "HBA", c_gene=1.5, c_par=2.0), "PMS2": _call(tmp_path, "PMS2")}
    monkeypatch.setattr(G, "call_gba", lambda *a, **k: calls["GBA"])
    monkeypatch.setattr(H, "call_hba", lambda *a, **k: calls["HBA"])
    monkeypatch.setattr(M, "call_pms2", lambda *a, **k: calls["PMS2"])
    scans = RS.run_read_scans(_args(), SimpleNamespace(build="grch38"), lambda _m: None)
    rf = RS.price_read_findings(RF.build(scans["repeat_scan"], scans["mito_scan"], scans["chip_scan"], scans["gba_scan"], scans["hba_scan"], scans["pms2_scan"]))
    assert rf["available"] and [g["key"] for g in rf["hard_genes"]["genes"]] == ["GBA", "HBA", "PMS2"]
    html = render_read_scans_section(rf, V.value_read_findings(rf))
    for key in ("GBA", "HBA", "PMS2"):
        assert f'data-hard-gene="{key}"' in html
    # one Estimated is the reader's own no-call estimate; the other is the pediatric registry's value for alpha-thalassemia shown beside the HBA finding (RC9 M-03)
    assert html.count('data-prov="computed"') == 2 and html.count('data-prov="estimated"') == 2 and html.count('data-prov="published"') == 1
    assert "the screen&#x27;s reading is not yet entered in it" in html
    assert "estimated: copy number between whole numbers" in html and "Does not cover: No public truth exists for this locus" in html
    assert "genes beside a pseudogene" in html and "Medicare laboratory fee <b>$102.26</b>" in html
    assert 'data-prov="published"' in html and "Clinical Laboratory Fee Schedule" in html


def test_a_result_without_the_hard_genes_renders_as_before():
    """A run whose readers did not run (or a result built before P1.3) shows no hard-gene block and the section's old heading."""
    rf = {"available": True, "repeats": {"available": False, "reason": "x"}, "mito": {"available": False, "reason": "x"}, "chip": {"available": False, "reason": "x"},
          "hard_genes": {"available": False, "genes": []}}
    html = render_read_scans_section(rf)
    assert "data-hard-gene" not in html and "genes beside a pseudogene" not in html
    assert "<h2>From your reads: repeat expansions, mitochondrial DNA, clonal hematopoiesis</h2>" in html


def test_an_alpha_globin_no_call_between_four_and_five_asks_the_duplication_question(tmp_path):
    """Three of the panel's four HBA no-calls (NA19625 4.47, HG01112 4.46, HG01113 4.39) sit between four and five copies: an extra copy, so the duplication test, not the deletion test."""
    g = _entry(tmp_path, "HBA", c_gene=2.5, c_par=2.0)
    assert g["status"] == "no_call"
    e = g["estimates"][0]
    assert e["lower"] >= 4 and g["confirmation"]["cpt"] == "81269"


def test_a_finding_points_to_what_the_program_prices_and_invents_no_number(tmp_path):
    rf = RF.build(None, None, None, pms2_scan=_call(tmp_path, "PMS2", c_gene=1, c_par=2))
    (v,) = [e for e in V.value_read_findings(rf)["entries"] if e["scan"] == "hard_genes"]
    assert "Lynch syndrome row" in v["pointer"] and "PMID 35809086" in v["pointer"] and v["projected_value"] is None
    assert "no known intervention" in R.MODEL_POINTERS["GBA"]


def test_the_hard_gene_entries_pass_into_the_payloads_projected_values_and_add_nothing_to_its_total(tmp_path):
    from report.payload import _projected_values
    rf = RS.price_read_findings(RF.build(None, None, None, hba_scan=_call(tmp_path, "HBA", c_gene=1, c_par=2), pms2_scan=_call(tmp_path, "PMS2", c_gene=1, c_par=2)))
    values = V.value_read_findings(rf)
    base = _projected_values({"findings_with_economics": []}, {})
    withr = _projected_values({"findings_with_economics": []}, {}, read_scan_values=values)
    hg = [e for e in withr["entries"] if e.get("scan") == "hard_genes"]
    assert len(hg) == 2 and all(e["state"] == V.pv.NO_MODEL_YET for e in hg)
    assert withr["total"] == base["total"]
    json.dumps(withr)                          # the payload is serialized as JSON


def test_the_interpretation_layer_names_the_test_and_the_pipeline_prices_it(tmp_path):
    """risk/ may not import econ/ (the layer ratchet): the reading says which test confirms it, and price_read_findings looks up the fee."""
    (g,) = R.build(hba=_call(tmp_path, "HBA", c_gene=1, c_par=2))["genes"]
    assert g["confirm_kind"] == "hba" and g["confirmation"] is None
    src = (ROOT / "risk" / "hard_gene_readings.py").read_text()
    assert "from econ" not in src and "import econ" not in src


def test_the_gba_and_hba_pointers_do_not_say_no_model_exists_where_the_registry_has_one_m03_m04():
    """RC9 M-03 / M-04: the pointers said "no GenomeLens model" / "no fitted parameter, so there is no model" for GBA and HBA while the pediatric registry
    computes a value for a child (ped081, ped030). They say what exists, that it is shown labeled, and what is not yet entered."""
    from risk.hard_gene_readings import MODEL_POINTERS
    assert "ped081" in MODEL_POINTERS["GBA"] and "ped030" in MODEL_POINTERS["HBA"]
    assert "no GenomeLens model prices" not in MODEL_POINTERS["HBA"] and "there is no GenomeLens model to enter it in" not in MODEL_POINTERS["GBA"]
    assert "not yet entered" in MODEL_POINTERS["HBA"] and "labeled as an estimate" in MODEL_POINTERS["GBA"]
