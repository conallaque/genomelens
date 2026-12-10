# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P1.5 (2026-12-01): the ClinGen gene-disease validity sync (tools/builders/build_clingen_validity.py, data/clingen/, risk/gene_detection/clingen_validity.py). Offline: the committed snapshot and
small synthetic inputs only."""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from core import provenance_labels as PL
from risk.gene_detection import clingen_validity as CV
from tools.builders import build_clingen_validity as B

ROOT = Path(__file__).resolve().parents[2]
DOC = json.loads(B.OUT.read_text(encoding="utf-8"))
CONDS = json.loads(B.CONDITIONS.read_text(encoding="utf-8"))["conditions"]


def test_the_committed_matches_follow_from_the_committed_rows():
    assert B.check() == 0


def test_the_snapshot_names_its_download():
    p = DOC["provenance"]
    assert p["url"] == B.URL and p["license"].startswith("CC0") and re.fullmatch(r"[0-9a-f]{64}", p["sha256"]) and p["bytes"] > 100_000
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", p["file_created"]) and p["rows_kept"] == len(DOC["rows"]) and p["rows_in_file"] >= p["rows_kept"]


def test_the_provenance_carries_what_the_ground_truth_checks_read():
    """One shared ClinGen file (agreed with Lane E, 2026-12-01): tools/audit/ground_truth.py reads these fields, and its --fetch only reports drift, never rewrites the file."""
    p = DOC["provenance"]
    assert {"source", "release", "retrieved", "license", "attribution", "scope", "builder"} <= set(p) and p["license"] == "CC0 1.0 (ClinGen curated content)"
    (f,) = p["files"]
    assert (f["url"], f["bytes"], f["sha256"]) == (B.URL, p["bytes"], p["sha256"]) and f["file"] and f["retrieved"]
    by_gene = {r["gene"] for r in DOC["rows"]}
    assert all({"mondo", "classification", "moi", "date"} <= set(r) for r in DOC["rows"])
    assert {g for c in CONDS.values() for g in c["genes"] if any(m["state"] != "not_curated" for m in [DOC["matches"][k][g] for k in DOC["matches"] if g in DOC["matches"][k]])} <= by_gene


def test_every_gene_the_registry_prints_has_a_clingen_state():
    """The guard: a classification, or an explicit not-curated state with its reason, for every (condition, gene)."""
    for cid, c in CONDS.items():
        got = DOC["matches"][cid]
        assert set(got) == set(c["genes"]), cid
        for g, m in got.items():
            assert m["state"] in B.STATES, (cid, g)
            if m["state"] == "matched":
                assert m["classification"] in B.CLASSES and m["mondo"].startswith("MONDO:") and m["how"], (cid, g)
            else:
                assert m["classification"] is None and m["why"], (cid, g)
    hand = json.loads(B.CONDITION_MONDO.read_text(encoding="utf-8"))["conditions"]
    assert {k for k in CONDS if not k.startswith("uro_")} == set(hand)


def test_no_printed_pair_is_disputed_refuted_or_without_a_known_relationship_in_this_sync():
    """Such a pair needs the coordinator's review (data/clingen/reviewed_changes.json) before the sync is written."""
    neg = [(c, g) for c, gs in DOC["matches"].items() for g, m in gs.items() if m.get("classification") in B.NEGATIVE]
    reviewed = {(r["condition"], r["gene"]) for r in json.loads(B.REVIEWED.read_text(encoding="utf-8"))["changes"]}
    assert set(neg) <= reviewed


@pytest.mark.parametrize("cid,gene,cls,how", [
    ("lynch", "MLH1", "Definitive", "same MONDO ID"),
    ("mody", "GCK", "Definitive", "ClinGen curated an ancestor of this disease"),
    ("fh", "LDLR", "Definitive", "ClinGen curated a descendant (a subtype) of this disease"),
    ("ttr_v142i", "TTR", "Definitive", "obsolete ClinGen ID that MONDO replaces with this disease"),
    ("hbb_sickle", "HBB", "Definitive", "accepted by name (see condition_mondo.json)"),
])
def test_each_way_a_match_is_made(cid, gene, cls, how):
    m = DOC["matches"][cid][gene]
    assert (m["state"], m["classification"], m["how"]) == ("matched", cls, how)


def test_a_sibling_or_other_disease_is_never_a_match():
    """TNNT2 is curated for dilated cardiomyopathy (Definitive) and has no hypertrophic cardiomyopathy row; PAX2 is curated for FSGS7, not renal coloboma."""
    t = DOC["matches"]["hcm"]["TNNT2"]
    assert t["state"] == "not_curated_for_this_disease" and any("dilated cardiomyopathy" in x for x in t["other_curations"])
    assert DOC["matches"]["dcm_ttn"]["TNNT2"]["state"] == "matched"
    assert DOC["matches"]["uro_pax2_rcs"]["PAX2"]["state"] == "not_curated_for_this_disease"
    assert DOC["matches"]["uro_pax2_fsgs7"]["PAX2"]["classification"] == "Definitive"


CSV = '''"CLINGEN GENE DISEASE VALIDITY CURATIONS","","","","","","","","",""
"FILE CREATED: 2026-12-01","","","","","","","","",""
"+++","+++","+++","+++","+++","+++","+++","+++","+++","+++"
"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI","SOP","CLASSIFICATION","ONLINE REPORT","CLASSIFICATION DATE","GCEP"
"+++","+++","+++","+++","+++","+++","+++","+++","+++","+++"
"GENEA","HGNC:1","disease x","MONDO:1","AD","SOP10","Definitive","https://example/a","2024-01-02T00:00:00.000Z","Panel 1"
"GENEA","HGNC:1","disease x","MONDO:1","AD","SOP11","Moderate","https://example/b","2025-03-04T00:00:00.000Z","Panel 2"
"GENEA","HGNC:1","sibling y","MONDO:3","AD","SOP10","Strong","https://example/c","2024-01-02T00:00:00.000Z","Panel 1"
'''


def test_the_parser_reads_the_download_format_and_skips_the_rule_lines():
    created, rows = B.parse_csv("﻿" + CSV)
    assert created == "2026-12-01" and len(rows) == 3 and rows[0]["date"] == "2024-01-02" and rows[0]["hgnc"] == "HGNC:1"


def test_two_panels_on_one_pair_take_the_latest_and_list_the_other():
    _c, rows = B.parse_csv(CSV)
    rel = {"MONDO:1": {"ancestors": [], "descendants": [], "replaced_by_this": []}}
    m = B.match({"mondo": "MONDO:1", "also_accept": []}, "GENEA", "HGNC:1", rows, rel)
    assert m["classification"] == "Moderate" and m["date"] == "2025-03-04" and len(m["also"]) == 1
    sib = B.match({"mondo": "MONDO:2", "also_accept": []}, "GENEA", "HGNC:1", rows, {"MONDO:2": {"ancestors": [], "descendants": [], "replaced_by_this": []}})
    assert sib["state"] == "not_curated_for_this_disease" and len(sib["other_curations"]) == 3
    assert B.match({"mondo": "MONDO:1", "also_accept": []}, "GENEB", "HGNC:9", rows, rel)["state"] == "not_curated"


def test_the_gate_stops_on_a_downgrade_a_negative_class_a_lost_curation_or_a_tier_move_until_reviewed():
    conds = {"x": {"validity": ""}, "uro_y": {"validity": "MODERATE"}}
    old = {"x": {"G1": {"state": "matched", "classification": "Definitive"}, "G2": {"state": "matched", "classification": "Moderate"},
                 "G3": {"state": "matched", "classification": "Strong"}},
           "uro_y": {"G4": {"state": "matched", "classification": "Moderate"}}}
    new = {"x": {"G1": {"state": "matched", "classification": "Disputed"}, "G2": {"state": "matched", "classification": "Definitive"},
                 "G3": {"state": "not_curated", "classification": None}},
           "uro_y": {"G4": {"state": "matched", "classification": "Limited"}}}
    chs = {(c["condition"], c["gene"]): c for c in B.changes(old, new, conds)}
    assert chs[("x", "G1")]["kind"] == "downgrade" and chs[("x", "G1")]["negative"] and chs[("x", "G1")]["needs_review"]
    assert chs[("x", "G2")]["kind"] == "upgrade" and not chs[("x", "G2")]["needs_review"]
    assert chs[("x", "G3")]["kind"] == "curation_lost" and chs[("x", "G3")]["needs_review"]
    assert chs[("uro_y", "G4")]["tier_move"] and chs[("uro_y", "G4")]["needs_review"]
    stop = B.unreviewed(list(chs.values()), {"changes": [{"condition": "x", "gene": "G1", "to": "Disputed"}]})
    assert {(c["condition"], c["gene"]) for c in stop} == {("x", "G3"), ("uro_y", "G4")}


def test_the_first_sync_compares_with_the_grade_each_condition_states():
    """A urologic grade that rests on another source (GenCC, the dossier) and has no ClinGen row is reported, not stopped on."""
    chs = B.changes({}, {"uro_y": {"G": {"state": "not_curated", "classification": None}}}, {"uro_y": {"validity": "STRONG"}})
    assert chs[0]["kind"] == "stated_elsewhere_not_in_clingen" and not chs[0]["needs_review"]


def test_the_detector_carries_each_genes_state_with_its_label_and_citation():
    got = CV.for_condition("lynch", ("MLH1", "PMS2"))
    assert got["MLH1"]["classification"] == "Definitive" and got["MLH1"]["label"] == PL.PUBLISHED and "ClinGen" in got["MLH1"]["citation"]
    assert CV.for_condition("not_a_condition", ("X",))["X"]["state"] == "not_synced"


def test_no_gene_clingen_curates_is_labeled_not_curated():
    """`not_curated` only for a gene with no row anywhere in the download (by symbol or HGNC ID), which the builder checks against the whole file (`genes_without_rows`)."""
    absent = set(DOC["provenance"]["genes_without_rows"])
    nc = {g for gs in DOC["matches"].values() for g, m in gs.items() if m["state"] == "not_curated"}
    assert nc <= absent
    assert not absent & {r["gene"] for r in DOC["rows"]}


def test_every_urologic_record_gene_has_its_clingen_rows():
    """The urologic records' clingen_status lines are checked against this file (tools/audit/ground_truth.py), including records that are not conditions of the registry (FLCN, VHL, FH ...)
    and the compiled table's genes (ROBO2, whose record is kept outside records.json)."""
    import glob
    kept = {r["gene"] for r in DOC["rows"]}
    absent = set(DOC["provenance"]["genes_without_rows"])
    recs = [rec for f in glob.glob(str(ROOT / "docs" / "research" / "urologic" / "dossiers" / "*" / "records.json")) for rec in json.loads(Path(f).read_text(encoding="utf-8"))]
    assert B.evidence_genes() - {r["gene"] for r in recs} <= kept | absent        # a gene of the compiled table kept outside records.json (ROBO2) too
    for rec in recs:
        g = rec["gene"]
        if " " in g:
            continue
        assert g in kept or g in absent, g
        if g in absent:
            assert str(rec.get("clingen_status") or "").lower().startswith(("not curated", "none", "no ")), (g, rec.get("clingen_status"))
