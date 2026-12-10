# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every PGS card scores the trait it is labeled with (RC7 D-A-400 / R-03, 2026-12-02).

THE DEFECT. Four PGS Catalog IDs printed under another trait's card: PGS000019 (coronary artery disease) as "Schizophrenia", PGS000020
(type 2 diabetes) as "Inflammatory Bowel Disease" (tiered HIGH CONFIDENCE), PGS000038 (stroke) as "Rheumatoid Arthritis", PGS000314
(C-reactive protein) as "Chronic Kidney Disease". The true trait was already in data/provenance/pgs_licenses.json; nothing compared it.
"""
from __future__ import annotations

import ast
import re
from pathlib import Path

from risk import pgs_catalog as P
from risk import pgs_quality as Q
from risk.pgs_quality import merged_scores   # the shared file plus every RC8 batch's own pgs_licenses_<batch>.json

ROOT = Path(__file__).resolve().parents[2]
LIC = merged_scores("pgs_licenses")


def test_every_card_label_is_its_scores_catalog_trait():
    for slug, info in P.CONDITIONS.items():
        assert Q.label_trait_mismatch(info["pgs_id"], info["label"]) is None, (slug, info["pgs_id"], LIC[info["pgs_id"]]["trait"])


def test_the_four_mismatched_ids_are_gone_or_relabeled():
    ids = {i["pgs_id"]: i["label"] for i in P.CONDITIONS.values()}
    assert "PGS000019" not in ids and "PGS000020" not in ids
    assert ids["PGS000314"].startswith("C-Reactive Protein") and ids["PGS000038"].startswith("Stroke")
    assert not {"schizophrenia", "inflammatory_bowel_disease", "rheumatoid_arthritis", "chronic_kidney_disease"} & set(P.CONDITIONS)


def test_the_guard_refuses_a_label_that_is_not_the_trait():
    assert "Coronary artery disease score" in Q.label_trait_mismatch("PGS000019", "Schizophrenia")


def test_setup_downloads_the_same_scores_and_names_their_real_papers():
    tree = ast.parse((ROOT / "setup.py").read_text())
    node = next(n for n in ast.walk(tree) if isinstance(n, ast.AnnAssign) and getattr(n.target, "id", "") == "PGS_CONDITIONS")
    setup = ast.literal_eval(node.value)
    assert {k: v["pgs_id"] for k, v in setup.items()} == {k: v["pgs_id"] for k, v in P.CONDITIONS.items()}
    for v in setup.values():
        author = LIC[v["pgs_id"]]["publication"].split()[0]
        assert re.search(rf"\b{re.escape(author)}\b", v["description"]), (v["pgs_id"], v["description"])
