# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2D6 per-variant consumer text must not state a metabolizer phenotype that one variant cannot establish.

The per-SNP entries are shown whenever the variant is carried, in one copy or two. A single *4 copy is not a poor metabolizer
(the phenotype is the sum over both copies, and copy number is often not visible), so the static text may name the allele's
function but must leave the phenotype to the CYP2D6 summary. Found on the public GIAB HG002 benchmark, called intermediate
metabolizer while the *4 text said "you may be a CYP2D6 poor metabolizer"."""
import json
import pathlib
import re

DB = json.loads((pathlib.Path(__file__).resolve().parents[2] / "data" / "snp_database.json").read_text())
CYP2D6 = {k: v for k, v in DB.items() if isinstance(v, dict) and v.get("gene") == "CYP2D6"}
PHENOTYPE_CLAIM = re.compile(r"\byou (may be|are) an? (cyp2d6 )?(poor|ultrarapid|intermediate) metabolizer", re.I)


def test_no_cyp2d6_variant_text_assigns_a_phenotype():
    assert CYP2D6, "CYP2D6 entries expected in the SNP database"
    for rsid, e in CYP2D6.items():
        text = " ".join(str(e.get(f, "")) for f in ("name", "summary", "recommendation"))
        assert not PHENOTYPE_CLAIM.search(text), rsid


def test_the_star4_text_names_the_allele_and_defers_to_both_copies():
    e = DB["rs3892097"]
    assert "poor metabolizer" not in e["name"].lower()
    rec = e["recommendation"].lower()
    assert "no-function" in rec and "both copies" in rec and "copy number" in rec
