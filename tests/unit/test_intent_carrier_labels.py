# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A carrier row is read under the carrier panel's own variant label at a multiallelic site (ledger E-057; D-P3-19).

THE DEFECT. The intent resolver (`tools/builders/resolve_multiallelic_intent.py`) decides which ALT a curated row means by matching the row's NAME against each ALT's own ClinVar record
("G542X" against `p.Gly542Ter`), and it read that name only from `data/snp_database.json`. Of the 45 carrier and carrier-coordinate rows the panel labels, ten had no entry there and so no name at all (among them CFTR G542X, W1282X and
N1303K, whose evidence step therefore answered "no evidence for a row with no name") and 16 carried that table's wording instead of the panel's, one of them for a different variant: snp_database
names rs5030849 "IVS12+1G>A" (a splice name) where the carrier panel says R261Q (the missense p.Arg261Gln), so the resolver asked ClinVar's records for a splice change this ALT does not make. The panel
declared all four `identity_verified` while the table that is supposed to back that declaration said INTENT_UNKNOWN / IDENTITY_PARTIAL, one table contradicting the other.

THE FIX. A carrier row, and the carrier-coordinate row for the same entry, is read under the panel's own label for the variant (`core.carrier_variants`). The four sites now resolve, each to the ALT the
panel stores and the coordinate table gives, by the nomenclature of that ALT's own ClinVar record. No row became a mismatch, so the change found no wrong allele: the panel's four letters were right.

WHAT STAYS UNRESOLVED, ON PURPOSE. HBB HbS and HbC (labeled "Glu6Val" and "Glu6Lys") and ACADM K304E are written in the legacy numbering of the mature protein (the initiator methionine, or the
mitochondrial leader peptide, is not counted), while ClinVar's HGVS names count from the translation start (p.Glu7Val, p.Glu7Lys, p.Lys329Glu). A label and a record that name different positions
cannot be matched by their text, and a table of "this gene's legacy offset" would be external knowledge the resolver has never used (the CYP2C19 *2 rule says the same): they fail closed.

The shipped tables only; no genome is read, no genotype is used.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

from core.carrier_variants import CARRIER_VARIANTS

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "data" / "multiallelic_intent.tsv"

CARRIER_SOURCES = ("carrier", "carrier_coordinates")
LABELS = {e["rsid"]: str(e.get("variant") or "") for e in CARRIER_VARIANTS if e.get("rsid")}

#: (rsID, gene, the panel's label, the stored and coordinate allele, the protein change ClinVar names for it)
NOW_RESOLVED = [
    ("rs113993959", "CFTR", "G542X", "T", "p.Gly542Ter"),
    ("rs77010898", "CFTR", "W1282X", "A", "p.Trp1282Ter"),
    ("rs80034486", "CFTR", "N1303K", "G", "p.Asn1303Lys"),
    ("rs5030849", "PAH", "R261Q", "T", "p.Arg261Gln"),
]
#: legacy mature-protein numbering in the label, translation-start numbering in ClinVar: (rsID, gene, label, ClinVar's protein change for the stored allele)
LEGACY_NUMBERING = [
    ("rs334", "HBB", "HbS (Glu6Val)", "p.Glu7Val"),
    ("rs33930165", "HBB", "HbC (Glu6Lys)", "p.Glu7Lys"),
    ("rs77931234", "ACADM", "K304E", "p.Lys329Glu"),
]


def _rows(*sources):
    with open(TABLE, newline="") as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["source"] in sources]


def _row(source, rsid):
    hit = [r for r in _rows(source) if r["rsid"] == rsid]
    assert len(hit) == 1, (source, rsid, len(hit))
    return hit[0]


def _position(text):
    m = re.search(r"(\d+)", text)
    assert m, text
    return int(m.group(1))


def test_the_panels_labels_are_one_per_rsid_so_a_label_cannot_be_the_wrong_entrys():
    """The premise of reading a row under `LABELS[rsid]`: no rsID has two labels on the panel."""
    with_rsid = [e for e in CARRIER_VARIANTS if e.get("rsid")]
    assert len(with_rsid) >= 40, "the premise: the carrier panel still holds its entries (49 when this was written)"
    assert len(with_rsid) == len({e["rsid"] for e in with_rsid})


def test_every_carrier_row_with_a_panel_label_is_named_by_it():
    """Before: 10 of these rows carried no name, 16 carried another table's wording, and rs5030849's was a different variant's name."""
    named = [r for r in _rows(*CARRIER_SOURCES) if LABELS.get(r["rsid"])]
    assert len(named) >= 40, len(named)
    for r in named:
        assert r["variant_name"] == LABELS[r["rsid"]], (r["source"], r["rsid"], r["variant_name"], LABELS[r["rsid"]])


@pytest.mark.parametrize("source, field", [("carrier", "pathogenic_allele"), ("carrier_coordinates", "alt")])
@pytest.mark.parametrize("rsid, gene, label, allele, protein", NOW_RESOLVED)
def test_the_four_snv_carrier_sites_resolve_to_the_allele_the_panel_stores(source, field, rsid, gene, label, allele, protein):
    r = _row(source, rsid)
    assert (r["gene"], r["field"], r["variant_name"]) == (gene, field, label)
    assert r["stored_allele"] == allele and r["intended_alt"] == allele, "the resolver found the stored allele to be the intended one"
    assert r["intent_basis"] == "clinvar_per_alt_protein_name" and r["confidence"] == "HIGH"
    assert r["hgvs_p_for_intended"] == protein == r["hgvs_p_for_stored"]
    assert r["clinvar_vid_for_intended"].isdigit(), "the record that names this protein change at this ALT"
    assert (r["intent_status"], r["identity_status"]) == ("INTENT_CONFIRMED", "IDENTITY_VERIFIED")


def test_the_panels_pah_entry_is_the_missense_the_panel_calls_it_not_a_splice_name():
    """rs5030849 is p.Arg261Gln (c.782G>A); the other table's name for the same rsID is a splice name, which demands a coding change this ALT does not make."""
    for source in CARRIER_SOURCES:
        r = _row(source, "rs5030849")
        assert r["variant_name"] == "R261Q" and "IVS" not in r["variant_name"], source


@pytest.mark.parametrize("rsid, gene, label, protein", LEGACY_NUMBERING)
def test_a_label_in_legacy_numbering_stays_unresolved_and_the_positions_show_why(rsid, gene, label, protein):
    r = _row("carrier", rsid)
    assert (r["gene"], r["variant_name"]) == (gene, label)
    assert r["hgvs_p_for_stored"] == protein
    assert _position(label) != _position(protein), "the label and ClinVar's name count the protein from different starts: that is why text cannot match them"
    assert (r["intent_status"], r["identity_status"], r["intended_alt"]) == ("INTENT_UNKNOWN", "IDENTITY_PARTIAL", ""), "fail closed: an unproven allele is never declared verified"


def test_reading_the_panels_label_found_no_wrong_allele():
    """The ledger's question was whether any newly named row would become a mismatch (a real defect). None did."""
    mismatched = [(r["source"], r["rsid"]) for r in _rows(*CARRIER_SOURCES) if r["intent_status"] == "INTENT_MISMATCH"]
    assert mismatched == []
