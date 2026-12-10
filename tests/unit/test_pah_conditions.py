# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""R3 (Welch et al., Genet Med 2023;25:100925, PMID 37422716): the pulmonary arterial hypertension (PAH) conditions of gene detection, on SYNTHETIC genotypes -- NOT A REAL PERSON.

Two conditions: `pah` (nine dominant genes ClinGen rates Definitive: BMPR2, GDF2, SMAD9, SOX17, ATP13A3, CAV1, KCNK3, KDR, TBX4) and `pah_eif2ak4` (recessive pulmonary veno-occlusive disease). ACVRL1 and ENG are read under
HHT (their rule text says PAH is a rare complication); the Moderate genes (ABCC8, GGCX, TET2), the Limited ones and the Disputed ones (SMAD4, BMPR1A, NOTCH3 ...) are not read as PAH. Every variant is taken out of the vendored ClinVar
snapshots, so the coordinates are the snapshot's own."""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from risk.clinical_variants import is_pathogenic_sig
from risk.gene_detection.clinvar_snapshot import load_snapshot
from risk.gene_detection.detect import PATHOGENIC_MIN_STARS, plp_counts, resolve_text
from tests.unit.test_gene_detection_conditions import REG, _ids, _run, _vcf

ROOT = Path(__file__).resolve().parents[2]
PAH, PVOD = REG["conditions"]["pah"], REG["conditions"]["pah_eif2ak4"]
DEFINITIVE_PAH_GENES = {"BMPR2", "GDF2", "SMAD9", "SOX17", "ATP13A3", "CAV1", "KCNK3", "KDR", "TBX4"}


def _plp(gene: str, needle: str = "", *, only: str | None = None, not_pos=()):
    """A single-base ClinVar record of the gene that is pathogenic or likely pathogenic at two or more review stars and whose conditions contain `needle` (or, with `only`, are exactly that one condition)."""
    def conditions(r):
        return [c.strip().lower() for c in re.split(r"[|;]", r.conditions) if c.strip()]
    return next(r for r in load_snapshot(gene).records()
                if r.stars >= PATHOGENIC_MIN_STARS and is_pathogenic_sig(r.significance) and r.pos not in not_pos and len(r.ref) == 1 and len(r.alt) == 1
                and ((only is not None and conditions(r) == [only]) or (only is None and needle in r.conditions.lower())))


def _n_plp(gene: str) -> int:
    return sum(1 for r in load_snapshot(gene).records() if r.stars >= PATHOGENIC_MIN_STARS and is_pathogenic_sig(r.significance))


def _sub(tmp_path, name: str):
    d = tmp_path / name
    d.mkdir()
    return d


# ── what the conditions are, and what they are not ──────────────────────────────────────────────────────────────────────────────
def test_the_pah_conditions_read_the_twelve_definitive_genes_apart_from_acvrl1_and_eng_and_nothing_else():
    assert set(PAH.genes) == DEFINITIVE_PAH_GENES and PVOD.genes == ("EIF2AK4",)
    for c in (PAH, PVOD):
        assert c.validity == "DEFINITIVE" and c.rules_only and c.deletions_not_assessed and c.kind == "mendelian" and c.section != "urologic"
    assert not ({"ACVRL1", "ENG"} & set(PAH.genes))                                     # read once, under HHT, whose rule text says PAH is a rare complication
    assert {"ACVRL1", "ENG"} <= set(REG["conditions"]["hht"].genes)
    assert PAH.inheritance.startswith("autosomal dominant") and PVOD.inheritance == "autosomal recessive"


def test_genes_the_review_rates_moderate_limited_or_disputed_are_never_read_as_pah():
    not_read = {"ABCC8", "GGCX", "TET2", "AQP1", "BMP10", "FBLN2", "KLF2", "KLK1", "PDGFD", "BMPR1A", "BMPR1B", "NOTCH3", "SMAD1", "SMAD4", "TOPBP1"}
    assert not (not_read & (set(PAH.genes) | set(PVOD.genes)))
    for c in (PAH, PVOD):
        for r in c.genotype_rules:                                                        # no reading names a disputed gene as a PAH cause
            assert not (re.findall(r"\b(SMAD4|BMPR1A|BMPR1B|NOTCH3|SMAD1)\b", r["text"] + r["title"] + r["headline"])), (c.id, r["id"])
    hht = REG["conditions"]["hht"]
    smad4 = next(r for r in hht.genotype_rules if r["id"] == "hht_plp_smad4")
    assert "pulmonary arterial hypertension" not in smad4["text"].lower() and "PAH" not in smad4["text"]      # SMAD4 keeps its HHT and juvenile polyposis meaning, with no PAH claim
    blind = " ".join(b["text"] for b in PAH.blind_spots)
    assert "Disputed" in blind and "does not change what SMAD4 and BMPR1A mean" in blind and "Moderate" in blind


def test_germline_tet2_stays_apart_from_the_clonal_hematopoiesis_scan():
    assert "TET2" not in PAH.genes and "TET2" not in REG["transcripts"]                  # no germline reading of TET2 as PAH exists to be confused with CHIP
    chip = json.loads((ROOT / "data" / "chip" / "chip_drivers.json").read_text(encoding="utf-8"))
    assert "TET2" in chip["genes"]                                                         # the somatic driver stays in the CHIP scan
    assert "CHIP" in " ".join(b["text"] for b in PAH.blind_spots) and "never as PAH" in " ".join(b["text"] for b in PAH.blind_spots)


def test_every_pah_reading_cites_the_clingen_review_and_the_finding_carries_a_labeled_cost():
    for c in (PAH, PVOD):
        assert "Cost: about $" in c.description                                                      # RC7 D-A-208 (was "Cost: unpriced")
        for r in c.genotype_rules:
            assert "37422716" in r["pmids"] and "Welch" in r["text"], (c.id, r["id"])
            if r["counts_as_detected"]:
                assert "unpriced" not in json.dumps(r).lower(), (c.id, r["id"])          # coordinator 12-03: the stale "Cost: unpriced" clause is removed; the cost line stands
        for b in c.blind_spots:
            assert b["pmids"] == ["37422716"]
    assert "BMPR2 18, GDF2 18, SMAD9 14.1, SOX17 13.3, ATP13A3 13, TBX4 13, KDR 12.5, CAV1 12, KCNK3 12" in PAH.description       # the paper's total scores, Tables 1 and 2
    assert "total score 12.5" in PVOD.description and "13 PVOD families" in PVOD.description
    assert PAH.frequency["pmids"] == ["37422716"] and "70% to 80%" in PAH.frequency["text"] and "10% to 20%" in PAH.frequency["text"]


def test_the_listed_variant_counts_in_the_blind_spots_are_the_snapshots_own():
    # RC7 D-A-206: the registry holds placeholders; with no screening table the release and the counts are the snapshots' own
    rel = load_snapshot("BMPR2").release_date
    counts = plp_counts([*DEFINITIVE_PAH_GENES, "EIF2AK4"], None)
    said = next(resolve_text(b["text"], rel, counts) for b in PAH.blind_spots if "ClinVar release used" in b["text"])
    pvod_said = " ".join(resolve_text(b["text"], rel, counts) for b in PVOD.blind_spots)
    for gene, n in re.findall(r"\b([A-Z0-9]{3,7}) (\d+)\b", said.split(f"in the ClinVar release used ({rel})")[1].split("A result with nothing found")[0]):
        if gene in DEFINITIVE_PAH_GENES:
            assert _n_plp(gene) == int(n), (gene, n)
    assert {g: _n_plp(g) for g in DEFINITIVE_PAH_GENES} == {"BMPR2": 83, "TBX4": 15, "SMAD9": 6, "GDF2": 5, "SOX17": 2, "ATP13A3": 2, "KCNK3": 1, "CAV1": 0, "KDR": 0}
    assert "CAV1 and KDR none" in said and _n_plp("EIF2AK4") == 8
    assert "EIF2AK4 has 8 such variants" in pvod_said


# ── the dominant genes ──────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_a_pathogenic_bmpr2_variant_is_a_pah_finding_and_never_an_eif2ak4_one(tmp_path):
    named = _plp("BMPR2", "pulmonary hypertension, primary, 1")
    c = _run(_vcf(tmp_path, (named, "0/1")), "pah", "female")
    assert _ids(c) == ["pah_plp_bmpr2"] and c["status"] == "genotype_detected" and "BMPR2 variant linked to pulmonary arterial hypertension" in c["genotype_findings"][0]["headline"]
    # a BMPR2 variant is never an EIF2AK4 reading and an EIF2AK4 variant is never a PAH reading
    assert _ids(_run(_vcf(_sub(tmp_path, "x"), (named, "0/1")), "pah_eif2ak4", "female")) == []
    ei = _plp("EIF2AK4", "hemangiomatosis")
    assert _ids(_run(_vcf(_sub(tmp_path, "y"), (ei, "0/1")), "pah", "female")) == []


def test_the_other_dominant_genes_read_their_pah_labeled_variants(tmp_path):
    c = _run(_vcf(tmp_path, (_plp("GDF2", "pulmonary arterial hypertension"), "0/1")), "pah", "female")
    assert _ids(c) == ["pah_plp_other"] and c["status"] == "genotype_detected"
    assert _ids(_run(_vcf(_sub(tmp_path, "s"), (_plp("SOX17", "pulmonary hypertension, primary, 7"), "0/1")), "pah", "female")) == ["pah_plp_other"]
    for gene, needle in (("SMAD9", "pulmonary hypertension, primary, 2"), ("ATP13A3", "pulmonary arterial hypertension"), ("KCNK3", "pulmonary hypertension, primary, 4")):
        d = _sub(tmp_path, gene)
        assert _ids(_run(_vcf(d, (_plp(gene, needle), "0/1")), "pah", "male")) == ["pah_plp_other"], gene


def test_the_trait_filters_keep_another_disease_label_from_becoming_a_pah_finding():
    """The snapshot has no single-base variant filed ONLY under the other disease's label, so the filters are checked on the condition strings ClinVar uses."""
    from risk.gene_detection.detect import _trait_ok
    other = PAH.genotype_rules[1]["requires"][0]                       # GDF2, SMAD9, SOX17, ATP13A3, CAV1, KCNK3, KDR: an explicit label is needed
    bmpr2 = PAH.genotype_rules[0]["requires"][0]                       # BMPR2: almost every pathogenic variant of the gene is PAH, so an unlabeled one counts too
    def ok(req, text):
        return _trait_ok(req, {"clinvar": {"conditions": text}})
    for label in ("Telangiectasia, hereditary hemorrhagic, type 5", "Vesicoureteral reflux 3", "not provided", "Type 2 diabetes mellitus", "Berardinelli-Seip congenital lipodystrophy type 3"):
        assert not ok(other, label), label
    for label in ("Pulmonary arterial hypertension", "Pulmonary hypertension, primary, 7", "Heritable pulmonary arterial hypertension", "GDF2-related vasculopathy", "SOX17-related disorder"):
        assert ok(other, label), label
    assert ok(other, "Vesicoureteral reflux 3|Pulmonary hypertension, primary, 7")        # a record that carries the PAH label among others still counts
    assert ok(bmpr2, "not provided") and ok(bmpr2, "BMPR2-related disorder") and ok(bmpr2, "Pulmonary venoocclusive disease 1")
    assert not ok(bmpr2, "Type 2 diabetes mellitus")


def test_a_pathogenic_tbx4_variant_names_small_patella_syndrome_and_pah(tmp_path):
    for needle in ("pulmonary hypertension, primary, 1", "coxopodopatellar"):
        d = _sub(tmp_path, needle[:5])
        c = _run(_vcf(d, (_plp("TBX4", needle), "0/1")), "pah", "female")
        assert _ids(c) == ["pah_plp_tbx4"] and "small patella syndrome" in c["genotype_findings"][0]["headline"], needle


# ── EIF2AK4, recessive ──────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_eif2ak4_two_copies_two_variants_and_one_copy(tmp_path):
    first = _plp("EIF2AK4", "hemangiomatosis")
    hom = _run(_vcf(tmp_path, (first, "1/1")), "pah_eif2ak4", "female")
    assert _ids(hom) == ["pah_eif2ak4_homozygous"] and hom["status"] == "genotype_detected"
    one = _run(_vcf(_sub(tmp_path, "c"), (first, "0/1")), "pah_eif2ak4", "female")
    assert _ids(one) == ["pah_eif2ak4_carrier"] and one["status"] == "carrier_detected"
    second = _plp("EIF2AK4", "hemangiomatosis", not_pos=(first.pos,))
    two = _run(_vcf(_sub(tmp_path, "b"), (first, "0/1"), (second, "0/1")), "pah_eif2ak4", "female")
    assert _ids(two) == ["pah_eif2ak4_biallelic"] and two["genotype_findings"][0]["phase"]["relation"] == "unknown"      # a plain file cannot say which copy each is on


@pytest.mark.parametrize("cid", ["pah", "pah_eif2ak4"])
def test_a_clean_file_is_never_called_none_detected_because_deletions_are_not_read(tmp_path, cid):
    c = _run(_vcf(tmp_path, (_plp("BMPR2", "pulmonary hypertension, primary, 1"), "0/0")), cid, "female")
    assert _ids(c) == [] and c["status"] != "genotype_detected"
    assert c["deletions_not_assessed"] is True
