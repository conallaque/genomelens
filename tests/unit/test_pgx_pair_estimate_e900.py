# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The most likely pair is named, from published frequencies, when the genome's own evidence leaves several (ledger E-900, 2026-12-05; owner: "okay add guessing rule"). SYNTHETIC genomes; no real person.

Evidence first: a defining site or phasing that separates the pairs never reaches the estimate. The estimate is labeled Estimated, keeps every pair listed, says whether the phenotype could differ, and changes no recommendation text.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from pgx import core
from pgx import definition_calls as C
from pgx import pair_estimate as E

pytest.importorskip("pysam")


def test_the_common_pair_beats_the_rare_one_and_the_share_is_stated():
    got = E.estimate("CYP2C19", ["*1/*2", "*2/*35"], {"*1/*2": "Intermediate Metabolizer", "*2/*35": "Intermediate Metabolizer"}, superpopulation="EUR", combine=False)
    assert got["pair"] == "*1/*2" and got["share"] > 0.95 and got["confidence"] == "Moderate" and got["label"] == "Estimated"
    assert "Most likely pair (estimated from allele frequencies): *1/*2" in got["statement"] and "Same phenotype either way (Intermediate Metabolizer)" in got["statement"]
    assert "CPIC allele frequency tables (retrieved" in got["statement"] and "European" in got["statement"]


def test_a_different_phenotype_among_the_candidates_is_flagged():
    got = E.estimate("TPMT", ["*1/*3A", "*3B/*3C"], {"*1/*3A": "Intermediate Metabolizer", "*3B/*3C": "Poor Metabolizer"}, superpopulation="EUR", combine=False)
    assert got["phenotypes_differ"] is True and "Phenotype could be Intermediate Metabolizer or Poor Metabolizer; confirm with a targeted test." in got["statement"]
    assert got["pair"] == "*1/*3A"                                         # *3A is far commoner than the *3B and *3C pair on one copy each


def test_no_ancestry_call_uses_the_average_over_all_groups_and_says_so():
    got = E.estimate("CYP2C19", ["*1/*2", "*2/*35"], {}, superpopulation=None, combine=False)
    assert got["groups"] == "all" and "no ancestry call" in got["statement"]


def test_an_allele_with_no_published_frequency_in_the_group_falls_back_and_says_so():
    # CPIC publishes no SLCO1B1 frequency for Latino: the average over its groups stands in for it, named in the statement
    got = E.estimate("SLCO1B1", ["*1/*15", "*5/*37"], {}, superpopulation="AMR", combine=False)
    assert got is not None and "no published frequency in that group" in got["statement"]


def test_an_allele_with_no_frequency_at_all_names_nothing():
    assert E.estimate("TPMT", ["*1/*3A", "*3B/*notanallele"], {}, superpopulation="EUR", combine=False) is None
    assert E.estimate("NOSUCHGENE", ["a/b", "c/d"], {}, superpopulation="EUR", combine=False) is None


def test_a_tie_names_nothing(monkeypatch):
    fake = {"genes": {"G": {"*1": {"frequency": {"European": 0.5}}, "*2": {"frequency": {"European": 0.25}}, "*3": {"frequency": {"European": 0.25}}}}, "provenance": {"retrieved": "x"}}
    monkeypatch.setattr(E, "_table", lambda: fake)
    got = E.estimate("G", ["*1/*2", "*1/*3"], {}, superpopulation="EUR", combine=False)
    assert got["pair"] is None and got["tie"] is True and "equally likely" in got["statement"]


def test_single_variants_with_no_linkage_information_are_equally_likely_and_nothing_is_named(monkeypatch):
    """Two variants on separate copies or together on one are equally likely when each is independent (no phased haplotype table): no pair is named, and the statement says why."""
    monkeypatch.setattr(E, "_haplotypes", lambda gene: {})
    got = E.estimate("DPYD", ["c.85T>C (*9A)/c.1627A>G (*5)", "Reference/c.1627A>G (*5) + c.85T>C (*9A)"], {}, superpopulation="EUR", combine=True)
    assert got["pair"] is None and got["tie"] is True and "equally likely" in got["statement"]


def _reader(tmp_path, gene, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, gene, a, b, "".join(ch for ch in f"{gene}{a}{b}" if ch.isalnum())[:40])


def _card(tmp_path, gene, a, b, scored):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, gene, a, b))
    C.set_ancestry("EUR")
    try:
        return C.card_fields(gene, core.GENES[gene], scored)
    finally:
        evidence.set_active_reader(None)
        C._ANCESTRY.update(set=False, superpopulation=None)


def test_the_card_names_the_estimated_pair_with_its_phenotype_labeled_and_keeps_the_alternatives(tmp_path):
    card = _card(tmp_path, "TPMT", "*1", "*3A", {"phenotype": "Intermediate Metabolizer (IM)", "phenotype_code": "IM"})
    assert card["diplotype_estimated"] is True and card["cpic_diplotype"] == "*1/*3A" and card["alternatives"] == ["*1/*3A", "*3B/*3C"]
    assert card["phenotype_estimated"] is True and card["phenotype_label"] == "Estimated"
    assert "confirm with a targeted test" in card["phase_caveat"] and card["estimated_pair"]["ranked"][0]["pair"] == "*1/*3A"


def test_evidence_first_a_resolved_pair_is_never_estimated(tmp_path):
    card = _card(tmp_path, "TPMT", "*1", "*1", {"phenotype": "Normal Metabolizer (NM)", "phenotype_code": "NM"})
    assert "estimated_pair" not in card and not card.get("diplotype_estimated") and not card.get("phenotype_estimated")


def _dpyd_card(tmp_path, a, b):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, "DPYD", a, b))
    C.set_ancestry("EUR")
    try:
        return C.card_fields("DPYD", core._dpyd_gene_def(), {"phenotype": "kept", "phenotype_code": "NM"})
    finally:
        evidence.set_active_reader(None)
        C._ANCESTRY.update(set=False, superpopulation=None)


def test_name_only_dpyd_names_a_clear_phase_from_phased_haplotypes_and_keeps_its_phenotype(tmp_path):
    got = _dpyd_card(tmp_path, "c.496A>G + c.85T>C (*9A)", "Reference")        # c.496A>G rides with c.85T>C on most chromosomes that carry either
    assert got["diplotype_estimated"] is True and got["cpic_diplotype"] == "Reference/c.496A>G + c.85T>C (*9A)" and len(got["alternatives"]) == 2
    assert "Most likely phase (estimated from phased population haplotypes)" in got["phase_caveat"] and got["estimated_pair"]["model"] == "haplotype frequencies from a phased panel"
    assert got["estimated_pair"]["confidence"] == "Moderate" and "phenotype" not in got and "phenotype_code" not in got and "activity_score" not in got


def test_a_dpyd_phase_under_eighty_percent_is_named_because_the_score_does_not_depend_on_phase(tmp_path):
    got = _dpyd_card(tmp_path, "c.85T>C (*9A)", "c.1627A>G (*5)")              # about 70 percent to 30 percent; same activity score either way, so the same-phenotype rule names it (E-909)
    assert got["diplotype_estimated"] is True and got["estimated_pair"]["confidence"] == "Low" and len(got["alternatives"]) == 2
    assert got["estimated_pair"]["statement"].startswith("Estimated,") and "phenotype" not in got and "activity_score" not in got


def test_the_haplotype_table_names_its_source_and_what_it_left_out():
    t = E._haplotypes("DPYD")
    pr = t["provenance"]
    assert pr["panel_samples"] == 3202 and pr["excluded_samples"] >= 182 and pr["kept_samples"] == pr["panel_samples"] - pr["excluded_samples"]
    assert "first-degree relative" in pr["excluded_rule"] and pr["excluded_ids_sha256"] and "GeT-RM" in pr["excluded_rule"]
    assert t["groups"]["ALL"]["n_chromosomes"] == 2 * pr["kept_samples"]
    assert not any(isinstance(v, str) and v.startswith(("HG0", "NA1", "NA2")) for v in pr.values())      # no sample name is recorded, only counts and a hash


def test_a_common_cis_combination_outweighs_independence():
    # c.496A>G rides with c.85T>C on most chromosomes that carry either, so the phased table prefers them together on one chromosome over one on each
    got = E.estimate("DPYD", ["c.496A>G/c.85T>C (*9A)", "Reference/c.496A>G + c.85T>C (*9A)"], {}, superpopulation="EUR", combine=True)
    assert got["pair"] == "Reference/c.496A>G + c.85T>C (*9A)" and got["share"] > 0.9 and got["model"] == "haplotype frequencies from a phased panel"


UNSEEN_ASSEMBLY_SAMPLES = ("HG00253", "NA19468", "HG00597", "HG03579", "HG01993", "NA18505", "HG03130", "HG03486", "NA18943", "HG00639", "HG03470", "HG04187", "HG03453", "HG00658", "HG00642",
                           "HG04115", "HG00706", "HG03050", "NA21102", "NA20282", "HG02583", "HG00544", "NA18944", "HG01255")


def _excluded():
    import hashlib
    pr = E._haplotypes("DPYD")["provenance"]
    ids = pr["excluded_ids"]
    assert hashlib.sha256("\n".join(sorted(ids)).encode()).hexdigest() == pr["excluded_ids_sha256"] and len(ids) == pr["excluded_samples"]
    return set(ids)


def test_every_unseen_assembly_sample_is_left_out_of_the_haplotype_table():
    """E-903 leak: an earlier build excluded only the GeT-RM list and counted 23 of these 24 unseen samples."""
    assert not set(UNSEEN_ASSEMBLY_SAMPLES) - _excluded()


def test_every_sample_of_every_manifest_present_in_the_checkout_is_left_out(tmp_path):
    """The development list, the held-out manifest and the unseen manifest, wherever they exist in this checkout, must all sit inside the exclusion set."""
    root = Path(__file__).resolve().parents[2] / "validation" / "public_truth"
    names: set[str] = set()
    for f, key in (("heldout_manifest.json", "samples"), ("unseen_manifest.json", "assembly_samples"), ("development_manifest.json", "samples")):
        if (root / f).exists():
            got = json.loads((root / f).read_text()).get(key) or []
            names |= {x["sample"] if isinstance(x, dict) else x for x in got}      # the checked-in held-out manifest lists a record per sample
    missing = names - _excluded()
    assert not missing, f"{len(missing)} manifest sample(s) are counted in the haplotype table: {sorted(missing)[:5]}"


def test_the_provenance_names_the_files_it_excluded_by_and_makes_no_claim_it_did_not_do():
    pr = E._haplotypes("DPYD")["provenance"]
    assert {"heldout_manifest.txt", "unseen_manifest_assembly_samples.txt", "dev_samples.txt"} <= set(pr["exclusion_files"])
    assert "unseen set's assembly samples" in pr["excluded_rule"] and "held-out manifest" in pr["excluded_rule"]


def _fake(monkeypatch, shares):
    f = {n: {"frequency": {"European": v}} for n, v in shares.items()}
    monkeypatch.setattr(E, "_table", lambda: {"genes": {"G": f}, "provenance": {"retrieved": "x"}})
    monkeypatch.setattr(E, "_site_haplotypes", lambda gene: {})


def test_same_phenotype_pairs_are_named_above_fifty_percent_and_labeled(monkeypatch):
    _fake(monkeypatch, {"*1": 0.5, "*2": 0.3, "*3": 0.2})           # *1/*2 against *1/*3: 0.30 : 0.20 = 60 percent to 40 percent
    got = E.estimate("G", ["*1/*2", "*1/*3"], {"*1/*2": "Intermediate Metabolizer", "*1/*3": "Intermediate Metabolizer"}, superpopulation="EUR", combine=False)
    assert got["pair"] == "*1/*2" and 0.5 < got["share"] < 0.8 and got["confidence"] == "Low"
    assert got["statement"].startswith("Estimated, 60% likely; same phenotype either way.")


def test_pairs_that_differ_in_phenotype_stay_a_list_below_eighty_percent(monkeypatch):
    _fake(monkeypatch, {"*1": 0.5, "*2": 0.3, "*3": 0.2})
    got = E.estimate("G", ["*1/*2", "*1/*3"], {"*1/*2": "Intermediate Metabolizer", "*1/*3": "Poor Metabolizer"}, superpopulation="EUR", combine=False)
    assert got["pair"] is None and got["unclear"] is True and "No pair is clearly more likely" in got["statement"]


def test_same_phenotype_at_or_below_fifty_percent_stays_a_list(monkeypatch):
    _fake(monkeypatch, {"*1": 0.5, "*2": 0.25, "*3": 0.25})         # a tie of the two pairs' weights is never named
    got = E.estimate("G", ["*1/*2", "*1/*3"], {"*1/*2": "Intermediate Metabolizer", "*1/*3": "Intermediate Metabolizer"}, superpopulation="EUR", combine=False)
    assert got["pair"] is None


def test_pairs_with_no_cpic_phenotype_do_not_get_the_exception(monkeypatch):
    _fake(monkeypatch, {"*1": 0.5, "*2": 0.3, "*3": 0.2})
    got = E.estimate("G", ["*1/*2", "*1/*3"], {}, superpopulation="EUR", combine=False)
    assert got["pair"] is None and got["unclear"] is True


UNSEEN_V2_IDS = ("HG00146", "HG00673", "HG01243", "HG01258", "HG01784", "HG01786", "HG01943", "HG01978", "HG02056", "HG02071", "HG02129", "HG02132", "HG02451", "HG02630", "HG02735", "HG02965",
                 "HG03017", "HG03139", "HG03209", "HG03369", "HG03654", "HG03742", "HG04228", "NA18747", "NA18982", "NA19087", "NA19159", "NA19443", "NA19682", "NA20752")


def test_every_unseen_v2_sample_is_left_out_of_every_haplotype_table():
    """E-911: the 30 unseen-v2 samples (and their relatives) sit outside the DPYD table and all eight site tables, and every table carries the same exclusion hash."""
    import hashlib
    assert hashlib.sha256("\n".join(sorted(UNSEEN_V2_IDS)).encode()).hexdigest() == "ada826fd2f0e1916f663576ad1f0e38a4b5ff92cea235be898aa5626ce5ad63c"
    root = Path(__file__).resolve().parents[2] / "data" / "pgx_haplotypes"
    hashes = set()
    for f in sorted(root.glob("*.json")):
        pr = json.loads(f.read_text())["provenance"]
        assert not set(UNSEEN_V2_IDS) - set(pr["excluded_ids"]), f.name
        hashes.add(pr["excluded_ids_sha256"])
    assert len(hashes) == 1
