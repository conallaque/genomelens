# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A36 (2026-11-26; ledger E-109): every polygenic panel variant the GWAS Catalog reports for the panel's trait has the effect allele and sign the catalog gives it, and a record of that check is kept.

The catalog check found four panel variants whose effect allele was the PROTECTIVE one with a positive log OR (PICALM rs3851179, SLC24A4 rs10498633, CASS4 rs7274581 in the Alzheimer panel, MORF4L1 rs7173743 in the
coronary artery disease panel): `af` was the frequency of the allele the panel named, so no frequency check could see it. `data/validation/prs_gwas_check.json` holds the verdict per variant and the strongest row. These
tests pin that the record is about the engine's panels as they stand (an edited effect allele or sign makes it stale until it is rebuilt against the catalog), that no variant opposes, that the four are corrected, and
that the classification rules do what the builder's docstring says on synthetic catalog rows. The catalog file itself (about 750 MB) is not in the repository. Synthetic rows only.
"""
from __future__ import annotations

import copy
import json

from risk.prs import PRS_PANELS
from tools.research import build_prs_gwas_check as G

DOC = json.loads(G.OUT.read_text(encoding="utf-8"))
ALZ, CAD = "Alzheimer's Disease (Late-onset)", "Coronary Artery Disease"
FOUR = {("rs3851179", ALZ, "T"), ("rs10498633", ALZ, "T"), ("rs7274581", ALZ, "C"), ("rs7173743", CAD, "C")}   # the protective allele each panel names: negative log OR since E-109


# ── the record against the engine's panels ───────────────────────────────────────────────────────────────────────────────────────

def test_the_record_is_consistent_with_itself_and_with_the_engines_panels():
    """A panel edit (effect allele or the sign of a log OR) that is not followed by a rebuild against the catalog fails here, and says which variant."""
    assert G.check_consistent(DOC) == []


def test_no_variant_opposes_the_catalog_and_the_one_outlier_is_reviewed():
    assert DOC["summary"]["by_verdict"]["OPPOSES"] == 0 and DOC["summary"]["by_verdict"]["AMBIGUOUS"] == 0
    assert DOC["summary"]["opposing"] == ["Type 2 Diabetes|rs10811661"] and "rs10811661" in DOC["reviewed"]       # CDKN2A/B: a curation outlier, read by hand
    assert DOC["summary"]["variants"] == sum(len(p["variants"]) for p in PRS_PANELS.values()) == 67


def test_the_four_protective_alleles_are_negative_and_the_catalog_supports_them():
    rows = {(v["rsid"], v["panel"]): v for v in DOC["variants"]}
    for rsid, panel, allele in FOUR:
        v = next(x for x in PRS_PANELS[panel]["variants"] if x["rsid"] == rsid)
        assert v["effect_allele"] == allele and v["log_or"] < 0, rsid                   # the named allele is the protective one: a negative effect
        assert rows[(rsid, panel)]["verdict"] == "SUPPORTS" and rows[(rsid, panel)]["strongest"]["verdict"] == "supports", rsid


def test_the_four_corrections_changed_only_the_sign_and_their_frequencies_still_belong_to_the_named_allele():
    """z is identical whether a protective allele carries a negative effect or the other allele carries the positive one, so the fix keeps `effect_allele` and `af` (each `af` is that allele's frequency)."""
    obs = json.loads((G.ROOT / "data" / "validation" / "prs_panel_fit.json").read_text(encoding="utf-8"))["panels"]
    for rsid, panel, _allele in FOUR:
        row = next(r for r in obs[panel]["variants"] if r["rsid"] == rsid)
        assert abs(row["af_panel"] - row["af_eur_observed"]) <= 0.05, (rsid, row)       # the panel's frequency is the named allele's, as observed in Europeans


def test_the_summary_counts_add_up_and_the_noise_is_the_mixed_variants_with_a_supporting_strongest_row():
    s = DOC["summary"]
    assert sum(s["by_verdict"].values()) == s["variants"]
    assert s["mixed_with_the_strongest_row_supporting"] == s["by_verdict"]["MIXED"] - 1          # all but CDKN2A/B, whose strongest row is the outlier


# ── the rules, on synthetic catalog rows ─────────────────────────────────────────────────────────────────────────────────────────────

def _row(allele: str, value: str, ci: str = "", trait: str = "Alzheimer disease", p: str = "1E-10", freq: str = "NR", pmid: str = "1") -> dict:
    return {"STRONGEST SNP-RISK ALLELE": f"rs1-{allele}", "OR or BETA": value, "95% CI (TEXT)": ci, "MAPPED_TRAIT": trait, "DISEASE/TRAIT": trait, "P-VALUE": p, "RISK ALLELE FREQUENCY": freq, "PUBMEDID": pmid}


def _v(effect: str, log_or: float, af: float = 0.3) -> dict:
    return {"rsid": "rs1", "gene": "G", "effect_allele": effect, "log_or": log_or, "af": af}


def _verdict(effect: str, log_or: float, rows: list[dict], alleles=("C", "T"), af: float = 0.3) -> str:
    return G.classify_variant(ALZ, _v(effect, log_or, af), alleles, rows)["verdict"]


def test_an_odds_ratio_above_one_for_the_panels_allele_supports_and_for_the_other_allele_opposes():
    assert _verdict("T", 0.1, [_row("T", "1.2")]) == "SUPPORTS"
    assert _verdict("T", 0.1, [_row("C", "1.2")]) == "OPPOSES"                          # the other allele raises risk: the effect allele protects
    assert _verdict("T", -0.1, [_row("C", "1.2")]) == "SUPPORTS" and _verdict("T", -0.1, [_row("T", "1.2")]) == "OPPOSES"
    assert _verdict("T", 0.1, [_row("T", "0.9")]) == "OPPOSES"                          # an odds ratio below one for the panel's allele: it lowers risk
    assert _verdict("T", 0.1, [_row("T", "1.2"), _row("C", "1.2")]) == "MIXED"


def test_a_beta_is_read_by_its_direction_word_and_a_row_without_one_is_skipped_or_read_by_its_sign():
    assert _verdict("T", 0.1, [_row("T", "0.3", "[0.2-0.4] unit increase")]) == "SUPPORTS"
    assert _verdict("T", 0.1, [_row("T", "0.3", "[0.2-0.4] unit decrease")]) == "OPPOSES"
    assert _verdict("T", 0.1, [_row("T", "NR")]) == "NONE" and _verdict("T", 0.1, [_row("?", "1.2")]) == "NONE"        # no number, no letter: nothing to read


def test_a_letter_on_the_other_strand_is_read_as_its_complement_unless_the_snp_is_palindromic():
    assert _verdict("T", 0.1, [_row("A", "1.2")], alleles=("C", "T")) == "SUPPORTS"          # A is T's complement
    assert _verdict("T", 0.1, [_row("G", "1.2")], alleles=("C", "T")) == "OPPOSES"           # G is C's complement, the other allele


def test_a_palindromic_snp_is_decided_by_the_catalogs_risk_allele_frequency():
    near = _row("A", "1.2", freq="0.31")                                                # the catalog's allele has about the panel's frequency (0.3): it IS the panel's allele
    far = _row("A", "1.2", freq="0.69")                                                 # its frequency is the other allele's: the catalog's A is the panel's other allele
    assert _verdict("T", 0.1, [near], alleles=("A", "T"), af=0.3) == "SUPPORTS"
    assert _verdict("T", 0.1, [far], alleles=("A", "T"), af=0.3) == "OPPOSES"
    assert G.classify_variant(ALZ, _v("T", 0.1), ("A", "T"), [_row("A", "1.2")])["verdict"] == "AMBIGUOUS"      # no frequency: ambiguous, never guessed


def test_only_rows_for_the_panels_own_trait_count():
    assert _verdict("T", 0.1, [_row("C", "1.2", trait="schizophrenia")]) == "NONE"
    assert _verdict("T", 0.1, [_row("T", "1.2", trait="late-onset Alzheimer disease")]) == "SUPPORTS"


def test_the_strongest_row_is_the_smallest_p_value_that_names_a_direction():
    rows = [_row("T", "1.2", p="1E-5", pmid="10"), _row("C", "1.3", p="1E-20", pmid="20"), _row("T", "1.1", p="1E-8", pmid="30")]
    got = G.classify_variant(ALZ, _v("T", 0.1), ("C", "T"), rows)
    assert got["verdict"] == "MIXED" and got["strongest"]["pubmed"] == "20" and got["strongest"]["verdict"] == "opposes"


def test_a_tampered_record_is_caught():
    stale = copy.deepcopy(DOC)
    stale["variants"][0]["log_or_sign"] *= -1
    assert any("rebuild the record" in p for p in G.check_consistent(stale))
    unreviewed = copy.deepcopy(DOC)
    unreviewed["reviewed"] = {}
    assert any("no review is recorded" in p for p in G.check_consistent(unreviewed))
