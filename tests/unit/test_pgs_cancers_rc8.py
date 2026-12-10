# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC8 batch 2: the seventeen cancer scores are registered, licensed, validated by the Catalog's own evaluations, and turned into a labeled absolute risk only where a lifetime risk and a verified per-SD effect exist."""
from __future__ import annotations

import contextlib
import gzip
import io
import json
from pathlib import Path

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from risk import pgs_catalog as P
from core import pgs_policy
from risk import pgs_cancers as C
from risk import pgs_quality as Q

ROOT = Path(__file__).resolve().parents[2]


def test_every_cancer_is_registered_once_with_its_own_score():
    assert len(C.CANCER_CONDITIONS) == 17
    ids = [c["pgs_id"] for c in C.CANCER_CONDITIONS.values()]
    assert len(set(ids)) == 17
    for slug, c in C.CANCER_CONDITIONS.items():
        assert P.CONDITIONS[slug] is c and c["label"] and c["short"] and c["population_lifetime_risk"]


def test_no_cancer_score_replaces_an_existing_condition():
    others = {k for k in P.CONDITIONS if k not in C.CANCER_CONDITIONS}
    assert {"breast_cancer", "prostate_cancer", "coronary_artery_disease"} <= others
    assert not others & set(C.CANCER_CONDITIONS)


def test_each_score_has_a_license_row_and_its_label_matches_its_catalog_trait():
    lic = pgs_policy.registry()
    for slug, c in C.CANCER_CONDITIONS.items():
        assert c["pgs_id"] in lic, slug
        assert Q.label_trait_mismatch(c["pgs_id"], c["label"]) is None, (slug, lic[c["pgs_id"]]["trait"])
        assert pgs_policy.decide(c["pgs_id"], commercial=False).allowed
        assert not pgs_policy.decide(c["pgs_id"], commercial=True).allowed       # unreviewed: fails closed, never reported as a genome problem


def test_a_label_on_another_cancers_score_is_refused():
    assert Q.label_trait_mismatch("PGS000083", "Lung Cancer") is not None


def test_validation_levels_follow_the_catalog_rule():
    lv = {c["short"]: Q.validation_level(c["pgs_id"], int(pgs_policy.registry()[c["pgs_id"]]["variants_number"])) for c in C.CANCER_CONDITIONS.values()}
    assert lv["CRC"]["level"] == "high" and lv["CRC"]["headline_eligible"]          # 103 variants, 3 evaluations
    assert lv["Lung"]["headline_eligible"]
    assert lv["Pancreas"]["validated"] and not lv["Pancreas"]["headline_eligible"]  # 22 variants: never a headline
    assert lv["NB"]["level"] == "low" and not lv["NB"]["validated"]                  # no European evaluation


def test_the_absolute_risk_is_the_published_baseline_scaled_by_the_published_effect():
    r = C.absolute_lifetime_risk("pancreatic_cancer", 0.0)
    assert r["lifetime_risk"] == pytest.approx(0.017, abs=1e-4)
    hi, lo = C.absolute_lifetime_risk("pancreatic_cancer", 2.0), C.absolute_lifetime_risk("pancreatic_cancer", -2.0)
    assert lo["lifetime_risk"] < r["lifetime_risk"] < hi["lifetime_risk"] < 1.0
    odds0, odds2 = 0.017 / 0.983, hi["lifetime_risk"] / (1 - hi["lifetime_risk"])
    assert odds2 / odds0 == pytest.approx(1.44 ** 2, rel=1e-3)
    assert "assumes the effect transports" in hi["basis"]


@pytest.mark.parametrize("slug", [s for s, c in C.CANCER_CONDITIONS.items() if c["lifetime_risk"] is None or c["effect_per_sd"] is None])
def test_no_absolute_risk_without_a_lifetime_risk_and_a_per_sd_effect(slug):
    assert C.absolute_lifetime_risk(slug, 1.0) is None


def test_sex_specific_scores_are_marked():
    assert C.CANCER_CONDITIONS["endometrial_cancer"]["applies_to"] == "female" and C.CANCER_CONDITIONS["testicular_cancer"]["applies_to"] == "male"


def _cancer_store_problems(store: Path, missing: dict[str, list[str]]) -> list[str]:
    """What is wrong with the cancer scoring files in `store`, given the missing inventory the setup manifest is written from (`setup._pgs_record`).

    A score passes only if its files are there for BOTH builds (each header names the score), or if it is absent for BOTH builds, listed as missing for both in the inventory, and its card says the file "is
    not installed". One build only, or absent with no inventory entry, is a problem. The author approved 15 of the 17 scores (2026-12-07), so a store without the other two is a legitimate state; a half-installed
    score, or one the manifest does not know is missing, is not."""
    problems: list[str] = []
    absent: list[str] = []
    for slug, c in C.CANCER_CONDITIONS.items():
        pid = c["pgs_id"]
        have = {b: (store / f"{pid}_hmPOS_{b}.txt.gz").exists() for b in ("GRCh37", "GRCh38")}
        listed = {b: pid in missing[b.lower()] for b in have}
        if all(have.values()):
            for b in have:
                with gzip.open(store / f"{pid}_hmPOS_{b}.txt.gz", "rt") as fh:
                    if not any(ln.startswith(f"#pgs_id={pid}") for ln in fh):
                        problems.append(f"{pid} {b}: the header does not name the score")
            if any(listed.values()):
                problems.append(f"{pid}: both files are there, but the missing inventory lists it for {[b for b in listed if listed[b]]}")
        elif not any(have.values()):
            absent.append(slug)
            if not all(listed.values()):
                problems.append(f"{pid}: absent for both builds, but the missing inventory lists it for {[b for b in listed if listed[b]] or 'neither build'}")
        else:
            problems.append(f"{pid}: present for {[b for b in have if have[b]]} only")
    if absent:
        pd = pytest.importorskip("pandas")
        from report.pages.polygenic import build_expanded_pgs_html
        with pytest.MonkeyPatch.context() as mp, contextlib.redirect_stdout(io.StringIO()):
            mp.setattr(P, "PGS_DIR", store)
            mp.setattr(P, "CONDITIONS", {s: P.CONDITIONS[s] for s in absent})
            got = P.analyze_expanded_pgs(pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid")))
            page = build_expanded_pgs_html(got)
        for slug in absent:
            pid = C.CANCER_CONDITIONS[slug]["pgs_id"]
            res = got["panels"][slug]["result"]
            said = f"{pid}_hmPOS_GRCh37.txt.gz is not installed"
            if res.get("status") != "not_downloaded" or said not in res.get("reason", ""):
                problems.append(f"{pid}: its card does not say the scoring file is not installed ({res.get('status')!r})")
            elif said not in page:
                problems.append(f"{pid}: the page does not print that the scoring file is not installed")
    return problems


def test_each_cancer_score_is_installed_for_both_builds_or_absent_for_both_and_says_so(monkeypatch):
    import setup as S
    d = P.PGS_DIR
    if not (d / "PGS000074_hmPOS_GRCh37.txt.gz").exists():
        pytest.skip("the cancer scoring files are not installed here (reference/ is never in git)")
    monkeypatch.setattr(S, "PGS_DIR", d)                  # the inventory reads the folder this module scores from
    assert _cancer_store_problems(d, S._pgs_record([])["missing"]) == []


_TWO = ("PGS005151", "PGS020001")                          # the colon polyps and actinic keratosis scores, not among the 15 the author approved


def _fake_store(root: Path, have: dict[str, tuple[str, ...]]) -> Path:
    """A store with a one-line scoring file per cancer score and build; `have` maps a score id to the builds it has (default: both)."""
    root.mkdir(parents=True, exist_ok=True)
    for c in C.CANCER_CONDITIONS.values():
        for b in have.get(c["pgs_id"], ("GRCh37", "GRCh38")):
            with gzip.open(root / f"{c['pgs_id']}_hmPOS_{b}.txt.gz", "wt") as fh:
                fh.write(f"#pgs_id={c['pgs_id']}\n")
    return root


def test_a_store_with_every_cancer_score_on_both_builds_has_no_problem(tmp_path):
    assert _cancer_store_problems(_fake_store(tmp_path / "s", {}), {"grch37": [], "grch38": []}) == []


def test_two_scores_absent_for_both_builds_and_listed_missing_are_not_a_problem(tmp_path):
    store = _fake_store(tmp_path / "s", {p: () for p in _TWO})
    assert _cancer_store_problems(store, {"grch37": list(_TWO), "grch38": list(_TWO)}) == []


def test_a_score_present_for_one_build_only_is_a_problem(tmp_path):
    store = _fake_store(tmp_path / "s", {"PGS005151": ("GRCh37",), "PGS020001": ()})
    assert _cancer_store_problems(store, {"grch37": ["PGS020001"], "grch38": list(_TWO)}) == ["PGS005151: present for ['GRCh37'] only"]


def test_a_score_absent_for_both_builds_without_a_missing_entry_is_a_problem(tmp_path):
    store = _fake_store(tmp_path / "s", {p: () for p in _TWO})
    got = _cancer_store_problems(store, {"grch37": list(_TWO), "grch38": ["PGS005151"]})
    assert got == ["PGS020001: absent for both builds, but the missing inventory lists it for ['GRCh37']"]


def test_a_score_both_files_of_which_are_there_but_listed_missing_is_a_problem(tmp_path):
    got = _cancer_store_problems(_fake_store(tmp_path / "s", {}), {"grch37": ["PGS000074"], "grch38": []})
    assert got == ["PGS000074: both files are there, but the missing inventory lists it for ['GRCh37']"]


def test_a_header_that_names_another_score_is_a_problem(tmp_path):
    store = _fake_store(tmp_path / "s", {})
    with gzip.open(store / "PGS000074_hmPOS_GRCh38.txt.gz", "wt") as fh:
        fh.write("#pgs_id=PGS999999\n")
    assert _cancer_store_problems(store, {"grch37": [], "grch38": []}) == ["PGS000074 GRCh38: the header does not name the score"]


def test_a_card_that_does_not_say_the_file_is_not_installed_is_a_problem(tmp_path, monkeypatch):
    real = P.analyze_expanded_pgs

    def vague(*args, **kwargs):
        got = real(*args, **kwargs)
        for panel in got["panels"].values():
            panel["result"]["reason"] = "Not scored."
        return got

    monkeypatch.setattr(P, "analyze_expanded_pgs", vague)
    store = _fake_store(tmp_path / "s", {p: () for p in _TWO})
    got = _cancer_store_problems(store, {"grch37": list(_TWO), "grch38": list(_TWO)})
    assert len(got) == 2 and all("its card does not say the scoring file is not installed" in g for g in got)


# ── stage 2: the priced exposure and its report block ─────────────────────────────────────────────────────────────

def test_the_first_year_costs_are_mariotto_2020_table_2_and_colorectal_matches_the_programs_anchor():
    assert sum(C.COST_OF_ILLNESS_TABLE_2["colorectal_cancer"][:2]) * 1000 == pytest.approx(64400.0)
    assert set(C.COST_OF_ILLNESS_TABLE_2) <= set(C.CANCER_CONDITIONS)
    for slug in ("testicular_cancer", "basal_cell_carcinoma", "squamous_cell_skin_cancer", "polycythemia_vera", "neuroblastoma"):
        assert slug not in C.COST_OF_ILLNESS_TABLE_2                       # not in the paper: never priced from memory


def test_the_priced_exposure_is_risk_times_first_year_cost_labeled_and_out_of_totals():
    p = C.priced_exposure("lung_cancer", 1.0)
    assert p["first_year_cost_usd"] == 69200.0 and p["price_year"] == 2019
    assert p["expected_first_year_cost_usd"] == pytest.approx(p["absolute_lifetime_risk"] * 69200.0, abs=0.01)
    assert p["label"] == "Calculated from published data" and p["in_totals"] is False and "PMID 32522832" in p["basis"]


@pytest.mark.parametrize("slug", ["testicular_cancer", "glioma", "multiple_myeloma", "basal_cell_carcinoma"])
def test_no_priced_exposure_without_both_an_absolute_risk_and_a_cost(slug):
    assert C.priced_exposure(slug, 1.0) is None


def test_the_note_says_which_input_is_missing():
    assert "lifetime risk" in C.exposure_note("basal_cell_carcinoma") and "per standard deviation" in C.exposure_note("glioma")
    assert C.exposure_note("testicular_cancer") == "" and C.absolute_lifetime_risk("testicular_cancer", 1.0) is not None   # a risk, no cost


def test_the_report_card_prints_the_labeled_exposure_or_says_why_not():
    from report.pages.polygenic import build_expanded_pgs_html
    from risk.pgs_quality import finish_panel

    def panel(slug, z):
        p = {**C.CANCER_CONDITIONS[slug], "result": {"status": "computed", "tier": "Elevated", "tier_class": "tier-elevated", "percentile": 90.0, "z_score": z, "confidence": "moderate",
                                                      "coverage": {"pct_callable": 80, "chip": 80, "imputed": 0, "total": 100}}}
        finish_panel(p)
        return p
    html = build_expanded_pgs_html({"available": True, "panels": {"lung_cancer": panel("lung_cancer", 1.5), "glioma": panel("glioma", 1.5)}})
    assert "Calculated from published data" in html and "First-year treatment cost at stake" in html     # the batch's absolute risk, then this batch's cost
    assert "no absolute risk is computed" in html
    assert "Estimated risk at this score" not in html and html.count("Absolute lifetime risk:") == 1       # the cancer block prints the batch's absolute risk once (lung), and the generic line leaves cancers out; glioma has none


def test_the_two_priced_tests_are_the_cms_physician_fee_schedule_price():
    assert C.CANCER_CONDITIONS["colorectal_cancer"]["decision"]["usd"] == pytest.approx(11.32 * 33.4009, abs=0.005)
    assert C.CANCER_CONDITIONS["lung_cancer"]["decision"]["usd"] == pytest.approx(4.08 * 33.4009, abs=0.005)
    assert [s for s, c in C.CANCER_CONDITIONS.items() if "decision" in c] == ["colorectal_cancer", "lung_cancer"]       # only where a screening test is published


def test_the_public_genome_record_scores_every_cancer_with_reference_blocks_read():
    """The committed record of the cancer panels scored on public 1000 Genomes genomes (offline: it reads the record, not the genome)."""
    files = sorted((ROOT / "validation").glob("cancer_scores_*.json"))
    assert files, "no public-genome record"
    for f in files:
        doc = json.loads(f.read_text())
        assert set(doc["panels"]) == set(C.CANCER_CONDITIONS), f.name
        for slug, p in doc["panels"].items():
            assert p["status"] == "computed", (f.name, slug)
            floor = 55 if slug == "colon_polyps" else 80       # 40% of that score's variants have no 1000 Genomes frequency, so the scorer leaves them out of the raw score and the null alike
            assert p["pct_callable"] >= floor and p["n_hom_reference"] > 0, (f.name, slug, "reference blocks were not read")
            assert 0.67 <= p["dose_ratio"] <= 1.5, (f.name, slug)
        assert doc["panels"]["colorectal_cancer"]["validation_level"] == "high" and doc["panels"]["lung_cancer"]["validation_level"] == "high"
