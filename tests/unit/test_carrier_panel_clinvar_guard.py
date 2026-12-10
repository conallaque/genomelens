# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-421 guard: the carrier panel screens an allele only if ClinVar calls it Pathogenic or Likely pathogenic, or the row is listed here with a reason that the check itself verifies.

ATP7B K832R (rs1061472) was screened as a Wilson disease allele while ClinVar classified it Benign and its C allele has a gnomAD frequency of 0.55, so about three people in ten were
printed under AFFECTED (homozygous / fully penetrant) on the carrier page. The check reads the committed named-variant table (`data/clinvar_named_variants.tsv`, one row per ClinVar
record at a panel position; it records no release, which E-426 owns) and the clinical layer's own significance for each row (`risk/carrier_clinical.py`).

THE RULE. Every row the panel screens (status not in `_NOT_SCREENED_STATUSES`) has one of four verdicts:
  ok          ClinVar's aggregate classification for the row's allele names Pathogenic or Likely pathogenic ("Conflicting classifications of pathogenicity" is not either);
  risk        listed in RISK_OR_TAG, and the clinical layer itself classes the row a risk, modifying or modifier-dependent allele, so it is no disease allele by its own account
              (a Benign allele cannot hide here: K832R's layer significance was "uncertain", which this category rejects);
  conflicting listed in CONFLICTING, ClinVar's aggregate is a conflict, and the clinical layer calls the row pathogenic (kept on the published association; for the author);
  no_row      listed in NO_ROW: the table has no row for the allele, so nothing can be checked against, and the clinical layer calls the row pathogenic.
Anything else fails. A listed row that no longer needs its entry also fails, so the lists only shrink.
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import pytest

from risk import carrier_clinical as CC
from risk.carrier import _NOT_SCREENED_STATUSES, CARRIER_VARIANTS, analyze_carriers

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "data" / "clinvar_named_variants.tsv"
INDELS = ("INS", "DEL", "INDEL")

#: Rows that are no disease allele by the clinical layer's own account: susceptibility, tag, risk and modifying alleles. ClinVar's class for them is anything but Pathogenic or Likely pathogenic.
RISK_OR_TAG = {
    "rs1799945": "HFE H63D: mild penetrance; ClinVar conflicting",
    "rs6025": "F5 Factor V Leiden: a thrombophilia risk allele; the table's class for it is 'drug response'",
    "rs75932628": "TREM2 R47H: the dominant Alzheimer's risk allele; ClinVar's 'Likely benign' is for the recessive TREM2 disease",
    "rs17879961": "CHEK2 I157T: moderate-risk allele; ClinVar conflicting, risk factor",
    "rs4349859": "HLA-B*27 proxy: a tag, not a disease allele",
    "rs2476601": "PTPN22 R620W: an autoimmunity susceptibility allele; no row for this allele",
    "rs2187668": "HLA-DQA1 DQ2.5 tag: not a disease allele",
    "rs7454108": "HLA-DQB1 DQ8 tag: not a disease allele",
    "rs642961": "IRF6 cleft lip and palate: a GWAS susceptibility allele; no row for this allele",
}
_RISK_LAYER = {"RISK_ALLELE", "MILD_OR_MODIFYING", "MODIFIER_DEPENDENT"}
#: ClinVar's aggregate is a conflict; the clinical layer calls the row pathogenic on the published association. For the author to confirm.
CONFLICTING = {
    "rs421016": "GBA L444P: ClinVar conflicting, risk factor",
    "rs75391579": "GALT Q188R: ClinVar conflicting",
}
#: The table has no row for the allele.
NO_ROW = {
    "rs80338685": "BTD Q456H: not in the named-variant table",
}
_DISEASE_LAYER = {"PATHOGENIC", "LIKELY_PATHOGENIC"}


def is_p_or_lp(classification: str | None) -> bool:
    """ClinVar's aggregate classification names Pathogenic ('Pathogenic, low penetrance' included) or Likely pathogenic among its terms."""
    if not classification:
        return False
    terms = [t.strip() for part in classification.split(";") for t in part.split("/")]
    return any(t == "Pathogenic" or t.startswith("Pathogenic,") or t == "Likely pathogenic" for t in terms)


def _table() -> dict[str, list[dict]]:
    rows: dict[str, list[dict]] = defaultdict(list)
    with TABLE.open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            rows[r["rsid"]].append(r)
    return rows


ROWS = _table()


def clinvar_class(entry: dict, rows: dict[str, list[dict]] = ROWS) -> str | None:
    """The aggregate classification of the entry's allele: an exact ALT for a single base; for an insertion or deletion (whose ALT is a sequence) the first Pathogenic row at the site.
    None when the table holds no row for the allele."""
    at = rows.get(entry["rsid"], [])
    if entry["pathogenic_allele"] in INDELS:
        return next((r["clinical_classification"] for r in at if is_p_or_lp(r["clinical_classification"])), None)
    return next((r["clinical_classification"] for r in at if r["alt"] == entry["pathogenic_allele"]), None)


def layer_significance(rsid: str) -> set[str]:
    return {CC.BIOLOGICAL_VARIANTS[i].significance.name for i in CC.RSID_TO_CANONICAL.get(rsid, ())}


def verdict(rsid: str, classification: str | None, layer: set[str]) -> str:
    """'ok', 'risk', 'conflicting', 'no_row', or a sentence saying what is wrong."""
    if is_p_or_lp(classification):
        return "ok"
    if rsid in RISK_OR_TAG:
        return "risk" if layer and layer <= _RISK_LAYER else f"listed as a risk row but the clinical layer says {sorted(layer)}"
    if rsid in CONFLICTING:
        ok = bool(classification and classification.startswith("Conflicting")) and bool(layer) and layer <= _DISEASE_LAYER
        return "conflicting" if ok else f"listed as conflicting but ClinVar says {classification!r} and the clinical layer {sorted(layer)}"
    if rsid in NO_ROW:
        return "no_row" if classification is None and bool(layer) and layer <= _DISEASE_LAYER else f"listed as having no row but ClinVar says {classification!r}, layer {sorted(layer)}"
    return f"ClinVar classifies it {classification!r} (clinical layer {sorted(layer)}): not Pathogenic or Likely pathogenic, and not listed"


SCREENED = [e for e in CARRIER_VARIANTS if e.get("panel_status") not in _NOT_SCREENED_STATUSES]


@pytest.mark.parametrize("entry", SCREENED, ids=lambda e: f"{e['gene']}-{e['rsid']}")
def test_every_screened_allele_is_pathogenic_in_clinvar_or_listed_with_a_reason_that_checks_out(entry):
    v = verdict(entry["rsid"], clinvar_class(entry), layer_significance(entry["rsid"]))
    assert v in ("ok", "risk", "conflicting", "no_row"), f"{entry['gene']} {entry['variant']} ({entry['rsid']}): {v}"


def test_no_listed_row_is_stale():
    """A listed row that ClinVar now calls Pathogenic or Likely pathogenic, or that the panel no longer screens, comes off its list."""
    by = {e["rsid"]: e for e in SCREENED}
    for name, listed in (("RISK_OR_TAG", RISK_OR_TAG), ("CONFLICTING", CONFLICTING), ("NO_ROW", NO_ROW)):
        for rsid in listed:
            assert rsid in by, f"{name}: {rsid} is not a screened row"
            assert not is_p_or_lp(clinvar_class(by[rsid])), f"{name}: {rsid} is Pathogenic or Likely pathogenic now; remove it"
    assert not (set(RISK_OR_TAG) & set(CONFLICTING) | set(RISK_OR_TAG) & set(NO_ROW) | set(CONFLICTING) & set(NO_ROW))


def test_the_panel_is_not_vacuous_for_the_check():
    """Most of the screen is Pathogenic or Likely pathogenic in ClinVar, and the listed rows are the minority."""
    verdicts = [verdict(e["rsid"], clinvar_class(e), layer_significance(e["rsid"])) for e in SCREENED]
    assert verdicts.count("ok") >= 30
    assert len(RISK_OR_TAG) + len(CONFLICTING) + len(NO_ROW) == len(verdicts) - verdicts.count("ok")


def test_the_k832r_pattern_fails_the_check_however_it_is_listed(monkeypatch):
    """The row as it was: ClinVar Benign, the clinical layer 'uncertain'. It fails unlisted, and it cannot hide among the risk rows, the conflicts or the missing rows."""
    benign, layer = "Benign", {"UNCERTAIN_SIGNIFICANCE"}
    assert "not Pathogenic or Likely pathogenic" in verdict("rs1061472", benign, layer)
    for lst in (RISK_OR_TAG, CONFLICTING, NO_ROW):
        monkeypatch.setitem(lst, "rs1061472", "ATP7B K832R")
        assert verdict("rs1061472", benign, layer).startswith("listed as"), lst
        monkeypatch.delitem(lst, "rs1061472")


def test_atp7b_k832r_is_off_the_screen_with_its_reason_and_the_table_says_why():
    [row] = [e for e in CARRIER_VARIANTS if e["rsid"] == "rs1061472"]
    assert row["panel_status"] == "not_a_disease_allele" and "Benign" in row["retired_reason"]
    assert clinvar_class(row) == "Benign"
    assert "rs1061472" not in {e["rsid"] for e in SCREENED}


def test_the_class_reader():
    for yes in ("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic", "Pathogenic/Likely pathogenic; risk factor", "Pathogenic/Pathogenic, low penetrance; other",
                "Pathogenic/Likely pathogenic/Pathogenic, low penetrance/Established risk allele; risk factor"):
        assert is_p_or_lp(yes), yes
    for no in ("Benign", "Likely benign", "Benign/Likely benign", "Uncertain significance", "Conflicting classifications of pathogenicity", "Conflicting classifications of pathogenicity; risk factor",
               "drug response", "risk factor", "", None):
        assert not is_p_or_lp(no), no


def test_no_genotype_of_a_not_screened_row_is_a_carrier_state():
    """Whatever the status, a not-screened row reaches no bucket the page reads as a result: it is excluded with its reason."""
    import pandas as pd
    for e in CARRIER_VARIANTS:
        if e.get("panel_status") not in _NOT_SCREENED_STATUSES or e["pathogenic_allele"] not in "ACGT" or len(e["pathogenic_allele"]) != 1:
            continue
        df = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [e["pathogenic_allele"] * 2]}, index=pd.Index([e["rsid"]], name="rsid"))
        res = analyze_carriers(df)
        for bucket in ("affected", "carriers", "not_carriers"):
            assert e["rsid"] not in {r["rsid"] for r in res[bucket]}, (e["rsid"], bucket)
        assert e["rsid"] in {r["rsid"] for r in res["excluded"]}
