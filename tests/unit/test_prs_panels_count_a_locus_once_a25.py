# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A25 (2026-11-25; E-061, the coordinator's ruling, item ii): the polygenic panels count one signal once.

THE DEFECT. `risk/prs.py` adds each variant's weighted dosage as if the variants were independent. The CAD panel carried three 9p21 variants (r2 0.85 to 0.97 between them in
1000 Genomes Europeans), so one signal entered the score three times and the score's spread was 1.4 in European-ancestry samples against 1 by design. 1p13 had been cut to one
variant in an earlier audit for exactly that reason; the other panels were never checked. `data/validation/prs_ld_clusters.json` holds the measurement of every same-locus
cluster on the six panels and the decisions of the rule fixed before it was measured (r2 of at least 0.5 in the European samples: one signal, counted once through the member with the
largest published |log OR|, a tie to the first listed).

THE REPAIR. Twelve variants leave the panels (CAD 2, type 2 diabetes 3, breast 2, prostate 1, Alzheimer 3, BMI 1); every other variant stays. `DROPPED` is the written record of
what the commit changed; the first two tests fail on the panels as they stood. The CAD ancestry calibration table was rebuilt from the new panel, and the ledger records the new
percentile measurement beside the as-found one. Synthetic genotypes and the public aggregate file only.
"""
from __future__ import annotations

import json

import pandas as pd
import pytest

from risk import prs
from tools.research import build_prs_ld_clusters as B

DOC = json.loads(B.OUT.read_text(encoding="utf-8"))

#: panel -> (the variants this change took out, the number of variants left)
DROPPED = {
    "Coronary Artery Disease": ({"rs1333049", "rs2383206"}, 12),
    "Type 2 Diabetes": ({"rs8050136", "rs1387153", "rs1801214"}, 15),
    "Breast Cancer": ({"rs2981579", "rs1219648"}, 8),
    "Prostate Cancer": ({"rs10505477"}, 7),
    "Alzheimer's Disease (Late-onset)": ({"rs10792832", "rs11136000", "rs6857"}, 15),
    "BMI / Obesity Tendency": ({"rs8050136"}, 7),
}


def _ids(panel: str) -> set[str]:
    return {v["rsid"] for v in prs.PRS_PANELS[panel]["variants"]}


def _components(panel: str, locus: dict) -> list[set[str]]:
    """The groups of one locus's variants joined by a 'one signal' pair, derived here from the stored r2 values and not read from the file's own `counted_once`."""
    parent: dict[str, str] = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for p in locus["pairs"]:
        find(p["a"]), find(p["b"])
        if p["r2"]["EUR"] is not None and p["r2"]["EUR"] >= 0.5:
            parent[find(p["a"])] = find(p["b"])
    groups: dict[str, set[str]] = {}
    for x in list(parent):
        groups.setdefault(find(x), set()).add(x)
    return list(groups.values())


# ── the rule, applied to the panels ──────────────────────────────────────────────────────────────────────────────────────────

def test_no_panel_counts_two_variants_of_one_signal():
    """Fails on the panels as they stood: the 9p21 trio, three FGFR2, the PICALM and CLU pairs, and the others."""
    for panel, loci in DOC["clusters"].items():
        for name, locus in loci.items():
            for comp in _components(panel, locus):
                assert len(comp & _ids(panel)) <= 1, (panel, name, sorted(comp & _ids(panel)))


def test_each_signal_is_still_counted_once_through_its_largest_effect():
    """A signal is not lost: the member with the largest published |log OR| (the first listed on a tie) stays."""
    for panel, loci in DOC["clusters"].items():
        for name, locus in loci.items():
            published = {v["rsid"]: v for v in DOC["effects_as_published"][panel][name]}
            order = [v["rsid"] for v in DOC["effects_as_published"][panel][name]]
            for comp in _components(panel, locus):
                keep = min(comp, key=lambda r: (-abs(published[r]["log_or"]), order.index(r)))
                assert keep in _ids(panel), (panel, name, keep)
                assert comp - {keep} <= set(order)


@pytest.mark.parametrize("panel", sorted(DROPPED))
def test_the_commit_took_out_exactly_these_variants_and_left_the_rest(panel):
    dropped, size = DROPPED[panel]
    assert not dropped & _ids(panel), panel
    assert len(prs.PRS_PANELS[panel]["variants"]) == size
    from_file = {r for locus in DOC["clusters"][panel].values() for one in locus["counted_once"] for r in one["drop"]}
    assert from_file == dropped, "the file's decisions and this record name the same variants"


def test_the_panels_without_a_same_locus_cluster_are_untouched():
    assert len(prs.PRS_PANELS["Atrial Fibrillation"]["variants"]) == 3
    assert set(prs.PRS_PANELS) == set(DROPPED) | {"Atrial Fibrillation"}


#: the four variants whose effect sign E-109 corrected after the same-locus measurement was made (the GWAS Catalog's risk allele is the other allele)
CORRECTED_SIGN = {"rs3851179", "rs10498633", "rs7274581", "rs7173743"}


def test_every_variant_still_counted_keeps_the_effect_the_measurement_was_made_on():
    for panel, loci in DOC["effects_as_published"].items():
        in_panel = {v["rsid"]: v for v in prs.PRS_PANELS[panel]["variants"]}
        for members in loci.values():
            for m in members:
                if m["rsid"] in in_panel:
                    sign = -1 if m["rsid"] in CORRECTED_SIGN else 1          # E-109 (2026-11-26): four effects carried the PROTECTIVE allele with a positive sign; the measurement was made on the old sign
                    assert (in_panel[m["rsid"]]["effect_allele"], in_panel[m["rsid"]]["log_or"]) == (m["effect_allele"], sign * m["log_or"]), (panel, m["rsid"])


def test_the_1p13_precedent_still_holds_and_the_variants_left_out_stay_in_the_snp_database():
    cad = _ids("Coronary Artery Disease")
    assert len(cad & {"rs646776", "rs599839", "rs12740374"}) == 1
    text = (B.ROOT / "data" / "snp_database.json").read_text(encoding="utf-8")
    for dropped, _ in DROPPED.values():
        for r in dropped:
            assert f'"{r}"' in text, f"{r} left a panel but not the SNP database"


# ── what the score does ──────────────────────────────────────────────────────────────────────────────────────────────────────

def _frame(panel: str, dosage: int) -> pd.DataFrame:
    gt = {}
    for v in prs.PRS_PANELS[panel]["variants"]:
        ea = v["effect_allele"]
        other = "A" if ea != "A" else "C"
        gt[v["rsid"]] = ea * dosage + other * (2 - dosage)
    return pd.DataFrame({"genotype": list(gt.values())}, index=pd.Index(list(gt), name="rsid"))


@pytest.mark.parametrize("panel", sorted(DROPPED))
@pytest.mark.parametrize("dosage", [0, 2])
def test_the_score_is_the_formula_over_the_variants_the_panel_has(panel, dosage):
    """z = (sum of log OR x dose - sum of log OR x 2 af) / sqrt(sum of log OR^2 x 2 af (1 - af)), over exactly the panel's variants: a dropped variant adds nothing to the score or to its expectation."""
    out = prs._score_panel(_frame(panel, dosage), prs.PRS_PANELS[panel])
    vs = prs.PRS_PANELS[panel]["variants"]
    raw = sum(v["log_or"] * dosage for v in vs)
    mean = sum(v["log_or"] * 2 * v["af"] for v in vs)
    var = sum(v["log_or"] ** 2 * 2 * v["af"] * (1 - v["af"]) for v in vs)
    assert out["z_score"] == pytest.approx((raw - mean) / var ** 0.5, abs=0.01)
    assert {u["rsid"] for u in out["used"]} == _ids(panel) and out["n_expected"] == len(vs)


def test_the_cad_scores_spread_in_europeans_is_about_one_and_the_old_panel_s_was_not():
    """The point of the repair, measured on the 2,504 public genomes: the standard deviation of the engine's own z-score is 1.0 in European-ancestry samples with the locus counted once,
    where the three-times-counted panel gave about 1.4 (ledger entry `cad_prs_percentile_at_or_above_80`'s note; the old panel is frozen in that entry)."""
    from risk import prs_ancestry as pa
    table = json.loads(pa.TABLE.read_text(encoding="utf-8"))
    assert table["populations"]["EUR"]["sd_z"] == pytest.approx(1.0, abs=0.05)
    assert f"{len(prs.PRS_PANELS['Coronary Artery Disease']['variants'])} SNPs" in table["_about"]
    from econ.audit import outcome_targets as ot
    old = next(e for e in ot.load() if e["id"] == "cad_prs_percentile_at_or_above_80")
    assert len(old["quantity"]["args"]["variants"]) == 14 and "9p21" in old["model"]


def test_the_calibration_table_is_the_one_the_builder_gives_for_this_panel():
    from risk import prs_ancestry as pa
    from tools.research import build_cad_ancestry_calibration as C
    assert json.dumps(C.build(), indent=1, ensure_ascii=False) + "\n" == pa.TABLE.read_text(encoding="utf-8")
