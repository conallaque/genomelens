# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancient-DNA reference data reproduce the numbers in the research dossier (2026-10-27).

`data/ancient_dna/` is the single source of every ancient count and frequency on the novelty page: 259 Viking-age
people from Denmark, Norway and Sweden and 508 Iron Age people from places linked to Celtic speech, in AADR v66.p1
(CC0), plus earlier and later people from Scandinavia and from Britain and Ireland for the allele trajectories, built by
`tools/builders/build_ancient_dna_reference.py`. These pins are the figures `docs/research/ancient_dna/README.md`
reports, so a rebuilt table that moves any of them fails here instead of silently changing the page.
"""
from __future__ import annotations

import pytest

from ancestry import ancient_dna as ad
from ancestry import ancient_dna_data as vd

VIKINGS = vd.people("viking")
CELTS = vd.people("celtic")


def test_the_viking_age_set_has_the_documented_size_and_scope():
    s = ad.reference_summary("viking")
    assert (s["n_individuals"], s["n_males"]) == (259, 153)
    assert s["people"] == {"all": 259, "Denmark": 82, "Norway": 27, "Sweden": 150}
    assert s["dates_ce"] == (720, 1094)
    assert {r["country"] for r in VIKINGS} == {"Denmark", "Norway", "Sweden"}
    assert len({r["genetic_id"] for r in VIKINGS}) == len(VIKINGS), "a person appears twice"
    assert all(650 <= 1950 - float(r["date_mean_bp"]) <= 1100 for r in VIKINGS)


def test_the_celtic_speaking_iron_age_set_has_the_documented_size_and_scope():
    s = ad.reference_summary("celtic")
    assert (s["n_individuals"], s["n_males"]) == (508, 267)
    assert s["people"] == {"all": 508, "Iron Age Britain": 341, "La Tene": 92, "Hallstatt": 37, "Gaul": 33,
                           "Celtiberians": 3, "Picts": 2}
    assert s["dates_ce"] == (-802, 480)
    assert len({r["genetic_id"] for r in CELTS}) == len(CELTS), "a person appears twice"
    assert not {r["genetic_id"] for r in CELTS} & {r["genetic_id"] for r in VIKINGS}
    assert {r["country"] for r in CELTS if r["subgroup"] == "Iron Age Britain"} == {"United Kingdom"}
    assert not any(r["country"] == "Ireland" for r in CELTS), "the resource has no Iron Age Irish genome"


def test_only_peer_reviewed_viking_age_publications_are_in_the_set():
    """The 40 PROVISIONAL_PASS rows of an unreviewed 2025 preprint are excluded by the AADR "Pass" rule."""
    assert ad.reference_summary("viking")["publications"] == {
        "MargaryanWillerslevNature2020": 223,
        "KrzewińskaGötherströmCurrBiol2018": 21,
        "Rodríguez-VarelaGötherströmCell2023": 15,
    }


def test_the_celtic_set_draws_on_the_studies_the_dossier_names():
    pubs = ad.reference_summary("celtic")["publications"]
    assert pubs["PattersonReichNature2021"] == 379                     # Patterson et al. 2022, Nature
    assert pubs["CassidyBradleyNature2025"] == 39                      # the Durotriges of Dorset
    assert pubs["FisherPruvostiScience2022"] == 32                     # Iron Age Gaul
    assert pubs["GretzingerSchiffelsNatHumBehav2024"] == 25            # Hallstatt elites
    assert pubs["MorezGirdland-FlinkPLoSGenet2023"] == 2               # Picts
    assert sum(pubs.values()) == 508


def test_y_lineage_counts_match_the_dossier():
    s = ad.reference_summary("viking")
    assert s["y_classified"] == {"all": 142, "Denmark": 43, "Norway": 15, "Sweden": 84}
    assert s["y"]["all"] == {"I1": 44, "R1b": 44, "R1a": 23, "N": 10, "I2": 7, "G": 4, "J": 4, "E": 3,
                             "Q": 1, "L": 1, "T": 1}
    assert s["y"]["Norway"] == {"I1": 6, "R1a": 6, "R1b": 2, "N": 1}
    c = ad.reference_summary("celtic")
    assert c["y_classified"]["all"] == 253
    assert c["y"]["all"] == {"R1b": 203, "G": 23, "I2": 16, "R1a": 4, "E": 3, "J": 2, "I1": 1, "N": 1}
    assert c["y"]["Iron Age Britain"]["R1b"] == 154 and c["y_classified"]["Iron Age Britain"] == 170
    assert c["y"]["Hallstatt"].get("G", 0) == 8                          # G2a, not R1b, leads among Hallstatt men


def test_mtdna_lineage_counts_match_the_dossier():
    s = ad.reference_summary("viking")
    assert s["mt_classified"]["all"] == 255
    assert s["mt"]["all"] == {"H": 100, "U": 44, "J": 34, "T": 25, "K": 19, "I": 9, "V": 7, "HV": 7, "N": 3,
                              "X": 3, "W": 2, "R": 1, "other": 1}
    c = ad.reference_summary("celtic")
    assert c["mt_classified"]["all"] == 498 and c["mt"]["all"]["H"] == 197


VIKING_AGE = {"rs4988235": (79, 138), "rs12913832": (109, 131), "rs16891982": (146, 151), "rs1426654": (147, 148),
              "rs12203592": (9, 144), "rs12821256": (19, 122), "rs1805008": (7, 159), "rs1805009": (3, 151),
              "rs1800562": (10, 121), "rs174546": (89, 147), "rs7940244": (89, 131), "rs1050152": (43, 140),
              "rs2549794": (55, 137)}
IRON_AGE_BRITAIN = {"rs4988235": (126, 254), "rs12913832": (125, 251), "rs1800562": (24, 203),
                    "rs1805008": (11, 274), "rs12203592": (51, 224)}


@pytest.mark.parametrize("rsid,k,n", [(r, k, n) for r, (k, n) in VIKING_AGE.items()])
def test_viking_age_marker_frequencies_match_the_dossier(rsid, k, n):
    effect = next(m["effect_allele"] for m in vd.PANEL_MARKERS if m["rsid"] == rsid)
    m = vd.marker_frequency("viking", rsid, effect)
    assert (m["k"], m["n"]) == (k, n)
    lo, hi = m["ci95"]
    assert lo < k / n < hi or k in (0, n)


@pytest.mark.parametrize("rsid,k,n", [(r, k, n) for r, (k, n) in IRON_AGE_BRITAIN.items()])
def test_iron_age_britain_marker_frequencies_match_the_dossier(rsid, k, n):
    effect = next(m["effect_allele"] for m in vd.PANEL_MARKERS if m["rsid"] == rsid)
    m = vd.marker_frequency("celtic", rsid, effect, ("Iron Age Britain",))
    assert (m["k"], m["n"]) == (k, n)


def test_the_timeline_set_rows_are_the_reference_sets_themselves():
    """One source per number: the Viking Age point is the Viking-age set, and Britain's Iron Age point is the Iron Age
    Britain group plus the few other British rows of that date."""
    for rsid, (k, n) in VIKING_AGE.items():
        va = next(p for p in vd.timeline()["Scandinavia"][rsid] if p["period"] == "Viking Age")
        assert (va["k"], va["n"], va["n_people"]) == (k, n, 259), rsid
    ia = next(p for p in vd.timeline()["Britain and Ireland"]["rs4988235"] if p["period"] == "Iron Age")
    assert ia["n_people"] == 341 + 27


def test_the_periods_and_their_sizes():
    assert vd.period_sizes("viking") == {"Mesolithic": 55, "Neolithic": 190, "Bronze Age": 42, "Iron Age": 15,
                                         "Viking Age": 259, "Medieval": 79}
    assert vd.period_sizes("celtic") == {"Mesolithic": 5, "Neolithic": 233, "Beaker and Early Bronze Age": 118,
                                         "Middle and Late Bronze Age": 84, "Iron Age": 368, "Roman": 13,
                                         "Early medieval": 239, "Medieval": 196}
    for panel in vd.PANELS.values():
        for rows in vd.timeline()[panel["region"]].values():
            assert [p["period"] for p in rows] == list(panel["period_order"])


def test_lactase_persistence_appears_in_the_iron_age_as_margaryan_reported():
    """Margaryan et al. (2020) put the Iron Age frequency at about 37.5%; the same AADR people give 3 of 8 reads."""
    lct = {p["period"]: (p["k"], p["n"]) for p in vd.timeline()["Scandinavia"]["rs4988235"]}
    assert lct["Iron Age"] == (3, 8)
    assert lct["Mesolithic"][0] == lct["Neolithic"][0] == lct["Bronze Age"][0] == 0


def test_lactase_persistence_rose_early_in_britain_as_patterson_reported():
    """Patterson et al. (2022): the allele was rare in Bronze Age Britain and common by the Iron Age, far ahead of the
    continent. The same AADR people give about 14% before 800 BC, about half in the Iron Age, about 12% on the
    continent."""
    lct = {p["period"]: p for p in vd.timeline()["Britain and Ireland"]["rs4988235"]}
    assert lct["Neolithic"]["k"] == 0
    assert lct["Middle and Late Bronze Age"]["freq"] < 0.2 < 0.4 < lct["Iron Age"]["freq"]
    continent = vd.marker_frequency("celtic", "rs4988235", "A", vd.CONTINENT)
    assert continent["ci95"][1] < lct["Iron Age"]["ci95"][0]


def test_the_r151c_red_hair_allele_has_no_ancient_frequency():
    """MC1R R151C is not on the 1240K capture panel: the page shows present-day frequencies only."""
    r151c = next(m for m in vd.PANEL_MARKERS if m["rsid"] == "rs1805007")
    assert r151c["on_1240k"] == "no" and r151c["category"] == "medical"
    assert "rs1805007" not in vd.timeline()["Scandinavia"] and "rs1805007" not in CELTS[0]


def test_each_ancient_read_is_one_of_the_two_panel_alleles():
    """Pseudo-haploid data: one allele per person at a site, or nothing; never a third allele."""
    for m in vd.PANEL_MARKERS:
        if m["on_1240k"] != "yes":
            continue
        reads = {r[m["rsid"]] for r in (*VIKINGS, *CELTS)}
        assert reads <= {"", m["effect_allele"], m["other_allele"]}, (m["rsid"], reads)


def test_the_wilson_interval_is_the_standard_one():
    lo, hi = vd.wilson(79, 138)
    assert (round(lo, 4), round(hi, 4)) == (0.4891, 0.6519)   # statsmodels proportion_confint(79, 138, method="wilson")
    assert vd.wilson(0, 0) == (0.0, 1.0)


def test_familiar_y_names_point_at_the_branch_their_synonym_names():
    """Each curated name maps to the tree branch that lists its synonym, so the page never names the wrong branch."""
    from core.y_phylogeny import markers_by_clade

    rows = vd.read_tsv(vd.Y_NAMES)
    tree = markers_by_clade()
    for r in rows:
        assert r["tree_marker"] in [m[0] for m in tree[r["clade"]]], r
    assert ad.display_name("R1b1a1b1a1a2c1") == "L21" and ad.display_name("R1b1a1b1a1a2c1a") == "DF13"
