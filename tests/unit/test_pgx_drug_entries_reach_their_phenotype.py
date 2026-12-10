# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A called phenotype finds its drug-database entries, and a tag-only call still reaches the economics (E-274, E-275).

THE DISCRIMINATOR. The sentence "No entry uses the phenotype name called on this genome" is CORRECT for a normal
metabolizer, because a guideline publishes no entry for one: CYP2C9 IM matches 29 entries and PM matches 20, while
NM matches none. It is a DEFECT only when the database HAS entries for the phenotype code this genome was called
and the name still fails to match -- which is what cost CYP3A5 every entry, CYP2C19 its ultrarapid ones, and
CYP2D6 all 50 of its ultrarapid ones (an activity-score gene, so E-275's first pass never touched it).

E-274: the finding was built and no ECON row ever was, because `_is_actionable_pgx` refuses every Indeterminate
phenotype. Two passing unit tests sat either side of that gap -- the finding exists, and the exclusion fires when
handed a row -- and the whole path between them was never driven. These tests drive it.

SYNTHETIC GENOTYPES ONLY -- hand-written frames; no genome is read.
"""
from __future__ import annotations

import pandas as pd
import pytest

import pgx.core as pc
from econ.totals import health_economics as he
from econ.totals.modeled_total import EXCL_UGT1A1_TAG_ONLY, technically_unresolved_pgx
from report.pages.pgx import _pheno_key

#: One genotype per band this panel can reach, per gene that has drug-database entries.
BANDS: dict[str, list[tuple[dict[str, str], str]]] = {
    "CYP2C9": [({"rs1799853": "CC", "rs1057910": "AA", "rs28371686": "CC"}, "NM"),
               ({"rs1799853": "CT", "rs1057910": "AA", "rs28371686": "CC"}, "IM"),
               ({"rs1799853": "TT", "rs1057910": "CC", "rs28371686": "CC"}, "PM")],
    "CYP2C19": [({"rs4244285": "GG", "rs12248560": "CC"}, "NM"), ({"rs4244285": "GA", "rs12248560": "CC"}, "IM"),
                ({"rs4244285": "AA", "rs12248560": "CC"}, "PM"), ({"rs4244285": "GG", "rs12248560": "CT"}, "RM"),
                ({"rs4244285": "GG", "rs12248560": "TT"}, "UM")],
    "CYP3A5": [({"rs776746": "TT"}, "NM"), ({"rs776746": "TC"}, "IM"), ({"rs776746": "CC"}, "PM")],
    "NUDT15": [({"rs116855232": "CC"}, "NM"), ({"rs116855232": "CT"}, "IM"), ({"rs116855232": "TT"}, "PM")],
}


def _call(gene: str, genotypes: dict[str, str]) -> dict:
    return pc._analyze_gene(gene, pc.GENES[gene], pd.DataFrame.from_dict(
        {k: {"genotype": v} for k, v in genotypes.items()}, orient="index"))


def _entry_names(gene: str) -> list[str]:
    """Every phenotype name the drug database uses for this gene."""
    out = []
    for d in pc._load_drug_database():
        if gene not in (d.get("genes") or []):
            continue
        for rec in d.get("recommendations") or []:
            for ph in rec.get("phenotypes") or []:
                g, _, name = str(ph).partition(" ")
                if g == gene and name.strip():
                    out.append(name.strip())
    return out


CASES = [(g, gts, code) for g, bands in BANDS.items() for gts, code in bands]


@pytest.mark.parametrize(("gene", "genotypes", "code"), CASES, ids=[f"{g} {c}" for g, _, c in CASES])
def test_a_called_phenotype_finds_the_entries_the_database_holds_for_it(gene, genotypes, code):
    r = _call(gene, genotypes)
    assert r["phenotype_code"] == code
    names = _entry_names(gene)
    # What the database holds for THIS code, judged by the name it would print for that code.
    from pgx.cpic_tables import RESULT_CODES
    for_code = [n for n in names if RESULT_CODES.get(n.strip()) == code]
    if not for_code:
        return          # no entry for this band: the page says so, correctly, and folds the others
    assert any(_pheno_key(n) == _pheno_key(r["phenotype"]) for n in for_code), (
        f"{gene} {code}: the database holds {len(for_code)} entries for this phenotype and the call prints "
        f"{r['phenotype']!r}, which matches none of them")


def test_cyp2d6_ultrarapid_finds_its_fifty_entries():
    # CYP2D6 is an activity-score gene, so E-275's first pass never touched it; its band read
    # "Rapid / Ultra-rapid Metabolizer" and matched nothing. It is reachable through the read path.
    label = pc.GENES["CYP2D6"]["phenotype_bins"][-1][1]
    matching = [n for n in _entry_names("CYP2D6") if _pheno_key(n) == _pheno_key(label)]
    assert len(matching) >= 50, f"CYP2D6's top band {label!r} matches {len(matching)} entries"
    assert "ultra-rapid" in label.lower(), "the engine's own wording is kept as a gloss"


def test_a_normal_metabolizer_now_has_entries_of_their_own():
    """THIS TEST USED TO ASSERT THE OPPOSITE, and the reversal is the point (E-280).

    It read: CYP2C9 holds no Normal Metabolizer entry, so a normal metabolizer matching none is correct and not a
    defect. That was true of the TABLE and never of CPIC. The table was silent because
    `scripts/build_cpic_cc0_tables.py` dropped every row whose phenotype label said "normal", on the assumption that
    a normal metabolizer needs nothing said -- wrong even here, and dangerous for CYP3A5, whose expresser needs a
    1.5-2x tacrolimus increase. With the filter fixed the premise is gone, so this pins what replaced it: the
    entries exist, and the call that was told there was nothing finds them."""
    from pgx.cpic_tables import RESULT_CODES
    normal = [n for n in _entry_names("CYP2C9") if RESULT_CODES.get(n.strip()) == "NM"]
    assert normal, "CYP2C9's normal-metabolizer entries are missing again"
    r = _call("CYP2C9", {"rs1799853": "CC", "rs1057910": "AA", "rs28371686": "CC"})
    assert r["phenotype_code"] == "NM"
    assert any(_pheno_key(n) == _pheno_key(r["phenotype"]) for n in normal), (
        f"the call prints {r['phenotype']!r}, which matches none of its own entries")


# ── E-274: the whole path, not its two ends ─────────────────────────────────

@pytest.mark.parametrize("genotype", ["CT", "TT"], ids=["*1/*80", "*80/*80"])
def test_a_tag_only_call_reaches_the_economics_and_is_excluded_with_its_reason(genotype):
    res = pc.analyze_pgx(pd.DataFrame.from_dict({"rs887829": {"genotype": genotype}}, orient="index"))
    summary = {g: r for g, r in res["per_gene"].items() if g == "UGT1A1"}
    rows = he._pgx_findings(summary)
    assert rows, "no econ row is the silent drop; the finding alone was not enough"
    for row in rows:
        assert row["estimated_genotype"] is True and row["valuation_state"] == "actionable_but_unvalued"
        assert row["qaly_gain"] is None and row["outcome_value"] is None, "an inferred genotype carries no value"
        assert "no dollar value is booked on an inferred genotype" in row["not_valued_reason"]
    kept, excluded = technically_unresolved_pgx(rows)
    assert kept == [] and [e["reason"] for e in excluded] == [EXCL_UGT1A1_TAG_ONLY] * len(excluded)


def test_a_genome_without_the_tag_reaches_the_economics_with_nothing():
    res = pc.analyze_pgx(pd.DataFrame.from_dict({"rs887829": {"genotype": "CC"}}, orient="index"))
    assert he._pgx_findings({g: r for g, r in res["per_gene"].items() if g == "UGT1A1"}) == []
