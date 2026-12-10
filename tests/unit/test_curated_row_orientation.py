# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P1.1 (2026-11-30): every curated row has a strand status from dbSNP's plus-strand record (`data/curated_row_orientation.tsv`).

The guard: the table has one line per row of `data/snp_database.json`, its letters are the table's letters, and a rebuild from the committed inputs reproduces it. One
test per outcome class follows, and the rows tier 1 estimates on the row's own strand are exactly the ones the table says cannot be settled.
"""
from __future__ import annotations

import contextlib
import io
import json
from pathlib import Path

import pandas as pd
import pytest

from core.tier1 import tier1_lookup
from tools.builders import build_curated_row_orientation as B

ROOT = Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text())
ROWS = {ln.split("\t")[0]: dict(zip(B.HEADER, ln.split("\t"), strict=False)) for ln in B.OUT.read_text().splitlines() if ln and not ln.startswith(("#", "rsid\t"))}


def test_every_curated_row_has_one_orientation_status():
    assert set(ROWS) == set(DB)
    assert {r["status"] for r in ROWS.values()} <= set(B.STATUSES)
    for rs, r in ROWS.items():
        assert (r["risk_allele"], r["normal_allele"]) == (str(DB[rs].get("risk_allele") or "").upper(), str(DB[rs].get("normal_allele") or "").upper()), rs


def test_the_committed_table_is_what_the_builder_writes():
    assert B.build(None) == B.OUT.read_text()


def _status(rs: str) -> str:
    return ROWS[rs]["status"]


def test_the_rule_settles_a_row_by_letters_frequency_or_gene_strand():
    assert B.classify("T", "C", "C", ["T"], {}, "") == ("verified_plus_letters", "T is an allele of C>T and A is not")
    assert B.classify("A", "G", "G", ["A", "T"], {"A": 0.3, "T": 0.001, "G": 0.699}, "")[0] == "verified_plus_frequency"
    assert B.classify("A", "G", "G", ["A", "T"], {"A": 0.0001, "G": 0.9999}, "")[0] == "verified_plus_frequency"
    assert B.classify("G", "C", "C", ["G"], {"G": 0.4, "C": 0.6}, "plus")[0] == "verified_plus_gene"
    assert B.classify("G", "C", "C", ["G"], {"G": 0.4, "C": 0.6}, "minus") is None          # a palindromic pair at a minus-strand gene needs a verdict
    assert B.classify("T", "C", "G", ["A"], {}, "minus") is None                             # letters on the other strand need a verdict
    assert B.classify("DEL", "", "A", ["G"], {}, "")[0] == "not_assessable"


@pytest.mark.parametrize("rs,status", [("rs429358", "verified_plus_letters"), ("rs143383", "verified_plus_frequency"), ("rs4654748", "verified_plus_frequency"),
                                       ("rs1042522", "verified_named_allele"), ("rs334", "verified_named_allele"), ("rs523349", "complemented"),
                                       ("rs1265181", "verified_named_allele"), ("rs2070951", "complemented"),
                                       ("rs2430561", "read_as_plus_unconfirmed"), ("rs2304672", "needs_recuration"), ("rs111033313", "verified_plus_frequency"), ("rs11046205", "verified_plus_letters"), ("rs36017", "verified_plus_gene"), ("rs7041", "verified_plus_frequency")])
def test_a_row_of_each_class(rs, status):
    if rs not in ROWS:
        pytest.skip(f"{rs} is not a curated row")
    assert _status(rs) == status


def test_the_complemented_row_holds_the_plus_strand_letters_its_sentence_names():
    e = DB["rs523349"]
    assert (e["risk_allele"], e["normal_allele"]) == ("G", "C")
    assert "G allele (coding-strand C) = L variant" in e["summary"] and "E-188" in e["provenance_note"]


def test_a_verdict_is_listed_only_where_the_rule_cannot_settle_the_row():
    """A verdict for a row the rule settles would hide a change in the rule; re-curation is the exception (a row that does not fit dbSNP whatever its strand)."""
    for rs, (status, _why) in B.VERDICTS.items():
        r = ROWS[rs]
        ref, alts = [*r["site"].split(">"), ""][:2]
        from core.tier1 import _site_frequencies
        ruled = B.classify(r["risk_allele"], r["normal_allele"], ref, [a for a in alts.split("/") if a], _site_frequencies().get(rs, ("", {}))[1], r["gene_orientation"])
        assert ruled is None or ruled[0] == "not_assessable" or status == "needs_recuration", (rs, ruled)


def _row_estimated(rs: str) -> bool:
    """Does tier 1 estimate this row on its own strand for any genotype of the site's letters, on a whole-genome file (where the file's strand is never in doubt)?"""
    site = ROWS[rs]["site"]
    if not site:
        return False
    ref, alts = site.split(">")
    letters = sorted({ref, *alts.split("/")} | ({ROWS[rs]["risk_allele"]} & set("ACGT")))
    for i, a in enumerate(letters):
        for b in letters[i:]:
            frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [a + b], "source": ["wgs"]}, index=pd.Index([rs], name="rsid"))
            with contextlib.redirect_stdout(io.StringIO()):
                [r], _ = tier1_lookup(frame, {rs: DB[rs]})
            if r.get("risk_copies_estimated") and (r.get("strand_estimate") or {}).get("flag") == "estimated: strand not confirmed":
                return True
    return False


def test_tier1_estimates_a_rows_strand_only_where_the_table_says_it_cannot_be_settled():
    estimated = {rs for rs in ROWS if _row_estimated(rs)}
    assert estimated <= {rs for rs, r in ROWS.items() if r["status"] in ("estimated_held", "needs_recuration")}
    assert {rs for rs, r in ROWS.items() if r["status"] == "estimated_held"} <= estimated
    assert len(estimated) == 0            # 2026-11-30: P1.1 measured 10; the project's decisions (P1.1c) settled three and P1.1b re-curated or retired the other seven
