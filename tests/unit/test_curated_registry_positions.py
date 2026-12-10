# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Curated rows get GRCh38 positions; rows whose letters no plus-strand genotype can contain are refused.

SYNTHETIC GENOTYPES -- NOT A REAL PERSON.

Before 2026-11-10, 314 of the 610 rows in data/snp_database.json had no GRCh38 placement, because the coordinate
builder took its demand from production .py files and the allergy registry only. A whole-genome VCF that carries no
rsIDs could never name those rows, and `tier1_lookup` skipped them without a row or a counter, so the report's match
count was the only trace. The builder now requests every curated rsID.

Placing a row lets a reference block, a confident-region mask or a position-named record type it. That is only safe
when the curated risk letter can appear in a plus-strand genotype. Eighteen rows store a letter that cannot (the
complement of the registered ALT, a letter dbSNP does not list, or one letter at an insertion/deletion site). They are
refused with a reason instead of reading "no risk allele" for everyone. The author chose on 2026-11-10 to refuse them on
every file type, chips included, and to correct CFH rs1061170, whose stored risk allele was the Tyr402 letter.
"""
from __future__ import annotations

import json
import pathlib

import pandas as pd
import pytest

from core.allele_audit import audit
from core.rsid_coordinates import lookup
from core.tier1 import curated_letter_countable, curated_rows_without_position, tier1_lookup

ROOT = pathlib.Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))

#: dbSNP gives these no usable GRCh38 placement (no record, or a scaffold-only one).
UNPLACEABLE = {"rs77036831"}       # RC4a (2026-12-01) retired the withdrawn or unknown rsIDs rs34602416, rs71748309, rs4646994, rs1129044 and rs909241

#: Curated letters a plus-strand genotype can never contain, as `core.allele_audit` flags them on risk_allele.
REFUSED_BY_LETTER = {
    "rs80338939", "rs121908769", "rs121909001", "rs9344026",       # RC4a retired or re-keyed NOD2 rs5743293, FBN1 rs140803, ZNF652 rs2810226 and UGT1A1 rs8175347
}
#: ESR1 rs9342590, CDKN2A rs187429064, LIN28B rs9536614 and CLOCK rs10925130 were retired, and NBPF3 re-keyed from rs6584433 to rs4654748, on 2026-11-30 (the project's decision).
#: P1.1b (2026-11-30): SLC26A4 and ABCC9 re-keyed, SLC6A2 rs36017's letters corrected, HJV, ARSE, PRDM16 and FOXO3 rs2811222 retired.
#: The HLA-B*57:01 proxy rs763035 was retired the same day (P1.1c, the project's decision: abacavir risk is read from rs2395029 and HLA typing).

#: High-significance rows whose risk allele is the GRCh38 reference base. The first four fired on an all-reference
#: genome before this change too; CFH rs1061170 joined them when its risk allele was corrected to C (His402), which the
#: GRCh38 reference carries.
HIGH_REFERENCE_RISK = {"rs4988235", "rs2476601", "rs11591147", "rs12498742", "rs1061170"}


def _block(rsid: str) -> dict:
    c = lookup(rsid)
    return {"rsid": rsid, "chrom": c.chrom, "pos": c.pos, "genotype": None, "alt_dosage": 0,
            "source": "wgs_refblock", "depth": 30}


def test_every_curated_rsid_is_requested_from_dbsnp():
    from tools.builders.build_rsid_coordinates import production_rsids
    demand = production_rsids()
    assert not [rs for rs in DB if rs not in demand]


def test_every_curated_rsid_has_a_registry_row():
    """Validated or recorded unresolved: either way `--only-missing` has nothing left to fetch for the database."""
    lines = (ROOT / "data" / "rsid_grch38_coordinates.tsv").read_text(encoding="utf-8").splitlines()[1:]
    have = {ln.split("\t")[0] for ln in lines}
    assert not [rs for rs in DB if rs not in have]


def test_only_the_unplaceable_rows_lack_a_position():
    assert {rs for rs in DB if lookup(rs) is None} == UNPLACEABLE


def test_the_letter_gate_refuses_exactly_the_rows_the_allele_audit_flags():
    gate = {rs for rs in DB if not curated_letter_countable(rs, DB[rs]["risk_allele"])[0]}
    assert gate == REFUSED_BY_LETTER
    flagged = {f.rsid for f in audit() if f.source == "snp_database" and f.field == "risk_allele"
               and f.kind in ("SIBLING_ALT", "WRONG_ORIENTATION", "NOT_A_REGISTERED_ALLELE")}
    assert gate == {rs for rs in flagged if lookup(rs) is not None}


@pytest.mark.parametrize("rsid", sorted(REFUSED_BY_LETTER))
def test_a_reference_block_never_reads_a_defective_row_as_negative(rsid):
    frame = pd.DataFrame([_block(rsid)]).set_index("rsid")
    results, _ = tier1_lookup(frame, {rsid: DB[rsid]})
    assert not [r for r in results if not r["unresolved"] and not r.get("risk_copies_estimated") and r["risk_copies"] == 0], results      # never a silent negative: refused, or a flagged value (E-182)
    assert all(r["unresolved_reason"] or r["strand_estimate"]["reason"] for r in results)


#: a SYNTHETIC defective row: FOXO3 rs2802292 (dbSNP G>T) storing the complement of its ALT (A) beside the reference G, the shape FOXO3 rs2811222 had before it was retired (P1.1b)
DEFECTIVE = ("rs2802292", {**DB["rs2802292"], "risk_allele": "A", "normal_allele": "G"})


def test_a_position_named_record_of_a_defective_row_is_refused():
    """The synthetic row stores A; dbSNP is G>T, so a carrier's record reads GT and never contains A."""
    rs, entry = DEFECTIVE
    frame = pd.DataFrame({"genotype": ["GT"], "source": ["wgs"]}, index=[rs])
    (r,), _ = tier1_lookup(frame, {rs: entry})
    assert r["risk_copies"] is None and r["risk_copies_estimated"] is True       # E-182: a flagged estimate, never a count
    assert "other strand" in r["strand_estimate"]["reason"]


def test_a_chip_genotype_of_a_defective_row_is_refused_too():
    """A chip reports the forward strand too, so the stored A never appears there either."""
    rs, entry = DEFECTIVE
    frame = pd.DataFrame({"genotype": ["GT"], "source": ["chip"]}, index=[rs])
    (r,), _ = tier1_lookup(frame, {rs: entry})
    assert r["risk_copies"] is None and r["risk_copies_estimated"] is True and r["evidence"] == "explicit"


@pytest.mark.parametrize("gt,copies", [("CC", 2), ("CT", 1), ("TT", 0)])
def test_cfh_y402h_counts_the_his402_c_allele(gt, copies):
    """dbSNP: NM_000186.4:c.1204C>T, p.His402Tyr. C is His402, the AMD risk allele; T is Tyr402."""
    row = DB["rs1061170"]
    assert (row["risk_allele"], row["normal_allele"]) == ("C", "T")
    assert "The C allele" in row["summary"] and "The T allele" not in row["summary"]
    (r,), _ = tier1_lookup(pd.DataFrame({"genotype": [gt], "source": ["chip"]}, index=["rs1061170"]),
                           {"rs1061170": row})
    assert r["risk_copies"] == copies and not r["unresolved"]


def test_an_all_reference_genome_gains_no_high_significance_finding():
    frame = pd.DataFrame([_block(rs) for rs in DB if lookup(rs) is not None]).set_index("rsid")
    results, _ = tier1_lookup(frame, DB)
    fires = {r["rsid"] for r in results if r["significance"] == "high" and not r["unresolved"] and r["risk_copies"]}
    assert fires == HIGH_REFERENCE_RISK


def test_a_genome_file_lists_the_rows_it_cannot_be_checked_for():
    from core.qc import run_qc
    from report.pages.qc import build_qc_html
    empty = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": ["AA"]}, index=["rs0"])
    unplaced = curated_rows_without_position(DB, empty)
    assert {u["rsid"] for u in unplaced} == UNPLACEABLE
    html = build_qc_html(run_qc(empty, tier1_unplaced=unplaced, db_size=len(DB)))
    assert f"Not checked on this file: <strong>{len(UNPLACEABLE)}</strong>" in html
    assert "rs77036831" in html                         # the one row left without a placement (the ACE rs4646994 example was retired in RC4a)


def test_a_run_with_nothing_unplaced_shows_no_such_line():
    from core.qc import run_qc
    from report.pages.qc import build_qc_html
    qc = run_qc(pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": ["AA"]}, index=["rs0"]))
    assert qc["tier1_unplaced"] == []
    assert "Not checked on this file" not in build_qc_html(qc)


_VCF_HEADER = [
    "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422,assembly=GRCh38>",
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]


@pytest.fixture
def alias_first_registry(monkeypatch):
    """The coordinate registry with a merge alias of rs699 (AGT M235T) placed AHEAD of rs699, at the same position.

    That was the state on 2026-11-10: the curated row rs4714, merged into rs699 by dbSNP, sorted first, so GIAB HG002's
    AG call at AGT was named rs4714 and rs699 read as absent. The rs4714 row was retired on 2026-11-11; the alias here
    is synthetic, kept so the ordering guard is still tested against the case that motivated it.
    """
    import dataclasses

    import core.rsid_coordinates as rc
    real = rc._load()
    agt = real[0]["rs699"]
    alias = dataclasses.replace(agt, rsid="rs4714", canonical_rsid="rs699")
    coords = {"rs4714": alias, **{k: v for k, v in real[0].items() if k != "rs4714"}}
    monkeypatch.setattr(rc, "_load", lambda: (coords, real[1]))
    rc._by_position.cache_clear()
    yield
    rc._by_position.cache_clear()


def test_a_merge_alias_never_takes_its_canonical_rsids_position(alias_first_registry):
    """Current rsIDs come before merge aliases in every position map, whatever the file order."""
    from core.genome_input import _registry_position_map
    from core.rsid_coordinates import lookup_position
    assert _registry_position_map("grch38")[("1", 230710048)].rsid == "rs699"
    assert _registry_position_map("grch37")[("1", 230845794)].rsid == "rs699"
    assert lookup_position("1", 230710048).rsid == "rs699"


def test_the_retired_rs4714_row_is_gone():
    """Retired 2026-11-11 (project call): it was labeled GNB3 C825T, but dbSNP merges rs4714 into rs699 (AGT M235T).
    GNB3 C825T is rs5443, which has its own row."""
    assert "rs4714" not in DB and lookup("rs4714") is None
    assert DB["rs5443"]["gene"] == "GNB3"


def test_a_vcf_call_at_agt_is_named_rs699(tmp_path):
    from core.genome_input import enrich_and_profile_vcf
    p = tmp_path / "agt.vcf"
    p.write_text("\n".join([*_VCF_HEADER, "chr1\t230710048\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"]) + "\n")
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    empty.index.name = "rsid"
    df, _ = enrich_and_profile_vcf(empty, str(p), "grch38", log=lambda *_: None)
    assert "rs699" in df.index
    results, _ = tier1_lookup(df, {"rs699": DB["rs699"]})
    assert [(r["rsid"], r["risk_copies"]) for r in results] == [("rs699", 1)]


def test_no_curated_row_names_another_rows_variant():
    from core.tier1 import curated_rsid_is_distinct
    assert {rs for rs in DB if not curated_rsid_is_distinct(rs, DB)[0]} == set()


#: dbSNP merged rs121912747 (SLC4A1) into rs121912745; the canonical row here is SYNTHETIC, so the rule has a case. RC4a (2026-12-01) re-keyed the curated row and the carrier
#: panel to rs121912745; the merged-rsID row is the one main 6bf5c36b held.
_FORMER_SLC4A1 = json.loads((pathlib.Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "rc4a_flagged_rows_before.json").read_text(encoding="utf-8"))["rows"]["rs121912747"]
_DUPLICATE_DB = {"rs121912747": _FORMER_SLC4A1,
                 "rs121912745": {**_FORMER_SLC4A1, "name": "synthetic canonical row"}}


@pytest.mark.parametrize("frame", [
    pd.DataFrame([{"rsid": "rs121912747", "chrom": "17", "pos": 44255708, "genotype": None, "alt_dosage": 0,
                   "source": "wgs_refblock", "depth": 30}]).set_index("rsid"),
    pd.DataFrame({"genotype": ["AG"], "source": ["chip"]}, index=["rs121912747"]),
], ids=["reference_block", "chip"])
def test_a_row_merged_into_another_rows_rsid_is_refused(frame):
    results, _ = tier1_lookup(frame, _DUPLICATE_DB)
    (r,) = [x for x in results if x["rsid"] == "rs121912747"]
    assert r["unresolved"] and r["risk_copies"] == 0
    assert "merged rs121912747 into rs121912745" in r["unresolved_reason"]


@pytest.mark.parametrize("build,contig,pos", [("grch38", "chr17", 44255708), ("grch37", "17", 42333076)])
def test_a_vcf_call_at_slc4a1_is_named_by_its_curated_row_on_both_builds(tmp_path, build, contig, pos):
    """dbSNP merged the curated rs121912747 into rs121912745, which no curated row uses. On GRCh37 the position was
    named rs121912745, so a carrier's call matched no row and the high-significance finding was silently missing
    (found 2026-11-12). A curated rsID now outranks an uncurated one at a shared position."""
    from core.genome_input import enrich_and_profile_vcf
    asm = "GRCh38" if build == "grch38" else "GRCh37"
    p = tmp_path / "slc4a1.vcf"
    p.write_text("\n".join([
        "##fileformat=VCFv4.2", f"##contig=<ID={contig},length=83257441,assembly={asm}>", _VCF_HEADER[2], _VCF_HEADER[3],
        f"{contig}\t{pos}\t.\tG\tA\t50\tPASS\t.\tGT\t0/1"]) + "\n")
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    empty.index.name = "rsid"
    df, _ = enrich_and_profile_vcf(empty, str(p), build, log=lambda *_: None)
    results, _ = tier1_lookup(df, {"rs121912745": DB["rs121912745"]})            # RC4a: the curated row and the carrier panel are keyed to rs121912745
    assert [(r["rsid"], r["risk_copies"], r["unresolved"]) for r in results] == [("rs121912745", 1, False)]


def test_curated_rows_outrank_uncurated_ones_at_a_shared_position():
    from core.rsid_coordinates import canonical_first
    order = [rs for rs, _ in canonical_first()]
    assert order.index("rs121912745") < order.index("rs121912747")            # the curated rsID first (rs121912745 since RC4a)
