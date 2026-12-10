# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Unit tests for clinical_variants.py (Phase-2 ClinVar screen)."""

from __future__ import annotations

import pytest

from risk import clinical_variants as cv

# ── pure helpers ──────────────────────────────────────────────────────────────

@pytest.mark.parametrize("sig,expected", [
    ("Pathogenic", True), ("Likely_pathogenic", True),
    ("Pathogenic/Likely_pathogenic", True),
    ("Uncertain_significance", False), ("Benign", False),
    ("Likely_benign", False),
    ("Conflicting_classifications_of_pathogenicity", False),
    ("", False),
])
def test_is_pathogenic_sig(sig, expected):
    assert cv.is_pathogenic_sig(sig) is expected


@pytest.mark.parametrize("rev,stars", [
    ("practice_guideline", 4),
    ("reviewed_by_expert_panel", 3),
    ("criteria_provided,_multiple_submitters,_no_conflicts", 2),
    ("criteria_provided,_single_submitter", 1),
    ("no_assertion_criteria_provided", 0),
    ("nonsense", 0),
])
def test_revstat_to_stars(rev, stars):
    assert cv.revstat_to_stars(rev) == stars


def test_norm_key_snv_identity():
    assert cv.norm_key("chr17", 100, "C", "T") == ("17", 100, "C", "T")


def test_norm_key_indel_trims_anchor_base():
    # AG>A (del) and a right-anchored representation collapse to the same key
    assert cv.norm_key("1", 100, "AG", "A") == cv.norm_key("1", 100, "AGG", "AG")


@pytest.mark.parametrize("gt,alt_idx,expected", [
    ("0/1", 1, "heterozygous"),
    ("1/1", 1, "homozygous"),
    ("1/2", 1, "heterozygous"),   # matched ALT1 in a multiallelic sample
    ("1/2", 2, "heterozygous"),
    ("1", 1, "hemizygous"),
    ("0/0", 1, None),             # doesn't carry the allele
    ("./.", 1, None),
    ("0/1:35", 1, "heterozygous"),
])
def test_zygosity_for_alt(gt, alt_idx, expected):
    assert cv.zygosity_for_alt(gt, alt_idx) == expected


@pytest.mark.parametrize("gt,chrom,expected", [
    (".|1", "X", "hemizygous"),     # phased caller, male non-PAR X (defect D3)
    ("1|.", "chrX", "hemizygous"),
    (".|1", "Y", "hemizygous"),
    (".|1", "MT", "hemizygous"),
    (".|0", "X", None),            # half-call of REFERENCE: not carried
    (".|1", "7", None),            # autosome: a partial no-call, not a call
    (".|1", None, None),           # no contig supplied: unchanged behavior
    (".|.", "X", None),
])
def test_half_missing_call_is_hemizygous_only_on_haploid_contigs(gt, chrom, expected):
    assert cv.zygosity_for_alt(gt, 1, chrom) == expected


@pytest.mark.parametrize("chrom,pos,expected", [
    ("X", 1_000_000, None),        # PAR1 (both builds): a male is diploid here
    ("X", 155_000_000, None),      # PAR2 of GRCh37 and GRCh38 overlap region
    ("X", 73_000_000, "hemizygous"),  # non-PAR X
    ("Y", 20_000_000, "hemizygous"),
    ("Y", 1_000_000, None),        # Y PAR1
])
def test_pseudoautosomal_half_calls_stay_partial_no_calls(chrom, pos, expected):
    assert cv.zygosity_for_alt(".|1", 1, chrom, pos) == expected


# ── end-to-end distill + analyze against synthetic fixtures ───────────────────

_CLINVAR_ROWS = [
    ("17", "41250000", "C", "T", "Pathogenic",
     "criteria_provided,_multiple_submitters,_no_conflicts", "BRCA1", "HBOC", "single_nucleotide_variant"),
    ("7", "117199644", "A", "G", "Likely_pathogenic",
     "criteria_provided,_single_submitter", "CFTR", "Cystic_fibrosis", "single_nucleotide_variant"),
    ("7", "117199700", "G", "T", "Pathogenic",
     "reviewed_by_expert_panel", "CFTR", "Cystic_fibrosis", "single_nucleotide_variant"),
    ("15", "72346580", "C", "A", "Pathogenic",
     "criteria_provided,_multiple_submitters,_no_conflicts", "HEXA", "Tay-Sachs", "single_nucleotide_variant"),
    ("1", "45797000", "AG", "A", "Pathogenic",
     "criteria_provided,_single_submitter", "MUTYH", "MAP", "Deletion"),
    ("17", "7670000", "G", "A", "Uncertain_significance",
     "criteria_provided,_single_submitter", "TP53", "Li-Fraumeni", "single_nucleotide_variant"),
    ("2", "1000", "C", "G", "Pathogenic",
     "no_assertion_criteria_provided", "FOO", "x", "single_nucleotide_variant"),
    ("2", "2000", "C", "G", "Benign",
     "criteria_provided,_single_submitter", "BAR", "y", "single_nucleotide_variant"),
]


@pytest.fixture()
def clinvar_table(tmp_path, monkeypatch):
    raw = tmp_path / "clinvar_raw.vcf"
    with open(raw, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, p, r, a, sig, rev, gene, dn, vc in _CLINVAR_ROWS:
            f.write(f"{c}\t{p}\t.\t{r}\t{a}\t.\t.\t"
                    f"CLNSIG={sig};CLNREVSTAT={rev};GENEINFO={gene}:1;CLNDN={dn};CLNVC={vc}\n")
    cvar_dir = tmp_path / "clinvar"
    cvar_dir.mkdir()
    dist = cvar_dir / "clinvar_plp_grch38.tsv.gz"
    n = cv.distill_clinvar_vcf(str(raw), str(dist), log=None)
    monkeypatch.setattr(cv, "CLINVAR_DIR", cvar_dir)
    return n


def _write_user_vcf(tmp_path, variants):
    p = tmp_path / "user.vcf"
    with open(p, "w") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
        for c, pos, r, a, gt in variants:
            f.write(f"{c}\t{pos}\t.\t{r}\t{a}\t.\t.\t.\tGT\t{gt}\n")
    return str(p)


def test_distill_keeps_clinvar_molecular_consequence_and_an_older_table_still_loads(tmp_path, monkeypatch):
    """The mc column (2026-10-09) carries ClinVar's MC as Sequence Ontology names; a table distilled before it loads with mc empty."""
    import gzip
    raw = tmp_path / "raw.vcf"
    raw.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "11\t17387155\t.\tG\tA\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter;GENEINFO=KCNJ11:3767;"
                   "CLNDN=Permanent_neonatal_diabetes_mellitus;CLNVC=single_nucleotide_variant;MC=SO:0001587|nonsense\n"
                   "11\t17387490\t.\tC\tT\t.\t.\tCLNSIG=Pathogenic;CLNREVSTAT=criteria_provided,_single_submitter;GENEINFO=KCNJ11:3767;"
                   "CLNDN=Permanent_neonatal_diabetes_mellitus;CLNVC=single_nucleotide_variant;"
                   "MC=SO:0001583|missense_variant,SO:0001627|intron_variant\n")
    d = tmp_path / "clinvar"
    d.mkdir()
    assert cv.distill_clinvar_vcf(str(raw), str(d / "clinvar_plp_grch38.tsv.gz"), log=None) == 2
    monkeypatch.setattr(cv, "CLINVAR_DIR", d)
    t = cv.load_clinvar_table("grch38")
    assert t[("11", 17387155, "G", "A")]["mc"] == "nonsense"
    assert t[("11", 17387490, "C", "T")]["mc"] == "missense_variant,intron_variant"
    old = d / "clinvar_plp_grch37.tsv.gz"
    with gzip.open(old, "wt") as f:
        f.write("chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\tvc\tis_vus\n"
                "11\t17408503\tG\tA\tPathogenic\t1\tKCNJ11\tx\tsingle_nucleotide_variant\t0\n")
    assert cv.load_clinvar_table("grch37")[("11", 17408503, "G", "A")]["mc"] == ""


def test_distill_keeps_plp_and_acmg_vus_only(clinvar_table):
    # 5 P/LP + 1 VUS-in-ACMG(TP53) + 1 zero-star P/LP(FOO) = 7; Benign dropped
    assert clinvar_table == 7


def test_full_screen_classifies_every_branch(clinvar_table, tmp_path):
    user = _write_user_vcf(tmp_path, [
        ("17", "41250000", "C", "T", "0/1"),   # BRCA1 het -> actionable
        ("7", "117199644", "A", "G", "0/1"),    # CFTR het #1
        ("7", "117199700", "G", "T", "0/1"),    # CFTR het #2 -> compound-het
        ("15", "72346580", "C", "A", "1/1"),    # HEXA hom -> affected
        ("1", "45797000", "AG", "A", "0/1"),    # MUTYH indel het -> carrier
        ("17", "7670000", "G", "A", "0/1"),     # TP53 VUS
        ("2", "1000", "C", "G", "0/1"),         # 0-star -> excluded
        ("9", "5000", "A", "G", "0/1"),         # no match
    ])
    r = cv.analyze_clinical_variants(user, "grch38", inferred_sex="M")
    assert r["available"]
    b = r["buckets"]
    assert len(b["actionable"]) == 1 and b["actionable"][0]["gene"] == "BRCA1"
    assert len(b["affected"]) == 1 and b["affected"][0]["gene"] == "HEXA"
    assert len(b["possible_compound_het"]) == 2  # both CFTR variants flagged
    assert len(b["carrier"]) == 1 and b["carrier"][0]["gene"] == "MUTYH"
    assert r["n_vus_in_acmg"] == 1               # TP53 VUS counted, not a finding
    assert r["n_excluded_0star"] == 1            # FOO excluded
    assert r["negative_disclaimer"]


def test_build_gate_refuses_unknown(clinvar_table, tmp_path):
    user = _write_user_vcf(tmp_path, [("17", "41250000", "C", "T", "0/1")])
    r = cv.analyze_clinical_variants(user, "unknown")
    assert r["available"] is False


def test_missing_table_degrades_gracefully(tmp_path, monkeypatch):
    # BOTH sources suppressed. There are now two: the full distilled table and
    # the committed two-record sample subset. The premise of this test is that
    # no table exists at all, so both have to be absent for it to test that.
    monkeypatch.setattr(cv, "CLINVAR_DIR", tmp_path / "nonexistent")
    monkeypatch.setattr(cv, "SAMPLE_SUBSETS", {})
    user = _write_user_vcf(tmp_path, [("1", "1", "C", "T", "0/1")])
    r = cv.analyze_clinical_variants(user, "grch38")
    assert r["available"] is False
    assert "setup.py" in r["reason"]
    assert r["negative_disclaimer"]


def test_sample_subset_is_used_only_as_a_fallback_and_says_so(tmp_path, monkeypatch):
    """The committed subset makes the sample reproducible without pretending
    to be a genome-wide screen.

    `reference/` is gitignored, so a clean clone has no ClinVar table and the
    documented `make_econ_sample.py` command produced a report that rendered
    correctly and disagreed with the committed sample — the screen matched
    nothing and everything fell through to the generic bucket. Silent fallback
    is the unacceptable outcome, so the fallback announces itself.
    """
    monkeypatch.setattr(cv, "CLINVAR_DIR", tmp_path / "nonexistent")
    # Both builds ship a subset: the sample is GRCh37, and the GRCh38 one is
    # kept for a GRCh38 input.
    for b, path in cv.SAMPLE_SUBSETS.items():
        assert path.exists(), f"the {b} subset must be committed"

    table = cv.load_clinvar_table("grch37")
    assert table, "the subset must load when the full table is absent"
    assert cv.subset_in_use() is True
    assert len(table) <= 25, ("the subset must stay minimal — it covers only the\n        variants this repository's own sample input can match, not a panel")

    # It covers the sample's own variants and nothing more.
    assert cv.norm_key("19", 11200225, "A", "C") in table   # LDLR, GRCh37
    assert cv.norm_key("17", 41197728, "G", "C") in table   # BRCA1, GRCh37

    # A build with no committed subset gets no fallback: screening a genome
    # against another build's coordinates is the defect the build guard exists
    # to prevent.
    assert cv.load_clinvar_table("hg99") is None

    # And a run that used it must say the coverage is partial.
    user = _write_user_vcf(tmp_path, [("19", "11200225", "A", "C", "0/1")])
    r = cv.analyze_clinical_variants(user, "grch37")
    assert r.get("clinvar_subset_only") is True
    assert "NOT a genome-wide screen" in r.get("coverage_note", "")


def test_freshness_fields_surface_and_flag_stale(clinvar_table, tmp_path, monkeypatch):
    import datetime
    import json
    # write a 60-day-old meta sidecar next to the distilled table
    meta = cv.CLINVAR_DIR / "clinvar_plp_grch38.meta.json"
    old = (datetime.datetime.now() - datetime.timedelta(days=60)).isoformat(timespec="seconds")
    meta.write_text(json.dumps({"distilled": old, "source_last_modified": "x", "rows": 7}))
    user = _write_user_vcf(tmp_path, [("17", "41250000", "C", "T", "0/1")])
    r = cv.analyze_clinical_variants(user, "grch38")
    assert r["available"]
    assert r["clinvar_date"] == old
    assert r["clinvar_stale"] is True     # >45 days → stale


def test_negative_result_disclaimer_always_present(clinvar_table, tmp_path):
    user = _write_user_vcf(tmp_path, [("9", "999", "A", "G", "0/1")])  # no matches
    r = cv.analyze_clinical_variants(user, "grch38")
    assert r["available"] and r["n_plp"] == 0
    assert "not" in r["negative_disclaimer"].lower()
