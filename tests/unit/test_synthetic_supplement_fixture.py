# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The synthetic supplement WGS fixture reads as intended through the pipeline's own parse path. SYNTHETIC - NOT A REAL PERSON.

The fixture (`SYN-SUPP-RULES` / `SYN-SUPP-ALLREF` *.snp-indel.genome.vcf.gz) is a DRAGEN-style gVCF built by
a synthetic-fixture generator kept outside the repository. It has no rsIDs; it has `<NON_REF>` reference
blocks (depth >= 30, GQ 60) around every supplement rule locus and over the whole transcript span of CYP24A1, HFE, G6PD
and BTD, plus, in RULES, an explicit `ALT,<NON_REF>` call at 16 of the 17 loci the supplement rules read. The genotypes
are hand-chosen to make the rules fire. They come from no person.

The path is the pipeline's own: analyze.parse_dna_file (no rsID-keyed SNPs, so an empty frame) -> core.genome_input
.enrich_and_profile_vcf (coordinate back-fill of explicit calls and reference blocks) -> the assay and build re-stamp
that pipeline.py applies after enrichment. Each locus is then read with core.locus_resolution.resolve_locus AND with the
dose accessor its rule uses (allele_dose / snp_registry.risk_dose_from_df). The two take different paths, and a locus
can carry a dose while having no genotype string.

Alleles are GRCh38 plus strand: the VCF writes them that way and the rules test plus-strand letters. Several
SNPRecord ancestral/derived pairs are transcript-strand. GC rs2282679 is the one that bites: its registry lists
"derived C", but the rule counts plus G.
"""
from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from core import assay, genome_input as gi
from core.evidence import capability_from_header
from core.locus_resolution import EXPLICIT_ALT, REFERENCE_BLOCK_HOM_REF, allele_dose, resolve_locus
from core.snp_registry import risk_dose_from_df

ROOT = Path(__file__).resolve().parents[2]
#: The fixture may sit in either place. tests/fixtures/synthetic/ is the only location .gitignore and
#: tools/privacy_guard.py let a VCF be committed from; tests/fixtures/synthetic_supplement_wgs/ is where it was first written.
CANDIDATE_DIRS = (ROOT / "tests" / "fixtures" / "synthetic" / "supplement_wgs",
                  ROOT / "tests" / "fixtures" / "synthetic_supplement_wgs")
SYNTHETIC = "SYNTHETIC - NOT A REAL PERSON"

#: rsid -> (RULES genotype, ALLREF genotype). Sorted allele strings as core.genome_input.vcf_gt_to_genotype emits them;
#: ALLREF is the GRCh38 reference base twice. rs6721961 is hom-ref inside a block in both.
EXPECTED = {
    "rs1801133": ("AG", "GG"),    # MTHFR C677T het (plus G>A)
    "rs1801131": ("GT", "TT"),    # MTHFR A1298C het (plus T>G)
    "rs4680": ("AA", "GG"),       # COMT Met/Met
    "rs10741657": ("GG", "AA"),   # CYP2R1: two plus-G low-25(OH)D alleles
    "rs2282679": ("GT", "TT"),    # GC: one plus-G low-25(OH)D allele
    "rs2228570": ("AG", "AA"),    # VDR FokI het
    "rs731236": ("AG", "AA"),     # VDR TaqI het (read by the vitamin D rule, not in _KEY_RULE_SNPS)
    "rs602662": ("AA", "GG"),     # FUT2 A/A
    "rs1801198": ("CG", "GG"),    # TCN2 776C/G (G is the GRCh38 REF)
    "rs855791": ("AG", "AA"),     # TMPRSS6: one A (A is the GRCh38 REF)
    "rs174547": ("CT", "TT"),     # FADS1 T het (T is the GRCh38 REF)
    "rs1799941": ("AG", "GG"),    # SHBG A carrier
    "rs1800795": ("CG", "CC"),    # IL6 -174G carrier
    "rs1695": ("AG", "AA"),       # GSTP1 105Val carrier
    "rs6721961": ("TT", "TT"),    # NRF2: reference block, T carried
    "rs762551": ("AC", "CC"),     # CYP1A2: one C (C is the GRCh38 REF)
    "rs1815739": ("CT", "CC"),    # ACTN3 R/X
}
BLOCK_IN_RULES = {"rs6721961"}

#: (rule accessor, rsid, effect allele, ref allele or None) -> (RULES dose, ALLREF dose). The accessor and the alleles
#: are the ones wellness/supplements.py passes (current rules; the MTHFR pair is the pre-audit 7f4a675 product rule).
DOSES = [
    ("risk", "rs4680", "A", "G", 2, 0),
    ("allele", "rs10741657", "G", None, 2, 0),
    ("allele", "rs2282679", "G", None, 1, 0),
    ("allele", "rs855791", "A", None, 1, 2),
    ("risk", "rs174547", "T", "C", 1, 2),
    ("risk", "rs762551", "C", "A", 1, 2),
    ("risk", "rs1815739", "C", "T", 1, 2),
    ("risk", "rs1801133", "T", "C", 1, 0),
    ("risk", "rs1801131", "C", "A", 1, 0),
]


def _fixture(variant: str) -> Path:
    name = f"SYN-SUPP-{variant.upper()}.snp-indel.genome.vcf.gz"
    for d in CANDIDATE_DIRS:
        if (d / name).exists():
            return d / name
    pytest.fail(f"{name} not found in {[str(d) for d in CANDIDATE_DIRS]}. It is git-ignored under synthetic_supplement_wgs/; "
                "regenerate it with make_synthetic_supplement_wgs.py or commit it under tests/fixtures/synthetic/supplement_wgs/.")


def _ingest(path: Path):
    """analyze.parse_dna_file -> enrich_and_profile_vcf -> the pipeline's assay/build re-stamp."""
    import analyze
    orig, analyze.log = analyze.log, (lambda *a, **k: None)
    try:
        df = analyze.parse_dna_file(str(path))
    finally:
        analyze.log = orig
    build = gi.detect_build_from_vcf_header(str(path))
    df, profile = gi.enrich_and_profile_vcf(df, str(path), build, log=lambda *a, **k: None)
    assay.stamp(df, assay.WGS)
    df.attrs["build"] = build
    return df, profile, build


@pytest.fixture(scope="module", params=["rules", "allref"])
def loaded(request):
    path = _fixture(request.param)
    df, profile, build = _ingest(path)
    return request.param, path, df, profile, build


def test_the_fixture_is_labelled_synthetic_and_reads_as_a_dragen_grch38_gvcf(loaded):
    variant, path, df, profile, build = loaded
    with gzip.open(path, "rt") as fh:
        header = [ln for ln in fh if ln.startswith("##")]
    assert any(SYNTHETIC in ln for ln in header[:5])
    cap, _ = capability_from_header(str(path))
    assert cap.name == "dragen" and cap.refblock_excludes_indels       # the ##source label does not displace the caller
    assert build == "grch38"
    assert profile["reference_blocks"] > 0 and profile["snv_records"] == (16 if variant == "rules" else 0)


def test_the_fixture_covers_every_supplement_rule_locus():
    from wellness.supplements import _KEY_RULE_SNPS
    assert {r[0] for r in _KEY_RULE_SNPS} <= set(EXPECTED), "a supplement rule reads a locus this fixture does not set"


@pytest.mark.parametrize("rsid", sorted(EXPECTED))
def test_each_rule_locus_resolves_to_the_intended_genotype(loaded, rsid):
    variant, _, df, _, _ = loaded
    obs = resolve_locus(df, rsid)
    want = EXPECTED[rsid][0 if variant == "rules" else 1]
    assert obs.genotype == want, f"{variant} {rsid}: {obs.state} {obs.genotype!r} ({obs.basis})"
    explicit = variant == "rules" and rsid not in BLOCK_IN_RULES
    assert obs.state == (EXPLICIT_ALT if explicit else REFERENCE_BLOCK_HOM_REF)
    assert obs.is_observed


@pytest.mark.parametrize("kind,rsid,effect,ref,rules_dose,allref_dose", DOSES, ids=[d[1] for d in DOSES])
def test_the_rules_own_dose_accessors_agree(loaded, kind, rsid, effect, ref, rules_dose, allref_dose):
    variant, _, df, _, _ = loaded
    dose = (allele_dose(df, rsid, effect).dose if kind == "allele"
            else risk_dose_from_df(df, rsid, risk_allele=effect, ref_allele=ref))
    assert dose == (rules_dose if variant == "rules" else allref_dose)


def test_all_four_safety_genes_are_read_and_not_triggered(loaded):
    """Reference blocks over the full transcript spans make each gene READ: not_triggered, never refused."""
    from risk.gene_detection import analyze_gene_detection
    from wellness import supplement_safety as ss
    _, path, _, _, build = loaded
    gd = analyze_gene_detection(str(path), build, conditions=["hfe_hh", "g6pd_def"], inferred_sex="male", assay_scope="WGS",
                                clinvar_table=None, mask=None)
    sd = ss.screen_safety_genes(str(path), build, inferred_sex="male", assay_scope="WGS", clinvar_table=None, mask=None)
    assert {g: sd["genes"][g]["coverage"]["read"] for g in ("CYP24A1", "BTD")} == {"CYP24A1": True, "BTD": True}
    assert {c: gd["conditions"][c]["status"] for c in ("hfe_hh", "g6pd_def")} == {"hfe_hh": "none_detected", "g6pd_def": "none_detected"}
    r = ss.assess_supplement_safety(gd, sd, assay="WGS", inferred_sex="male")
    assert {g: s["state"] for g, s in r["genes"].items()} == {g: ss.NOT_TRIGGERED for g in ss.GENES}
    assert r["blocks"] == [] and r["n_refused"] == 0
