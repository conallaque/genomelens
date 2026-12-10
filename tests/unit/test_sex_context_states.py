# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Sex context states (2026-09-26): a pathogenic BRCA2 finding is valued on
the pathway its sex supports, and an unresolved sex is shown as both
branches -- never as "no economic value"."""
import pytest

import econ.modeled_total as MT
from econ import monetization_state as MS
from tests.unit.test_bennette_carriers import _evidence_haircut

BRCA2 = {"kind": "coi", "gene": "BRCA2", "label": "BRCA2 pathogenic variant (heterozygous)",
         "coi_key": "BreastOvarian", "condition": "Hereditary breast and ovarian cancer",
         "econ_inert": True, "econ_status": "econ_needs_state_specific_pathway"}


def _build(sex):
    return MT.build(disease_rows=[dict(BRCA2)], fwe_rows=[], pgx_table={},
                    evidence_haircut=_evidence_haircut, wtp=100_000.0,
                    test_cost=599.0, sex=sex, age=45)


def test_pathogenic_brca2_female_receives_the_female_pathway():
    o = _build("female")
    assert o["sex_context"]["state"] == MT.SEX_KNOWN_FEMALE
    (d,) = [x for x in o["decisions"] if x["decision"] == "carrier_hboc"]
    assert d["nmb"] > 0 and o["evidence_supported_value"] == pytest.approx(d["nmb"])
    assert o["sex_branches"] is None


def test_pathogenic_brca2_male_is_actionable_not_valueless():
    o = _build("male")
    assert o["sex_context"]["state"] == MT.SEX_KNOWN_MALE
    assert not [x for x in o["decisions"] if str(x["decision"]).startswith("carrier_hboc")]
    male = [x for x in o["excluded"] if x.get("reason") == MT.EXCL_MALE_BRCA]
    assert male, "the male breast pathway must be recorded, not dropped"
    assert "breast pathway" in MT.EXCL_MALE_BRCA
    # the man's own priced pathway (2026-09-26): prostate screening, the
    # highest-NMB strategy of the UK NSC model, research-tier
    (d,) = [x for x in o["decisions"] if x["decision_key"] == "prostate_screening"]
    assert d["status"] in MT.RESEARCH
    counts = (o.get("monetization") or {}).get("counts") or {}
    assert counts.get(MS.State.ACTIONABLE_NO_ANCHOR.value, 0) >= 1
    assert "NO_VALUE" not in " ".join(counts)


def test_pathogenic_brca2_unknown_sex_is_conditional_on_both_branches_not_zero():
    o = _build(None)
    assert o["sex_context"]["state"] == MT.SEX_UNRESOLVED
    br = o["sex_branches"]
    assert set(br) == {MT.SEX_KNOWN_FEMALE, MT.SEX_KNOWN_MALE}
    f, m = br[MT.SEX_KNOWN_FEMALE], br[MT.SEX_KNOWN_MALE]
    assert f["evidence_supported_value"] == pytest.approx(_build("female")["evidence_supported_value"])
    assert m["evidence_supported_value"] == pytest.approx(_build("male")["evidence_supported_value"])
    assert m["actionable_without_anchor"], "the male branch keeps its actionability"
    lo, hi = o["evidence_supported_range_if_sex_unresolved"]
    assert hi > 0 and (lo, hi) == (min(f["evidence_supported_value"], m["evidence_supported_value"]),
                                   max(f["evidence_supported_value"], m["evidence_supported_value"]))
    # the female value is visible, conditional on sex, never silently zero
    assert any(c["decision"].startswith("carrier_hboc") for c in o["conditional"])


def test_a_known_sex_carries_its_provenance():
    o = MT.build(disease_rows=[dict(BRCA2)], fwe_rows=[], pgx_table={},
                 evidence_haircut=_evidence_haircut, wtp=100_000.0, test_cost=599.0,
                 sex="male", age=45,
                 sex_context={"source": "verified_public_metadata",
                              "detail": "https://my.pgp-hms.org/profile/hu0000"})
    assert o["sex_context"]["source"] == "verified_public_metadata"


PGP = "https://my.pgp-hms.org/profile/hu0000AA"


@pytest.mark.parametrize("measured,stated,source,want_sex,want_src,conflict", [
    # 1. verified public metadata precedes genomic inference; a CONFLICT
    #    between them withholds sex-dependent pathways (unresolved)
    ("male", "female", PGP, None, "conflict_withheld", True),
    ("male", "male", PGP, "male", "verified_public_metadata", False),
    # 2. genomic inference when there is no verified metadata
    ("female", None, None, "female", "genomic_inference", False),
    ("female", "male", None, "female", "genomic_inference", True),
    ("female", "male", "https://evil.example/profile", "female", "genomic_inference", True),
    # 3. an unverified --sex only fills a gap the DNA leaves
    ("unknown — no sex-chromosome data in this input", "male", None, "male",
     "operator_stated_unverified", False),
    # 4. unresolved
    ("unknown — no sex-chromosome data in this input", None, None, None, None, False),
])
def test_sex_precedence(measured, stated, source, want_sex, want_src, conflict):
    from pipeline import resolve_stated_sex
    q = resolve_stated_sex({"inferred_sex": measured}, stated, log=lambda *_: None,
                           stated_source=source)
    ctx = q["sex_context"]
    assert ctx["source"] == want_src and bool(ctx["conflict"]) is conflict
    assert ctx["state"] == (MT.SEX_KNOWN_MALE if want_sex == "male" else
                            MT.SEX_KNOWN_FEMALE if want_sex == "female" else MT.SEX_UNRESOLVED)
    if want_sex:
        assert q["inferred_sex"] == want_sex


def test_a_wellness_awareness_row_never_prices_a_drug_decision():
    """27 of 27 public genomes were priced NAT2-guided isoniazid from the
    detox table's awareness row while NAT2 was never called by the PGx
    module (2026-09-26)."""
    aware = {"gene": "NAT2", "label": "NAT2 — NAT2 slow acetylator — occupational cancer risk awareness",
             "finding": "NAT2 slow acetylator — occupational cancer risk awareness",
             "economic_pathway_id": "detox:nat2", "confidence": "low"}
    genes, _ = MT.routed_genes([], [aware])
    assert "NAT2" not in genes


def test_a_conflict_withholds_sex_dependent_pathways_as_both_branches():
    from pipeline import resolve_stated_sex
    q = resolve_stated_sex({"inferred_sex": "male"}, "female", log=lambda *_: None,
                           stated_source=PGP)
    assert q["sex_context"]["state"] == MT.SEX_UNRESOLVED
    assert q["inferred_sex"].startswith("unknown")
    # the economics then receives no sex and shows both branches, never $0
    o = MT.build(disease_rows=[dict(BRCA2)], fwe_rows=[], pgx_table={},
                 evidence_haircut=_evidence_haircut, wtp=100_000.0, test_cost=599.0,
                 sex=None, age=45, sex_context=q["sex_context"])
    assert o["sex_context"]["conflict"] and o["sex_branches"]
    assert o["evidence_supported_range_if_sex_unresolved"][1] > 0


def test_header_only_y_contig_and_missing_y_calls_decide_nothing(tmp_path):
    """A chrY ##contig line is not maleness; absent Y calls are not
    femaleness: only the X calls decide."""
    import gzip
    from core import qc

    def vcf(name, x_gts):
        p = tmp_path / name
        with gzip.open(p, "wt") as f:
            f.write("##fileformat=VCFv4.2\n##contig=<ID=chrX,length=155270560>\n"
                    "##contig=<ID=chrY,length=59373566>\n"
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
            pos = 3_000_000
            for g in x_gts:
                pos += 50
                f.write(f"chrX\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t{g}\n")
        return str(p)
    assert qc.sex_from_vcf(vcf("none.vcf.gz", []))[0] == qc.SEX_NOT_DETERMINABLE
    assert qc.sex_from_vcf(vcf("few.vcf.gz", ["1/1"] * 50))[0] == qc.SEX_NOT_DETERMINABLE
    assert qc.sex_from_vcf(vcf("m.vcf.gz", ["1/1"] * 1800 + ["0/1"] * 200))[0] == "male"
    assert qc.sex_from_vcf(vcf("f.vcf.gz", ["0/1"] * 1300 + ["1/1"] * 700))[0] == "female"


@pytest.mark.parametrize("bad", [
    {"econ_status": "econ_identity_not_verified"},
    {"registry_basis": "hypothetical"},
    {"econ_status": "econ_not_actionable"}])
def test_a_nonqualifying_brca2_row_stays_excluded_in_every_sex_branch(bad):
    row = {**BRCA2, **bad}
    for sx in ("female", "male", None):
        o = MT.build(disease_rows=[row], fwe_rows=[], pgx_table={},
                     evidence_haircut=_evidence_haircut, wtp=100_000.0,
                     test_cost=599.0, sex=sx, age=45)
        assert not [d for d in o["decisions"] if str(d["decision"]).startswith("carrier_hboc")]
        assert not [c for c in o["conditional"] if str(c["decision"]).startswith("carrier_hboc")]
        for br in (o.get("sex_branches") or {}).values():
            assert br["evidence_supported_value"] == 0.0


def test_an_intermediate_nat2_acetylator_is_not_labelled_slow():
    """The intermediate text says "(one slow allele)"; the keyword match
    labeled every intermediate acetylator slow (27 of 27, 2026-09-26)."""
    from econ.health_economics import _detox_findings
    def res(impact, text):
        return {"available": True, "findings": [{"gene": "NAT2", "impact": impact,
                                                 "result": text, "trait": "NAT2"}]}
    assert not _detox_findings(res("intermediate", "Intermediate NAT2 acetylator (one slow allele) — between the fast and slow phenotypes."))
    assert not _detox_findings(res("typical", "Predicted FAST/normal NAT2 acetylator"))
    slow = _detox_findings(res("reduced-clearance", "Predicted SLOW NAT2 acetylator."))
    assert slow and "slow acetylator" in slow[0]["finding"].lower()
