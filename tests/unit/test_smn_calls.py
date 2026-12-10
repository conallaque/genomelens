# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SMN1 copy number from the DRAGEN SMN caller, and the SMA registry value's dosage gate (2026-10-13).

SYNTHETIC FILES -- NOT A REAL PERSON. The one real row is Illumina's documented example for 1000 Genomes sample HG00111 (DRAGEN product
guide, "SMN Caller"). The branch the SMA value prices is one SMN1 point-mutation allele (visible) in trans with a deleted SMN1 allele (not
visible to short reads): one SMN1 copy prices it in the totals; zero copies (homozygous deletion, found by exon-7 newborn screening) or two
or more copies (a second allele present) refuse it; no file, or a no-call, keeps it in the conditional ledger.
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json

import pytest

from core import smn_calls as SC

HEAD = "#Sample\tisSMA\tisCarrier\tSMN1_CN\tSMN2_CN\tSMN2delta7-8_CN\tTotal_CN_raw\tFull_length_CN_raw\tSMN1_CN_raw\n"
VCF = ("##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{s}\n"
       "chr5\t70951946\t.\tC\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n")
_SMN1 = {"chrom": "5", "pos": 70951946, "ref": "C", "alt": "T", "gene": "SMN1", "condition": "Spinal_muscular_atrophy",
         "significance": "Pathogenic", "stars": 3, "vc": "SNV", "is_vus": False, "mc": "missense_variant"}


def _row(cn, sample="SYN1", sma="False", carrier="False", smn2="2"):
    return f"{sample}\t{sma}\t{carrier}\t{cn}\t{smn2}\t0\t4.01\t3.99\t1.00,1.02,0.98,1.01,0.97,1.03,1.00,0.99\n"


def _files(tmp_path, body, sample="SYN1", suffix=".smn.tsv", vcf_name="SYN1.hard-filtered.gvcf.gz"):
    """A variant file and an SMN caller file named as DRAGEN names them, side by side."""
    import gzip
    vcf = tmp_path / vcf_name
    with gzip.open(vcf, "wt") as fh:
        fh.write(VCF.format(s=sample))
    (tmp_path / ("SYN1" + suffix)).write_text(body)
    return str(vcf)


def _reading(vcf, smn_calls=None):
    import pipeline
    logs = []
    got = pipeline._read_smn_input(argparse.Namespace(dna_file=vcf, smn_calls=smn_calls), logs.append)
    return got, logs


def _mt(cn_reading, zyg="heterozygous", age=0.0):
    """The modeled total of a child carrying one SMN1 P/LP allele, with the copy-number reading attached as the pipeline attaches it."""
    from risk.clinical_variants import _classify
    from econ import health_economics as he, value_of_information as voi
    person = {"sex": "female", "age": age}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify([{**_SMN1, "zygosity": zyg}], 1000, "female")
        if cn_reading:
            cvr["copy_number"] = cn_reading
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        return voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)["modeled_total"]


def _where(mt):
    dec = [d for d in mt.get("decisions") or () if d["decision"] == "carrier_ped_ped028"]
    con = [d for d in mt.get("conditional") or () if d["decision"] == "carrier_ped_ped028"]
    exc = [e for e in mt.get("excluded") or () if e.get("code") == "EXCL_COPY_NUMBER_NOT_BRANCH"]
    return dec, con, exc


# ── reading the files ───────────────────────────────────────────────────────────────────────────────────────────────────────────


def test_the_documented_example_row_reads(tmp_path):
    p = tmp_path / "HG00111.smn.tsv"
    p.write_text(HEAD + "HG00111\tFalse\tFalse\t2\t3\t2\t4.88\t5.04\t1.00,2.74,2.10,1.89,2.21,1.63,2.47,2.00\n")
    c = SC.read_smn(str(p))
    assert (c.smn1_cn, c.smn2_cn, c.smn2_delta78_cn, c.is_sma, c.is_carrier, c.file_format) == (2, 3, 2, False, False, "smn.tsv")


def test_none_is_a_no_call_never_zero_copies(tmp_path):
    p = tmp_path / "a.smn.tsv"
    p.write_text(HEAD + _row("None", sma="None", carrier="None", smn2="None"))
    c = SC.read_smn(str(p))
    assert c.smn1_cn is None and c.smn2_cn is None and c.is_sma is None and c.engine_reading()["SMN1"]["no_call"] is True


def test_the_targeted_json_of_dragen_4_2_on_reads(tmp_path):
    doc = {"smn": {"fullLengthCopyNumber": 3, "totalCopyNumber": 3, "smn1CopyNumber": 1, "smn2CopyNumber": 2, "smn2Delta78CopyNumber": 0,
                   "fullLengthCopyNumberFloat": "3.01", "totalCopyNumberFloat": "2.98", "variants": []}}
    p = tmp_path / "a.targeted.json"
    p.write_text(json.dumps(doc))
    c = SC.read_smn(str(p))
    assert (c.smn1_cn, c.smn2_cn, c.total_cn, c.file_format) == (1, 2, 3, "targeted.json")
    doc["smn"].update(smn1CopyNumber=None)
    p.write_text(json.dumps(doc))
    assert SC.read_smn(str(p)).smn1_cn is None
    p.write_text(json.dumps({"cyp2d6": {}}))
    with pytest.raises(SC.SmnFileError):
        SC.read_smn(str(p))


def test_a_file_for_another_sample_or_several_samples_is_refused(tmp_path):
    p = tmp_path / "a.smn.tsv"
    p.write_text(HEAD + _row(1, sample="OTHER"))
    with pytest.raises(SC.SmnFileError):
        SC.read_smn(str(p), sample="SYN1")
    p.write_text(HEAD + _row(1, sample="A") + _row(2, sample="B"))
    with pytest.raises(SC.SmnFileError):
        SC.read_smn(str(p))
    assert SC.read_smn(str(p), sample="B").smn1_cn == 2           # the sample's own row of a multi-sample table


def test_the_engine_reading_carries_no_sample_name_or_path(tmp_path):
    vcf = _files(tmp_path, HEAD + _row(1))
    got, _ = _reading(vcf)
    blob = json.dumps(got)
    assert got["SMN1"]["copies"] == 1 and "SYN1" not in blob and str(tmp_path) not in blob


def test_the_sibling_file_is_found_by_its_exact_name_only(tmp_path):
    vcf = _files(tmp_path, HEAD + _row(1))
    assert SC.smn_sibling_path(vcf) == str(tmp_path / "SYN1.smn.tsv")
    (tmp_path / "SYN1.smn.tsv").unlink()
    (tmp_path / "SYN1-old.smn.tsv").write_text(HEAD + _row(1))
    assert SC.smn_sibling_path(vcf) is None
    got, logs = _reading(vcf)
    assert got is None and not logs
    # a provider's snp-indel name has the same prefix rule
    assert SC.smn_sibling_path(_files(tmp_path, HEAD + _row(1), vcf_name="SYN1.snp-indel.genome.vcf.gz")) == str(tmp_path / "SYN1.smn.tsv")


def test_an_unusable_file_is_logged_and_skipped(tmp_path):
    vcf = _files(tmp_path, HEAD + _row(1, sample="OTHER"))
    got, logs = _reading(vcf)
    assert got is None and "not used" in logs[0] and "different sample" in logs[0]


def test_the_explicit_flag_wins_over_the_sibling(tmp_path):
    vcf = _files(tmp_path, HEAD + _row(2))
    other = tmp_path / "named.smn.tsv"
    other.write_text(HEAD + _row(1))
    assert _reading(vcf, smn_calls=str(other))[0]["SMN1"]["copies"] == 1


# ── the SMA value, end to end from the files ───────────────────────────────────────────────────────────────────────────────────


def test_one_smn1_copy_prices_the_row_in_the_totals(tmp_path):
    got, logs = _reading(_files(tmp_path, HEAD + _row(1, carrier="True")))
    assert "SMN1 1" in logs[0]
    mt = _mt(got)
    dec, con, exc = _where(mt)
    assert dec and not con and not exc
    d = dec[0]
    assert d["conditional_context"] == "" and d["copy_number"]["copies"] == 1 and d["nmb"] > 0
    assert any(i["name"] == "SMN1 copy number called by the DRAGEN SMN caller" and "32066871" in i["citation"] for i in d["inputs"])
    # counted: the research total moves by the row's value against the no-file run
    assert round(mt["nmb"] - _mt(None)["nmb"], 2) == round(d["nmb"], 2)


def test_two_smn1_copies_refuse_the_row(tmp_path):
    dec, con, exc = _where(_mt(_reading(_files(tmp_path, HEAD + _row(2)))[0]))
    assert not dec and not con and exc and "copy number 2" in exc[0]["reason"] and exc[0]["method"] == "ZERO_DECISION_DELTA"


def test_three_smn1_copies_refuse_the_row_too(tmp_path):
    dec, con, exc = _where(_mt(_reading(_files(tmp_path, HEAD + _row(3)))[0]))
    assert not dec and not con and "copy number 3" in exc[0]["reason"]


def test_a_two_copy_haplotype_is_named_when_refused(tmp_path):
    doc = {"smn": {"smn1CopyNumber": 2, "smn2CopyNumber": 2, "smn2Delta78CopyNumber": 0, "totalCopyNumber": 4, "fullLengthCopyNumber": 4,
                   "smn1Duplication": True, "smn1DuplicationQual": 31.0, "smn1DuplicationFilter": "PASS", "variants": []}}
    dec, con, exc = _where(_mt(_reading(_files(tmp_path, json.dumps(doc), suffix=".targeted.json"))[0]))
    assert not dec and not con and "both copies sit on one chromosome" in exc[0]["reason"]


def test_zero_smn1_copies_is_not_this_branch(tmp_path):
    dec, con, exc = _where(_mt(_reading(_files(tmp_path, HEAD + _row(0, sma="True")))[0]))
    assert not dec and not con and "copy number 0" in exc[0]["reason"] and "newborn screening" in exc[0]["reason"]


def test_without_a_file_the_row_stays_conditional(tmp_path):
    vcf = _files(tmp_path, "")
    (tmp_path / "SYN1.smn.tsv").unlink()
    got, _ = _reading(vcf)
    assert got is None
    dec, con, exc = _where(_mt(got))
    assert not dec and con and not exc and "no SMN1 copy number was read" in con[0]["context"]


def test_a_no_call_keeps_the_row_conditional_and_says_the_file_was_read(tmp_path):
    dec, con, exc = _where(_mt(_reading(_files(tmp_path, HEAD + _row("None", sma="None", carrier="None")))[0]))
    assert not dec and con and not exc and "made no SMN1 copy-number call" in con[0]["context"]


def test_one_copy_does_not_admit_a_homozygous_point_mutation_call(tmp_path):
    dec, con, exc = _where(_mt(_reading(_files(tmp_path, HEAD + _row(1)))[0], zyg="homozygous"))
    assert not dec and not con


def test_an_adult_carrier_is_untouched_even_with_one_copy(tmp_path):
    mt = _mt(_reading(_files(tmp_path, HEAD + _row(1, carrier="True")))[0], age=35.0)
    dec, con, exc = _where(mt)
    assert not dec and not con and not exc
    assert not [e for e in mt.get("excluded") or () if "SMN1" in str(e.get("label"))]


@pytest.mark.parametrize("cn", [1, 2])
def test_every_report_surface_renders_with_a_copy_number_reading(tmp_path, cn):
    """The payload and every artifact built from it, with the reading on the result: the priced row carries its insurer cost and full-cost
    NMB on every surface (the payer-cost ratchet), and a refused row renders its zero-decision verdict."""
    import test_payer_cost_every_surface as S
    from risk.clinical_variants import _classify
    got = _reading(_files(tmp_path, HEAD + _row(cn)))[0]
    person = {"sex": "female", "age": 0.0}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify([{**_SMN1, "zygosity": "heterozygous"}], 1000, "female")
        cvr["copy_number"] = got
        econ = S.he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = S.voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)
        pers = S.he.analyze_personal_economics(econ, clinical_variants_result=cvr)
        p = S.build_report_payload(econ, r, pers, {}, metadata={"is_synthetic": True, "input_label": "F1"})
    arts = S._artifacts(econ, p)
    keys = S._person_keys(p)
    bad = [v for name, html in arts.items() for v in S._violations(name, html, keys)[0]]
    assert not bad
    blob = " ".join(arts.values())
    if cn == 1:
        assert keys and "Spinal muscular atrophy" in blob
    else:
        assert "carrier_ped_ped028" not in {d["decision"] for d in r["modeled_total"].get("decisions") or ()}
