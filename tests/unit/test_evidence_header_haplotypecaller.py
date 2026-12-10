# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The evidence header reader names the GATK tool that made the calls, and prefers HaplotypeCaller (route 03, lane B, B14, 2026-11-24).

A GATK file's header carries one `##GATKCommandLine` line for every tool that touched it. The reader used to keep the first, store the whole `<ID=..., CommandLine=...>`
string as the caller's version, and hand the generic GATK token to the capability table, so the HaplotypeCaller profile (`core/caller_profile.py`) could never be reached from
a header. Synthetic headers only, modeled on the header of a HaplotypeCaller `-ERC GVCF` file.
"""
from __future__ import annotations

import pytest

from core.caller_profile import capability_for
from core.evidence import EvidenceReader, capability_from_header, header_provenance

HC = ('##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller --sample-ploidy 2 --emit-ref-confidence GVCF --output calls.g.vcf.gz --input slice.bam '
      '--reference ref.fa",Version="4.7.0.0",Date="November 23, 2026 at 9:09:11 PM EST">')
GG = ('##GATKCommandLine=<ID=GenotypeGVCFs,CommandLine="GenotypeGVCFs --variant calls.g.vcf.gz --output calls.vcf.gz",Version="4.7.0.0",Date="November 24, 2026 at 1:00:00 AM EST">')
SV = ('##GATKCommandLine=<ID=SelectVariants,CommandLine="SelectVariants --variant calls.vcf.gz --output sub.vcf.gz",Version="4.6.1.0",Date="November 24, 2026 at 2:00:00 AM EST">')
VF = ('##GATKCommandLine=<ID=VariantFiltration,CommandLine="VariantFiltration --filter-name LowQual",Version="4.6.1.0",Date="November 24, 2026 at 3:00:00 AM EST">')
BODY = ("##ALT=<ID=NON_REF,Description=\"any other allele\">\n##source=HaplotypeCaller\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n"
        "1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=500\tGT:DP:GQ:MIN_DP:PL\t0/0:30:99:25:0,90,900\n")


def vcf(tmp_path, *gatk_lines, name="s.g.vcf"):
    path = tmp_path / name
    path.write_text("##fileformat=VCFv4.2\n" + "".join(line + "\n" for line in gatk_lines) + BODY)
    return str(path)


def test_a_haplotypecaller_header_reaches_the_haplotypecaller_profile_with_its_version_and_command(tmp_path):
    p = header_provenance(vcf(tmp_path, HC))
    assert p["caller_token"] == "haplotypecaller" and p["caller_tool"] == "HaplotypeCaller"
    assert p["caller_version"] == "4.7.0.0"                     # the Version= value, not the whole line
    assert p["caller_command"].startswith("HaplotypeCaller --sample-ploidy 2") and "--emit-ref-confidence GVCF" in p["caller_command"]
    cap, _ = capability_from_header(vcf(tmp_path, HC, name="again.g.vcf"))
    assert cap.name == "gatk_haplotypecaller" and cap.version == "4.7.0.0"
    assert cap.local_assembly and cap.refblock_excludes_indels and cap.refblock_excludes_snvs


@pytest.mark.parametrize("order", [(GG, HC), (SV, GG, HC), (VF, SV, HC, GG), (HC, GG, SV, VF)])
def test_haplotypecaller_is_preferred_whatever_order_the_tools_were_appended_in(tmp_path, order):
    p = header_provenance(vcf(tmp_path, *order))
    assert p["caller_tool"] == "HaplotypeCaller" and p["caller_token"] == "haplotypecaller" and p["caller_version"] == "4.7.0.0"


def test_without_haplotypecaller_the_first_calling_tool_is_named_and_the_profile_is_the_generic_gatk_one(tmp_path):
    p = header_provenance(vcf(tmp_path, SV, GG, VF))
    assert p["caller_tool"] == "GenotypeGVCFs" and p["caller_token"] == "gatk" and p["caller_version"] == "4.7.0.0"
    assert capability_from_header(vcf(tmp_path, SV, GG, name="b.vcf"))[0].name == "gatk"


def test_a_file_that_only_a_non_calling_gatk_tool_touched_keeps_the_first_line_and_claims_no_more(tmp_path):
    p = header_provenance(vcf(tmp_path, SV, VF))
    assert p["caller_tool"] == "SelectVariants" and p["caller_token"] == "gatk" and p["caller_version"] == "4.6.1.0"


def test_a_gatk_line_with_no_version_has_an_empty_version_not_the_line(tmp_path):
    line = '##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller --input x.bam">'
    p = header_provenance(vcf(tmp_path, line))
    assert p["caller_tool"] == "HaplotypeCaller" and p["caller_version"] == "" and "<ID=" not in p["caller_version"]


def test_other_callers_are_unchanged(tmp_path):
    bcf = tmp_path / "b.vcf"
    bcf.write_text("##fileformat=VCFv4.2\n##bcftoolsVersion=1.11+htslib-1.11\n##bcftools_callVersion=1.11+htslib-1.11\n##bcftools_callCommand=call -m x\n" + BODY)
    p = header_provenance(str(bcf))
    assert p["caller_token"] == "bcftools" and p["caller_version"].startswith("1.11") and p["caller_tool"] == "" and p["caller_command"] == "call -m x"
    none = tmp_path / "n.vcf"
    none.write_text("##fileformat=VCFv4.2\n" + BODY.replace("##source=HaplotypeCaller\n", ""))
    assert header_provenance(str(none))["caller_token"] == ""


def test_the_evidence_reader_carries_the_haplotypecaller_capability(tmp_path):
    reader = EvidenceReader(vcf(tmp_path, GG, HC))
    assert reader.capability.name == "gatk_haplotypecaller" and reader.provenance["caller_tool"] == "HaplotypeCaller"


def test_the_haplotypecaller_profile_was_unreachable_before_and_is_the_named_one_now():
    """The table has had a HaplotypeCaller row ahead of the generic GATK one; only a token that contains "haplotypecaller" selects it."""
    assert capability_for("haplotypecaller", "4.7.0.0").name == "gatk_haplotypecaller"
    assert capability_for("gatk", "4.7.0.0").name == "gatk"
