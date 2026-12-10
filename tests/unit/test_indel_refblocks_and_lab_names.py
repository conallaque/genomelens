# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two report defects seen on a real DRAGEN WGS run, pinned on synthetic inputs.

1. ABO read 3 / 4 callable: rs8176719 (the O-allele indel) sat inside a DRAGEN
   reference block, and a block was never allowed to speak for an indel. A
   caller that reassembles locally (core/caller_profile.py) does speak for
   indels in its blocks, so at adequate depth the locus is a sequenced
   "no indel on either copy". Every other caller keeps the old rule.
2. Lab names written the way a lab report writes them ("Vitamin D, 25-OH
   (ng/mL)") matched no biomarker, so the supplement checks read
   not_measured. Look-alike assays (1,25-dihydroxy vitamin D, RBC folate)
   must stay unrecognized rather than be guessed into the wrong marker.
"""

import gzip
import json

import pandas as pd
import pytest

from core import genome_input as gi
from core.evidence import capability_from_header
from core.locus_resolution import REFERENCE_BLOCK_HOM_REF, resolve_locus
from core.panel_callability import measure_all
from wellness import bloodwork as bw
from wellness.blood_type import analyze_abo

_DRAGEN_HEADER = (
    '##DRAGENVersion=<ID=dragen,Version="SW: 07.021.624.3.10.9">\n'
    '##DRAGENCommandLine=<ID=dragen,Version="SW: 07.021.624.3.10.9",'
    'CommandLineOptions="--vc-emit-ref-confidence GVCF">\n')
_MPILEUP_HEADER = '##bcftoolsVersion=1.17\n##bcftools_callCommand=call -m\n'


def _gvcf(tmp_path, caller_lines, min_dp):
    body = (
        "##fileformat=VCFv4.2\n" + caller_lines +
        "##reference=GRCh38\n##contig=<ID=chr9,length=138394717>\n"
        '##ALT=<ID=NON_REF,Description="any">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="dp">\n'
        '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="mindp">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="gq">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN\n"
        f"chr9\t133250000\t.\tN\t<NON_REF>\t.\tPASS\tEND=133265000\t"
        f"GT:DP:MIN_DP:GQ\t0/0:{max(min_dp, 1) + 5}:{min_dp}:60\n")
    p = tmp_path / "SYN.snp-indel.genome.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write(body)
    return str(p)


def _load(path):
    df = pd.DataFrame({"genotype": {}})
    df.index.name = "rsid"
    df2, prof = gi.enrich_and_profile_vcf(df, path, "grch38")
    return df2, prof


def test_the_dragen_header_is_recognised_as_a_local_assembly_caller(tmp_path):
    cap, _ = capability_from_header(_gvcf(tmp_path, _DRAGEN_HEADER, 25))
    assert cap.name == "dragen"
    assert cap.local_assembly and cap.refblock_excludes_indels


def test_a_dragen_block_resolves_the_abo_indel_and_types_abo(tmp_path):
    df, prof = _load(_gvcf(tmp_path, _DRAGEN_HEADER, 25))
    obs = resolve_locus(df, "rs8176719")
    assert obs.state == REFERENCE_BLOCK_HOM_REF and obs.dosage == 0
    assert obs.detail.get("indel_excluded_by_caller") is True
    assert prof.get("refblock_indel_resolved", 0) >= 1
    # The GRCh38 reference carries the O-allele deletion, so an all-reference
    # block at the indel is two O alleles; with the SNV loci also reference,
    # that is O/O.
    abo = analyze_abo(df)
    assert abo["genotype"] == "O/O"
    pc = measure_all(df)["ABO / blood type"]
    assert all(o.resolution.value == REFERENCE_BLOCK_HOM_REF for o in pc.outcomes)
    assert len(pc.outcomes) == 4


def test_a_shallow_dragen_block_does_not_resolve_the_indel(tmp_path):
    """Depth floor: a block too thin to see an indel is not evidence against one."""
    df, _ = _load(_gvcf(tmp_path, _DRAGEN_HEADER, 3))
    obs = resolve_locus(df, "rs8176719")
    assert not (obs.detail or {}).get("indel_excluded_by_caller")
    assert analyze_abo(df)["genotype"] != "O/O"


def test_a_pileup_caller_block_still_cannot_speak_for_the_indel(tmp_path):
    """Anti-overreach: the old rule holds for a caller that does not reassemble."""
    path = _gvcf(tmp_path, _MPILEUP_HEADER, 25)
    assert not capability_from_header(path)[0].refblock_excludes_indels
    df, prof = _load(path)
    obs = resolve_locus(df, "rs8176719")
    assert not (obs.detail or {}).get("indel_excluded_by_caller")
    assert prof.get("refblock_indel_resolved", 0) == 0
    assert analyze_abo(df)["genotype"] != "O/O"


def test_the_snv_abo_loci_resolve_the_same_way_for_both_callers(tmp_path):
    """The change touches indels only; SNV block resolution is unchanged."""
    for name, header in (("d", _DRAGEN_HEADER), ("m", _MPILEUP_HEADER)):
        d = tmp_path / name
        d.mkdir()
        df, _ = _load(_gvcf(d, header, 25))
        for rsid in ("rs8176746", "rs8176747", "rs7853989"):
            assert resolve_locus(df, rsid).state == REFERENCE_BLOCK_HOM_REF


@pytest.mark.parametrize("name,expected", [
    ("Vitamin D, 25-OH (ng/mL)", "vitamin_d"),
    ("25-Hydroxyvitamin D", "vitamin_d"),
    ("Ferritin, Serum", "ferritin"),
    ("Folate (Serum)", "folate"),
    ("Vitamin B12", "vitamin_b12"),
    ("1,25-Dihydroxy Vitamin D", None),
    ("RBC Folate", None),
    ("Vitamin D Binding Protein", None),
])
def test_lab_report_names_find_their_biomarker_and_look_alikes_do_not(name, expected):
    assert bw._lab_id_from_name(name) == expected


def test_compare_bloodwork_uses_report_names_and_lists_the_rest(tmp_path):
    p = tmp_path / "labs.json"
    p.write_text(json.dumps({"Vitamin D, 25-OH (ng/mL)": 18, "Ferritin, Serum": 40,
                             "Folate (Serum)": 9, "1,25-Dihydroxy Vitamin D": 40,
                             "RBC Folate": 500}))
    cl = bw.compare_bloodwork(str(p), None)["clinical"]
    assert cl["n_markers"] == 3
    assert sorted(cl["unrecognized"]) == ["1,25_dihydroxy_vitamin_d", "rbc_folate"]


def _load_labs(tmp_path, labs):
    p = tmp_path / "labs.json"
    p.write_text(json.dumps(labs))
    return bw.load_bloodwork(str(p))


def test_vitamin_d_fractions_never_overwrite_the_total(tmp_path):
    """LC/MS reports list Total, D2 and D3 as separate rows; a D2 of 2 must not read as deficiency."""
    v = _load_labs(tmp_path, {"Vitamin D, 25-OH, Total": 32, "Vitamin D, 25-OH, D2": 2,
                              "Vitamin D, 25-OH, D3": 30})
    assert v["vitamin_d"] == 32
    v = _load_labs(tmp_path, {"Vitamin D, 25-OH, D2": 2, "Vitamin D, 25-OH (ng/mL)": 32})
    assert v["vitamin_d"] == 32


def test_an_exact_marker_name_wins_over_a_report_style_name(tmp_path):
    v = _load_labs(tmp_path, {"vitamin_d": 40, "Vitamin D, 25-OH (ng/mL)": 20})
    assert v["vitamin_d"] == 40


def test_a_unit_written_in_the_name_is_converted(tmp_path):
    v = _load_labs(tmp_path, {"25-Hydroxyvitamin D (nmol/L)": 75})
    assert v["vitamin_d"] == pytest.approx(75 / 2.496, abs=0.01)


@pytest.mark.parametrize("name", ["Holotranscobalamin", "B12 binding capacity",
                                  "25-OH Vitamin D2", "Vitamin D3, 25-OH"])
def test_different_assays_stay_unrecognised(name):
    assert bw._lab_id_from_name(name) is None


def test_vitamin_d_total_with_fraction_words_is_still_total():
    assert bw._lab_id_from_name("Vitamin D, Total (D2+D3)") == "vitamin_d"
