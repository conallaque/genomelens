# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A ClinVar variant is counted for, and shown under, the gene whose transcript it is on (ledger E-409, S0; the coordinator's rule of 26 November 2026 on the project's delegation; the choices are D-P3-16 and, after
the independent review of the same day, E-413 to E-418 and the coordinator's four rulings).

THE DEFECT. ClinVar lists every gene a variant overlaps (`GENEINFO=DLG4:1742|ACADVL:37`) and the distiller kept the first. Where genes overlap, the first listed won whatever the variant's own transcript names say:
a synthetic VCF with the public coordinate chr17:7,220,021 C>T screened against the installed table returned a 3-star Pathogenic "very long chain acyl-CoA dehydrogenase deficiency" finding under DLG4, 14 ACADVL
variants were counted as DLG4's, and on the 24 November 2026 release 39 FBXO11 variants were shown as MSH6 (a Lynch syndrome secondary finding) and 17 LPAR6 variants as RB1.

THE FIX. `distill_clinvar_vcf(..., hgvs_path=)` reads ClinVar's `hgvs4variation.txt.gz` and puts each variant on the listed gene with a PROTEIN CHANGE or a CANONICAL SPLICE SITE (a UTR or intron expression never moves a variant:
ruling a, the review's E-413), a tie going to an ACMG gene, then to a gene a submitter currently describes the variant on, then to the first listed; an uncertain variant whose first listed gene is an ACMG gene with a promoter or UTR
expression stays there (ruling b); `genes` and `tx_genes` are appended to the table; with no file the first listed gene is kept and said so. The weekly job fetches the expression file first and keeps last week's tables when it
cannot be fetched or read (ruling d, E-416). SYNTHETIC records only: every VCF and HGVS line below is made up for this test; the gene symbols and the shape of each review case are those of the public records the review names
(GLA VariationID 222420, ATM 3148568, RNU2-2 4540547, UGT1A1 2634101, ERCC5 800881), the positions are made up (the DLG4 and ACADVL coordinate is public).
"""
from __future__ import annotations

import gzip
import importlib
import json

import pytest

from risk import clinical_variants as CV
from risk import clinvar_gene_attribution as A
from risk import variant_watch as VW

ACMG = set(CV._ACMG_SF_INHERITANCE)
HEADER_LINE = "#Symbol\tGeneID\tVariationID\tAlleleID\tType\tAssembly\tNucleotideExpression\tNucleotideChange\tProteinExpression\tProteinChange\tUsedForNaming\tSubmitted\tOnRefSeqGene\n"
P, LP, VUS, CONFL = "Pathogenic", "Likely_pathogenic", "Uncertain_significance", "Conflicting_classifications_of_pathogenicity"
#: (VariationID, chrom, pos, ref, alt, CLNSIG, review status, condition, GENEINFO)
VCF_RECORDS = [
    ("812785", "17", 7220021, "C", "T", P, "reviewed_by_expert_panel", "Very_long_chain_acyl-CoA_dehydrogenase_deficiency", "DLG4:1742|ACADVL:37"),
    ("1805210", "17", 7217134, "CAGAG", "C", P, "criteria_provided,_single_submitter", "Intellectual_developmental_disorder_62", "DLG4:1742|ACADVL:37"),
    ("872795", "2", 47808144, "G", "T", P, "criteria_provided,_single_submitter", "Intellectual_developmental_disorder_with_dysmorphic_facies", "MSH6:2956|FBXO11:80204"),
    ("455291", "2", 47806464, "G", "A", P, "criteria_provided,_multiple_submitters,_no_conflicts", "Lynch_syndrome", "MSH6:2956|FBXO11:80204"),
    ("5001", "13", 32340000, "A", "G", P, "criteria_provided,_single_submitter", "Hereditary_cancer", "NEIGHBOR1:1|BRCA2:675"),
    ("5002", "1", 1000, "C", "T", P, "criteria_provided,_single_submitter", "Some_disease", "GENEU:2|GENES:3"),
    ("5003", "3", 3000, "G", "A", P, "criteria_provided,_single_submitter", "Another_disease", "GENEX:4|GENEY:5"),
    ("6001", "3", 4000, "T", "C", VUS, "criteria_provided,_single_submitter", "Lynch_syndrome", "OTHER1:6|MSH2:4436"),
    ("6002", "3", 5000, "A", "T", VUS, "criteria_provided,_single_submitter", "Lynch_syndrome", "MLH1:4292|NEIGHBOR2:7"),
    ("7001", "7", 7000, "G", "A", P, "criteria_provided,_single_submitter", "Cystic_fibrosis", "CFTR:1080"),
    ("8001", "5", 100, "G", "A", CONFL, "criteria_provided,_conflicting_classifications", "Some_disease", "A1:8|B1:9"),
    # the review's cases (E-413 to E-414)
    ("222420", "X", 101398562, "CACTA", "C", P, "criteria_provided,_multiple_submitters,_no_conflicts", "Fabry_disease", "GLA:2717|RPL36A-HNRNPH2:100529097"),
    ("3148568", "11", 108335843, "AG", "A", P, "criteria_provided,_single_submitter", "Familial_cancer_of_breast", "ATM:472|C11orf65:160140"),
    ("4540547", "11", 62841627, "C", "T", LP, "criteria_provided,_single_submitter", "Neurodevelopmental_disorder", "RNU2-2:26855|WDR74:54663"),
    ("37143", "11", 299000, "C", "T", P, "criteria_provided,_multiple_submitters,_no_conflicts", "Osteogenesis_imperfecta_type_V", "PGGHG:1|IFITM5:2"),
    ("2634101", "2", 233760202, "G", "A", P, "criteria_provided,_single_submitter", "Crigler-Najjar_syndrome", "UGT1A:1|UGT1A10:2|UGT1A8:3|UGT1A1:4"),
    ("800881", "13", 102866738, "G", "T", P, "criteria_provided,_multiple_submitters,_no_conflicts", "Xeroderma_pigmentosum", "ERCC5:2073|BIVM-ERCC5:3"),
    # ruling (b): an uncertain variant in the promoter of an ACMG gene whose neighbor has a coding change
    ("127680", "10", 87863562, "T", "G", VUS, "criteria_provided,_single_submitter", "Cowden_syndrome", "PTEN:5728|KLLN:2"),
    ("127681", "10", 87863563, "A", "C", VUS, "criteria_provided,_single_submitter", "Cowden_syndrome", "PTEN:5728|KLLN:2"),
    ("127682", "10", 87863564, "G", "T", P, "criteria_provided,_single_submitter", "Cowden_syndrome", "PTEN:5728|KLLN:2"),
    # E-419: the first listed gene is the only listed gene with any coding expression (locus symbols and an antisense gene beside it have none): nothing competes with it
    ("810795", "19", 45770204, "C", "T", P, "criteria_provided,_multiple_submitters,_no_conflicts", "Myotonic_dystrophy_type_1", "DMPK:1760|DM1-AS:1|LOC107075317:2"),
    ("982010", "11", 5225256, "A", "G", P, "criteria_provided,_single_submitter", "beta_Thalassemia", "HBB:3043|LOC107133510:2|LOC110006319:3"),
    ("997757", "3", 10142362, "G", "A", P, "criteria_provided,_single_submitter", "Von_Hippel-Lindau_syndrome", "VHL:7428|LOC107303340:2"),
]
#: (Symbol, VariationID, Type, NucleotideExpression, NucleotideChange, ProteinExpression, ProteinChange[, Submitted])
HGVS_ROWS = [
    ("ACADVL", "812785", "coding", "NM_000018.4:c.37C>T", "c.37C>T", "NP_000009.1:p.Gln13Ter", "p.Gln13Ter"),
    ("DLG4", "812785", "coding", "NM_001321074.1:c.-1139G>A", "c.-1139G>A", "-", "-"),          # DLG4's UTR only
    ("DLG4", "812785", "non-coding", "NR_135527.1:n.63G>A", "n.63G>A", "-", "-"),
    ("ACADVL", "1805210", "coding", "NM_001270447.2:c.-10_-7del", "c.-10_-7del", "-", "-"),      # ACADVL's UTR only
    ("DLG4", "1805210", "coding", "NM_001128827.4:c.10_13del", "c.10_13del", "NP_001122299.1:p.Leu4fs", "p.Leu4fs"),
    ("FBXO11", "872795", "coding", "NM_025133.4:c.2506G>T", "c.2506G>T", "NP_079409.3:p.Glu836Ter", "p.Glu836Ter"),
    ("MSH6", "872795", "genomic", "NG_007111.1:g.30009G>T", "g.30009G>T", "-", "-"),             # a RefSeqGene expression is not evidence
    ("MSH6", "455291", "coding", "NM_000179.3:c.3818dup", "c.3818dup", "NP_000170.1:p.Phe1274fs", "p.Phe1274fs"),
    ("NEIGHBOR1", "5001", "coding", "NM_000001.1:c.100A>G", "c.100A>G", "NP_000001.1:p.Thr34Ala", "p.Thr34Ala"),
    ("BRCA2", "5001", "coding", "NM_000059.4:c.200A>G", "c.200A>G", "NP_000050.3:p.Lys67Arg", "p.Lys67Arg"),   # a tie at 3: the ACMG gene wins, listed second
    ("GENEU", "5002", "coding", "NM_000002.1:c.-5C>T", "c.-5C>T", "-", "-"),                    # 1.5: a UTR
    ("GENES", "5002", "coding", "NM_000003.1:c.62+1G>A", "c.62+1G>A", "-", "-"),                # 2: a canonical splice site beats a UTR, listed second
    ("GENEY", "5003", "non-coding", "NR_000004.1:n.5G>A", "n.5G>A", "-", "-"),                  # nothing coding: undecided
    ("GENEX", "5003", "genomic", "NG_000005.1:g.50G>A", "g.50G>A", "-", "-"),
    ("MSH2", "6001", "coding", "NM_000251.3:c.700T>C", "c.700T>C", "NP_000242.1:p.Cys234Arg", "p.Cys234Arg"),
    ("NEIGHBOR2", "6002", "coding", "NM_000007.1:c.9A>T", "c.9A>T", "NP_000007.1:p.Lys3Met", "p.Lys3Met"),
    ("B1", "8001", "coding", "NM_000009.1:c.7G>A", "c.7G>A", "NP_000009.9:p.Gly3Asp", "p.Gly3Asp"),
    # E-413: GLA's only transcript expression is typed "genomic"; the readthrough gene has an intronic one
    ("GLA", "222420", "genomic", "NM_000169.3:c.803_806del", "c.803_806del", "-", "-", "Current"),
    ("GLA", "222420", "genomic", "NG_007119.1:g.14398_14401del", "g.14398_14401del", "-", "-"),
    ("RPL36A-HNRNPH2", "222420", "coding", "NM_001199973.2:c.300+3109_300+3112del", "c.300+3109_300+3112del", "-", "-"),
    # ATM has RefSeqGene expressions only; C11orf65 an intronic one
    ("ATM", "3148568", "genomic", "NG_009830.1:g.118015del", "g.118015del", "-", "-"),
    ("C11orf65", "3148568", "coding", "NM_001330368.2:c.641-26773del", "c.641-26773del", "-", "-"),
    # an RNA gene whose variant lies in the 5' UTR of its host gene
    ("RNU2-2", "4540547", "non-coding", "NR_199791.1:n.183G>A", "n.183G>A", "-", "-", "Current"),
    ("WDR74", "4540547", "coding", "NM_001369451.1:c.-356G>A", "c.-356G>A", "-", "-"),
    # a real pathogenic UTR variant of the gene listed SECOND: a UTR is not enough to move it (the cost of ruling a, measured: 22 of 1,851 pathogenic moves)
    ("IFITM5", "37143", "coding", "NM_001025295.3:c.-14C>T", "c.-14C>T", "-", "-"),
    # E-414: a shared exon codes in all of them; only UGT1A1 is the gene a submitter describes it on
    ("UGT1A10", "2634101", "coding", "NM_019075.4:c.1000G>A", "c.1000G>A", "NP_061948.1:p.Gly334Arg", "p.Gly334Arg"),
    ("UGT1A8", "2634101", "coding", "NM_019076.5:c.1000G>A", "c.1000G>A", "NP_061949.1:p.Gly334Arg", "p.Gly334Arg"),
    ("UGT1A1", "2634101", "coding", "NM_000463.3:c.1000G>A", "c.1000G>A", "NP_000454.1:p.Gly334Arg", "p.Gly334Arg", "Current"),
    # a readthrough gene shares the exons of its parts: it never wins a tie against a part that is listed too
    ("BIVM-ERCC5", "800881", "coding", "NM_001204425.2:c.3500del", "c.3500del", "NP_001191354.1:p.Asp1167fs", "p.Asp1167fs", "Current"),
    ("ERCC5", "800881", "coding", "NM_000123.4:c.2427del", "c.2427del", "NP_000114.2:p.Asp809fs", "p.Asp809fs"),
    # ruling (b)
    ("PTEN", "127680", "coding", "NM_000314.4:c.-907T>G", "c.-907T>G", "-", "-"),
    ("KLLN", "127680", "coding", "NM_001126049.2:c.65T>A", "c.65T>A", "NP_001119521.1:p.Val22Asp", "p.Val22Asp"),
    ("PTEN", "127681", "coding", "NM_000314.4:c.-906A>C", "c.-906A>C", "-", "-"),
    ("KLLN", "127681", "coding", "NM_001126049.2:c.66A>C", "c.66A>C", "NP_001119521.1:p.Val22Gly", "p.Val22Gly", "Current"),
    ("PTEN", "127682", "coding", "NM_000314.4:c.-905G>T", "c.-905G>T", "-", "-"),
    ("KLLN", "127682", "coding", "NM_001126049.2:c.67G>T", "c.67G>T", "NP_001119521.1:p.Val23Phe", "p.Val23Phe"),
    # E-419: DMPK's only coding expression is a UTR position, HBB's and VHL's are intronic; the other listed genes have no transcript expression at all
    ("DMPK", "810795", "coding", "NM_004409.5:c.*224C>T", "c.*224C>T", "-", "-", "Current"),
    ("HBB", "982010", "coding", "NM_000518.5:c.316-106C>G", "c.316-106C>G", "-", "-", "Current"),
    ("VHL", "997757", "coding", "NM_000551.4:c.340+13G>A", "c.340+13G>A", "-", "-"),
]
N_MULTI = sum(1 for r in VCF_RECORDS if "|" in r[8])


def write_vcf(path):
    with gzip.open(path, "wt") as f:
        f.write("##fileformat=VCFv4.1\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for vid, chrom, pos, ref, alt, sig, rev, dn, genes in VCF_RECORDS:
            f.write(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\t.\tCLNSIG={sig};CLNREVSTAT={rev};CLNDN={dn};CLNVC=single_nucleotide_variant;GENEINFO={genes};MC=SO:0001583|missense_variant\n")


def write_hgvs(path, rows=None, header=HEADER_LINE):
    with gzip.open(path, "wt") as f:
        f.write("##Report of HGVS expressions for VariationIDs and AlleleIDs\n")
        if header:
            f.write(header)
        for sym, vid, typ, nx, nc, px, pc, *sub in (HGVS_ROWS if rows is None else rows):
            f.write(f"{sym}\t1\t{vid}\t9\t{typ}\tna\t{nx}\t{nc}\t{px}\t{pc}\tYes\t{sub[0] if sub else 'No'}\tNo\n")


@pytest.fixture()
def tables(tmp_path):
    """The synthetic ClinVar VCF distilled twice: with the HGVS file (the fix) and without it (the first listed gene, as before)."""
    vcf, hgvs = tmp_path / "clinvar.vcf.gz", tmp_path / "hgvs4variation.txt.gz"
    write_vcf(vcf)
    write_hgvs(hgvs)
    out = {}
    for name, hp in (("hgvs", str(hgvs)), ("plain", None)):
        d = tmp_path / name
        d.mkdir()
        stats: dict = {}
        n = CV.distill_clinvar_vcf(str(vcf), str(d / "clinvar_plp_grch38.tsv.gz"), log=None, watch_path=str(d / "clinvar_watch_grch38.tsv.gz"), stats=stats, hgvs_path=hp)
        out[name] = {"dir": d, "stats": stats, "n": n}
    return out


def read_table(d):
    with gzip.open(d / "clinvar_plp_grch38.tsv.gz", "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        return hdr, [dict(zip(hdr, line.rstrip("\n").split("\t"), strict=False)) for line in f]


def read_watch(d):
    with gzip.open(d / "clinvar_watch_grch38.tsv.gz", "rt") as f:
        f.readline()
        return [line.rstrip("\n").split("\t") for line in f]


def by_pos(rows):
    return {(r["chrom"], int(r["pos"])): r for r in rows}


def main_rows(tables, which="hgvs"):
    return by_pos(read_table(tables[which]["dir"])[1])


# ── the pieces ───────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("nuc, prot, want", [
    ("c.37C>T", "p.Gln13Ter", 3), ("c.4C>T", "p.Gln2Ter", 3), ("c.10_13del", "p.Leu4fs", 3), ("c.100G>A", "p.Met34?", 3),
    ("c.62+1G>T", "-", 2), ("c.124-2A>G", "-", 2), ("c.62+2T>C", "-", 2), ("c.62+1_62+2del", "-", 2), ("c.100-1_100del", "-", 2),
    ("c.-10_-7del", "-", 1.5), ("c.*12G>A", "-", 1.5), ("c.-907T>G", "-", 1.5), ("c.-4G>A", "-", 1.5), ("c.-85_-83dupCAT", "-", 1.5), ("c.*3_*9del", "-", 1.5),
    ("c.803_806del", "-", 1.25), ("c.-10_5del", "-", 1.25), ("c.-4_*3del", "-", 1.25), ("c.1349_1351dup", "-", 1.25),
    ("c.5763-1050A>G", "-", 1), ("c.5129_5763-1060del", "-", 1), ("c.1234+10_1234+11del", "-", 1), ("c.62+12G>A", "-", 1), ("c.641-26773del", "-", 1), ("c.-47+3170T>C", "-", 1),
])
def test_the_strength_of_a_coding_expression(nuc, prot, want):
    assert A.expression_strength(nuc, prot) == want


def test_geneinfo_is_read_in_clinvars_order_and_the_first_is_the_old_choice():
    assert A.parse_geneinfo("DLG4:1742|ACADVL:37") == ["DLG4", "ACADVL"]
    assert A.parse_geneinfo("PCDHB@:1|PCDHB10:2") == ["PCDHB@", "PCDHB10"] and A.parse_geneinfo("") == [] and A.parse_geneinfo("CFTR:1080") == ["CFTR"]


def ev(**kw):
    """{gene: GeneEvidence} from gene=strength or gene=(strength, current)."""
    return {g: (A.GeneEvidence(*v) if isinstance(v, tuple) else A.GeneEvidence(float(v), False)) for g, v in kw.items()}


def test_choose_gene_a_protein_change_or_splice_site_moves_a_variant_and_nothing_weaker_does():
    assert A.choose_gene(["DLG4", "ACADVL"], ev(ACADVL=3, DLG4=1.5), ACMG) == ("ACADVL", "hgvs", ("ACADVL",))
    assert A.choose_gene(["X", "Y"], ev(X=1.5, Y=2), ACMG) == ("Y", "hgvs", ("Y",)), "a canonical splice site is the weakest evidence that moves a variant"
    for weak in (1.5, 1.0):        # E-413 (ruling a): a UTR, a promoter or an intron expression never takes a variant off the first listed gene
        assert A.choose_gene(["X", "Y"], ev(Y=weak), ACMG) == ("X", "listed_first", ()), weak
    assert A.choose_gene(["X", "Y"], ev(X=1.0, Y=1.5), ACMG)[:2] == ("X", "listed_first")
    assert A.choose_gene(["X", "BRCA2"], ev(X=3, BRCA2=2), ACMG)[0] == "X", "an ACMG gene does not outrank stronger evidence"


def test_choose_gene_ties_go_to_an_acmg_gene_then_to_the_gene_a_submitter_describes_it_on_then_to_the_first_listed():
    assert A.choose_gene(["X", "BRCA2"], ev(X=3, BRCA2=3), ACMG)[0] == "BRCA2"
    assert A.choose_gene(["X", "Y", "Z"], ev(X=3, Y=(3, True), Z=3), ACMG)[0] == "Y"
    assert A.choose_gene(["X", "Y"], ev(X=3, Y=3), ACMG)[0] == "X"
    assert A.choose_gene(["X", "Y"], ev(X=(3, True), Y=(3, True)), ACMG)[0] == "X"


def test_choose_gene_a_readthrough_gene_never_wins_a_tie_against_a_part_of_it_that_is_listed():
    for order in (["ERCC5", "BIVM-ERCC5"], ["BIVM-ERCC5", "ERCC5"]):
        assert A.choose_gene(order, ev(**{"BIVM-ERCC5": (3, True), "ERCC5": 3}), ACMG)[0] == "ERCC5", order
    assert A.choose_gene(["X", "HLA-A"], ev(X=3, **{"HLA-A": 3}), ACMG)[0] == "X", "a hyphen alone makes no readthrough: the parts must be listed"
    assert A.choose_gene(["BIVM-ERCC5", "OTHER"], ev(**{"BIVM-ERCC5": 3, "OTHER": 3}), ACMG)[0] == "BIVM-ERCC5"


def test_choose_gene_no_evidence_or_no_file_keeps_the_first_listed_and_says_so():
    assert A.choose_gene(["X", "Y"], {}, ACMG) == ("X", "listed_first", ())
    assert A.choose_gene(["X", "Y"], None, ACMG) == ("X", "listed_first", ())
    assert A.choose_gene(["CFTR"], None, ACMG) == ("CFTR", "single", ()) and A.choose_gene([], None, ACMG) == ("", "single", ())


def test_choose_gene_an_uncertain_variant_in_an_acmg_genes_promoter_stays_unless_a_submitter_describes_it_on_the_other_gene():
    """Ruling (b): the first listed gene is on the ACMG list and has an exonic expression (a promoter or UTR position)."""
    assert A.choose_gene(["PTEN", "KLLN"], ev(PTEN=1.5, KLLN=3), ACMG, uncertain=True) == ("PTEN", "acmg_uncertain", ("KLLN",))
    assert A.choose_gene(["PTEN", "KLLN"], ev(PTEN=1.5, KLLN=(3, True)), ACMG, uncertain=True)[:2] == ("KLLN", "hgvs"), "a submitter currently puts it on KLLN"
    assert A.choose_gene(["PTEN", "KLLN"], ev(PTEN=1.5, KLLN=3), ACMG, uncertain=False)[:2] == ("KLLN", "hgvs"), "a pathogenic variant is not kept on weak evidence"
    assert A.choose_gene(["PTEN", "KLLN"], ev(PTEN=1.0, KLLN=3), ACMG, uncertain=True)[:2] == ("KLLN", "hgvs"), "an intron is not a promoter"
    assert A.choose_gene(["PTEN", "KLLN"], ev(KLLN=3), ACMG, uncertain=True)[:2] == ("KLLN", "hgvs"), "no expression of its own in PTEN at all"
    assert A.choose_gene(["BTD", "HACL1"], ev(BTD=1.5, HACL1=(3, True)), ACMG, uncertain=True)[:2] == ("HACL1", "hgvs")
    assert A.choose_gene(["NOTACMG", "KLLN"], ev(NOTACMG=1.5, KLLN=3), ACMG, uncertain=True)[:2] == ("KLLN", "hgvs"), "only an ACMG gene is kept"
    assert A.choose_gene(["KLLN", "PTEN"], ev(PTEN=1.5, KLLN=3), ACMG, uncertain=True)[:2] == ("KLLN", "hgvs"), "it stays: nothing enters the ACMG list that was not in it"


def test_choose_gene_ruling_b_is_for_a_promoter_or_utr_position_only_not_a_splice_site_or_a_coding_indel():
    """A splice site (2) of the ACMG gene against a neighbor's protein change (3), or a coding indel the file gives no protein change for (1.25), is not a promoter or UTR: it competes on its strength,
    the row is read back as "hgvs" (never "acmg_uncertain" with the ACMG gene among the genes the evidence names), and the page's "promoter or UTR" sentence is never said of it."""
    gene, how, members = A.choose_gene(["PTEN", "KLLN"], ev(PTEN=2, KLLN=3), ACMG, uncertain=True)
    assert (gene, how) == ("KLLN", "hgvs") and members == ("PTEN", "KLLN")
    assert A.attribution_of(gene, ["PTEN", "KLLN"], members) == "hgvs"
    assert A.choose_gene(["PTEN", "KLLN"], ev(PTEN=2, KLLN=2), ACMG, uncertain=True)[:2] == ("PTEN", "hgvs"), "a tie goes to the ACMG gene as always"
    assert A.choose_gene(["PTEN", "KLLN"], ev(PTEN=1.25, KLLN=3), ACMG, uncertain=True)[:2] == ("KLLN", "hgvs")
    for gene_listed, evidence in ((["PTEN", "KLLN"], ev(PTEN=1.5, KLLN=3)), (["PTEN", "KLLN"], ev(PTEN=1.5, KLLN=2))):
        g, h, m = A.choose_gene(gene_listed, evidence, ACMG, uncertain=True)
        assert (g, h) == ("PTEN", "acmg_uncertain") and "PTEN" not in m and A.attribution_of(g, gene_listed, m) == "acmg_uncertain"


def test_attribution_of_a_table_row_is_read_from_its_own_columns():
    assert A.attribution_of("DLG4", (), (), True) == "single"
    assert A.attribution_of("DLG4", ("DLG4", "ACADVL"), (), True) == "listed_first"
    assert A.attribution_of("ACADVL", ("DLG4", "ACADVL"), ("ACADVL",), True) == "hgvs"
    assert A.attribution_of("PTEN", ("PTEN", "KLLN"), ("KLLN",), True) == "acmg_uncertain"
    assert A.attribution_of("DLG4", (), (), False) == "unknown", "E-418: a table without the columns cannot say, and is not read as one gene per record"


def test_only_multi_gene_records_are_looked_up_and_only_coding_expressions_count(tmp_path):
    vcf, hgvs = tmp_path / "c.vcf.gz", tmp_path / "h.txt.gz"
    write_vcf(vcf)
    write_hgvs(hgvs)
    with gzip.open(vcf, "rt") as f:
        multi = A.multi_gene_variation_ids(f)
    assert "7001" not in multi and {"812785", "1805210", "872795", "5003"} <= multi
    st = A.load_gene_evidence(str(hgvs), multi)
    assert st["812785"] == {"ACADVL": A.GeneEvidence(3.0, False), "DLG4": A.GeneEvidence(1.5, False)}, "the non-coding NR_ expression adds nothing and the UTR one is 1.5"
    assert st["872795"] == {"FBXO11": A.GeneEvidence(3.0, False)}, "a RefSeqGene expression is not evidence"
    assert "5003" not in st, "no coding expression at all"
    assert "GLA" not in st["222420"], "an NM_ transcript the file types genomic is not evidence either (E-413: the GLA case); it must not be what makes the neighbor win"
    assert st["2634101"]["UGT1A1"].current and not st["2634101"]["UGT1A10"].current, "Submitted = Current"


def test_the_evidence_file_is_refused_when_its_columns_are_not_the_ones_the_reader_was_written_for(tmp_path):
    """E-416: a changed format must not read as 'no variant has evidence' under a meta file that still says hgvs."""
    swapped = HEADER_LINE.replace("Type\tAssembly", "Assembly\tType")
    p = tmp_path / "h.txt.gz"
    write_hgvs(p, header=swapped)
    with pytest.raises(A.HgvsFormatError):
        A.load_gene_evidence(str(p), {"812785"})
    write_hgvs(p, header="")
    with pytest.raises(A.HgvsFormatError):
        A.load_gene_evidence(str(p), {"812785"})
    appended = HEADER_LINE.rstrip("\n") + "\tANewColumn\n"
    write_hgvs(p, header=appended)
    assert A.load_gene_evidence(str(p), {"812785"}), "a column appended at the end does not move the ones used"


def test_check_header_reads_a_few_lines_and_refuses_a_changed_format(tmp_path):
    """The weekly job calls it on the file it has just fetched, before the VCFs are downloaded."""
    p = tmp_path / "h.txt.gz"
    write_hgvs(p)
    A.check_header(str(p))
    write_hgvs(p, header=HEADER_LINE.replace("Type\tAssembly", "Assembly\tType"))
    with pytest.raises(A.HgvsFormatError):
        A.check_header(str(p))
    write_hgvs(p, header="")
    with pytest.raises(A.HgvsFormatError):
        A.check_header(str(p))
    p.write_bytes(b"not an archive")
    with pytest.raises(OSError):
        A.check_header(str(p))


def test_a_damaged_archive_raises_and_no_table_is_written(tmp_path):
    vcf = tmp_path / "c.vcf.gz"
    write_vcf(vcf)
    bad = tmp_path / "h.txt.gz"
    write_hgvs(bad)
    bad.write_bytes(bad.read_bytes()[:60])
    out, watch = tmp_path / "t.tsv.gz", tmp_path / "w.tsv.gz"
    with pytest.raises((OSError, EOFError, A.HgvsFormatError)):
        CV.distill_clinvar_vcf(str(vcf), str(out), log=None, watch_path=str(watch), hgvs_path=str(bad))
    assert not out.exists() and not watch.exists(), "the expression file is read before any output is opened"


# ── the distiller, one case per pair type ────────────────────────────────────────────────────────

def test_the_table_header_keeps_the_first_eleven_columns_and_appends_three(tables):
    hdr, _ = read_table(tables["hgvs"]["dir"])
    assert hdr[:11] == ["chrom", "pos", "ref", "alt", "sig", "stars", "gene", "condition", "vc", "is_vus", "mc"] and hdr[11:] == ["genes", "tx_genes", "ev_genes"]


def test_the_reproduction_an_acadvl_nonsense_variant_is_acadvls_not_dlg4s(tables):
    """The coordinator's case: chr17:7,220,021 C>T, c.37C>T p.Gln13Ter in ACADVL, listed after DLG4."""
    r = main_rows(tables)[("17", 7220021)]
    assert r["gene"] == "ACADVL" and r["tx_genes"] == "ACADVL" and r["genes"] == "DLG4|ACADVL"
    assert main_rows(tables, "plain")[("17", 7220021)]["gene"] == "DLG4", "without the file: the first listed, as before"


def test_a_variant_in_the_first_listed_genes_coding_sequence_stays_with_it_though_the_other_has_a_utr_expression(tables):
    deletion = next(r for r in main_rows(tables).values() if r["condition"].startswith("Intellectual_developmental_disorder_62"))
    assert deletion["gene"] == "DLG4" and deletion["tx_genes"] == "DLG4"


def test_an_fbxo11_variant_is_no_longer_an_msh6_finding_and_a_true_msh6_variant_stays_msh6(tables):
    """The ACMG case: 39 FBXO11 variants were shown as MSH6 (Lynch syndrome) on the 24 November 2026 release."""
    rows = main_rows(tables)
    assert rows[("2", 47808144)]["gene"] == "FBXO11" and rows[("2", 47806464)]["gene"] == "MSH6"
    assert main_rows(tables, "plain")[("2", 47808144)]["gene"] == "MSH6"


def test_a_tie_goes_to_the_acmg_gene_even_when_it_is_listed_second(tables):
    assert main_rows(tables)[("13", 32340000)]["gene"] == "BRCA2"


def test_a_canonical_splice_site_beats_a_utr_expression_in_the_gene_listed_first(tables):
    r = main_rows(tables)[("1", 1000)]
    assert r["gene"] == "GENES" and r["tx_genes"] == "GENES"


def test_a_record_no_listed_gene_has_a_coding_expression_for_keeps_the_first_listed_gene_and_every_listed_gene(tables):
    r = main_rows(tables)[("3", 3000)]
    assert r["gene"] == "GENEX" and r["genes"] == "GENEX|GENEY" and r["tx_genes"] == ""


def test_a_one_gene_record_is_unchanged_and_writes_nothing_extra(tables):
    r = main_rows(tables)[("7", 7000)]
    assert r["gene"] == "CFTR" and r["genes"] == "" and r["tx_genes"] == ""


def test_E413_a_gla_frameshift_stays_on_gla_though_the_readthrough_gene_has_an_intronic_expression(tables):
    """VariationID 222420, Fabry disease, an ACMG secondary finding. GLA's only transcript expression is typed genomic, RPL36A-HNRNPH2 has an intronic coding one: the first version moved it to
    RPL36A-HNRNPH2 and the finding was lost. An intron is not evidence."""
    r = main_rows(tables)[("X", 101398562)]
    assert r["gene"] == "GLA" and r["genes"] == "GLA|RPL36A-HNRNPH2" and r["tx_genes"] == ""
    assert main_rows(tables, "plain")[("X", 101398562)]["gene"] == "GLA"


def test_E413_an_atm_variant_with_only_refseqgene_expressions_stays_on_atm(tables):
    assert main_rows(tables)[("11", 108335843)]["gene"] == "ATM"


def test_E413_an_rna_gene_variant_is_not_moved_to_the_utr_of_its_host_gene(tables):
    """VariationID 4540547, NR_199791.1(RNU2-2):n.183G>A; WDR74 has a 5' UTR expression."""
    assert main_rows(tables)[("11", 62841627)]["gene"] == "RNU2-2"


def test_E413_a_real_utr_variant_of_the_gene_listed_second_stays_on_the_first_with_a_note_the_cost_of_never_moving_on_weak_evidence(tables):
    """IFITM5 c.-14C>T (osteogenesis imperfecta type V) is a UTR position: ruling (a) does not move it, so it stays on PGGHG and the page says the gene was not confirmed."""
    r = main_rows(tables)[("11", 299000)]
    assert r["gene"] == "PGGHG" and r["genes"] == "PGGHG|IFITM5" and r["tx_genes"] == ""


def test_E414_a_shared_ugt1a_exon_goes_to_the_gene_a_submitter_describes_it_on_not_the_first_of_the_tied_genes(tables):
    assert main_rows(tables)[("2", 233760202)]["gene"] == "UGT1A1"


def test_E414_a_readthrough_gene_never_wins_a_tie_against_its_part_in_the_table(tables):
    assert main_rows(tables)[("13", 102866738)]["gene"] == "ERCC5"


def test_ruling_b_an_uncertain_variant_in_an_acmg_genes_promoter_stays_in_its_uncertain_list_with_every_listed_gene(tables):
    """PTEN promoter variants a neighbor's coding change would have taken out of the ACMG uncertain list (PTEN 72, MUTYH 15, TP53 3 on the 24 November release)."""
    rows = main_rows(tables)
    r = rows[("10", 87863562)]
    assert r["gene"] == "PTEN" and r["is_vus"] == "1" and r["genes"] == "PTEN|KLLN" and r["tx_genes"] == "KLLN"
    assert ("10", 87863563) not in rows and any(w[0] == "10" and w[1] == "87863563" and w[6] == "KLLN" for w in read_watch(tables["hgvs"]["dir"])), "a submitter describes it on KLLN: it leaves"
    assert rows[("10", 87863564)]["gene"] == "KLLN", "a pathogenic variant is moved on a protein change, whatever the promoter"


def test_an_uncertain_variant_is_kept_in_the_main_table_for_the_gene_it_is_on_not_the_one_listed_first(tables):
    """6001: OTHER1 listed first, the variant is in MSH2 (ACMG): it enters the main table. 6002: MLH1 (ACMG) listed first with no expression of its own, the variant is in NEIGHBOR2: it leaves."""
    main, watch = main_rows(tables), read_watch(tables["hgvs"]["dir"])
    assert main[("3", 4000)]["gene"] == "MSH2" and main[("3", 4000)]["is_vus"] == "1"
    assert ("3", 5000) not in main
    assert any(w[0] == "3" and w[1] == "5000" and w[4] == "U" and w[6] == "NEIGHBOR2" for w in watch), "it goes to the watch table, under its own gene"
    plain = main_rows(tables, "plain")
    assert ("3", 5000) in plain and ("3", 4000) not in plain, "the old behavior, for contrast"


def test_the_watch_table_carries_the_gene_the_variant_is_on(tables):
    watch = read_watch(tables["hgvs"]["dir"])
    assert any(w[0] == "5" and w[1] == "100" and w[4] == "C" and w[6] == "B1" for w in watch)
    with gzip.open(tables["hgvs"]["dir"] / "clinvar_watch_grch38.tsv.gz", "rt") as f:
        assert f.readline() == CV.WATCH_HEADER


def test_the_stats_count_what_changed_and_say_how_the_table_was_built(tables):
    s, p = tables["hgvs"]["stats"], tables["plain"]["stats"]
    assert s["gene_attribution"] == "hgvs" and p["gene_attribution"] == "listed_first_only"
    assert s["multi_gene_records"] == p["multi_gene_records"] == N_MULTI == 22
    # 812785, 872795, 5001, 5002, 6001, 6002, 8001, 2634101, 127681 and 127682 are on another gene than the first listed; 1805210, 455291, 800881 stay on theirs by evidence
    assert s["gene_changed_records"] == 10
    # 5003, GLA, ATM, RNU2-2 and IFITM5 have no gene with a protein change or a splice site; 127680 is kept on PTEN by ruling (b)
    assert s["gene_unresolved_records"] == 5 and s["gene_acmg_uncertain_records"] == 1
    # E-419: 810795 (DMPK), 982010 (HBB) and 997757 (VHL) stay on the first listed gene, which is the only listed gene with any coding expression: not a question
    assert s["gene_only_coding_records"] == 3 and p["gene_only_coding_records"] == 0
    assert p["gene_changed_records"] == 0 and p["gene_unresolved_records"] == N_MULTI


# ── the loader and the finding ───────────────────────────────────────────────────────────────────

def load(monkeypatch, d):
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)
    t = CV.load_clinvar_table("grch38")
    assert t is not None
    return t


def test_the_loader_reads_the_new_columns_and_an_old_eleven_column_table_still_loads_as_unknown(tables, monkeypatch, tmp_path):
    t = load(monkeypatch, tables["hgvs"]["dir"])
    rec = t[CV.norm_key("17", 7220021, "C", "T")]
    assert rec["gene"] == "ACADVL" and rec["genes"] == ("DLG4", "ACADVL") and rec["tx_genes"] == ("ACADVL",) and rec["attribution"] == "hgvs"
    assert t[CV.norm_key("7", 7000, "G", "A")]["attribution"] == "single"
    assert t[CV.norm_key("10", 87863562, "T", "G")]["attribution"] == "acmg_uncertain"
    assert t[CV.norm_key("X", 101398562, "CACTA", "C")]["attribution"] == "listed_first"
    assert t[CV.norm_key("19", 45770204, "C", "T")]["attribution"] == "only_coding_gene" and t[CV.norm_key("19", 45770204, "C", "T")]["ev_genes"] == ("DMPK",)
    old = tmp_path / "old"
    old.mkdir()
    with gzip.open(old / "clinvar_plp_grch38.tsv.gz", "wt") as f:
        f.write("chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\tvc\tis_vus\tmc\n17\t7220021\tC\tT\tPathogenic\t4\tDLG4\tx\tsnv\t0\tnonsense\n")
    monkeypatch.setattr(CV, "CLINVAR_DIR", old)
    r = CV.load_clinvar_table("grch38")[CV.norm_key("17", 7220021, "C", "T")]
    assert r["gene"] == "DLG4" and r["genes"] == () and r["tx_genes"] == () and r["attribution"] == "unknown"


def screen(monkeypatch, d, tmp_path, line="chr17\t7220021\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n"):
    vcf = tmp_path / "person.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr17>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                   f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYNTHETIC\n{line}")
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)
    return CV.analyze_clinical_variants(str(vcf), "grch38")


def test_screening_the_reproduction_vcf_names_acadvl_where_it_named_dlg4(tables, monkeypatch, tmp_path):
    res = screen(monkeypatch, tables["hgvs"]["dir"], tmp_path)
    (f,) = res["findings"]
    assert f["gene"] == "ACADVL" and f["condition"].startswith("Very long chain acyl-CoA dehydrogenase deficiency") and f["stars"] == 3
    assert f["genes_listed"] == ["DLG4", "ACADVL"] and f["gene_attribution"] == "hgvs"


def test_screening_a_gla_frameshift_finds_a_gla_secondary_finding_not_a_readthrough_gene_finding(tables, monkeypatch, tmp_path):
    """The review's headline case, end to end through the loader and the screen: the Fabry finding is kept, under GLA, with the note that the gene was not confirmed."""
    res = screen(monkeypatch, tables["hgvs"]["dir"], tmp_path, "chrX\t101398562\t.\tCACTA\tC\t50\tPASS\t.\tGT\t0/1\n")
    (f,) = res["findings"]
    assert f["gene"] == "GLA" and f["gene_attribution"] == "listed_first" and f["genes_listed"] == ["GLA", "RPL36A-HNRNPH2"]


def test_a_table_built_without_the_expression_file_still_says_the_gene_was_not_confirmed(tables, monkeypatch, tmp_path):
    (f,) = screen(monkeypatch, tables["plain"]["dir"], tmp_path)["findings"]
    assert f["gene"] == "DLG4" and f["gene_attribution"] == "listed_first" and f["genes_listed"] == ["DLG4", "ACADVL"]


def test_a_one_gene_finding_carries_no_attribution_question(tables, monkeypatch, tmp_path):
    (f,) = screen(monkeypatch, tables["hgvs"]["dir"], tmp_path, "7\t7000\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n")["findings"]
    assert f["gene"] == "CFTR" and f["gene_attribution"] == "single" and f["genes_listed"] == []


def test_a_finding_from_a_table_distilled_before_this_says_unknown_not_single(monkeypatch, tmp_path):
    """E-418: an eleven-column table cannot say how its genes were chosen; every record used to read as having one gene."""
    old = tmp_path / "old"
    old.mkdir()
    with gzip.open(old / "clinvar_plp_grch38.tsv.gz", "wt") as f:
        f.write("chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\tvc\tis_vus\tmc\n17\t7220021\tC\tT\tPathogenic\t4\tDLG4\tx\tsnv\t0\tnonsense\n")
    (f,) = screen(monkeypatch, old, tmp_path)["findings"]
    assert f["gene"] == "DLG4" and f["gene_attribution"] == "unknown" and f["genes_listed"] == []


# ── reanalysis: a gene-only change is the program reading the site differently (ruling c, E-415) ──────────

def _rec(gene, sig="Uncertain_significance"):
    return {"significance": sig, "stars": 2, "gene": gene, "is_vus": True}


def test_E415_two_records_that_differ_only_in_the_gene_are_not_the_same_record_but_are_the_same_but_for_the_gene():
    a, b = _rec("MUTYH"), _rec("TOE1")
    assert not VW._same_record(a, b), "the weekly sweep's own check keeps treating a different gene as a different record"
    assert VW._same_but_for_the_gene(a, b) and VW._same_but_for_the_gene(b, a)
    assert not VW._same_but_for_the_gene(a, dict(b, stars=3)) and not VW._same_but_for_the_gene(a, dict(b, significance="Likely_pathogenic", is_vus=False))
    assert not VW._same_but_for_the_gene(a, a) and not VW._same_but_for_the_gene(a, None) and not VW._same_but_for_the_gene(None, b)


def test_E415_a_variant_that_changes_only_its_gene_between_two_releases_is_engine_change_not_news(monkeypatch, tmp_path):
    """VariationID 231593 (MUTYH to TOE1) and 2467017 (BTD to HACL1) on the first refresh after E-409: the diff said CLINVAR_RECLASSIFIED."""
    key = "1:45340258:G:A"
    old_t, new_t, old_w, new_w = (tmp_path / n for n in ("old.tsv.gz", "new.tsv.gz", "oldw.tsv.gz", "neww.tsv.gz"))
    for p in (old_t, new_t, old_w, new_w):
        p.write_bytes(b"x")
    monkeypatch.setattr(VW, "table_for", lambda build, tag: old_t if tag == "r1" else new_t)
    monkeypatch.setattr(VW, "watch_table_for", lambda build, tag: old_w if tag == "r1" else new_w)
    recs = {old_t: {key: _rec("MUTYH")}, old_w: {}, new_t: {}, new_w: {key: _rec("TOE1")}}

    def lookup(paths, keys, detail=False):
        out = {}
        for p in paths:
            out.update({k: v for k, v in recs[p].items() if k in keys and k not in out})
        return out
    monkeypatch.setattr(VW, "_lookup", lookup)

    def snap(tag, kind, gene):
        return {"matches": {key: {"kind": kind, "stars": 2, "significance": "Uncertain_significance", "gene": gene}}, "input_hash": "h", "clinvar": {"tag": tag, "build": "grch38"}}
    d = VW.diff(snap("r1", "uncertain_acmg", "MUTYH"), snap("r2", "watch_uncertain", "TOE1"))
    assert [c["cause"] for c in d["changes"]] == ["ENGINE_CHANGE"] and d["news"] == []


# ── the weekly job: the same code path the Monday refresh runs ───────────────────────────────────

@pytest.fixture()
def job(tmp_path, monkeypatch):
    """`setup.setup_clinvar` with the network replaced: `download_to` writes the synthetic files, `_remote_last_modified` answers `calls["release"]`."""
    import setup
    importlib.reload(setup)
    ref = tmp_path / "ref"
    monkeypatch.setattr(setup, "REF_DIR", ref)
    calls = {"downloaded": [], "hgvs_ok": True, "release": "Mon, 16 Nov 2026 21:45:32 GMT", "hgvs_writer": write_hgvs, "log": [], "part_seen": {}}
    monkeypatch.setattr(setup, "log", lambda *a, **k: calls["log"].append(" ".join(str(x) for x in a)))
    monkeypatch.setattr(setup, "_remote_last_modified", lambda url: calls["release"])

    def fake_download(url, dest, label="", **kw):
        calls["downloaded"].append(label)
        calls.setdefault("present_before", {})[label] = dest.exists()
        calls["part_seen"][label] = dest.with_suffix(dest.suffix + ".part").exists()
        if "HGVS" in label:
            if not calls["hgvs_ok"]:
                return False
            calls["hgvs_writer"](dest)
        else:
            write_vcf(dest)
        return True
    monkeypatch.setattr(setup, "download_to", fake_download)
    return setup, ref, calls


def read_table_at(clinvar_dir, build):
    with gzip.open(clinvar_dir / f"clinvar_plp_{build}.tsv.gz", "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        return hdr, [dict(zip(hdr, line.rstrip("\n").split("\t"), strict=False)) for line in f]


def leftovers(clinvar_dir):
    """Any file in the store that is not a distilled table or its meta file: a raw ClinVar file, the expression file, a partial download or a table being written."""
    return sorted(p.name for p in clinvar_dir.iterdir() if p.is_file() and not (p.name.startswith(("clinvar_plp_", "clinvar_watch_")) and p.name.endswith((".tsv.gz", ".meta.json"))))


def snapshot(clinvar_dir):
    """The store's files byte for byte (the archive folder of past releases is a folder, and a failed refresh may add last week's copy to it: that is not a change to a live table)."""
    return {p.name: p.read_bytes() for p in sorted(clinvar_dir.iterdir()) if p.is_file()}


def week_two(calls):
    calls["release"] = "Mon, 23 Nov 2026 21:45:32 GMT"
    calls["downloaded"].clear()


def test_the_monday_job_downloads_the_expression_file_once_builds_both_tables_with_it_and_deletes_it(job):
    setup, ref, calls = job
    assert setup.setup_clinvar(force=True) is True
    assert calls["downloaded"].count("ClinVar HGVS expressions") == 1, "once, for both builds"
    assert calls["downloaded"][0] == "ClinVar HGVS expressions", "first, before either VCF (E-416, ruling d)"
    for build in ("grch37", "grch38"):
        meta = json.loads((ref / "clinvar" / f"clinvar_plp_{build}.meta.json").read_text())
        assert meta["gene_attribution"] == "hgvs" and meta["multi_gene_records"] == N_MULTI and meta["gene_changed_records"] == 10 and meta["gene_acmg_uncertain_records"] == 1 and meta["gene_only_coding_records"] == 3
        _, rows = read_table_at(ref / "clinvar", build)
        assert by_pos(rows)[("17", 7220021)]["gene"] == "ACADVL"
    assert leftovers(ref / "clinvar") == [], "no raw ClinVar file, no expression file, no partial download"


def test_the_next_run_at_the_same_release_skips_when_attribution_is_by_transcript_names(job):
    setup, ref, calls = job
    setup.setup_clinvar(force=True)
    n = len(calls["downloaded"])
    assert setup.setup_clinvar() is True and len(calls["downloaded"]) == n, "up to date: nothing downloaded"


def test_a_table_built_before_this_fix_is_rebuilt_at_the_same_release_without_saying_newer_clinvar_is_available(job):
    """The Monday job re-distills with the fixed code even though NCBI has nothing newer: the old meta file has no gene_attribution. E-418: and it does not claim a newer release ("have X -> X")."""
    setup, ref, calls = job
    setup.setup_clinvar(force=True)
    for build in ("grch37", "grch38"):
        m = ref / "clinvar" / f"clinvar_plp_{build}.meta.json"
        meta = json.loads(m.read_text())
        for k in ("gene_attribution", "hgvs_source_last_modified", "multi_gene_records", "gene_changed_records", "gene_unresolved_records", "gene_acmg_uncertain_records"):
            meta.pop(k, None)
        m.write_text(json.dumps(meta))
    before, calls["log"][:] = len(calls["downloaded"]), []
    assert setup.setup_clinvar() is True and len(calls["downloaded"]) > before
    assert json.loads((ref / "clinvar" / "clinvar_plp_grch38.meta.json").read_text())["gene_attribution"] == "hgvs"
    assert not any("newer ClinVar available" in m for m in calls["log"]), calls["log"]


def test_a_new_release_says_newer_clinvar_is_available(job):
    setup, ref, calls = job
    setup.setup_clinvar(force=True)
    week_two(calls)
    calls["log"][:] = []
    assert setup.setup_clinvar() is True
    assert any("newer ClinVar available" in m for m in calls["log"])


def test_E416_when_the_expression_file_cannot_be_fetched_last_weeks_tables_are_kept_and_the_refresh_is_reported_incomplete(job):
    """Ruling (d): never build a first-listed table over an attributed one. Nothing is archived, downloaded or replaced; the next run tries again."""
    setup, ref, calls = job
    assert setup.setup_clinvar(force=True) is True
    kept = snapshot(ref / "clinvar")
    week_two(calls)
    calls["hgvs_ok"] = False
    assert setup.setup_clinvar() is False, "not a green run"
    assert calls["downloaded"] == ["ClinVar HGVS expressions"], "the expression file was asked for, and no VCF was downloaded after it failed"
    assert snapshot(ref / "clinvar") == kept, "every table and meta file is byte for byte last week's"
    _, rows = read_table_at(ref / "clinvar", "grch38")
    assert by_pos(rows)[("17", 7220021)]["gene"] == "ACADVL"
    calls["hgvs_ok"] = True
    assert setup.setup_clinvar() is True
    meta = json.loads((ref / "clinvar" / "clinvar_plp_grch38.meta.json").read_text())
    assert meta["gene_attribution"] == "hgvs" and meta["source_last_modified"] == calls["release"], "the next run takes the new release"


@pytest.mark.parametrize("damage", ["changed columns", "not an archive", "truncated archive", "truncated after the header"])
def test_E416_an_expression_file_that_cannot_be_read_keeps_last_weeks_attributed_tables_and_leaves_nothing_behind(job, damage):
    """A damaged archive, a changed column header: the job used to crash with a traceback after the first build, skip GRCh38, and leave a 200 MB raw VCF that the next run would skip and distill under a newer date.
    A header or archive that is wrong from the first lines is found at the fetch, before any VCF is downloaded; one that breaks later is found while distilling, and the raw VCF is removed."""
    setup, ref, calls = job
    assert setup.setup_clinvar(force=True) is True
    kept = snapshot(ref / "clinvar")
    week_two(calls)

    def bad(dest):
        if damage == "changed columns":
            write_hgvs(dest, header=HEADER_LINE.replace("Type\tAssembly", "Assembly\tType"))
            return
        write_hgvs(dest)
        raw = dest.read_bytes()
        dest.write_bytes(b"this is not a gzip archive" if damage == "not an archive" else raw[:50] if damage == "truncated archive" else raw[:len(raw) - 12])
    calls["hgvs_writer"] = bad
    assert setup.setup_clinvar() is False
    assert snapshot(ref / "clinvar") == kept, "last week's tables, untouched"
    assert any("cannot be used" in m or "could not be read" in m for m in calls["log"]), calls["log"]
    if damage != "truncated after the header":
        assert calls["downloaded"] == ["ClinVar HGVS expressions"], "found at the fetch: no VCF was downloaded to find out"
    else:
        assert "ClinVar grch37" in calls["downloaded"], "this one breaks only when the file is read, so the VCF was fetched, and then removed"


def test_E416_an_unattributed_table_is_refreshed_with_the_first_listed_gene_when_the_expression_file_fails(job):
    """Ruling (d) protects an ATTRIBUTED table. The first-listed table every earlier run built (and the one a first install gets) is still refreshed at the new release, flagged and reported INCOMPLETE,
    as main's job would: no ClinVar release is skipped for want of the expression file."""
    setup, ref, calls = job
    calls["hgvs_ok"] = False
    assert setup.setup_clinvar() is False
    meta = json.loads((ref / "clinvar" / "clinvar_plp_grch38.meta.json").read_text())
    assert meta["gene_attribution"] == "listed_first_only" and meta["source_last_modified"] == calls["release"] and meta["hgvs_source_last_modified"] is None
    week_two(calls)
    assert setup.setup_clinvar() is False
    meta = json.loads((ref / "clinvar" / "clinvar_plp_grch38.meta.json").read_text())
    assert meta["source_last_modified"] == calls["release"] and meta["gene_attribution"] == "listed_first_only", "the table moved to the new release"
    assert "ClinVar grch38" in calls["downloaded"] and leftovers(ref / "clinvar") == []
    _, rows = read_table_at(ref / "clinvar", "grch38")
    assert by_pos(rows)[("17", 7220021)]["gene"] == "DLG4", "with the first listed gene, as before, and every finding says so"


def test_E416_an_unattributed_table_is_refreshed_first_listed_when_the_expression_file_breaks_while_it_is_read(job):
    setup, ref, calls = job
    calls["hgvs_ok"] = False
    setup.setup_clinvar()
    week_two(calls)
    calls["hgvs_ok"] = True

    def truncated(dest):
        write_hgvs(dest)
        dest.write_bytes(dest.read_bytes()[:-12])
    calls["hgvs_writer"] = truncated
    assert setup.setup_clinvar() is False
    meta = json.loads((ref / "clinvar" / "clinvar_plp_grch38.meta.json").read_text())
    assert meta["source_last_modified"] == calls["release"] and meta["gene_attribution"] == "listed_first_only" and meta["hgvs_source_last_modified"] is None
    assert leftovers(ref / "clinvar") == []


def test_E416_a_first_install_that_cannot_fetch_the_expression_file_builds_flagged_first_listed_tables_and_rebuilds_them_next_run(job):
    """No table yet: ClinVar with the first listed gene, said so in its meta file and in the findings, is better than none (it is never built over an attributed table)."""
    setup, ref, calls = job
    calls["hgvs_ok"] = False
    assert setup.setup_clinvar() is False
    meta = json.loads((ref / "clinvar" / "clinvar_plp_grch38.meta.json").read_text())
    assert meta["gene_attribution"] == "listed_first_only"
    _, rows = read_table_at(ref / "clinvar", "grch38")
    assert by_pos(rows)[("17", 7220021)]["gene"] == "DLG4"
    calls["hgvs_ok"] = True
    assert setup.setup_clinvar() is True and json.loads((ref / "clinvar" / "clinvar_plp_grch38.meta.json").read_text())["gene_attribution"] == "hgvs"


def test_E416_partial_downloads_of_an_earlier_run_are_removed_before_each_fetch(job):
    """`download_to` resumes a `.part` file by Range: against a newer release that splices two files into one archive whose length still checks."""
    setup, ref, calls = job
    (ref / "clinvar").mkdir(parents=True)
    for name in ("hgvs4variation.txt.gz.part", "clinvar_grch38.vcf.gz.part", "clinvar_grch37.vcf.gz.part"):
        (ref / "clinvar" / name).write_bytes(b"the first bytes of an older release")
    assert setup.setup_clinvar(force=True) is True
    assert not any(calls["part_seen"].values()), calls["part_seen"]
    assert leftovers(ref / "clinvar") == []


def test_a_complete_expression_file_left_by_an_interrupted_run_is_not_reused(job):
    """`download_to` skips a file that is already there; an old release of the expression file read against this week's VCF would leave every variant added since on its first listed gene without a word."""
    setup, ref, calls = job
    (ref / "clinvar").mkdir(parents=True)
    (ref / "clinvar" / "hgvs4variation.txt.gz").write_bytes(b"left by an interrupted run: an old release")
    assert setup.setup_clinvar(force=True) is True
    assert calls["present_before"]["ClinVar HGVS expressions"] is False, "it was removed before the download was asked for"
    _, rows = read_table_at(ref / "clinvar", "grch38")
    assert by_pos(rows)[("17", 7220021)]["gene"] == "ACADVL", "and the fresh file is the one read"


# ── what the page says when the gene was not confirmed ───────────────────────────────────────────

def _finding(**kw):
    base = {"gene": "DLG4", "condition": "Some condition", "stars": 3, "interpretation": "Pathogenic.", "chrom": "17", "pos": 7220021, "ref": "C", "alt": "T",
            "significance": "Pathogenic", "zygosity": "heterozygous", "inheritance": "unknown", "category": "uncertain_inheritance"}
    return {**base, **kw}


def _page(finding, vus=()):
    from report.pages.clinical import build_clinical_variants_html
    cv = {"available": True, "n_plp": 1, "n_actionable": 0, "n_carrier": 0, "n_affected": 0, "n_scanned": 1, "n_vus_in_acmg": len(vus), "vus_in_acmg": list(vus),
          "buckets": {"uncertain_inheritance": [finding]}, "negative_disclaimer": "x", "disclaimer": "y", "assay_scope": "WGS", "assay_scope_note": "z"}
    return build_clinical_variants_html(cv)


def test_a_finding_whose_gene_was_not_confirmed_says_so_and_names_every_listed_gene():
    html = _page(_finding(gene_attribution="listed_first", genes_listed=["DLG4", "ACADVL"]))
    assert 'class="gene-attribution-note"' in html and "ClinVar lists 2 genes for this variant (DLG4, ACADVL)" in html and "check the gene before relying on it" in html


@pytest.mark.parametrize("extra", [{"gene_attribution": "hgvs", "genes_listed": ["DLG4", "ACADVL"]}, {"gene_attribution": "only_coding_gene", "genes_listed": ["DMPK", "DM1-AS", "LOC107075317"]}, {"gene_attribution": "single", "genes_listed": []}, {"gene_attribution": "unknown"}, {}])
def test_a_finding_decided_by_its_transcript_names_or_with_one_gene_or_from_an_older_result_carries_no_note(extra):
    assert "gene-attribution-note" not in _page(_finding(**extra))


def test_ruling_b_an_uncertain_variant_kept_on_its_acmg_gene_says_so_in_the_uncertain_list_and_names_every_listed_gene():
    vus = _finding(gene="PTEN", condition="Cowden syndrome", gene_attribution="acmg_uncertain", genes_listed=["PTEN", "KLLN"], significance="Uncertain_significance")
    html = _page(_finding(), vus=[vus])
    assert "Variants of uncertain significance in actionable genes (1)" in html
    assert "ClinVar lists 2 genes for this variant (PTEN, KLLN)" in html and "counted under PTEN, an ACMG gene" in html and "promoter or UTR" in html


# ── E-419: the first listed gene is the only one with any coding expression: nothing competes, so nothing warns ─────────────────────

def test_E419_the_first_listed_gene_that_is_the_only_one_with_any_coding_expression_stays_and_nothing_warns():
    """DMPK (a UTR position), HBB and VHL (intronic ones) and TERC (an exonic position with no protein change), each listed first beside locus symbols and an antisense gene that have no transcript
    expression at all: 2,550 main-table rows on the 24 November release (1,253 pathogenic) read as "could not be told" and carried the warning, though no other gene had any evidence against them."""
    for name, e in (("DMPK", ev(DMPK=(1.5, True))), ("HBB", ev(HBB=(1.0, True))), ("VHL", ev(VHL=1.0)), ("TERC", ev(TERC=1.25))):
        assert A.choose_gene([name, "LOC107000001", "AS1"], e, ACMG) == (name, "only_coding_gene", ()), name
    assert A.genes_with_evidence(["A", "B", "C"], ev(C=1.0, A=3)) == ("A", "C")
    assert A.genes_with_evidence(["A", "B"], {}) == () and A.genes_with_evidence(["A"], None) == ()


def test_E419_weak_evidence_still_never_moves_a_variant_and_a_real_question_stays_a_question():
    assert A.choose_gene(["DMPK", "X"], ev(DMPK=1.5, X=3), ACMG)[:2] == ("X", "hgvs"), "a protein change elsewhere still wins"
    assert A.choose_gene(["X", "Y"], ev(Y=1.5), ACMG) == ("X", "listed_first", ()), "only ANOTHER gene has weak evidence: still shown with the question (IFITM5, ATM)"
    assert A.choose_gene(["X", "Y"], ev(X=1.0, Y=1.5), ACMG) == ("X", "listed_first", ()), "two genes with weak evidence: still a question"
    assert A.choose_gene(["X", "Y"], {}, ACMG)[1] == "listed_first" and A.choose_gene(["X", "Y"], None, ACMG)[1] == "listed_first", "no evidence, or no file"
    assert A.choose_gene(["CFTR"], ev(CFTR=1.0), ACMG)[1] == "single"


def test_E419_attribution_of_reads_only_coding_gene_from_the_evidence_genes_column():
    genes = ("DMPK", "DM1-AS")
    assert A.attribution_of("DMPK", genes, (), True, ("DMPK",)) == "only_coding_gene"
    assert A.attribution_of("DMPK", genes, (), True, None) == "listed_first", "a table without the column cannot say"
    assert A.attribution_of("DMPK", genes, (), True, ()) == "listed_first"
    assert A.attribution_of("DMPK", genes, (), True, ("DMPK", "DM1-AS")) == "listed_first", "two genes with a coding expression: still a question"
    assert A.attribution_of("DMPK", genes, (), True, ("DM1-AS",)) == "listed_first", "the only gene with evidence is another one: still a question"
    assert A.attribution_of("X", ("DMPK", "X"), ("X",), True, ("DMPK", "X")) == "hgvs", "a gene the evidence names decides first"
    assert A.attribution_of("DMPK", (), (), True, ("DMPK",)) == "single" and A.attribution_of("DMPK", genes, (), False, ("DMPK",)) == "unknown"


def test_E419_the_table_writes_the_evidence_genes_and_the_three_records_read_as_only_coding_genes(tables):
    rows = main_rows(tables)
    for key, gene, genes in ((("19", 45770204), "DMPK", "DMPK|DM1-AS|LOC107075317"), (("11", 5225256), "HBB", "HBB|LOC107133510|LOC110006319"), (("3", 10142362), "VHL", "VHL|LOC107303340")):
        r = rows[key]
        assert r["gene"] == gene and r["genes"] == genes and r["tx_genes"] == "" and r["ev_genes"] == gene, key
    assert rows[("17", 7220021)]["ev_genes"] == "DLG4|ACADVL", "both have a coding expression (DLG4's is a UTR one); the protein change decides"
    assert rows[("3", 3000)]["ev_genes"] == "", "no listed gene has a coding expression"
    assert rows[("X", 101398562)]["ev_genes"] == "RPL36A-HNRNPH2", "GLA's only expression is typed genomic: the first gene has none and a neighbor has an intronic one, so the question stays"
    assert rows[("7", 7000)]["ev_genes"] == "", "one gene: nothing is written"
    assert main_rows(tables, "plain")[("19", 45770204)]["ev_genes"] == "", "without the file there is no evidence to keep"


def test_E419_an_old_thirteen_column_table_loads_as_before_and_the_dmpk_finding_carries_no_question(tables, monkeypatch, tmp_path):
    old = tmp_path / "old13"
    old.mkdir()
    with gzip.open(old / "clinvar_plp_grch38.tsv.gz", "wt") as f:
        f.write("chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\tvc\tis_vus\tmc\tgenes\ttx_genes\n19\t45770204\tC\tT\tPathogenic\t2\tDMPK\tMyotonic dystrophy\tsnv\t0\tutr\tDMPK|DM1-AS\t\n")
    monkeypatch.setattr(CV, "CLINVAR_DIR", old)
    r = CV.load_clinvar_table("grch38")[CV.norm_key("19", 45770204, "C", "T")]
    assert r["attribution"] == "listed_first" and r["ev_genes"] == (), "a table from before E-419 cannot tell the two apart and reads as it did"
    (f,) = screen(monkeypatch, tables["hgvs"]["dir"], tmp_path, "chr19\t45770204\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n")["findings"]
    assert f["gene"] == "DMPK" and f["gene_attribution"] == "only_coding_gene" and f["genes_listed"] == ["DMPK", "DM1-AS", "LOC107075317"]
    assert "gene-attribution-note" not in _page(_finding(**{k: f[k] for k in ("gene", "gene_attribution", "genes_listed")}))


def test_E419_a_record_kept_on_its_gene_only_because_a_neighbor_has_weak_evidence_still_says_so(tables, monkeypatch, tmp_path):
    """IFITM5's UTR variant (VariationID 37143) is on PGGHG, which has no expression at all: the neighbor's weak evidence does not move it, and it is not the only-coding-gene case either."""
    (f,) = screen(monkeypatch, tables["hgvs"]["dir"], tmp_path, "chr11\t299000\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\n")["findings"]
    assert f["gene"] == "PGGHG" and f["gene_attribution"] == "listed_first"
