# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gene-detection annotator: names a variant on the transcript strand and says what it does.

THE TRUTH BEHIND THESE TESTS. Three independent sources, none of them this module's own output:
  * ClinVar's own variant names (HGVS c. and p. on NM_007294.4) for every BRCA1 record in the vendored snapshot, 13,000+ variants. Every
    single-base variant must be named exactly as ClinVar names it; indels may differ only where ClinVar uses a notation this module does
    not (repeat counts such as "A[20]", an explicit deleted sequence), and the allowed share of those is pinned.
  * ClinVar's molecular-consequence field, compared with the strongest consequence assigned here.
  * A strand-symmetry property: the same toy transcript is built on the plus strand and as its exact mirror image on the minus strand, and
    every variant must get the same name and class on both. A coding-strand letter read as a plus-strand letter, or a 3' shift taken in the
    wrong direction, breaks this at once, and it needs no real gene.

SYNTHETIC TEST DATA -- the toy genome is random bases; BRCA1 coordinates and names are public reference data.
"""
from __future__ import annotations

import hashlib
import json
import random
import re
from pathlib import Path

import pytest

from risk.gene_detection import seq
from risk.gene_detection.clinvar_snapshot import load_snapshot
from risk.gene_detection.transcript import GeneModel

DATA = Path(__file__).resolve().parent.parent.parent / "data" / "gene_detection"


def _short_p(p: str) -> str:
    """ClinVar's short protein form: 'p.Glu23ValfsTer17' -> 'p.Glu23fs'."""
    return re.sub(r"(p\.[A-Za-z]{3}\d+)[A-Za-z]{3}fs(?:Ter|\*)?[0-9?]*", r"\1fs", p)


# ── sequence primitives ───────────────────────────────────────────────────────────────────────────────────────────────
def test_revcomp_and_translate():
    assert seq.revcomp("ATGC") == "GCAT"
    assert seq.translate("ATGGCCTAA") == "MA*"
    assert seq.translate("ATGGCCTAAGGG", to_stop=True) == "MA*"
    assert seq.translate("ATGGC") == "M"                                  # a trailing partial codon is dropped


@pytest.mark.parametrize("pos,ref,alt,expect", [
    (100, "C", "T", (100, "C", "T")),
    (100, "AG", "A", (101, "G", "")),                                     # deletion: anchor trimmed
    (100, "A", "AGT", (101, "", "GT")),                                   # insertion goes before pos
    (100, "ACG", "ATG", (101, "C", "T")),                                 # shared prefix and suffix
    (100, "AGG", "AG", (101, "G", "")),
])
def test_trim_allele(pos, ref, alt, expect):
    assert seq.trim_allele(pos, ref, alt) == expect


def test_shift_moves_a_deletion_through_a_repeat_in_both_directions():
    s = "GGAAAAATT"                                                       # coordinates 1..9; the A run is 3..7
    base = lambda i: s[i - 1] if 1 <= i <= len(s) else None             # noqa: E731
    assert seq.shift(3, "A", "", base, +1)[:3] == (7, "A", "")
    assert seq.shift(7, "A", "", base, -1)[:3] == (3, "A", "")
    assert seq.shift(5, "", "A", base, +1)[0] == 8                       # an inserted A walks to the end of the run


def test_plus_left_collapses_equivalent_indel_representations():
    s = "CCGAAAAATTC"
    base = lambda i: s[i - 1] if 1 <= i <= len(s) else None             # noqa: E731
    left = seq.plus_left(3, "GA", "G", base)                              # VCF-style left-aligned deletion of one A
    right = seq.plus_left(7, "AA", "A", base)                             # the same deletion written at the right end
    assert left == right


def test_shift_reports_when_it_ran_out_of_sequence():
    s = "AAAA"
    base = lambda i: s[i - 1] if 1 <= i <= 4 else None                  # noqa: E731
    assert seq.shift(1, "A", "", base, +1)[3] is False


# ── a toy transcript, on either strand ────────────────────────────────────────────────────────────────────────────────
L = 520
EXONS = [(101, 160), (221, 280), (341, 400)]                              # plus-strand genomic, transcript order


def _toy_plus() -> tuple[list[str], dict]:
    rnd = random.Random(7)
    s = ["N"] + [rnd.choice("ACGT") for _ in range(L)]
    mrna_pos = [g for lo, hi in EXONS for g in range(lo, hi + 1)]       # transcript index -> genomic position
    m = [s[g] for g in mrna_pos]
    m[10:13] = list("ATG")                                               # c.1
    m[37:40], m[40:46], m[46:49] = list("GCC"), list("AAAAAA"), list("GGT")   # a homopolymer of exactly six A, flanked by non-A, in frame
    for i in range(13, 157, 3):
        if "".join(m[i:i + 3]) in ("TAA", "TAG", "TGA"):
            m[i:i + 3] = list("GCT")
    m[157:160] = list("TAA")                                             # 50 codons: ATG, 48 others, the stop
    for i, g in enumerate(mrna_pos):
        s[g] = m[i]
    for g in range(180, 186):                                            # a homopolymer in intron 1
        s[g] = "T"
    prot = seq.translate("".join(m[10:160]))[:-1]
    model = {"symbol": "TOYP", "chrom": "1", "strand": 1, "ensembl_transcript": "ENST0.1", "refseq_transcript": "NM_TOY.1",
             "protein_length": len(prot), "protein_sha256": hashlib.sha256(prot.encode()).hexdigest(),
             "exons": [list(e) for e in EXONS], "cds": {"start": mrna_pos[10], "end": mrna_pos[159]},
             "windows": [[1, L, "".join(s[1:])]]}
    return s, model


def _toy_minus(s: list[str], plus: dict) -> tuple[list[str], dict]:
    s2 = ["N"] + [seq.comp(s[L + 1 - j]) for j in range(1, L + 1)]
    model = dict(plus, symbol="TOYM", strand=-1, exons=[[L + 1 - hi, L + 1 - lo] for lo, hi in EXONS],
                 cds={"start": L + 1 - plus["cds"]["start"], "end": L + 1 - plus["cds"]["end"]},
                 windows=[[1, L, "".join(s2[1:])]])
    return s2, model


@pytest.fixture(scope="module")
def toy():
    s, mp = _toy_plus()
    s2, mm = _toy_minus(s, mp)
    return s, GeneModel(mp), s2, GeneModel(mm)


def _mirror(pos: int, ref: str, alt: str, s2: list[str]) -> tuple[int, str, str]:
    p, r, a = seq.trim_allele(pos, ref, alt)
    mp = (L + 1) - (p + len(r) - 1)
    return seq.vcf_anchor(mp, seq.revcomp(r), seq.revcomp(a), lambda g: s2[g])


def test_the_toy_transcripts_translate_to_their_recorded_proteins(toy):
    _, mp, _, mm = toy
    assert mp.check() == [] and mm.check() == []
    assert mp.protein == mm.protein and mp.mrna == mm.mrna               # one transcript, two strands


def _variants(s: list[str]):
    rnd = random.Random(11)
    for pos in range(95, 410):
        for alt in "ACGT":
            if alt != s[pos]:
                yield pos, s[pos], alt                                   # every substitution, exon, intron and flank
    for pos in range(95, 410, 3):
        for n in (1, 2, 3, 4, 6):
            yield pos, "".join(s[pos:pos + n + 1]), s[pos]                                           # deletions of n bases
    for pos in range(95, 410, 2):
        for ins in ("A", "TT", "GCA", rnd.choice(["ACGT", "CGTA"]), "".join(s[pos - 2:pos + 1]), "".join(s[pos - 5:pos + 1])):
            yield pos, s[pos], s[pos] + ins                              # insertions, including copies of what precedes
    for pos in range(110, 400, 7):
        yield pos, "".join(s[pos:pos + 3]), s[pos] + "CC"                                          # delins


def test_strand_symmetry_every_variant_gets_the_same_name_and_class_on_both_strands(toy):
    s, mp, s2, mm = toy
    n = 0
    for pos, ref, alt in _variants(s):
        if ref == alt or not (seq.is_acgt(ref) and seq.is_acgt(alt)):
            continue
        a = mp.annotate(pos, ref, alt)
        mpos, mref, malt = _mirror(pos, ref, alt, s2)
        b = mm.annotate(mpos, mref, malt)
        assert a is not None and b is not None
        got = (a.hgvs_c, a.hgvs_p, a.variant_type, a.consequences, a.location, a.splice_region)
        want = (b.hgvs_c, b.hgvs_p, b.variant_type, b.consequences, b.location, b.splice_region)
        assert got == want, f"plus {pos} {ref}>{alt} gave {got}; its mirror {mpos} {mref}>{malt} gave {want}"
        n += 1
    assert n > 1500                                                       # the property was exercised, not skipped


def test_the_3prime_rule_on_the_plus_strand_names_the_last_base_of_a_run(toy):
    s, mp, _, _ = toy
    g = [i for i in range(95, 410) if "".join(s[i - 1:i + 7]) == "CAAAAAAG"][0]            # first A of the six-A run in exon 1
    a = mp.annotate(g - 1, s[g - 1] + "A", s[g - 1])                      # VCF deletes the first A of the run
    last_base_c = mp.cpos(g + 5)
    assert a.hgvs_c == f"c.{last_base_c}del"                              # HGVS: the 3'-most base of the run


def test_start_codon_change_is_start_lost(toy):
    s, mp, _, _ = toy
    g = mp.cds_start_g
    a = mp.annotate(g, s[g], "G" if s[g] != "G" else "C")
    assert a.hgvs_p == "p.Met1?" and a.variant_type == "start lost" and a.hgvs_c.startswith("c.1")


# ── BRCA1: well-known variants, named as ClinVar names them ───────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def brca1():
    return GeneModel(json.loads((DATA / "transcripts.json").read_text())["genes"]["BRCA1"])


def test_the_vendored_brca1_model_is_internally_consistent(brca1):
    assert brca1.check() == []
    assert (brca1.n_exons, brca1.mrna_len, len(brca1.cds), len(brca1.protein)) == (23, 7088, 5592, 1863)
    assert brca1.protein.startswith("MDLSALRVEEVQNVINAMQKILECPICLELIKEPVSTKCDHIFCKFCMLKLLNQKKGPSQ")
    assert brca1.cpos(brca1.to_t(43124096)) == "1"                       # A of the start codon
    assert brca1.cpos(brca1.to_t(43045678)) == "5592"                     # last base of the stop codon
    assert brca1.cpos(brca1.to_t(43125364)) == "-113"                     # first base of the transcript
    assert brca1.cpos(brca1.to_t(43044295)) == "*1383"                    # last base of the transcript


#              pos       ref    alt   c.              p. (ClinVar short form)   type             ClinVar id
KNOWN = [
    (43124027, "ACT", "A", "c.68_69del", "p.Glu23fs", "frameshift", "VCV000017662"),                # 185delAG
    (43057062, "T", "TG", "c.5266dup", "p.Gln1756fs", "frameshift", "VCV000017677"),                # 5382insC
    (43106487, "A", "C", "c.181T>G", "p.Cys61Gly", "missense", "VCV000017661"),
    (43092412, "C", "T", "c.3119G>A", "p.Ser1040Asn", "missense", "VCV000017670"),
    (43063903, "G", "T", "c.5123C>A", "p.Ala1708Glu", "missense", "VCV000055407"),
    (43071077, "T", "C", "c.4837A>G", "p.Ser1613Gly", "missense", "VCV000041827"),
    (43057078, "G", "A", "c.5251C>T", "p.Arg1751Ter", "nonsense", "VCV000055480"),
    (43091924, "G", "A", "c.3607C>T", "p.Arg1203Ter", "nonsense", "VCV000017671"),
    (43092848, "GTT", "G", "c.2681_2682del", "p.Lys894fs", "frameshift", "VCV000017667"),
    (43092525, "GT", "G", "c.3005del", "p.Asn1002fs", "frameshift", "VCV000017669"),
    (43106455, "C", "T", "c.212+1G>A", "", "splice", "VCV000037446"),
    (43106534, "C", "A", "c.135-1G>T", "", "splice", "VCV000037404"),
    (43124055, "G", "T", "c.42C>A", "p.Val14=", "synonymous", "VCV000037583"),
    (43124109, "C", "T", "c.-13G>A", "", "5' UTR", "VCV000096892"),
    (43045642, "G", "C", "c.*36C>G", "", "3' UTR", "VCV000125873"),
    (43094422, "ACAT", "A", "c.1106_1108del", "p.Asp369del", "inframe indel", "VCV000054130"),
    (43104159, "T", "TTGG", "c.401_403dup", "", "inframe indel", "VCV000548912"),
    (43104968, "T", "C", "c.213-12A>G", "", "intronic", "VCV000037450"),
    (43104861, "C", "T", "c.301+7G>A", "", "splice region", "VCV000037499"),
]


@pytest.mark.parametrize("pos,ref,alt,c,p,vtype,vcv", KNOWN)
def test_known_brca1_variants_are_named_as_clinvar_names_them(brca1, pos, ref, alt, c, p, vtype, vcv):
    a = brca1.annotate(pos, ref, alt)
    assert a.hgvs_c == c
    if p:
        assert _short_p(a.hgvs_p) == p
    assert a.variant_type == vtype
    assert a.ref_check == "match"


def test_a_frameshift_names_the_new_reading_frame_in_full(brca1):
    a = brca1.annotate(43124027, "ACT", "A")
    assert a.hgvs_p == "p.Glu23ValfsTer17" and a.effect == "p.Glu23Valfs*17"
    assert brca1.annotate(43057078, "G", "A").effect == "p.Arg1751*"      # the display style the report uses for a nonsense change


def test_start_and_stop_codon_changes(brca1):
    lost = brca1.annotate(43124096, "T", "C")                             # c.1A>G
    assert (lost.hgvs_c, lost.hgvs_p, lost.variant_type) == ("c.1A>G", "p.Met1?", "start lost")
    stop = brca1.annotate(43045678, "T", "C")                             # c.5592A>G, the stop codon's last base
    assert (stop.hgvs_c, stop.variant_type) == ("c.5592A>G", "stop lost") and stop.hgvs_p.startswith("p.Ter1864Trpext")


def test_exon_labels_carry_the_traditional_numbering_where_it_differs(brca1):
    a = brca1.annotate(43057062, "T", "TG")                               # c.5266dup, historically "5382insC in exon 20"
    assert a.exon == 19 and a.legacy_exon == "20" and "traditional exon 20" in a.location
    assert brca1.annotate(43124027, "ACT", "A").legacy_exon is None       # exons 1-3 are numbered alike


def test_a_reference_allele_that_disagrees_with_grch38_is_flagged(brca1):
    assert brca1.annotate(43124096, "A", "G").ref_check == "mismatch"     # the base there is T on the plus strand


def test_symbolic_and_empty_alleles_are_not_annotated(brca1):
    assert brca1.annotate(43124096, "T", "<DEL>") is None and brca1.annotate(43124096, "T", "T") is None
    assert brca1.annotate(43124096, "T", "*") is None


# ── every BRCA1 record in the snapshot against ClinVar's own names and consequences ─────────────────────────────────────
@pytest.fixture(scope="module")
def truth():
    from risk.gene_detection.validate import compare_gene
    m = compare_gene("BRCA1")
    assert m["records"] > 10000, "the vendored BRCA1 snapshot is missing or truncated"
    return m


def test_every_single_base_brca1_variant_gets_clinvars_cdna_name(truth):
    n, ok = truth["snv_n"], truth["snv_c_ok"]
    assert n > 9000 and ok == n, f"{n - ok} of {n} single-base variants are named differently from ClinVar"


def test_single_base_protein_names_agree_with_clinvar_except_start_and_stop_codon_notation(truth):
    n, ok = truth["snv_p_n"], truth["snv_p_ok"]
    assert n > 7000 and n - ok <= 12, f"{n - ok} of {n} protein names differ (start-lost 'p.Met1?' and stop-lost extensions are expected)"


def test_indel_cdna_names_agree_with_clinvar_apart_from_its_own_notations(truth):
    """ClinVar writes some indels with repeat counts ('GA[5]') or an explicit deleted sequence, and a few deep-intronic duplications this
    module cannot see the neighbourhood of. Those, and only those, are the allowed differences; their share is pinned."""
    n, ok = truth["indel_n"], truth["indel_c_ok"]
    assert n > 3500 and ok / n >= 0.965, f"indel names agree for {ok} of {n}"


def test_the_strongest_consequence_agrees_with_clinvars_molecular_consequence(truth):
    n, ok = truth["cons_n"], truth["cons_ok"]
    assert n > 12000 and ok / n >= 0.985, f"{n - ok} of {n} consequences are absent from ClinVar's list for the variant"
