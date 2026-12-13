# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The carrier panel's curated rows: every pathogenic variant `risk.carrier` screens, as data.

Layer: core (data). It lives here, below `risk`, because `core` modules (the allele audit, the curated-identity gate,
genome input) read the panel, and `core` may not import from `risk`. `risk.carrier` re-exports both names, so
`from risk.carrier import CARRIER_VARIANTS` still returns this same list object. The CFTR rows come from
`core.cftr_panel` and are appended at import, as before.
"""
from __future__ import annotations

from core.pgx_display_policy import display_text

from core import cftr_panel as _cftr_panel

#: Entries kept in the table for audit that are NOT screened. `redundant_representation`: a second spelling of another row. `retired_identity`: a row whose label does not describe
#: its variant. `not_a_disease_allele`: the variant is what its label says and ClinVar classifies it Benign, so no genotype of it is a carrier or an affected state (E-421).
_NOT_SCREENED_STATUSES = frozenset({"redundant_representation",
                                    "retired_identity",
                                    "not_a_disease_allele"})


# ── Plus-strand audit ─────────────────────────────────────────────────────────
# Every `pathogenic_allele` below refers to the + strand of GRCh38, checked
# against reference/genome/GRCh38.fa and dbSNP's SPDI alleles. Eleven entries
# failed that check the first time it ran, and in both directions:
#
#   * SEVEN recorded the allele on the MINUS strand. `_dose` counts a letter
#     inside a plus-strand genotype, so the complement never appears there and
#     a real carrier was counted as zero copies -- a false negative on a screen
#     whose entire purpose is finding carriers. Corrected in place.
#   * FOUR recorded the REFERENCE base as pathogenic, which cannot be right and
#     is actively dangerous: a homozygous-reference position then counts two
#     copies and reports as AFFECTED. Three did exactly that the first time
#     gVCF reference blocks were resolved. Marked UNRESOLVED, so `_dose`
#     returns None and they report as not screened rather than as a negative.
#
# Both errors were dormant while those positions read "untested", and went live
# the moment the positions became findable. Making a locus testable makes its
# annotation testable too, and the annotation has to be audited in the same
# change that makes it reachable.
# `array_indel_code` ("D" or "I") on an indel entry says which code a genotyping array writes for this entry's PATHOGENIC allele in a text export: "D" is the deletion
# (the shorter allele), "I" the insertion (the longer). A deletion variant's pathogenic allele is the shorter one (F508del, 6174delT, 185delAG, 394delTT, R608del) and an
# insertion variant's is the longer (5382insC, 1278insTATC). It lets `risk.carrier` read a chip's I/D call for these seven and nothing else: a sequence callset never writes I or D.
CARRIER_VARIANTS: list[dict] = [
    {
        "rsid": "rs1800562",
        "gene": "HFE",
        "variant": "C282Y",
        "disease": "Hereditary Hemochromatosis (HH, type 1)",
        "inheritance": "autosomal recessive (incomplete penetrance)",
        "pathogenic_allele": "A",
        "carrier_implication": (
            "Heterozygous carriers (C282Y/wt) are mostly unaffected but can transmit "
            "the variant. If partner is also a C282Y carrier, each child has 25% "
            "chance of being homozygous (clinical hemochromatosis risk)."
        ),
        "affected_implication": (
            "Homozygous C282Y/C282Y is the classical hemochromatosis genotype "
            "with ~25–60% lifetime penetrance for iron overload. Test ferritin "
            "and transferrin saturation; therapeutic phlebotomy is curative."
        ),
    },
    {
        "rsid": "rs1799945",
        "gene": "HFE",
        "variant": "H63D",
        "disease": "Hereditary Hemochromatosis (mild variant)",
        "inheritance": "autosomal recessive, mild penetrance",
        "pathogenic_allele": "G",
        "carrier_implication": (
            "H63D alone confers little risk. Most relevant in compound heterozygosity "
            "with C282Y (see Compound Heterozygosity findings)."
        ),
        "affected_implication": (
            "H63D/H63D homozygous has very low penetrance for clinical iron overload "
            "but periodic ferritin monitoring is reasonable."
        ),
    },
    {
        "rsid": "rs6025",
        "gene": "F5",
        "variant": "Factor V Leiden (R506Q)",
        "disease": "Venous Thromboembolism (VTE) Susceptibility",
        "inheritance": "autosomal dominant (incomplete penetrance)",
        "pathogenic_allele": "T",
        "carrier_implication": (
            "One copy of Factor V Leiden raises lifetime VTE risk ~5–7×. Affects "
            "individual risk; family planning relevance is dominant-style."
        ),
        "affected_implication": (
            "Homozygous Factor V Leiden carries ~80× VTE risk. Strong indication "
            "to avoid estrogen-containing contraceptives, careful management during "
            "pregnancy, hematology consultation."
        ),
    },
    {
        "rsid": "rs1799963",
        "gene": "F2",
        "variant": "Prothrombin G20210A",
        "disease": "Venous Thromboembolism (VTE) Susceptibility",
        "inheritance": "autosomal dominant (incomplete penetrance)",
        "pathogenic_allele": "A",
        "carrier_implication": (
            "One copy raises VTE risk ~3–4×."
        ),
        "affected_implication": (
            "Homozygous G20210A/G20210A is rare and confers substantially elevated VTE risk."
        ),
    },
    {
        "rsid": "rs75932628",
        "gene": "TREM2",
        "variant": "R47H",
        "disease": "Late-Onset Alzheimer's Disease (susceptibility)",
        "inheritance": "autosomal dominant susceptibility",
        "pathogenic_allele": "T",
        "carrier_implication": (
            "Single copy R47H is associated with ~2.5–4× AD risk — comparable to "
            "one APOE-ε4 allele. Also associated with FTD and PD risk."
        ),
        "affected_implication": (
            "Homozygous is very rare; risk likely further elevated. Discuss "
            "AD-prevention strategies with a neurologist."
        ),
    },
    {
        "rsid": "rs61816761",
        "gene": "FLG",
        "variant": "R501X",
        "disease": "Atopic Dermatitis / Ichthyosis Vulgaris (filaggrin deficiency)",
        "inheritance": "semi-dominant",
        "pathogenic_allele": "A",
        # REWORDED 2026-10-14 against the allergy registry's sources: the
        # asthma association is with asthma accompanied by eczema (none
        # without it), the food-allergy association appears to run through
        # eczema, and "atopic march" read as a causal chain. Association, not
        # prediction.
        "carrier_implication": (
            "Heterozygotes have about 3-fold odds of atopic dermatitis (eczema) "
            "in a meta-analysis of 24 studies (Rodriguez 2009, OR 3.12). "
            "Associations with asthma are seen in people who also have eczema, "
            "not with asthma alone, and food-allergy associations are reported "
            "but appear to run through eczema. These are associations, not a "
            "prediction for one person."
        ),
        "affected_implication": (
            "Homozygous typically causes severe ichthyosis vulgaris and atopic "
            "dermatitis. Barrier care with emollients is the standard treatment "
            "for the skin condition; it has not been shown to prevent eczema."
        ),
    },
    {
        "rsid": "rs17879961",
        "gene": "CHEK2",
        "variant": "I157T",
        "disease": "Hereditary Breast/Colon/Prostate/Kidney Cancer Susceptibility",
        "inheritance": "autosomal dominant (moderate penetrance)",
        "pathogenic_allele": "G",
        "carrier_implication": (
            "I157T heterozygous: ~1.5–2× breast cancer risk; moderate associations "
            "with colorectal, prostate, kidney cancers."
        ),
        "affected_implication": (
            "Homozygous is rare and substantially elevates cancer risk. Genetic "
            "counselor referral; enhanced surveillance per guidelines."
        ),
    },
    {
        "rsid": "rs4349859",
        "gene": "HLA-B*27 region",
        "variant": "HLA-B*27 proxy",
        "disease": "Ankylosing Spondylitis / Acute Anterior Uveitis",
        "inheritance": "autosomal dominant susceptibility",
        "pathogenic_allele": "A",
        "carrier_implication": (
            "Carrier of HLA-B*27 tag — ~90% of AS patients are B27+ but only "
            "~6–8% of B27 carriers develop AS. Awareness of red-flag symptoms."
        ),
        "affected_implication": (
            "Homozygous B27 carries similar individual risk to heterozygous."
        ),
    },
    {
        "rsid": "rs763035",
        "gene": "HLA-B*57:01 (proxy)",
        "variant": "B*57:01 tag",
        "disease": "Abacavir Hypersensitivity",
        "inheritance": "single positive copy contraindicates",
        # UNRESOLVED: rs763035 is NOT a tag for HLA-B*57:01. It sits at
        # 6:32,427,068 -- about 1 Mb from HLA-B, inside the class II region --
        # and dbSNP records no risk annotation for it. `pgx/hla.py` already
        # replaced it there with rs2395029 (HCP5, 6:31,464,002), which is the
        # validated tag and is absent from this file, so B*57:01 is correctly
        # indeterminate.
        #
        # This entry survived the pgx fix and was then strand-corrected here,
        # which made an invalid tag CALLABLE and produced a B*57:01 carrier
        # claim from a real variant with the wrong meaning. Fixing a defect in
        # one module does not fix the copy of it in another.
        "pathogenic_allele": "UNRESOLVED",
        "panel_status": "retired_identity",
        "retired_reason": "rs763035 is not a tag for HLA-B*57:01 (class II region, ~1 Mb from HLA-B); the validated tag rs2395029 (HCP5) is read by pgx/hla.py.",
        "carrier_implication": (
            "If HIV+ and considering abacavir: confirm HLA-B*57:01 with direct "
            "HLA typing — do NOT rely on this SNP proxy alone. Abacavir is "
            "CONTRAINDICATED in HLA-B*57:01-positive individuals (severe, "
            "potentially fatal hypersensitivity)."
        ),
        "affected_implication": "Same as carrier — single copy contraindicates abacavir.",
    },
    {
        "rsid": "rs2476601",
        "gene": "PTPN22",
        "variant": "R620W",
        "disease": "Broad Autoimmunity Susceptibility (T1D, RA, lupus, Graves')",
        "inheritance": "autosomal dominant susceptibility",
        "pathogenic_allele": "A",
        "carrier_implication": (
            "Carriage modestly raises risk of multiple autoimmune diseases; "
            "penetrance is low. Anti-inflammatory lifestyle, vitamin D sufficiency."
        ),
        "affected_implication": "Homozygous further elevates autoimmune risk modestly.",
    },
    {
        "rsid": "rs2187668",
        "gene": "HLA-DQA1",
        "variant": "DQ2.5 tag",
        "disease": "Celiac Disease Susceptibility",
        "inheritance": "autosomal dominant susceptibility",
        "pathogenic_allele": "T",
        "carrier_implication": (
            "Carrier of HLA-DQ2.5 — necessary but not sufficient for celiac disease "
            "(~30% of population carries DQ2; only ~1% develops celiac). Negative "
            "for both DQ2 and DQ8 essentially rules out celiac."
        ),
        "affected_implication": "Same as carrier — being positive enables celiac risk.",
    },
    {
        "rsid": "rs7454108",
        "gene": "HLA-DQB1",
        "variant": "DQ8 tag",
        "disease": "Celiac Disease Susceptibility (second-most-common allele)",
        "inheritance": "autosomal dominant susceptibility",
        "pathogenic_allele": "C",
        "carrier_implication": (
            "Carrier of HLA-DQ8 — second major celiac-risk allele (after DQ2)."
        ),
        "affected_implication": "Same — enables celiac risk.",
    },

    # ──────────────────────────────────────────────────────────────────────
    # V4 — Massively expanded carrier panel
    # Many of these are RARE pathogenic variants. Consumer chips often do NOT
    # type them; in that case the user appears in `untested`. When present,
    # the framework can detect them.
    # ──────────────────────────────────────────────────────────────────────

    # ── CFTR: NOT DEFINED HERE ───────────────────────────────────────────
    # CFTR targets are emitted from core/cftr_panel.py, which is the single
    # source of canonical CFTR variant identity. They are appended to this
    # list below.
    #
    # Five hand-written CFTR entries used to live here and four of them named
    # the wrong variant, so G542X, W1282X and N1303K were never tested while
    # the panel claimed to screen them. Correcting the names left the clinical
    # prose swapped, because prose and identity were maintained separately.
    # Both now live together in one place, and duplicating them back into this
    # literal would recreate the drift.

    # ── Sickle cell / hemoglobinopathies ──
    {"rsid": "rs334", "gene": "HBB", "variant": "HbS (Glu6Val)",
     "disease": "Sickle Cell Disease", "inheritance": "autosomal recessive",
     "pathogenic_allele": "A", "carrier_implication":
     "Carriers (sickle trait) usually asymptomatic. Trait protects against severe P. falciparum malaria.",
     "affected_implication":
     "Homozygous HbSS = sickle cell anemia (chronic hemolysis, pain crises, organ damage). HbSC and HbS/β-thal are similar.",
     "carrier_frequency": "Sub-Saharan African ~1:12, African American ~1:13, Hispanic ~1:200, Mediterranean ~1:100"},
    {"rsid": "rs33930165", "gene": "HBB", "variant": "HbC (Glu6Lys)",
     "disease": "HbC / HbSC Disease", "inheritance": "autosomal recessive",
     "pathogenic_allele": "T", "carrier_implication": "HbC carrier (~25% of West Africans).",
     "affected_implication": "HbCC mild. HbSC (with HbS) causes sickle-related disease."},
    {"rsid": "rs11549407", "gene": "HBB", "variant": "Codon 39 (Q39X) β-thal",
     "disease": "Beta-thalassemia", "inheritance": "autosomal recessive",
     "pathogenic_allele": "A", "carrier_implication": "Common β-thal variant in Mediterranean.",
     "affected_implication": "β-thal major (transfusion-dependent) or β-thal intermedia."},

    # ── Alpha-1 antitrypsin deficiency ──
    {"rsid": "rs28929474", "gene": "SERPINA1", "variant": "Z allele (Glu342Lys)",
     "disease": "Alpha-1 Antitrypsin Deficiency", "inheritance": "autosomal codominant",
     "pathogenic_allele": "T", "carrier_implication":
     "MZ heterozygotes have ~60% normal A1AT — small COPD risk with smoking.",
     "affected_implication": "ZZ homozygotes — severe deficiency, early COPD (especially smokers), liver disease risk. Augmentation therapy available.",
     "carrier_frequency": "European ~1:30 (Z allele)"},
    {"rsid": "rs17580", "gene": "SERPINA1", "variant": "S allele (Glu264Val)",
     "disease": "Alpha-1 Antitrypsin Deficiency (mild)", "inheritance": "autosomal codominant",
     "pathogenic_allele": "A", "carrier_implication": "S allele milder than Z.",
     "affected_implication": "SS or SZ compound has intermediate-to-mild deficiency."},

    # ── PKU ──
    {"rsid": "rs5030858", "gene": "PAH", "variant": "R408W",
     "disease": "Phenylketonuria (classical)", "inheritance": "autosomal recessive",
     "pathogenic_allele": "A", "carrier_implication": "Most common Eastern European PKU mutation.",
     "affected_implication": "Severe PKU — caught on newborn screening; lifelong low-phe diet."},

    # ── Gaucher ──
    {"rsid": "rs76763715", "gene": "GBA", "variant": "N370S",
     "disease": "Gaucher Disease Type 1 / Parkinson's Risk",
     "inheritance": "autosomal recessive; heterozygotes have PD risk",
     "pathogenic_allele": "C", "carrier_implication":
     "Most common Gaucher mutation in Ashkenazi Jews (~1:15 AJ carrier). Heterozygotes have ~5× Parkinson's disease risk.",
     "affected_implication": "Type 1 Gaucher — splenomegaly, hepatomegaly, bone disease. Enzyme replacement (imiglucerase) and substrate reduction (eliglustat) effective."},
    {"rsid": "rs421016", "gene": "GBA", "variant": "L444P",
     "disease": "Gaucher Disease Type 2/3 / Parkinson's", "inheritance": "autosomal recessive",
     "pathogenic_allele": "G", "carrier_implication":
     "Pan-ethnic Gaucher variant. Heterozygotes have elevated PD risk.",
     "affected_implication": "Severe neuronopathic Gaucher when homozygous."},

    # ── Tay-Sachs ──
    # rs121907968 WAS HERE AND DENOTES A DIFFERENT VARIANT. It is HEXA
    # c.1453T>C (p.Trp485Arg), a rare missense of uncertain significance -- not
    # the Ashkenazi founder allele this entry is named for. The screen therefore
    # returned a clean "tested, negative" for 1278insTATC, which was never
    # tested: the one failure mode carrier screening cannot tolerate.
    # rs387906309 is c.1274_1277dup (SPDI 15:72346579:GATA:GATAGATA), the
    # founder allele, AJ allele frequency ~1.3%.
    {"rsid": "rs387906309", "array_indel_code": "I", "gene": "HEXA", "variant": "1278insTATC",
     "disease": "Tay-Sachs Disease", "inheritance": "autosomal recessive",
     "pathogenic_allele": "INS", "carrier_implication":
     "AJ founder Tay-Sachs mutation (~1:30 AJ carrier rate).",
     "affected_implication": "Progressive fatal infantile neurodegeneration (death by age 4-5). No cure.",
     "carrier_frequency": "Ashkenazi Jewish ~1:30, French Canadian ~1:30",
     "chip_caveat": "Insertion variant — most consumer chips do NOT type this."},

    # ── Familial Mediterranean fever ──
    # ── MEFV: PLUS-STRAND ALLELES ON A MINUS-STRAND GENE ──────────────────
    # Both entries here named the wrong substitution, and the reason is worth
    # stating because the pattern will recur on every minus-strand gene.
    #
    # MEFV is transcribed from the minus strand, so the coding change and the
    # VCF's plus-strand ALT are complements. `_dose` counts a letter inside a
    # plus-strand genotype, so the allele recorded here must be the plus-strand
    # one. Both rows instead carried a letter derived from the coding change.
    #
    # Worse, all three MEFV sites in this repository are TRI-ALLELIC, and the
    # sibling substitutions are NOT clinically equivalent -- each has its own
    # ClinVar record and its own classification. So a wrong letter at one of
    # these positions does not fail to match; it silently matches a DIFFERENT
    # variant of uncertain significance.
    #
    #   rs61752717  16:3,243,407  REF T
    #       T>C  = c.2080A>G  p.Met694Val  ClinVar 2538   Pathogenic/LP  <- target
    #       T>A  = c.2080A>T  p.Met694Leu  ClinVar 97487  Uncertain      <- was here
    #   rs28940579  16:3,243,310  REF A
    #       A>G  = c.2177T>C  p.Val726Ala  ClinVar 2540   Pathogenic/LP  <- target
    #       A>C  = c.2177T>G  p.Val726Gly  ClinVar 2011491 Uncertain     <- was here
    #       A>T  = c.2177T>A  p.Val726Asp  ClinVar 2637664 Uncertain
    #
    # A het A>G at rs28940579 -- a V726A carrier -- was reported as a screened
    # negative, because the panel was matching the
    # letter for V726Gly. Found by the sequence-evidence layer, which read the
    # called ALT instead of counting a letter.
    {"rsid": "rs61752717", "gene": "MEFV", "variant": "M694V",
     "disease": "Familial Mediterranean Fever", "inheritance": "autosomal recessive",
     "pathogenic_allele": "C", "clinvar_variation_id": "2538",
     "hgvs_c": "c.2080A>G", "hgvs_p": "p.Met694Val", "transcript": "NM_000243.3",
     "gene_strand": "-", "carrier_implication":
     "Most common FMF mutation. Heterozygotes mostly asymptomatic.",
     "affected_implication": "Recurrent fevers + serositis. Colchicine prevents attacks and amyloidosis.",
     "carrier_frequency": "Sephardic Jewish ~1:5, Armenian ~1:7, Turkish ~1:5, Arab ~1:5"},
    {"rsid": "rs28940579", "gene": "MEFV", "variant": "V726A",
     "disease": "Familial Mediterranean Fever", "inheritance": "autosomal recessive",
     "pathogenic_allele": "G", "clinvar_variation_id": "2540",
     "hgvs_c": "c.2177T>C", "hgvs_p": "p.Val726Ala", "transcript": "NM_000243.3",
     "gene_strand": "-", "carrier_implication": "Second common FMF variant.",
     "affected_implication": "Generally milder phenotype than M694V."},

    # ── Wilson disease ──
    {"rsid": "rs76151636", "gene": "ATP7B", "variant": "H1069Q",
     "disease": "Wilson Disease", "inheritance": "autosomal recessive",
     "pathogenic_allele": "T", "carrier_implication": "Most common European Wilson variant.",
     "affected_implication": "Copper accumulation — liver, neurologic, psychiatric. Highly treatable (zinc, chelators) if caught early."},

    # ── HFI ──
    # ALDOB lies on the MINUS strand, so the gene-strand c.448G>C is the
    # plus-strand C>G. GRCh38 plus-strand REF is C (checked against the FASTA);
    # ClinVar VCV000000464 NM_000035.4:c.448G>C p.Ala150Pro (legacy A149P) is
    # Pathogenic/Likely pathogenic, criteria provided, multiple submitters, no
    # conflicts, and it is the sole pathogenic ALT at this site (the T allele
    # has no ClinVar record). The pathogenic allele is therefore the plus-strand
    # G, which is the ALT and not the reference base.
    {"rsid": "rs1800546", "gene": "ALDOB", "variant": "A149P",
     "disease": "Hereditary Fructose Intolerance", "inheritance": "autosomal recessive",
     "pathogenic_allele": "G", "carrier_implication":
     "Most common HFI variant (~50% of alleles).",
     "affected_implication": "Severe symptoms with fructose. Manageable with strict avoidance."},

    # ── Galactosemia ──
    {"rsid": "rs75391579", "gene": "GALT", "variant": "Q188R",
     "disease": "Classical Galactosemia", "inheritance": "autosomal recessive",
     "pathogenic_allele": "G", "carrier_implication": "Most common European galactosemia variant.",
     "affected_implication": "Detected by newborn screening; lifelong galactose avoidance."},

    # ── Canavan ──
    {"rsid": "rs28940279", "gene": "ASPA", "variant": "E285A",
     "disease": "Canavan Disease", "inheritance": "autosomal recessive",
     "pathogenic_allele": "C", "carrier_implication": "AJ founder Canavan (~1:55 AJ carrier).",
     "affected_implication": "Fatal infantile leukodystrophy."},

    # ── Niemann-Pick ──
    {"rsid": "rs120074118", "array_indel_code": "D", "gene": "SMPD1", "variant": "R608del",
     "disease": "Niemann-Pick Disease Type A/B", "inheritance": "autosomal recessive",
     "pathogenic_allele": "DEL", "carrier_implication": "AJ founder NP-A/B.",
     "affected_implication": "Type A: severe infantile; Type B: chronic visceral."},

    # ── Maple syrup urine ──
    # RETIRED FROM THE SCREEN (E-422, 2026-11-28). rs121964939 is annotated to F10 (coagulation factor X, chromosome 13) in dbSNP build 157 (13:113,129,541 G>A/C/T; F10 and
    # F10-AS1; p.Glu54Gln, Lys and Ter), not to BCKDHA (chromosome 19). The Mennonite founder MSUD allele (BCKDHA Y393N) has not been re-identified to a verified rsID, so the
    # row was screening a variant of another gene: A/G printed as an MSUD carrier and G/G as a non-carrier for a variant the panel does not test. No pathogenic allele exists
    # at this site to resolve, so none is invented, as for the MLH1 row below. `tests/registry/test_rsid_denotes_labelled_variant.py` holds every known-unresolved identity off the screen.
    {"rsid": "rs121964939", "gene": "BCKDHA", "variant": "Y393N",
     "disease": "Maple Syrup Urine Disease", "inheritance": "autosomal recessive",
     "pathogenic_allele": "UNRESOLVED", "panel_status": "retired_identity",
     "retired_reason": "dbSNP annotates rs121964939 to F10 on chromosome 13, not to BCKDHA on chromosome 19: the stored label does not describe the variant, and the founder allele has not been re-identified to a verified rsID.",
     "carrier_implication": "Mennonite founder MSUD.",
     "affected_implication": "Severe BCAA metabolism disorder; specialized diet."},
    # THE TWO MSUD FOUNDER VARIANTS THAT REPLACE IT (E-174, 2026-11-28). Each is ClinVar Pathogenic or Likely pathogenic with two review stars and no conflict (VCV000100009 and
    # VCV000011937, read 2026-11-28), a single base on the plus strand, and named in a paper that prints its population figure; the figures are the papers' own, flagged as one population each.
    # BCKDHA c.1312T>A (p.Tyr438Asn) is the Old Order Mennonite variant that older papers call Y393N; BCKDHB c.548G>C (p.Arg183Pro) is the common Ashkenazi Jewish one.
    {"rsid": "rs137852870", "gene": "BCKDHA", "variant": "Y438N (c.1312T>A; Y393N in older papers)",
     "disease": "Maple Syrup Urine Disease", "inheritance": "autosomal recessive",
     "pathogenic_allele": "A", "carrier_implication":
     "Old Order Mennonite founder variant of classical MSUD: about 1 in 358 births and a 7.96% carrier frequency in that one population (Puffenberger, Am J Med Genet C, 2003, abstract, PMID 12888983).",
     "affected_implication":
     "Classical MSUD: a lifelong diet that limits leucine, isoleucine and valine, with close care during any illness (Morton, Pediatrics, 2002, abstract, PMID 12042535)."},
    {"rsid": "rs79761867", "gene": "BCKDHB", "variant": "R183P (c.548G>C)",
     "disease": "Maple Syrup Urine Disease", "inheritance": "autosomal recessive",
     "pathogenic_allele": "C", "carrier_implication":
     "Ashkenazi Jewish founder variant of MSUD: a carrier frequency of about 1 in 113 in that one population (Edelmann, Am J Hum Genet, 2001, abstract, PMID 11509994).",
     "affected_implication":
     "MSUD: a lifelong diet that limits leucine, isoleucine and valine, with close care during any illness (Morton, Pediatrics, 2002, abstract, PMID 12042535)."},

    # ── G6PD deficiency (X-linked) ──
    {"rsid": "rs1050828", "gene": "G6PD", "variant": "V68M (A- variant)",
     "disease": "G6PD Deficiency", "inheritance": "X-linked recessive",
     "pathogenic_allele": "T", "carrier_implication":
     "Common African variant. Males hemizygous, females heterozygous (variable expression).",
     "affected_implication":
     f"Hemolysis risk with oxidative triggers. {display_text('G6PD', 'sulfamethoxazole, primaquine, dapsone, nitrofurantoin', '', 'Avoid fava beans, sulfa drugs (sulfamethoxazole), primaquine, nitrofurantoin, naphthalene.')}",
     "carrier_frequency": "African ~10% males, Mediterranean ~5%, Asian ~5%"},

    # ── BRCA1/2 expanded ──
    # REMOVED: a second rs80357906 row labeled "185delAG (AJ founder)".
    # ONE rsID CANNOT BE TWO VARIANTS, AND THE PANEL LOOPS PER ROW. `_dose_and_reason`
    # keys on rsID and `analyze_carriers` emits one record per ENTRY, so a carrier of
    # this allele was reported twice -- as 5382insC and as 185delAG -- each carrying
    # the "~60-72% lifetime breast cancer risk ... risk-reducing salpingo-oophorectomy"
    # implication. Two BRCA1 founder mutations in a person who has one, in the highest-
    # consequence gene on the panel.
    #
    # THE IDENTITY IS SETTLED BY THIS FILE'S OWN ADJUDICATION, immediately below:
    # rs80357906 is BRCA1 NM_007300.4:c.5329dup, legacy BIC "5382insC".
    # `data/carrier_coordinates.tsv` agrees -- 17:43057062 T>TG, a single-base
    # insertion, which cannot be the 2-bp deletion 185delAG.
    #
    # 185delAG IS THEREFORE NO LONGER SCREENED, and that is the honest state. It is a
    # real Ashkenazi founder allele and belongs on this panel, but it needs its own
    # verified rsID and a REF-checked coordinate before it can return. Guessing an
    # identifier here is what produced the defect.
    {"rsid": "rs80359550", "array_indel_code": "D", "gene": "BRCA2", "variant": "6174delT (AJ founder)",
     "disease": "Hereditary Breast/Ovarian/Prostate Cancer",
     "inheritance": "autosomal dominant (high penetrance)",
     "pathogenic_allele": "DEL", "carrier_implication": "AJ founder BRCA2 mutation.",
     "affected_implication":
     "BRCA2: similar female cancer risks plus elevated male breast (~6%) and prostate cancer."},
    # rs28897743 WAS HERE AND IS A BRCA2 VARIANT, not BRCA1. rs80357906 is
    # BRCA1 NM_007300.4:c.5329dup (legacy BIC "5382insC"), pathogenic -- the
    # Slavic/Ashkenazi founder allele this entry names.
    {"rsid": "rs80357906", "array_indel_code": "I", "gene": "BRCA1", "variant": "5382insC (Slavic founder)",
     "disease": "Hereditary Breast/Ovarian Cancer",
     "inheritance": "autosomal dominant (high penetrance)",
     "pathogenic_allele": "INS", "carrier_implication": "Slavic founder BRCA1 mutation.",
     "affected_implication": "Same as 185delAG."},
    # RESTORED UNDER ITS OWN VERIFIED IDENTITY. 185delAG was previously
    # registered against rs80357906, which is 5382insC -- one rsID standing for
    # two founder mutations 66,965 bp apart, so one dosage emitted two carrier
    # records. The row was removed rather than relabelled by guesswork.
    #
    # THREE INDEPENDENT SOURCES AGREE on the identity now used:
    #   dbSNP esummary rs80357914 -> 17:43124028, SPDI
    #     NC_000017.11:43124027:CTCT:CT, a 2-base deletion, BRCA1, pathogenic;
    #   left-alignment against this repo's own reference/genome/GRCh38.fa
    #     gives 1-based 43124027 REF=ACT ALT=A after trimming the shared CT;
    #   tests/unit/test_variant_identity_contract.py already declared exactly
    #     17:43124027 ACT>A rs80357914 "185delAG" before this restoration.
    #
    # STRAND. BRCA1 is on the minus strand, so the coding-strand name "delAG"
    # appears on the plus strand as a CT deletion -- revcomp(AG) == CT. The
    # plus-strand representation is therefore consistent with the clinical
    # name, not in conflict with it.
    #
    # ECONOMICS. This shares the disease string "Hereditary Breast/Ovarian
    # Cancer" with 5382insC deliberately. They are two distinct biological
    # findings and each may emit its own carrier record, but they route to one
    # `BreastOvarian` anchor, so a person carrying both is not priced twice.
    # A second disease string would have recreated the double-anchor that was
    # just removed.
    {"rsid": "rs80357914", "array_indel_code": "D", "gene": "BRCA1", "variant": "185delAG (AJ founder)",
     "disease": "Hereditary Breast/Ovarian Cancer",
     "inheritance": "autosomal dominant (high penetrance)",
     "pathogenic_allele": "DEL", "carrier_implication":
     "Ashkenazi founder BRCA1 mutation.",
     "affected_implication":
     "BRCA1: markedly elevated lifetime breast and ovarian cancer risk; "
     "management follows NCCN high-risk guidance."},

    # ── Lynch syndrome ──
    {"rsid": "rs63750449", "gene": "MLH1", "variant": "Lynch splice variant",
     "disease": "Lynch Syndrome (HNPCC)",
     "inheritance": "autosomal dominant",
     # RETIRED FROM THE SCREEN. rs63750449 is MLH1 c.1853A>C/G/T, p.Lys618
     # Thr/Arg/Met -- ClinVar: Benign, Likely benign, conflicting -- a missense
     # at Lys618, not a Lynch splice variant (data/quarantined_variants.json).
     # No pathogenic allele exists at this site to resolve, so none is
     # invented. Lynch is screened by the native gene-detection engine
     # (risk/gene_detection, MLH1/MSH2/MSH6/PMS2/EPCAM), not by this row.
     "pathogenic_allele": "UNRESOLVED", "panel_status": "retired_identity",
     "retired_reason": "ClinVar classifies every allele at this position Benign, Likely benign or conflicting; the stored 'Lynch splice' label does not describe the variant. Lynch genes are read in full by the gene-detection engine.",
     "carrier_implication":
     "Lynch syndrome carriers have markedly elevated colorectal, endometrial, ovarian, gastric, urinary tract cancer risks.",
     "affected_implication":
     "Carriers (heterozygotes) ARE affected — Lynch is autosomal dominant. Colonoscopy every 1-2 years from age 20-25; gynecologic screening from 30-35; risk-reducing hysterectomy after childbearing."},

    # ── Familial Hypercholesterolemia ──
    {"rsid": "rs5742904", "gene": "APOB", "variant": "R3500Q (FDB)",
     "disease": "Familial Hypercholesterolemia (Defective ApoB)",
     "inheritance": "autosomal dominant",
     "pathogenic_allele": "T", "carrier_implication":
     "Causes familial defective apolipoprotein B-100. Markedly elevated LDL from childhood.",
     "affected_implication":
     "Untreated CAD by 50s. Aggressive lipid-lowering (statin + ezetimibe ± PCSK9i)."},

    # ── Hereditary spherocytosis ──
    # RC4a (2026-12-01): keyed to rs121912745, into which dbSNP merged rs121912747 (the same variant, NM_000342.4:c.1765C>T/G/A, R589C/G/S), together with the curated row.
    # GENE CORRECTED. rs121912747 is in SLC4A1 (band 3), not ANK1. Both cause
    # hereditary spherocytosis, so the disease was right and the gene was not --
    # a finding would have been attributed to the wrong protein. Note the wider
    # problem this entry cannot solve: HS is genetically heterogeneous and
    # mostly caused by private mutations, so no single rsID is a screen for it.
    # Treated as a single reportable variant, not as HS carrier screening.
    {"rsid": "rs121912745", "gene": "SLC4A1", "variant": "Hereditary Spherocytosis",
     "disease": "Hereditary Spherocytosis", "inheritance": "autosomal dominant",
     "pathogenic_allele": "A", "carrier_implication":
     "Carrier of HS-causing variant.",
     "affected_implication": "Chronic hemolytic anemia, gallstones, splenomegaly. Splenectomy curative."},

    # ── Phenylketonuria additional ──
    # RE-IDENTIFIED (2026-09-26 strand sweep). rs5030849 is PAH c.782G>A
    # p.R261Q (dbSNP: C>A,G,T on the plus strand; T = R261Q), not the
    # IVS12+1G>A splice variant the row was named for (that is rs5030861).
    # The stored "A" was R261L, so R261Q carriers read zero copies and the
    # named splice variant was never assessed. The row now screens what its
    # rsid actually is.
    {"rsid": "rs5030849", "gene": "PAH", "variant": "R261Q",
     "disease": "Phenylketonuria", "inheritance": "autosomal recessive",
     "pathogenic_allele": "T", "carrier_implication":
     "Common European PAH missense allele; carriers are unaffected.",
     "affected_implication": "PKU / hyperphenylalaninemia; R261Q is often "
     "BH4-responsive."},

    # ── Biotinidase deficiency ──
    # RE-KEYED. This row carried the label Q456H on rs80338686, which is
    # p.Arg518Ser / p.Arg518Cys (c.1552C>A / c.1552C>T) -- the quarantine
    # ledger (data/quarantined_variants.json) withdrew it for exactly that. The
    # label is the legacy numbering of NM_000060: ClinVar's NM_001370658.1 is 20
    # residues shorter, so legacy p.Gln456His is current p.Gln436His, which is
    # rs80338685, c.1308A>C (legacy c.1368A>C), GRCh38 3:15645224 A>C, BTD on
    # the plus strand. ClinVar VCV000001902: Pathogenic/Likely pathogenic,
    # criteria provided, multiple submitters, no conflicts. REF A (FASTA
    # checked), pathogenic ALT C. rs80338686 stays quarantined: it has two
    # pathogenic ALTs and no row here picks one.
    {"rsid": "rs80338685", "gene": "BTD", "variant": "Q456H",
     "disease": "Biotinidase Deficiency", "inheritance": "autosomal recessive",
     "pathogenic_allele": "C", "carrier_implication": "Common BTD def variant.",
     "affected_implication": "Treatable with biotin if caught early. NBS catches it."},

    # ── MCAD ──
    {"rsid": "rs77931234", "gene": "ACADM", "variant": "K304E",
     "disease": "MCAD Deficiency", "inheritance": "autosomal recessive",
     "pathogenic_allele": "G", "carrier_implication": "Most common MCAD def variant.",
     "affected_implication": "Avoid prolonged fasting. NBS catches it."},

    # ── Hemochromatosis additional ──
    # REMOVED: a duplicate rs1799945 HFE H63D row differing only in its disease
    # string -- "Hereditary Hemochromatosis (mild)" against "(mild variant)". Same
    # rsID, same allele, same gene, so it emitted a second identical carrier record.
    # Two names for one thing is also the double-count vector queued in
    # CARRIER_COI_CANDIDATES, where both spellings map to one anchor.
    # ATP7B K832R (rs1061472) IS NOT SCREENED (E-421, 2026-11-28). It was listed here as a Wilson disease allele and the carrier page printed a C/C person under AFFECTED
    # (homozygous / fully penetrant). ClinVar classifies c.2495A>G (p.Lys832Arg, variation 35707) Benign, and the C allele is the commoner one (gnomAD 0.55, so about three
    # people in ten carry two copies), which no Wilson disease frequency allows. The row stays for audit with its status and reason, as the MLH1 row above does. The panel's
    # Wilson disease allele is H1069Q (rs76151636), and the whole-genome screen of ClinVar's Pathogenic and Likely pathogenic variants (`risk/clinical_variants.py`) covers ATP7B.
    # `tests/unit/test_carrier_panel_clinvar_guard.py` keeps a Benign allele off the screen.
    {"rsid": "rs1061472", "gene": "ATP7B", "variant": "K832R",
     "disease": "Wilson Disease (variable)", "inheritance": "autosomal recessive (variable)",
     "pathogenic_allele": "C", "panel_status": "not_a_disease_allele",
     "retired_reason": "ClinVar classifies ATP7B c.2495A>G (p.Lys832Arg) Benign and its C allele has a gnomAD frequency of 0.55: a common polymorphism, not a Wilson disease allele.",
     "carrier_implication": "Common polymorphism; debated pathogenicity.",
     "affected_implication": "Variable phenotype."},

    # ── Cleft Lip/Palate susceptibility ──
    {"rsid": "rs642961", "gene": "IRF6", "variant": "Cleft lip / palate",
     "disease": "Nonsyndromic Cleft Lip / Palate",
     "inheritance": "complex (susceptibility)",
     # THE RISK ALLELE IS THE GRCh38 REFERENCE BASE, and that is correct here
     # rather than the "reference counted as pathogenic" error the audit hunts:
     # rs642961 G>A lies in the IRF6 MCS9.7 enhancer, the A allele is the
     # associated allele for orofacial clefts (Rahimov 2008, Nat Genet 40:1341;
     # NHGRI-EBI GWAS Catalog records A), and the reference genome happens to
     # carry it (1000 Genomes A frequency 0.18 overall, 0.21 in Europeans).
     # Because the effect allele is the REF, dosage cannot be read from an ALT
     # count: `_dose_and_reason` routes it through the orientation-aware
     # accessor, so a homozygous-reference genome is two copies and an
     # explicit G/G genome is none.
     "pathogenic_allele": "A", "carrier_implication":
     "Modest susceptibility variant for nonsyndromic cleft lip/palate.",
     "affected_implication": "Surgical correction; multidisciplinary care."},

    # ── Marfan / FBN1 (chip limitation note) ──
    # rs140803 WAS HERE, labeled "FBN1 common SNP (NOT diagnostic)". The rsID
    # is in ATXN1, not FBN1. The entry was explicitly non-diagnostic, so it
    # carried no clinical function while asserting a gene it does not lie in.
    # Removed rather than repointed: Marfan syndrome is caused by private FBN1
    # mutations across a 235 kb gene and is not screenable from tag SNPs.

    # ── Spinal muscular atrophy — DELIBERATELY ABSENT ──
    # An SMN1 entry keyed to rs1554286236 was here. That rsID is in RPS6KA2 on
    # chromosome 6; SMN1 is on chromosome 5, so the entry could not have
    # detected anything, while reporting a screened negative.
    #
    # No substitute proxy SNV is provided, because none can exist. SMA carrier
    # status is SMN1 exon 7 COPY NUMBER (1 copy vs 2), which no single-position
    # genotype represents. It is additionally paralog-gated: SMN2 is ~99%
    # identical, mapping quality at the locus measures 21-22 with MQ0F 0.17-0.26,
    # and the discriminating base c.840C>T falls inside a hom-ref block carrying
    # no allele depths. The SMN1/SMN2 depth ratio is not a partial substitute --
    # SMN2 copy number itself varies 0-4 in the population, so the ratio is not
    # identifiable.
    #
    # Resolving it requires read-level data with a paralog-aware caller
    # (Chen et al., Genet Med 2020, PMID 32066871) or a targeted assay (MLPA).
    # Even then, silent (2+0) carriers cap detection at 71-94% by ancestry
    # (Sugarman et al., Eur J Hum Genet 2012, PMID 21811307).
    #
    # `family_planning._RECESSIVE_CARRIER_FREQ["SMN1"]` still carries the
    # correct partner-testing guidance ("copy-number (dosage) analysis -- not a
    # sequencing test"), which is what a reader needs. Screening claims belong
    # only where the assay can support them.
]


# CFTR identity and clinical text come from ONE place. `as_carrier_entries`
# excludes the redundant F508del representation so a single biological finding
# cannot be counted twice.
CARRIER_VARIANTS.extend(_cftr_panel.as_carrier_entries())
