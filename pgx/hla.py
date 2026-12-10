# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
HLA Imputation via Tag SNPs
===========================

HLA genes (chromosome 6p21) are the most polymorphic in the human genome.
Full-resolution HLA typing requires a reference panel (T1DGC, ~5000 phased
reference samples with both SNP and HLA typing) plus SNP2HLA/HIBAG software.

This module implements a simplified but useful approximation: for each
*clinically actionable* HLA allele, we use well-established tag SNPs from
the literature to predict carrier status. Tag SNPs are surrounding common
SNPs in tight linkage disequilibrium with the HLA allele of interest.

What we can detect well (single high-LD tag SNP):
  * HLA-B*57:01 — abacavir hypersensitivity / flucloxacillin hepatotoxicity
  * HLA-B*27 — ankylosing spondylitis, uveitis
  * HLA-B*58:01 — allopurinol SCAR
  * HLA-DRB1*15:01 — multiple sclerosis
  * HLA-DQ2.5 / DQ8 — celiac disease
  * HLA-DQB1*06:02 — narcolepsy type 1
  * HLA-C*06:02 — psoriasis
  * HLA-A*31:01 — carbamazepine SCAR

What we CANNOT reliably detect from common SNPs:
  * HLA-B*15:02 — only an Asian-specific tag exists; warn the user explicitly
  * Full 4-digit typing — needs T1DGC-quality reference panel + sequencing

This is enough for the vast majority of clinically actionable HLA findings.
"""

from __future__ import annotations

from functools import cache
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd

if TYPE_CHECKING:
    from pgx.contracts import HlaResult


def _gt(snps_df: pd.DataFrame, rsid: str) -> str | None:
    """Allele string via the canonical accessor: resolved first, raw fallback.

    THIS READ THE RAW COLUMN. On a block-compressed callset a homozygous-
    reference locus is silence inside a reference block -- no string -- so
    every such locus in this panel read as never typed. `allele_string`
    rebuilds it from the canonical GRCh38 reference base and still falls
    back to an explicitly recorded string, so a chip-typed indel such as
    ACE I/D is displayed exactly as before.
    """
    from core.locus_resolution import allele_string
    return allele_string(snps_df, rsid)


def _dose(snps_df: pd.DataFrame, rsid: str, allele: str) -> int | None:
    """Tag-allele dosage via the canonical accessor.

    TWO PRODUCERS DISAGREED ON THE SAME LOCUS IN THE SAME REPORT. This counted
    letters in a genotype string, so a homozygous-reference tag SNP inside a
    reference block -- which carries no string -- returned None and rendered
    as "untested", while `pgx/core.py` resolved the identical rsID through the
    canonical accessor, got a callable dose of zero, and rendered "Negative
    (proxy)". A reader saw both.

    THIS DOES NOT UPGRADE THE EVIDENCE CLASS. These are tag SNPs in linkage
    with an HLA allele, not HLA typing; a proxy resolved correctly is still a
    proxy, and direct typing must continue to outrank it. Only the
    representation inconsistency is fixed here.
    """
    from core.locus_resolution import allele_dose
    obs = allele_dose(snps_df, rsid, allele)
    # None is never a quiet zero: an uncallable tag stays distinguishable from
    # a tag genuinely observed absent.
    return obs.dose if obs.callable else None


# ─── Tag-SNP definitions for clinically actionable HLA alleles ───────────────
# Each allele lists one or more tag SNPs. The "primary" tag is the highest-LD
# marker. Confidence reflects literature D' or r² values.
#
# Sources: Karnes 2017, de Bakker 2006, Hetherington 2002, Karlin-Neumann
# HLA-tag literature, and CPIC documentation.

HLA_TAGS: list[dict] = [
    {
        "allele": "HLA-B*57:01",
        "tags": [
            {"rsid": "rs2395029", "carrier_allele": "G", "ld_quality": "very high (r²>0.95)",
             "note": "HCP5 G2735C — perfect tag for B*57:01 in Europeans"},
        ],
        "frequency": "European ~6-8%, African ~3-4%, East Asian <1%",
        "clinical": [
            ("Drug — Abacavir (HIV)",
             "CONTRAINDICATED in B*57:01 carriers — severe (5-8%) and potentially fatal "
             "hypersensitivity reaction. CPIC Level A. Direct HLA typing required for confirmation "
             "before any abacavir prescription."),
            ("Drug — Flucloxacillin (antibiotic)",
             "B*57:01 carriers have ~80× risk of drug-induced liver injury. Limit use."),
            ("HIV control",
             "B*57:01 carriers are over-represented among HIV elite controllers — "
             "associated with slower progression to AIDS."),
        ],
    },
    {
        "allele": "HLA-B*27",
        "tags": [
            {"rsid": "rs4349859", "carrier_allele": "A", "ld_quality": "very high (r²>0.9)",
             "note": "Strongest tag for B*27 in Europeans"},
            {"rsid": "rs13202464", "carrier_allele": "G", "ld_quality": "high",
             "note": "Secondary B*27 tag"},
        ],
        "frequency": "European ~6-8%, Nordic peoples ~10-15%, African <1%, East Asian ~2-6%",
        "clinical": [
            ("Disease — Ankylosing spondylitis",
             "~90% of AS patients are B27+, but only ~6-8% of B27 carriers develop AS. "
             "Be aware of chronic inflammatory back pain (>3 months, age <45, morning stiffness >30 min, "
             "alternating buttock pain, improves with exercise) — see rheumatology if present."),
            ("Disease — Acute anterior uveitis",
             "Carriers have markedly elevated uveitis risk. Sudden eye pain/redness → urgent ophthalmology."),
            ("Disease — Reactive arthritis, psoriatic arthritis",
             "Modestly elevated risk; B27+ AS patients respond well to IL-17/TNF biologics."),
        ],
    },
    {
        "allele": "HLA-B*58:01",
        # TAG REMOVED (2026-09-26 strand sweep). rs9263726 carried "T", which
        # is not an allele at 6:31138722 on the plus strand (dbSNP G>A,C), so
        # the proxy could never be positive. Correcting it to A does not
        # rescue it outside East Asian ancestry: A is ~12.6% in Europeans
        # against a B*58:01 allele frequency of ~1%, so r2 is bounded near
        # 0.07 there and the "fixed" tag would flag about a quarter of
        # Europeans for allopurinol SCAR. It is a Japanese/Han tag (Tohkin
        # 2013) under a pan-ancestry label -- the same failure the A*31:01
        # entry below documents. Handled like B*15:02: no tag, the drug
        # interaction still documented; B*58:01 needs HLA typing.
        "tags": [],
        "frequency": "Han Chinese ~10-15%, Thai ~8-10%, European ~1-2%",
        "clinical": [
            ("Drug — Allopurinol (gout)",
             "Severe cutaneous adverse reactions (SJS/TEN) markedly elevated in B*58:01 carriers — "
             "Asian populations especially. CPIC Level A. If gout in B*58:01 carrier, use febuxostat or "
             "uricosurics instead."),
        ],
    },
    {
        "allele": "HLA-A*31:01",
        # TAG REMOVED. It was rs1633021 with carrier_allele "T" and a claimed
        # r2 of ~0.7, and it was wrong three ways at once:
        #
        #  1. T IS THE REFERENCE ALLELE at 6:29779091 (dbSNP SPDI T:A, T:C,
        #     T:G) and the major allele in every population. The minor allele
        #     is C. Keying the carrier call on T flagged roughly 96% of
        #     Europeans -- P(>=1 T) = 1 - 0.207^2 -- against a true A*31:01
        #     carrier rate of 2-5%. It was a near-universal false positive
        #     that happened to fire on any sample carrying a reference base.
        #
        #  2. THE CLAIMED r2 IS ARITHMETICALLY IMPOSSIBLE IN EUROPEANS. With
        #     A*31:01 at p=0.03 and the C allele at q=0.207, D_max =
        #     min(p(1-q), q(1-p)) = 0.0238, so r2_max = D^2/(p(1-p)q(1-q)) is
        #     about 0.12 -- roughly 0.20 even at p=0.05. r2~0.7 is unreachable
        #     at these frequencies. Correcting the allele to C alone would
        #     still flag ~37% of Europeans for a ~4% phenotype, so the tag is
        #     not rescued by fixing the polarity.
        #
        #  3. IT IS A JAPANESE TAG UNDER A EUROPEAN LABEL. In Japanese
        #     (A*31:01 ~10%, C ~9.6%) r2_max is about 0.93, which is why
        #     rs1633021 was the top hit in Ozeki et al. 2011 (Hum Mol Genet
        #     20:1034-41, PMID 21149285). The European tag is rs1061235, which
        #     is not called in the reference input. Applying one population's
        #     tag under another's label is the ancestry-equity failure this
        #     module already avoids for B*15:02.
        #
        # Handled the way HLA-B*15:02 is handled below: no tag, and the
        # clinical significance kept so the drug interaction is still
        # documented. A 4-digit HLA allele call needs typing, not one
        # moderately-linked SNP 163 kb outside the gene.
        "tags": [],
        "frequency": "European ~2-5%, Japanese ~10%, Native American ~10-15%",
        "clinical": [
            ("Drug — Carbamazepine",
             "A*31:01 carriers have elevated risk of carbamazepine-induced hypersensitivity reactions "
             "(DRESS, maculopapular eruption, SJS). CPIC Level A. Consider alternative anticonvulsants "
             "or test HLA before carbamazepine initiation."),
        ],
    },
    {
        "allele": "HLA-B*15:02",
        "tags": [],  # No reliable common-SNP tag in non-Asian populations
        "frequency": "Han Chinese ~5-10%, Thai/Malay ~10-20%, European <0.1%",
        "clinical": [
            ("Drug — Carbamazepine, oxcarbazepine, phenytoin, lamotrigine",
             "B*15:02 carriers have >1000× risk of SJS/TEN with these aromatic anticonvulsants. "
             "FDA black-box warning for Han Chinese / SE Asian patients. CPIC Level A. "
             "DIRECT HLA TYPING is required — this SNP-array proxy cannot rule out B*15:02 "
             "reliably outside of Asian populations."),
        ],
        "chip_caveat": True,
    },
    {
        "allele": "HLA-DRB1*15:01",
        "tags": [
            {"rsid": "rs3135388", "carrier_allele": "A", "ld_quality": "very high (r²>0.95)",
             "note": "Best tag for DRB1*15:01 in Europeans"},
            # rs9271100 REMOVED (2026-09-26 strand sweep): its stored "A" is
            # a rare sibling at a T>A,C site, and the candidate T is the
            # plus-strand REFERENCE (23.8%), which the polarity guard refuses
            # and whose LD direction is unverified. The primary tag above
            # carries the call.
        ],
        "frequency": "European ~10-15%, African ~10%, East Asian <5%",
        "clinical": [
            ("Disease — Multiple sclerosis",
             "DRB1*15:01 is the strongest single MS risk factor (per-allele OR ~3, accounting "
             "for ~10% of MS heritability). Most carriers never develop MS. Vitamin D sufficiency "
             "(≥40 ng/mL) is associated with reduced MS risk. Don't smoke. Watch for episodic "
             "neurological symptoms (vision, sensation, balance)."),
            ("Disease — Narcolepsy modifier",
             "Tagged secondarily for some narcolepsy haplotypes."),
        ],
    },
    {
        "allele": "HLA-DQ2.5 (DQA1*05:01 / DQB1*02:01)",
        "tags": [
            {"rsid": "rs2187668", "carrier_allele": "T", "ld_quality": "very high (perfect tag)",
             "note": "Definitive DQ2.5 tag"},
        ],
        "frequency": "European ~25-30%, North African ~15-20%, East Asian <5%",
        "clinical": [
            ("Disease — Celiac disease",
             "~95% of celiac patients carry DQ2 or DQ8. Carriage is necessary but not sufficient — "
             "only ~1% of carriers develop celiac. If GI symptoms, fatigue, anemia, "
             "or first-degree celiac family history, test tTG-IgA antibodies on a gluten-containing diet. "
             "Being negative for both DQ2 and DQ8 essentially RULES OUT celiac."),
            ("Disease — Dermatitis herpetiformis",
             "Same celiac-spectrum association."),
        ],
    },
    {
        "allele": "HLA-DQ8 (DQA1*03:01 / DQB1*03:02)",
        "tags": [
            {"rsid": "rs7454108", "carrier_allele": "C", "ld_quality": "very high",
             "note": "Strong DQ8 tag"},
        ],
        "frequency": "European ~10%, Native American higher, African lower",
        "clinical": [
            ("Disease — Celiac disease (second major risk haplotype)",
             "~5% of celiac patients carry only DQ8 (not DQ2). Together DQ2+DQ8 cover ~99% of celiac."),
            ("Disease — Type 1 diabetes",
             "DQ8 + DQ2 (DR3/DR4 heterozygous) is the strongest T1D HLA risk profile."),
        ],
    },
    {
        "allele": "HLA-DQB1*06:02",
        "tags": [
            # RC9, 2026-12-04 (ledger E-720). The counted allele is T, the plus-strand REFERENCE base on GRCh38 (the primary assembly's MHC is the DR15 haplotype, so its base here is the DQB1*06:02 one).
            # Counting C, which 74 of 80 people carry, called 771 of 785 judged people positive (PPV 13%). Measured on 230 public 1000 Genomes genomes against their HLA types: T finds every carrier (42 of 42,
            # PPV 79%); rs2858884 C finds 36% of carriers (PPV 17%) and, taken with T in a maximum, lowered the PPV from 79% to 35%, so it is no longer a tag of this allele.
            {"rsid": "rs3104373", "carrier_allele": "T", "ld_quality": "moderate",
             "note": "DQB1*06:02 tag (narcolepsy); T is the GRCh38 reference base"},
        ],
        "frequency": "European ~25%, African ~30%, East Asian ~10%",
        "clinical": [
            ("Disease — Narcolepsy type 1 (with cataplexy)",
             ">98% of narcolepsy-with-cataplexy patients are DQB1*06:02 positive. However, only "
             "~0.05% of carriers develop narcolepsy — the variant is necessary but far from sufficient. "
             "Triggered by viral infections (H1N1, post-vaccination cases reported with one specific "
             "adjuvanted H1N1 vaccine). If unexplained daytime sleepiness, see sleep medicine."),
        ],
    },
    {
        "allele": "HLA-C*06:02",
        "tags": [
            {"rsid": "rs10484554", "carrier_allele": "T", "ld_quality": "very high (r²>0.9)",
             "note": "Cw6 tag for psoriasis"},
        ],
        "frequency": "European ~10-15%, lower in African/East Asian",
        "clinical": [
            ("Disease — Psoriasis vulgaris",
             "Cw6+ individuals have ~10× psoriasis risk; ~60% of psoriasis patients carry Cw6. "
             "Cw6+ patients tend to have earlier onset and respond particularly well to ustekinumab "
             "(IL-12/23 inhibitor)."),
            ("Disease — Psoriatic arthritis",
             "Modestly elevated risk in Cw6 carriers."),
        ],
    },
    {
        "allele": "HLA-B*51",
        "tags": [
            # plus strand A (site G>A, 3.9%); "T" was its complement. dbSNP
            # has merged this rsid into rs76546355 (the coordinate map
            # resolves it by position).
            {"rsid": "rs116799036", "carrier_allele": "A", "ld_quality": "moderate",
             "note": "B*51 tag (Behcet's)"},
        ],
        "frequency": "Mediterranean / Silk Road populations highest; lower elsewhere",
        "clinical": [
            ("Disease — Behçet's syndrome",
             "B*51 is the strongest single-gene risk factor for Behçet's, a multi-system inflammatory "
             "disease with oral and genital ulcers, uveitis, skin involvement. Most B*51 carriers do not "
             "develop Behçet's."),
        ],
    },
]


# ─── Transplant compatibility context ────────────────────────────────────────
TRANSPLANT_CONTEXT = (
    "HLA matching is critical for organ transplantation (kidney, heart, liver, lung) and "
    "particularly for hematopoietic stem cell (bone marrow) transplantation. Donors and "
    "recipients are matched on HLA-A, -B, -C (class I) and HLA-DR, -DQ, -DP (class II). "
    "Closer HLA matching reduces graft rejection and graft-versus-host disease risk. "
    "Rare HLA types make finding matched unrelated donors more difficult, especially "
    "for individuals of mixed or non-European ancestry where bone marrow donor registries "
    "have lower representation. If transplantation is ever needed, full clinical HLA typing "
    "(not chip-based prediction) is required."
)


# ─── HIV / infection context ─────────────────────────────────────────────────
INFECTION_CONTEXT = [
    {"hla": "HLA-B*27, B*57:01, B*51",
     "association": "Slower HIV progression / elite control. CD8+ T-cell responses against "
                    "conserved HIV epitopes are particularly effective from these alleles."},
    {"hla": "HLA-B*35:01",
     "association": "Faster HIV progression."},
    {"hla": "HLA-B*46:01",
     "association": "Associated with worse SARS / SARS-CoV-2 (COVID-19) outcomes in some studies."},
    {"hla": "HLA-DRB1*15:01",
     "association": "Influences EBV response (relevant for MS risk pathway)."},
    {"hla": "HLA-B*15:01",
     "association": "Recently identified as the strongest known genetic factor for asymptomatic "
                    "SARS-CoV-2 infection."},
]


# ─── Core analysis ───────────────────────────────────────────────────────────

@cache
def _performance_doc() -> dict:
    """data/hla_tag_performance.json (tools/builders/build_hla_tag_performance.py): the measured sensitivity and positive predictive value of four tags by ancestry, or {} when the file is absent."""
    import json
    try:
        return json.loads((Path(__file__).resolve().parents[1] / "data" / "hla_tag_performance.json").read_text())
    except (OSError, ValueError):
        return {}


def tag_performance(allele: str) -> dict | None:
    """How well this allele's tag finds it, by ancestry, against public truth (RC9, 2026-12-04); None where it was not measured as a label."""
    doc = _performance_doc()
    row = (doc.get("alleles") or {}).get(allele)
    return {**row, "measured_on": doc.get("measured_on"), "truth": doc.get("truth"), "people_scored": doc.get("people_scored")} if row else None


def _impute_allele(snps_df: pd.DataFrame, allele_def: dict) -> dict:
    """Estimate carrier status for one HLA allele using its tag SNP(s).

    Returns dict with status, dosage, confidence, called_tags.
    """
    if not allele_def["tags"]:
        return {
            "allele": allele_def["allele"],
            "status": "no_tag_available",
            "dosage": None,
            "confidence": "unable",
            "called_tags": [],
            "untested_tags": [],
            "frequency": allele_def.get("frequency", ""),
            "clinical": allele_def.get("clinical", []),
            "chip_caveat": bool(allele_def.get("chip_caveat", False)),
        }

    called: list[dict] = []
    untested: list[dict] = []
    dosages: list[int] = []
    qualities: list[str] = []

    for tag in allele_def["tags"]:
        rsid = tag["rsid"]
        dose = _dose(snps_df, rsid, tag["carrier_allele"])
        if dose is None:
            untested.append(tag)
            continue
        called.append({**tag, "dosage": dose,
                       "genotype": _gt(snps_df, rsid)})
        dosages.append(dose)
        qualities.append(tag["ld_quality"])

    if not called:
        return {
            "allele": allele_def["allele"],
            "status": "untested",
            "dosage": None,
            "confidence": "unable",
            "called_tags": [],
            "untested_tags": untested,
            "frequency": allele_def.get("frequency", ""),
            "clinical": allele_def.get("clinical", []),
            "chip_caveat": bool(allele_def.get("chip_caveat", False)),
        }

    # If multiple tag SNPs called, take maximum dosage (most informative for carrier status).
    # In reality the proper approach is consensus / haplotype phasing, but for clinically
    # actionable carrier status this approximation works.
    dosage = max(dosages)
    if dosage == 0:
        status = "negative"
    elif dosage == 1:
        status = "carrier (heterozygous)"
    else:
        status = "homozygous"

    # Confidence based on best tag quality + number of tags called
    if any("very high" in q for q in qualities):
        confidence = "high"
    elif any("high" in q for q in qualities):
        confidence = "moderate"
    else:
        confidence = "low"

    return {
        "allele": allele_def["allele"],
        "status": status,
        "dosage": dosage,
        "confidence": confidence,
        "called_tags": called,
        "untested_tags": untested,
        "frequency": allele_def.get("frequency", ""),
        "clinical": allele_def.get("clinical", []),
        "chip_caveat": bool(allele_def.get("chip_caveat", False)),
    }


def _fields(allele: str) -> list[str]:
    return str(allele).upper().replace("HLA-", "").strip().split(":")


def apply_direct_typing(row: dict, allele_def: dict, typing: dict) -> dict:
    """The row for one allele answered by a DIRECT typing (two-field HLA class I typed from the reads, `hla_from_reads`), or `row` unchanged.

    Used only when the typing covers this allele's locus at the resolution its name needs (B*57:01 needs two fields, B*27 one). A direct type,
    unlike a tag, may say NOT carried. The tag result is kept beside it for comparison and never decides. Class II (DRB1, DQ) is not typed from
    the reads, so those rows keep their tag result."""
    want = _fields(allele_def.get("allele", ""))
    if len(want) == 0 or "*" not in want[0] or "/" in allele_def.get("allele", "") or "(" in allele_def.get("allele", ""):
        return row
    locus = want[0].split("*")[0]
    typed = [_fields(a) for a in typing.get("alleles") or []]
    at_locus = [t for t in typed if t[0].split("*")[0] == locus]
    if len(at_locus) != 2 or any(len(t) < len(want) for t in at_locus):   # two alleles at the locus, each at the needed resolution
        return row
    n = sum(1 for t in at_locus if not t[-1].endswith("N") and t[:len(want)] == want)     # a null (N) allele is not expressed (E-339)
    status = {0: "negative", 1: "carrier (heterozygous)", 2: "homozygous"}[n]
    return {**row, "status": status, "dosage": n, "confidence": "direct typing", "typing_method": "direct",
            "typed_alleles": [":".join(t) for t in at_locus], "typing_source": typing.get("source", ""),
            "tag_result": {"status": row.get("status"), "dosage": row.get("dosage")}, "chip_caveat": False}


def analyze_hla(snps_df: pd.DataFrame, direct_typing: dict | None = None) -> HlaResult:
    """Impute clinically actionable HLA alleles. Returns a structured dict for
    the HTML report and downstream consumers (PGx, counseling, emergency card).

    `direct_typing` (2026-11-07): a DIRECT HLA typing, such as class I typed from the reads by T1K in stage 3 (`hla_from_reads`: alleles,
    method "direct", source). Where it covers an allele's locus at the needed resolution it answers that allele, present or absent
    (`apply_direct_typing`); the tag-SNP imputation still runs and is kept beside it.
    """
    direct = direct_typing if (direct_typing and str(direct_typing.get("method", "")).lower() == "direct") else None
    results: list[dict] = []
    for allele_def in HLA_TAGS:
        # THE TAG'S OWN IDENTITY, AND ONLY THAT. `core.curated_sources`
        # recorded these 12 tags as bypassing identity validation. The
        # check asks whether each tag's `carrier_allele` is an allele the
        # committed GRCh38 authority registers at that rsID, on either
        # strand -- a statement about one SNP.
        #
        # IT IS NOT A STATEMENT ABOUT THE HLA TYPE, and conflating the two
        # is the HLA-B*57:01 failure mode this repository already has a
        # vocabulary for: `HlaTypingMethod.TAG_PROXY` stays TAG_PROXY
        # whatever this verdict says, `supports_allele_level_claim` is
        # untouched, and a verified tag does not become an observed allele.
        # Only a tag whose own identity CONFLICTS is withheld, because a
        # tag that is not the SNP it claims to be cannot proxy for
        # anything.
        from core.curated_identity import tag_verdict
        _bad = [t for t in (allele_def.get("tags") or [])
                if not tag_verdict(
                    t.get("rsid", ""),
                    t.get("carrier_allele", "")).may_supply_a_dosage_basis]
        if _bad and direct is None:
            results.append({
                "allele": allele_def.get("allele", "?"),
                "status": "no_tag_available",
                "dosage": None, "confidence": "unable",
                "called_tags": [], "untested_tags": [],
                "frequency": allele_def.get("frequency", ""),
                "clinical": allele_def.get("clinical", []),
                "identity_refused": [t.get("rsid") for t in _bad],
                "chip_caveat": True,
                "identity_note": (
                    "tag identity conflict: "
                    + "; ".join(f"{t.get('rsid')} carrier allele "
                                f"{t.get('carrier_allele')!r} is not "
                                f"registered at that site"
                                for t in _bad)
                    + ". This is NOT a negative result and no absence of "
                      "the allele may be inferred from it."),
            })
            continue
        r = _impute_allele(snps_df, allele_def) if not _bad else {
            "allele": allele_def.get("allele", "?"), "status": "no_tag_available", "dosage": None, "confidence": "unable",
            "called_tags": [], "untested_tags": [], "frequency": allele_def.get("frequency", ""),
            "clinical": allele_def.get("clinical", []), "chip_caveat": bool(allele_def.get("chip_caveat", False))}
        if direct is not None:
            r = apply_direct_typing(r, allele_def, direct)
        _perf = tag_performance(allele_def.get("allele", ""))
        if _perf:
            r = {**r, "performance": _perf}          # the tag's measured sensitivity and predictive value by ancestry, printed beside the call
        results.append(r)

    # Summary statistics
    n_total = len(results)
    n_called = sum(1 for r in results if r["status"] not in ("untested", "no_tag_available"))
    n_carrier = sum(1 for r in results if r["status"] in ("carrier (heterozygous)", "homozygous"))

    # Carrier alleles list for downstream consumers
    carrier_alleles = [r["allele"] for r in results
                       if r["status"] in ("carrier (heterozygous)", "homozygous")]

    return {
        "alleles": results,
        "direct_typing": ({"source": direct.get("source", ""), "alleles": list(direct.get("alleles") or []),
                           "n_answered": sum(1 for r in results if r.get("typing_method") == "direct")} if direct else None),
        "carrier_alleles": carrier_alleles,
        "n_alleles_tested": n_total,
        "n_alleles_called": n_called,
        "n_carrier_alleles": n_carrier,
        "transplant_context": TRANSPLANT_CONTEXT,
        "infection_context": INFECTION_CONTEXT,
    }
