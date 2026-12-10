# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Each closed bypass is closed by a gate the consumer actually consults.

A DECLARATION IS NOT A GATE. `test_declared_gates_name_something_real`
checks only that the named attribute exists, so a source could be declared
covered by a function nothing calls. These tests drive the three consumers
a traced `analyze.py` run executes -- `risk_dose_from_df`, `analyze_hla`,
`analyze_novelty_panels` -- and plant an identity the authority does not
register, so the gate has to change the answer.

Each source gets DIFFERENT semantics, because they store different things:

  * `core.snp_registry.SNPS` stores an ancestral/derived PAIR that becomes
    a dosage basis, so both alleles must be at the site;
  * `pgx.hla.HLA_TAGS` stores one carrier allele per tag SNP, and the
    verdict is about the TAG, never about the HLA allele it proxies for;
  * `pgx.novelty_panels.NOVELTY_PANELS` stores no allele at all, so the only
    identity question is whether the authority knows the site.

WHAT DID NOT CHANGE, which is the point of the negative tests: 119 of 131
variants verify, 0 conflict, and the 12 without committed authority are
left IDENTITY_UNKNOWN rather than promoted or refused.
"""
from __future__ import annotations

import pandas as pd
import pytest

import core.curated_identity as ci
from core.variant_identity import IdentityStatus


def _frame(rsid: str, genotype: str) -> pd.DataFrame:
    df = pd.DataFrame({"genotype": [genotype]}, index=[rsid])
    df.index.name = "rsid"
    df.attrs["build"] = "grch38"
    return df


def _authority(rsid: str):
    import core.allele_audit as aa
    return aa.load_truth().get(rsid)


def _foreign_allele(rsid: str) -> str:
    """A base that is NOT at this site on either strand."""
    from core.snp_registry import complement
    t = _authority(rsid)
    assert t is not None, f"{rsid} has no committed authority"
    site = {t.ref.upper()} | {a.upper() for a in t.alts}
    for b in "ACGT":
        if b not in site and complement(b) not in site:
            return b
    pytest.skip(f"{rsid} registers every base; no foreign allele exists")


# ── source 1: core.snp_registry.SNPS ─────────────────────────────────────
_REG_RSID = "rs1801133"          # MTHFR C677T, stored in transcript orientation

#: A site whose authority registers only two bases, so a THIRD base is
#: genuinely foreign to it. Needed because most curated sites here register
#: all four -- at such a site no allele is foreign and allele identity
#: cannot discriminate, which is a real limit of this gate and is recorded
#: in `test_a_site_registering_every_base_cannot_be_discriminated`.
_RESTRICTED_RSID = "rs41423247"  # site C/G per data/dbsnp_alleles.tsv


def test_registry_baseline_scores_normally():
    """Guards every assertion below. MTHFR is stored minus-strand and
    `risk_dose` is strand-aware, so this must still count."""
    from core.snp_registry import risk_dose_from_df
    assert risk_dose_from_df(_frame(_REG_RSID, "CT"), _REG_RSID) == 1
    assert risk_dose_from_df(_frame(_REG_RSID, "TT"), _REG_RSID) == 2


def test_registry_gate_refuses_a_pair_not_at_the_site(monkeypatch):
    """Plants an allele from nowhere and drives the real consumer."""
    import dataclasses

    from core import snp_registry as reg

    rsid = _RESTRICTED_RSID
    rec = reg.SNPS.get(rsid)
    if rec is None:
        pytest.skip(f"{rsid} left the registry")
    foreign = _foreign_allele(rsid)
    monkeypatch.setitem(reg.SNPS, rsid,
                        dataclasses.replace(rec, derived=foreign))

    assert ci.registry_entry_verdict(rsid).status is \
        IdentityStatus.IDENTITY_CONFLICT
    assert reg.risk_dose_from_df(_frame(rsid, "CG"), rsid) is None, (
        "a registry entry whose allele is not at the site still produced a "
        "dosage")


def test_the_same_entry_scores_before_the_plant():
    """Without this the test above passes on a gate that refuses
    everything at that locus."""
    from core.snp_registry import risk_dose_from_df
    if _RESTRICTED_RSID not in __import__("core.snp_registry",
                                          fromlist=["SNPS"]).SNPS:
        pytest.skip("locus left the registry")
    assert risk_dose_from_df(_frame(_RESTRICTED_RSID, "CG"),
                             _RESTRICTED_RSID) is not None


def test_a_site_registering_every_base_cannot_be_discriminated():
    """A RECORDED LIMIT, not a defect to hide. Most curated sites here list
    all four bases as registered ALTs -- dbSNP's ALT set is a union of all
    submissions -- so no base is foreign to them and allele identity cannot
    refuse anything. MTHFR rs1801133 is one. The gate still catches an
    allele foreign to a RESTRICTED site, which is the discriminating case
    that exists."""
    t = _authority(_REG_RSID)
    if t is None:
        pytest.skip("no authority")
    site = {t.ref.upper()} | {a.upper() for a in t.alts}
    assert len(site) >= 4, (
        "fixture drift: this locus no longer demonstrates the limit")
    assert ci.registry_entry_verdict(_REG_RSID).status is \
        IdentityStatus.IDENTITY_VERIFIED


def test_registry_gate_does_not_refuse_an_explicit_caller_supplied_pair():
    """The gate covers the REGISTRY's pair. A caller passing its own
    alleles is making its own assertion and is not gated here -- narrowing
    that would change unrelated call sites."""
    from core.snp_registry import risk_dose_from_df
    assert risk_dose_from_df(_frame(_REG_RSID, "CT"), _REG_RSID,
                             risk_allele="T", ref_allele="C") == 1


def test_every_registry_entry_is_verified_or_unknown_never_conflicted():
    from core.snp_registry import SNPS
    conflicted = [r for r in SNPS
                  if ci.registry_entry_verdict(r).status is
                  IdentityStatus.IDENTITY_CONFLICT]
    assert not conflicted, f"registry identity conflicts: {conflicted}"


def test_ancestral_need_not_equal_the_reference_base():
    """THE MOST IMPORTANT NEGATIVE TEST for this source. Requiring
    `ancestral == REF` would refuse 19 of 109 correct entries, because the
    reference genome carries the derived allele at many loci. PTPN22
    rs2476601 is one, and the reconciliation audit adjudicates it
    COMMON_GWAS by name."""
    t = _authority("rs2476601")
    if t is None:
        pytest.skip("rs2476601 has no committed authority")
    from core.snp_registry import SNPS
    rec = SNPS.get("rs2476601")
    if rec is None:
        pytest.skip("rs2476601 left the registry")
    assert rec.ancestral.upper() != t.ref.upper(), (
        "fixture drift: this entry no longer demonstrates the case")
    assert ci.registry_entry_verdict("rs2476601").status is \
        IdentityStatus.IDENTITY_VERIFIED


# ── source 2: pgx.hla.HLA_TAGS ───────────────────────────────────────────
def _first_tag():
    import pgx.hla as ph
    for a in ph.HLA_TAGS:
        for t in (a.get("tags") or []):
            if t.get("rsid") and _authority(t["rsid"]) is not None:
                return a, t
    pytest.skip("no HLA tag has committed authority")


def test_hla_baseline_still_reports_every_allele():
    import pgx.hla as ph
    res = ph.analyze_hla(_frame("rs2395029", "AG"))
    rows = res.get("alleles") or res.get("findings") or []
    assert len(rows) == len(ph.HLA_TAGS)


def test_no_real_hla_tag_can_be_discriminated_by_allele_identity():
    """RECORDED LIMIT. Every one of the 12 tagged sites registers all four
    bases, so no carrier allele is foreign to its own site and this gate
    cannot currently refuse any real tag. It is a wiring guard against a
    tag arriving with an allele from elsewhere, proven below on a
    restricted site, and it is not discriminating on today's data."""
    import pgx.hla as ph
    from core.snp_registry import complement
    discriminable = []
    for a in ph.HLA_TAGS:
        for t in (a.get("tags") or []):
            au = _authority(t.get("rsid") or "")
            if au is None:
                continue
            site = {au.ref.upper()} | {x.upper() for x in au.alts}
            if any(b not in site and complement(b) not in site
                   for b in "ACGT"):
                discriminable.append(t["rsid"])
    assert not discriminable, (
        f"these tag sites now have a foreign allele available, so the "
        f"limit recorded here has changed: {discriminable}")


def test_hla_gate_withholds_an_allele_whose_tag_identity_conflicts(monkeypatch):
    import pgx.hla as ph
    allele_def, tag = _first_tag()
    # The tag is repointed at a RESTRICTED site and given an allele foreign
    # to it, because no real tag site has a foreign allele (see above).
    foreign = _foreign_allele(_RESTRICTED_RSID)
    patched = dict(allele_def)
    patched["tags"] = [{**tag, "rsid": _RESTRICTED_RSID,
                        "carrier_allele": foreign}]
    # A NEW LIST, so monkeypatch can restore it. Assigning into the
    # existing list and then setattr-ing the same object back restores
    # nothing and leaks the planted tag into every later test in the
    # session -- which is what the first version of this did.
    idx = ph.HLA_TAGS.index(allele_def)
    monkeypatch.setattr(
        ph, "HLA_TAGS",
        [patched if i == idx else a for i, a in enumerate(ph.HLA_TAGS)])
    tag = {"rsid": _RESTRICTED_RSID}

    assert ci.tag_verdict(tag["rsid"], foreign).status is \
        IdentityStatus.IDENTITY_CONFLICT
    res = ph.analyze_hla(_frame(tag["rsid"], "AG"))
    rows = res.get("alleles") or res.get("findings") or []
    hit = [r for r in rows if r.get("allele") == patched.get("allele")]
    assert hit, "the allele vanished rather than being withheld with a reason"
    assert hit[0]["status"] == "no_tag_available"
    assert hit[0].get("identity_refused") == [tag["rsid"]]
    assert hit[0]["chip_caveat"] is True          # one type on every path; the reason is in identity_note (2026-11-14)
    assert "NOT a negative result" in hit[0]["identity_note"], (
        "a withheld tag must not read as an absence of the allele")


def test_a_verified_tag_does_not_become_an_observed_hla_allele():
    """The HLA-B*57:01 failure mode. The tag verdict says a SNP is the SNP
    it claims to be; it says nothing about allele-level typing, and the
    typing-method vocabulary must be untouched by it."""
    from core.hla_state import HlaTypingMethod
    assert HlaTypingMethod.TAG_PROXY.supports_allele_level_claim is False
    assert HlaTypingMethod.DIRECT.supports_allele_level_claim is True
    import inspect
    doc = (ci.tag_verdict.__doc__ or "").lower()
    assert "not an observed hla allele" in doc or \
        "is not a statement about the hla type" in doc, (
        "the tag verdict must state in its own contract that it says "
        "nothing about allele-level typing")


# ── source 3: pgx.novelty_panels.NOVELTY_PANELS ──────────────────────────
def test_novelty_baseline_reports_every_section():
    import pgx.core as pc
    from pgx import novelty_panels as _novelty
    out = pc.analyze_novelty_panels(_frame("rs4680", "AG"))
    assert len(out) == len(_novelty.NOVELTY_PANELS)


def test_novelty_gate_refuses_a_variant_in_the_wrong_gene(monkeypatch):
    """THE DISCRIMINATING CHECK for a source that stores no allele.

    The first version of this gate only asked whether the site was known,
    so it returned VERIFIED or UNKNOWN and never CONFLICT -- a declared
    gate that could refuse nothing, which the mutation gate exposed by
    surviving. It now asks whether the rsID sits in the gene the panel
    claims, against `data/rsid_gene_map.tsv`.
    """
    import pgx.core as pc
    from pgx import novelty_panels as _novelty
    v = ci.panel_variant_verdict("rs4680", "BRCA1")
    assert v.status is IdentityStatus.IDENTITY_CONFLICT
    assert not v.may_supply_a_dosage_basis
    assert ci.panel_variant_verdict("rs4680", "COMT").status is \
        IdentityStatus.IDENTITY_VERIFIED, (
        "the correct gene must still verify, or the gate refuses everything")

    panel = dict(_novelty.NOVELTY_PANELS[0])
    panel["genes"] = [{"gene": "BRCA1", "rsid": "rs4680",
                       "note": "planted: rs4680 is in COMT, not BRCA1"}]
    # A new list, for the same reason as the HLA case above.
    monkeypatch.setattr(
        _novelty, "NOVELTY_PANELS",
        [panel if i == 0 else x for i, x in enumerate(_novelty.NOVELTY_PANELS)])

    out = pc.analyze_novelty_panels(_frame("rs4680", "AG"))
    genes = [g for sec in out for g in (sec.get("genes") or [])
             if g.get("gene") == "BRCA1"]
    assert genes, "the planted entry vanished rather than being refused"
    assert genes[0]["tested"] is False
    assert genes[0].get("identity_refused") is True
    assert genes[0]["genotype"] is None
    assert "Not a negative result" in genes[0]["state"], (
        "a refused entry must not read as an absence")


def test_an_unknown_site_stays_unknown_and_is_not_refused():
    """Coverage of our own table is not evidence about the variant. The
    committed gene map knows 5 of the 10 panel rsIDs; the rest must stay
    UNKNOWN rather than being refused for our table's sake."""
    v = ci.panel_variant_verdict("rs999999999", "PLANTED")
    assert v.status is IdentityStatus.IDENTITY_UNKNOWN
    assert v.may_supply_a_dosage_basis


def test_a_declared_absence_is_not_an_identity_conflict():
    """Panel entries with `rsid: None` say "no variant is defined for it on
    this panel". That is a declared absence, not a claim, and must not be
    reported as a conflict."""
    v = ci.panel_variant_verdict("", "CRHR2")
    assert v.status is IdentityStatus.IDENTITY_UNKNOWN
    assert v.may_make_a_definitive_claim


# ── shared authority, not three copies ───────────────────────────────────
def test_the_three_gates_share_one_authority():
    """Step 5 of the brief, and the defect this session already made once:
    the adjudication table was copied instead of moved."""
    import inspect
    src = inspect.getsource(ci)
    assert src.count("def _truth_for") == 1
    for fn in (ci.registry_entry_verdict, ci.tag_verdict,
               ci.panel_variant_verdict):
        body = inspect.getsource(fn)
        assert "load_truth" not in body, (
            f"{fn.__name__} loads the authority itself instead of going "
            f"through the shared accessor")


def test_the_adjudication_table_has_exactly_one_home():
    import core.curated_identity as core_ci
    from tools.build_allele_reconciliation import ADJUDICATED as tools_adj
    assert tools_adj is core_ci.ADJUDICATED, (
        "the adjudication table has been copied again; the builder must "
        "import it from core")
