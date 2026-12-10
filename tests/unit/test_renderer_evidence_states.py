# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The report must not turn missing evidence into a negative result.

WHAT THIS GUARDS. The carrier section used one bucket, `untested`, rendered as
"Not on chip (cannot determine)". On a whole genome that was wrong twice over:
there is no chip, and the three reasons a locus cannot be called are not one
reason. A target sequenced at MinDP 18 whose variant class this caller cannot
exclude is a different finding from a target no record covers, and neither is a
negative.

It also guards the four-layer separation. A real variant call at a retired tag
is POSITIVE sequence evidence and an invalid clinical finding simultaneously;
rs763035 sits about a megabase from HLA-B with no dbSNP gene annotation, so its
het call must never be promoted into a carrier claim.
"""
from __future__ import annotations

import re

from report.renderers import build_carrier_html

NEGATIVE_WORDS = ("non-carrier", "not a carrier", "screened negative",
                  "negative for", "does not carry", "ruled out", "excluded as")


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]*>", " ", html)).strip()


def _row(**kw):
    base = dict(rsid="rs1", gene="GENE", variant="V1", disease="Cond",
                inheritance="autosomal recessive", pathogenic_allele="A",
                genotype="AA", carrier_implication="impl",
                affected_implication="aff")
    base.update(kw)
    return base


def _carr(**buckets):
    d = {k: [] for k in ("affected", "carriers", "not_carriers", "untested",
                         "unresolved", "untestable")}
    d.update(buckets)
    d["untested"] = (d.get("unresolved") or []) + (d.get("untestable") or [])
    return d


# ── the chip-era wording is gone when evidence exists ────────────────────────

def test_a_wgs_report_never_says_not_on_chip():
    html = build_carrier_html(_carr(
        carriers=[_row(rsid="rsX", evidence_state="positive", depth=25)],
        unresolved=[_row(rsid="rsY", evidence_state="unresolved",
                         min_block_depth=18, evidence_reason="caller_capability: ...")],
        untestable=[_row(rsid="rsZ", evidence_state="not_tested")]))
    assert "Not on chip" not in html
    assert "this chip's variants" not in html
    assert "Chip-detectable" not in html


def test_chip_input_without_evidence_keeps_the_old_honest_wording():
    """A genotyping array really does only type fixed positions. Removing the
    caveat everywhere would overstate what a chip run assessed."""
    html = build_carrier_html(_carr(
        carriers=[_row(rsid="rsX")], untestable=[_row(rsid="rsZ")]))
    assert "Not assessed:" in html
    assert "clinical-grade sequencing" in html


# ── each state renders as itself, and only one of them is a negative ─────────

def test_negative_with_adequate_evidence_renders_as_an_evidence_conditioned_negative():
    html = build_carrier_html(_carr(not_carriers=[_row(
        evidence_state="negative_with_adequate_evidence",
        min_block_depth=18, caller="bcftools_mpileup")]))
    t = _text(html)
    assert "No alternate allele detected" in t
    assert "adequate sequence evidence" in t
    # the claim must not read as absolute
    assert "not an absolute" in t
    assert "MinDP 18" in t
    assert "bcftools_mpileup" in t


def test_unresolved_never_renders_as_a_negative():
    html = build_carrier_html(_carr(unresolved=[_row(
        gene="CFTR", variant="F508del", evidence_state="unresolved",
        min_block_depth=18, caller="bcftools_mpileup",
        evidence_reason=("caller_capability: bcftools_mpileup performs no local "
                         "reassembly, so a reference block over "
                         "117559480-117562379 at MinDP=18 does not establish "
                         "absence of a del in repeat context"))]))
    t = _text(html).lower()
    for w in NEGATIVE_WORDS:
        assert w not in t, f"unresolved rendered with negative wording: {w!r}"
    assert "not a negative result" in t
    assert "sequence data present but not conclusive" in t


def test_the_caller_capability_reason_is_visible_for_an_unresolved_indel():
    """The reason IS the finding for these loci."""
    html = build_carrier_html(_carr(unresolved=[_row(
        gene="CFTR", variant="F508del", evidence_state="unresolved",
        min_block_depth=18, caller="bcftools_mpileup",
        evidence_reason=("caller_capability: bcftools_mpileup performs no local "
                         "reassembly, so a reference block at MinDP=18 does not "
                         "establish absence"))]))
    t = _text(html)
    assert "caller_capability" in t
    assert "no local reassembly" in t
    assert "MinDP=18" in t


def test_not_tested_never_renders_as_a_negative():
    html = build_carrier_html(_carr(untestable=[_row(
        evidence_state="not_tested")]))
    t = _text(html).lower()
    for w in NEGATIVE_WORDS:
        assert w not in t, f"not_tested rendered with negative wording: {w!r}"
    assert "no evidence available to assess" in t
    assert "nothing is claimed about them either way" in t


def test_unresolved_and_not_tested_are_reported_as_different_findings():
    """They used to be one bucket. Only one means the locus was absent."""
    html = build_carrier_html(_carr(
        unresolved=[_row(rsid="rsU", gene="AAA", variant="u1",
                         evidence_state="unresolved")],
        untestable=[_row(rsid="rsN", gene="BBB", variant="n1",
                         evidence_state="not_tested")]))
    t = _text(html)
    assert "Sequence data present but not conclusive:" in t
    assert "No evidence available to assess:" in t
    assert t.index("Sequence data present") != t.index("No evidence available")


def test_insufficient_coverage_and_low_quality_render_as_themselves():
    html = build_carrier_html(_carr(
        unresolved=[_row(rsid="rsA", evidence_state="insufficient_coverage",
                         min_block_depth=4),
                    _row(rsid="rsB", evidence_state="low_quality",
                         depth=25, genotype_quality=8)]))
    t = _text(html)
    assert "Insufficient coverage to assess" in t
    assert "below quality threshold" in t
    for w in NEGATIVE_WORDS:
        assert w not in t.lower()


def test_unsupported_by_short_read_states_the_technology_limit():
    html = build_carrier_html(_carr(unresolved=[_row(
        evidence_state="unsupported_by_short_read")]))
    t = _text(html)
    assert "not reliably resolvable from 30x short-read data" in t.lower()


# ── the four layers stay apart ───────────────────────────────────────────────

def test_positive_sequence_evidence_shows_its_numbers():
    html = build_carrier_html(_carr(carriers=[_row(
        rsid="rs78655421", gene="CFTR", variant="R117H", genotype="GA",
        evidence_state="positive", depth=30, allele_fraction=0.5333,
        genotype_quality=99, caller="bcftools_mpileup",
        evidence={"allele_depths": [14, 16]})]))
    t = _text(html)
    assert "Variant detected" in t
    assert "DP 30" in t and "AD ref 14, alt 16" in t and "AF 0.533" in t and "GQ 99" in t


def test_a_positive_at_a_retired_tag_stays_out_of_the_carrier_group():
    """THE CLINICAL-VALIDITY GATE.

    rs763035 is a real het call and an invalid HLA-B*57:01 tag -- about a
    megabase from HLA-B, with no dbSNP gene annotation. `_dose` returns None
    for it, so it belongs in the unresolved group. A POSITIVE evidence state
    must not move it into `carriers`, because that would resurrect a retired
    tag as an abacavir-hypersensitivity finding.
    """
    html = build_carrier_html(_carr(unresolved=[_row(
        rsid="rs763035", gene="HLA-B*57:01 (proxy)", variant="B*57:01 tag",
        genotype="GA", pathogenic_allele="UNRESOLVED",
        evidence_state="positive", depth=20, allele_fraction=0.526,
        genotype_quality=127)]))
    t = _text(html)
    # sequence layer says detected
    assert "Variant detected" in t
    # clinical layer does not promote it
    assert "Carriers (heterozygous)" not in html
    assert "Sequence data present but not conclusive:" in t


def test_r117h_can_be_sequence_positive_while_reproductive_pricing_is_blocked():
    """Two independent layers. A confident call does not unblock pricing."""
    from econ.reproductive_value import AVERTED_OUTCOMES  # noqa: F401
    html = build_carrier_html(_carr(carriers=[_row(
        rsid="rs78655421", gene="CFTR", variant="R117H",
        disease="Cystic Fibrosis (modifier-dependent)", genotype="GA",
        evidence_state="positive", depth=25, genotype_quality=127,
        carrier_implication=("R117H missense carrier. Clinical consequence "
                             "depends on the CIS poly-T/TG haplotype."))]))
    t = _text(html)
    assert "Variant detected" in t          # sequence layer
    assert "poly-T" in t                     # clinical layer still conditional
    # the renderer makes no pricing claim at all
    assert "$" not in t


def test_the_intro_does_not_equate_detection_with_a_clinical_finding():
    html = build_carrier_html(_carr(carriers=[_row(evidence_state="positive")]))
    t = _text(html)
    assert "not by itself a valid clinical finding" in t


# ── personal_view ────────────────────────────────────────────────────────────

def test_an_empty_personal_view_verdict_is_never_rendered_as_not_cost_effective():
    from econ.health_economics import analyze_personal_economics
    r = analyze_personal_economics({}) or {}
    assert r.get("n_items") == 0
    assert "not cost-effective" not in str(r.get("verdict", "")).lower()


def test_good_evidence_with_an_unresolved_allele_definition_is_not_called_missing_evidence():
    """The routing error this caught.

    Three targets (ALDOB A149P, MLH1, BTD Q456H) are hom-reference at adequate
    depth but carry an unresolved plus-strand allele definition, so `_dose`
    returns None. Grouping them by the dose verdict put them under "No
    evidence available to assess", which states the opposite of the truth: the
    sequence is fine and the panel's annotation is not.
    """
    rows = [_row(rsid="rs1800546", gene="ALDOB", variant="A149P",
                 pathogenic_allele="UNRESOLVED",
                 evidence_state="negative_with_adequate_evidence",
                 min_block_depth=23, caller="bcftools_mpileup"),
            _row(rsid="rs63750449", gene="MLH1", variant="Lynch splice",
                 pathogenic_allele="UNRESOLVED",
                 evidence_state="negative_with_adequate_evidence",
                 min_block_depth=20, caller="bcftools_mpileup")]
    html = build_carrier_html(_carr(unresolved=rows))
    t = _text(html)
    assert "No evidence available to assess" not in t
    assert "Sequence data present but not conclusive" in t
    assert "allele definition" in t
    # and it still must not read as a negative result
    for w in NEGATIVE_WORDS:
        assert w not in t.lower(), w


def test_a_target_with_no_registered_coordinate_is_reported_as_no_evidence():
    """The genuinely-absent case keeps its own group."""
    # A run only uses evidence-aware wording when some target actually has
    # evidence, so the fixture needs a realistic mix.
    html = build_carrier_html(_carr(
        carriers=[_row(rsid="rsP", evidence_state="positive", depth=25)],
        untestable=[_row(
            rsid="rs4349859", gene="HLA-B*27 region", variant="HLA-B*27 proxy",
            evidence_state=None,
            evidence_reason="no canonical coordinate registered for this target")]))
    t = _text(html)
    assert "No evidence available to assess" in t
    assert "nothing is claimed about them either way" in t
