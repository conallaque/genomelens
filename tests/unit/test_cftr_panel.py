# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CFTR target-definition integrity, and the pricing block it enforces.

The previous panel used display names as identifiers and four of five rows
targeted the wrong variant, so G542X, W1282X and N1303K were never tested and
every "screened negative" for them was false. These tests pin the corrected
identities and the refusals that depend on them.
"""

from __future__ import annotations

import os

import pytest

from core.cftr_panel import (CFTR_PANEL, GenotypeStatus, InterpretationStatus,
                             PanelStatus, PhaseStatus, R117H_TO_TRACT_BP,
                             _expected_hgvs_p, active_targets, by_rsid,
                             validate_panel)

FASTA = "reference/genome/GRCh38.fa"
needs_ref = pytest.mark.skipif(not os.path.exists(FASTA),
                               reason="needs the GRCh38 reference genome, reference/genome/GRCh38.fa "
                                      "(python setup.py --genome)")

# rsID -> (legacy name, HGVS c., HGVS p., ClinVar VID), all verified against
# dbSNP and ClinVar esummary.
TRUTH = {
    "rs113993960": ("F508del", "c.1521_1523del", "p.Phe508del", "7105"),
    "rs75961395":  ("G85E", "c.254G>A", "p.Gly85Glu", "7143"),
    "rs78655421":  ("R117H", "c.350G>A", "p.Arg117His", "7109"),
    "rs121908769": ("394delTT", "c.262_263del", "p.Leu88IlefsTer22", "7232"),
    "rs113993959": ("G542X", "c.1624G>T", "p.Gly542Ter", "7115"),
    "rs77010898":  ("W1282X", "c.3846G>A", "p.Trp1282Ter", "7129"),
    "rs80034486":  ("N1303K", "c.3909C>G", "p.Asn1303Lys", "7136"),
}


@pytest.mark.parametrize("rsid,expected", list(TRUTH.items()))
def test_each_rsid_resolves_to_its_true_variant(rsid, expected):
    name, hgvs_c, hgvs_p, vid = expected
    v = by_rsid(rsid)
    assert v is not None, f"{rsid} missing from the panel"
    assert v.legacy_name == name
    assert v.hgvs_c == hgvs_c
    assert v.hgvs_p == hgvs_p
    assert v.clinvar_variation_id == vid


def test_rs78655421_is_r117h_and_never_g542x():
    """The defect at the center of the audit."""
    v = by_rsid("rs78655421")
    assert v.legacy_name == "R117H"
    assert v.hgvs_p == "p.Arg117His"
    assert v.protein_consequence_class == "missense"
    assert "G542X" not in v.legacy_name
    # And the real G542X is a different row at a different locus.
    g = by_rsid("rs113993959")
    assert g.legacy_name == "G542X"
    assert g.protein_consequence_class == "nonsense"
    assert g.pos != v.pos and g.pos == 117_587_778


def test_the_three_intended_targets_are_now_actually_present():
    """They were claimed by the old panel and never queried."""
    for rsid in ("rs113993959", "rs77010898", "rs80034486"):
        v = by_rsid(rsid)
        assert v is not None and v.counts_as_independent_target
        assert "NEWLY ADDED" in v.notes


def test_rs121909001_cannot_masquerade_as_n1303k():
    v = by_rsid("rs121909001")
    assert v is not None
    assert "N1303K" not in v.legacy_name
    assert v.status is PanelStatus.REDUNDANT_REPRESENTATION
    assert v.counts_as_independent_target is False
    # The real N1303K is a separate row.
    assert by_rsid("rs80034486").legacy_name == "N1303K"


def test_protein_equivalent_representations_cannot_double_count():
    """rs113993960 and rs121909001 are both annotated p.Phe508del. At most one
    may count, or one biological finding is counted twice.

    Note DNA-level left-alignment does NOT catch this -- they delete different
    bases and normalize to different keys. Only the protein consequence does.
    """
    a, b = by_rsid("rs113993960"), by_rsid("rs121909001")
    assert a.hgvs_p == b.hgvs_p == "p.Phe508del"
    assert a.normalized_variant_key != b.normalized_variant_key
    counted = [v for v in (a, b) if v.counts_as_independent_target]
    assert len(counted) == 1 and counted[0].rsid == "rs113993960"


@needs_ref
def test_the_panel_validates_clean_against_grch38():
    assert validate_panel(fasta_path=FASTA) == []
    assert len(active_targets()) == 7


def test_a_swapped_label_fails_validation():
    """Reintroducing the original defect must be caught."""
    import dataclasses
    bad = tuple(
        dataclasses.replace(v, legacy_name="G542X") if v.rsid == "rs78655421"
        else v for v in CFTR_PANEL)
    problems = validate_panel(bad)
    assert any("legacy name implies" in p for p in problems), problems


def test_a_nonsense_row_with_a_missense_name_fails_validation():
    import dataclasses
    bad = tuple(
        dataclasses.replace(v, legacy_name="R117H", hgvs_p="p.Arg117His")
        if v.rsid == "rs113993959" else v for v in CFTR_PANEL)
    problems = validate_panel(bad)
    assert any("nonsense variant without a Ter" in p or
               "inconsistent with consequence" in p for p in problems), problems


@needs_ref
def test_a_wrong_ref_allele_fails_validation():
    import dataclasses
    bad = tuple(dataclasses.replace(v, ref="A") if v.rsid == "rs78655421"
                else v for v in CFTR_PANEL)
    problems = validate_panel(bad, fasta_path=FASTA)
    assert any("disagrees with GRCh38" in p for p in problems), problems


def test_a_second_independent_row_for_one_protein_change_fails():
    import dataclasses
    bad = tuple(
        dataclasses.replace(v, status=PanelStatus.ACTIVE)
        if v.rsid == "rs121909001" else v for v in CFTR_PANEL)
    problems = validate_panel(bad)
    assert any("counted twice" in p for p in problems), problems


def test_expected_hgvs_p_derivation():
    assert _expected_hgvs_p("R117H") == "p.Arg117His"
    assert _expected_hgvs_p("G542X") == "p.Gly542Ter"
    assert _expected_hgvs_p("G85E") == "p.Gly85Glu"
    assert _expected_hgvs_p("394delTT") is None      # not a missense pattern


# ── modifier context and the pricing block ────────────────────────────────────
def test_r117h_carries_an_unresolved_modifier_context():
    v = by_rsid("rs78655421")
    m = v.modifier
    assert m.required is True
    assert m.loci and m.loci[0]["hgvs"] == "c.1210-12"
    assert m.genotype_status is GenotypeStatus.UNRESOLVED
    assert m.phase_status is PhaseStatus.UNRESOLVED
    assert m.interpretation_status is InterpretationStatus.UNRESOLVED
    assert m.max_phasing_distance_bp == R117H_TO_TRACT_BP == 17_632


def test_r117h_cannot_receive_classic_cf_penetrance():
    """The modifier is unresolved, so no penetrance may be assigned at all --
    not a reduced one, not a default one."""
    v = by_rsid("rs78655421")
    assert v.modifier.blocks_pricing is True
    assert "variable expressivity" in v.clinical_classification


def test_unresolved_phase_blocks_reproductive_pricing():
    from econ.reproductive_value import value_carrier_findings
    r = value_carrier_findings(["CFTR"], ancestry="European",
                               carrier_rsids=["rs78655421"])
    assert r["n_valued"] == 0
    # Zero, not None. Nothing was valued, so nothing is missing from the
    # sum -- a distinction the arm depends on elsewhere.
    assert r["total_nmb"] == 0
    assert r["gross_benefit"] == 0
    blocked = [u for u in r["unpriced"]
               if u.get("blocked_by") == "unresolved_modifier_context"]
    assert len(blocked) == 1
    why = blocked[0]["reason"]
    assert "cis phase" in why and "17,632 bp" in why
    assert "No generic penetrance fallback" in why


def test_the_block_is_variant_specific_not_a_blanket_gene_block():
    """F508del has no modifier requirement and must still price.

    "Price" is read on the benefit side. `total_nmb` is None for a different
    and unrelated reason -- the cost of averting an affected birth is
    unsourced repo-wide -- and reading the block through a None total would
    make a refused variant and a valued one indistinguishable, which is
    exactly what this test exists to tell apart.
    """
    from econ.reproductive_value import value_carrier_findings
    r = value_carrier_findings(["CFTR"], ancestry="European",
                               carrier_rsids=["rs113993960"])
    assert r["n_valued"] == 1
    assert r["gross_benefit"] > 0
    assert not r["unpriced"]


def test_a_resolved_modifier_would_not_block():
    import dataclasses
    from core.cftr_panel import ModifierContext
    v = by_rsid("rs78655421")
    ok = dataclasses.replace(v, modifier=ModifierContext(
        required=True, loci=v.modifier.loci,
        genotype_status=GenotypeStatus.RESOLVED,
        phase_status=PhaseStatus.RESOLVED_CIS,
        interpretation_status=InterpretationStatus.RESOLVED))
    assert ok.modifier.blocks_pricing is False


def test_a_reference_block_cannot_prove_homopolymer_tract_length():
    """A gVCF reference block asserts that nothing was CALLED. For a poly-T
    homopolymer -- the variant class short-read callers handle worst -- that is
    not the same as confirming 7T/7T, and the panel records it as unresolved.
    """
    v = by_rsid("rs78655421")
    assert v.modifier.genotype_status is GenotypeStatus.UNRESOLVED
    assert "reference block" in v.modifier.notes
    assert "not the same as 7T/7T" in v.modifier.notes


def test_population_linkage_is_not_phase():
    v = by_rsid("rs78655421")
    assert "Population linkage is not phase" in v.modifier.notes


def test_the_carrier_panel_labels_match_the_canonical_panel():
    """The two must not drift.

    The canonical panel was built first and `risk/carrier.py` kept the old
    mislabels for a while, so the report said "CFTR carrier — G542X" in one
    section while the reproductive arm correctly called R117H unresolved. One
    document contradicting itself is worse than either version alone.
    """
    from risk.carrier import CARRIER_VARIANTS
    for e in CARRIER_VARIANTS:
        if e.get("gene") != "CFTR":
            continue
        canon = by_rsid(str(e.get("rsid")))
        assert canon is not None, f"{e['rsid']} not in the canonical panel"
        label = str(e.get("variant", ""))
        # The canonical legacy name must be the leading token of the label.
        head = canon.legacy_name.split(" ")[0].split("(")[0]
        assert head in label, (
            f"{e['rsid']}: carrier panel says {label!r} but the canonical "
            f"identity is {canon.legacy_name!r}")


def test_no_carrier_row_still_claims_g542x_for_rs78655421():
    from risk.carrier import CARRIER_VARIANTS
    row = next(e for e in CARRIER_VARIANTS if e.get("rsid") == "rs78655421")
    assert "G542X" not in str(row.get("variant"))
    assert "R117H" in str(row.get("variant"))


def test_the_redundant_row_is_marked_in_the_carrier_panel_too():
    """Reported, but never countable.

    Both F508del representations translate to Ile-Ile-Gly, so both are
    p.Phe508del -- but no ClinVar record adjudicates whether rs121909001 is a
    distinct allele, and the panel classifies it `unresolved`. Unresolved
    identity does not get clinical pricing. So the row is emitted with an
    allele `_dose` refuses to count, which keeps it visible without letting it
    become a second carrier for one variant.
    """
    from core.cftr_panel import CFTR_PANEL, PanelStatus
    from risk.carrier import CARRIER_VARIANTS, _dose_and_reason
    import pandas as pd

    rec = next(v for v in CFTR_PANEL if v.rsid == "rs121909001")
    assert "N1303K" not in rec.legacy_name
    assert rec.status is PanelStatus.REDUNDANT_REPRESENTATION
    assert rec.clinical_classification == "unresolved"

    row = next(e for e in CARRIER_VARIANTS if e.get("rsid") == "rs121909001")
    assert "REDUNDANT" in str(row.get("variant")).upper() or \
           "alternate representation" in str(row.get("variant"))
    assert row["pathogenic_allele"] == "UNRESOLVED"

    # Even with a called dosage present, it cannot become a carrier.
    df = pd.DataFrame([{"rsid": "rs121909001", "genotype": "--",
                        "alt_dosage": 1}]).set_index("rsid")
    dose, reason = _dose_and_reason(df, "rs121909001", row["pathogenic_allele"])
    assert dose is None and reason == "allele_unresolved"

    # The protein-level equivalence is recorded machine-readably, linked by
    # HGVS p. rather than by anything a DNA matcher could infer. It is
    # metadata, deliberately not a pricing route: promoting it would bypass
    # the AMBIGUOUS gate that keeps a merely-equivalent-looking candidate
    # from being monetized.
    from core.cftr_panel import alternate_query_keys, as_carrier_entries
    assert alternate_query_keys()["rs113993960"] == (rec.normalized_variant_key,)
    f508 = next(e for e in as_carrier_entries() if e["rsid"] == "rs113993960")
    assert rec.normalized_variant_key in f508["alternate_keys"]


def test_all_three_truth_sources_agree_on_rs78655421():
    """There were THREE copies of the variant name, not two.

    `risk/carrier.py`, `data/snp_database.json` and the canonical panel each
    carried a label. Correcting the first two left the third saying
    "CFTR G542X nonsense mutation" in the report while four other places said
    R117H -- and its stale minus-strand `risk_allele: "T"` also made a real
    carrier read as risk "None".
    """
    import json
    from risk.carrier import CARRIER_VARIANTS
    canon = by_rsid("rs78655421")
    carrier = next(e for e in CARRIER_VARIANTS if e["rsid"] == "rs78655421")
    db = json.load(open("data/snp_database.json", encoding="utf-8"))["rs78655421"]

    assert canon.legacy_name == "R117H"
    assert "R117H" in str(carrier.get("variant"))
    assert db["name"] == "R117H"
    for src in (str(carrier.get("variant")), db["name"], db["summary"]):
        assert "G542X" not in src, src
    # Plus-strand allele, and it must match the canonical ALT.
    assert db["risk_allele"] == canon.alt == "A"
    assert db["normal_allele"] == canon.ref == "G"
    # And the clinical statement must not assert severe CF unconditionally.
    assert "modifier-dependent" in db["summary"]
    assert "nonsense" not in db["summary"].lower() or "Not a" in db["summary"]


def test_rs75961395_agrees_across_sources():
    import json
    from risk.carrier import CARRIER_VARIANTS
    carrier = next(e for e in CARRIER_VARIANTS if e["rsid"] == "rs75961395")
    db = json.load(open("data/snp_database.json", encoding="utf-8"))["rs75961395"]
    assert by_rsid("rs75961395").legacy_name == "G85E"
    assert "G85E" in str(carrier.get("variant"))
    assert db["name"] == "G85E"
    assert "R117H" not in db["summary"]


# ── the prose has to follow the variant, not the label ────────────────────────
_STALE_PROSE = {
    # rsID -> phrases that belonged to a DIFFERENT variant
    "rs78655421":  ("nonsense", "Severe CF nonsense"),
    "rs75961395":  ("poly-T tract length",),   # that is R117H's characterization
    "rs121908769": ("Ashkenazi", "AJ founder", "1:24"),  # that is W1282X's
    "rs121909001": ("Mediterranean",),          # that is N1303K's
}


@pytest.mark.parametrize("rsid,stale", list(_STALE_PROSE.items()))
def test_no_row_carries_another_variants_clinical_prose(rsid, stale):
    """Correcting the NAMES left the prose swapped, and only the rendered
    report exposed it.

    The clearest example: the note "Phenotype depends on poly-T tract length"
    sat on rs75961395, because the prose followed the label "R117H" rather
    than the variant. The correct clinical knowledge about R117H was in the
    repo the whole time, attached to the wrong rsID.
    """
    # Sourced with include_redundant=True. The redundant representation is
    # no longer emitted as a carrier target, but its prose still has to be
    # guarded -- it is where the N1303K description was found.
    from core.cftr_panel import as_carrier_entries
    from risk.carrier import CARRIER_VARIANTS
    rows = list(CARRIER_VARIANTS) + as_carrier_entries(include_redundant=True)
    row = next(e for e in rows if e.get("rsid") == rsid)
    blob = " ".join(str(v) for v in row.values())
    for phrase in stale:
        if phrase == "nonsense":
            # allowed only as an explicit denial
            occurrences = blob.count(phrase)
            denied = blob.count("Not a severe nonsense") + blob.count("NOT a nonsense")
            assert occurrences <= denied, (
                f"{rsid} still describes itself as a nonsense variant")
            continue
        if phrase not in blob:
            continue
        # A stale phrase is allowed ONLY inside a corrective note that names
        # the true owner. A bare claim is the defect; naming the
        # misattribution is the fix. So it must not appear before "NOTE:".
        assert "NOTE:" in blob, (
            f"{rsid} carries {phrase!r} with no corrective note")
        before_note = blob.split("NOTE:")[0]
        assert phrase not in before_note, (
            f"{rsid} asserts {phrase!r} as its own, outside the note")
        assert "belongs to" in blob, (
            f"{rsid} carries {phrase!r} without naming whose it is")


def test_indel_rows_do_not_carry_a_single_letter_pathogenic_allele():
    """A frameshift or multi-base deletion has no one-letter allele. Leaving
    'A' there let `_dose` count a letter that means nothing for the variant."""
    # The sentinel is "INDEL", not "UNRESOLVED". "UNRESOLVED" was wrong here
    # for a specific reason: `_dose` returns None on it BEFORE it consults the
    # ALT-dosage back-fill, so it hard-blocked an indel the caller had in fact
    # resolved. What actually has to hold is that the allele is not a single
    # base -- `_dose` refuses to letter-count anything that isn't -- and that
    # is asserted structurally here rather than by string equality.
    from core.cftr_panel import as_carrier_entries
    rows = as_carrier_entries()
    for rsid in ("rs121908769", "rs113993960"):
        row = next(e for e in rows if e.get("rsid") == rsid)
        allele = str(row.get("pathogenic_allele"))
        assert len(allele) != 1, f"{rsid} carries a one-letter allele {allele!r}"
        assert allele == "INDEL", f"{rsid} sentinel is {allele!r}"
    # The redundant representation is deliberately NOT "INDEL": it must never
    # be counted at all, so it carries the allele `_dose` refuses outright.
    red = next(e for e in rows if e.get("rsid") == "rs121909001")
    assert red["pathogenic_allele"] == "UNRESOLVED"


def test_r117h_row_states_the_modifier_requirement_in_its_prose():
    from risk.carrier import CARRIER_VARIANTS
    row = next(e for e in CARRIER_VARIANTS if e.get("rsid") == "rs78655421")
    blob = " ".join(str(v) for v in row.values())
    assert "poly-T" in blob and "cis" in blob
    assert "modifier-dependent" in str(row.get("disease"))
    assert "Reflex haplotyping" in blob or "reflex" in blob.lower()


@needs_ref
def test_the_other_f508del_representation_is_reported_not_silently_dropped(tmp_path):
    """What happens when a caller writes the OTHER F508del representation.

    The two representations delete different bases and left-align to different
    keys -- ('7', 117559590, 'ATCT', 'A') and ('7', 117559592, 'CTTT', 'C') --
    so normalization does not collapse them, and `classify_match` calls the
    pair AMBIGUOUS by design. Both translate to Ile-Ile-Gly and are therefore
    both p.Phe508del, but nothing adjudicates whether rs121909001 is a
    distinct allele, so the equivalence is not acted on.

    The requirement is that the finding is neither invented nor lost:

      * canonical form  -> one carrier
      * alternate form  -> NO carrier, but a reported `unresolved` row
      * both present    -> still exactly one carrier, never two

    Silently dropping the alternate form is the failure mode this pins: it
    would report the commonest CF allele in the world as simply not assessed.
    """
    import pandas as pd
    pytest.importorskip("pysam")
    from core.genome_input import enrich_and_profile_vcf
    from risk.carrier import analyze_carriers

    HEADER = ("##fileformat=VCFv4.2\n##reference=GRCh38\n"
              "##contig=<ID=chr7,length=159345973>\n"
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
    CANON = "chr7\t117559590\t.\tATCT\tA\t500\tPASS\t.\tGT\t0/1\n"
    ALTREP = "chr7\t117559592\t.\tCTTT\tC\t500\tPASS\t.\tGT\t0/1\n"

    def run(body):
        vcf = tmp_path / "in.vcf"
        vcf.write_text(HEADER + body)
        df = pd.DataFrame(columns=["genotype"])
        df.index.name = "rsid"
        out = enrich_and_profile_vcf(df, str(vcf), "grch38", log=lambda m: None)
        enriched = out[0] if isinstance(out, tuple) else out
        return enriched, analyze_carriers(enriched)

    enriched, r = run(CANON)
    pos = [e for e in r["carriers"] if e.get("gene") == "CFTR"]
    assert [(e["rsid"], e["dosage"]) for e in pos] == [("rs113993960", 1)]

    enriched, r = run(ALTREP)
    assert [e for e in r["carriers"] if e.get("gene") == "CFTR"] == []
    # Present in the callset, and reported -- not vanished.
    assert "rs121909001" in enriched.index
    # Reported as EXCLUDED with its reason -- a redundant representation of
    # rs113993960 -- not as "untested", which would imply a screen was tried
    # and failed. Still one visible row, still never a carrier.
    excl = [e for e in r["excluded"] if e["rsid"] == "rs121909001"]
    assert len(excl) == 1 and excl[0]["reason"] == "redundant_representation"
    assert not [e for e in r["untested"] if e["rsid"] == "rs121909001"]

    enriched, r = run(CANON + ALTREP)
    pos = [e for e in r["carriers"] if e.get("gene") == "CFTR"]
    assert [(e["rsid"], e["dosage"]) for e in pos] == [("rs113993960", 1)], \
        "one variant must not yield two carriers"
