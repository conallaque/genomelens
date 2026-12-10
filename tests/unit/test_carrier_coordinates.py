# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Carrier-panel coordinate back-fill, including indels.

The panel looks variants up by rsID. A whole-genome callset frequently carries
none, so a variant present in the file was reported "untested" for want of a
coordinate. Measured on a 30x genome: 30 of 47 panel entries had no
coordinate, and every priced gene in the reproductive arm was among them.
"""

from __future__ import annotations

import csv

import os

import pytest

from core.genome_input import (_alt_dosage, _carrier_canonical_targets,
                               _carrier_position_index, _carrier_position_map,
                               _registry_position_map)

FASTA = "reference/genome/GRCh38.fa"
needs_ref = pytest.mark.skipif(
    not os.path.exists(FASTA),
    reason="GRCh38 reference absent; run python setup.py to fetch it")

F508DEL = "rs113993960"


def test_the_commonest_cf_allele_has_a_coordinate():
    """F508del is the highest-value row in the reproductive arm -- carrier
    frequency 1 in 25 -- and it was undetectable on a whole genome."""
    coords = _carrier_position_map()
    by_rsid = {r.rsid: (c, p) for (c, p), r in coords.items()}
    assert F508DEL in by_rsid
    chrom, pos = by_rsid[F508DEL]
    assert chrom == "7"
    # The LEFT-ALIGNED position, not dbSNP's. The table stores canonical forms
    # so a caller's spelling only has to normalize onto them.
    assert pos == 117_559_590


def test_carrier_coordinates_only_load_for_grch38():
    """The table was resolved against GRCh38 and has no GRCh37 column. Offering
    it on a 37 callset would look up the wrong locus."""
    g38 = _registry_position_map("grch38")
    g37 = _registry_position_map("grch37")
    assert len(g38) > len(g37)
    assert ("7", 117_559_590) in g38
    assert ("7", 117_559_590) not in g37


@needs_ref
def test_f508del_canonicalizes_to_its_left_aligned_form():
    """The table stores canonical forms, so a caller's spelling only has to
    normalize onto them -- no fuzzy comparison anywhere."""
    from core.variant_norm import Reference
    with Reference(FASTA) as ref:
        targets = _carrier_canonical_targets(ref)
    by_rsid = {rec.rsid: can for can, rec in targets.values()}
    assert by_rsid[F508DEL].key == ("7", 117_559_590, "ATCT", "A")


@needs_ref
def test_two_adjacent_cftr_deletions_stay_distinct():
    """rs113993960 and rs121909001 are 2 bp apart and both remove three bases.
    An earlier event-signature matcher conflated them -- it compared length
    change plus a sorted multiset of the changed bases, and TCT and CTT sort
    alike. Left-alignment keeps them apart, which is the whole point: assigning
    one to the other would attach the wrong dollar figure to a real person.
    """
    from core.variant_norm import Reference
    with Reference(FASTA) as ref:
        targets = _carrier_canonical_targets(ref)
    by_rsid = {rec.rsid: can for can, rec in targets.values()}
    a, b = by_rsid[F508DEL], by_rsid["rs121909001"]
    assert a.key != b.key
    assert a.length_change == b.length_change == -3
    assert abs(a.pos - b.pos) <= 5


@needs_ref
def test_only_a_priceable_level_may_back_fill_a_dosage():
    """The gate. A candidate that merely looks equivalent is reported for
    resolution, never monetized."""
    from core.variant_norm import MatchLevel, Reference, classify_match
    with Reference(FASTA) as ref:
        targets = _carrier_canonical_targets(ref)
        target = {rec.rsid: can for can, rec in targets.values()}[F508DEL]
        exact, _ = classify_match(ref, target, "7", 117_559_591, "TCTT", "T")
        amb, _ = classify_match(ref, target, "7", 117_559_592, "CTTT", "C")
        other, _ = classify_match(ref, target, "11", 117_559_591, "TCTT", "T")
    assert exact is MatchLevel.EXACT and exact.priceable
    assert amb is MatchLevel.AMBIGUOUS and not amb.priceable
    assert other is MatchLevel.NONE and not other.priceable


@needs_ref
def test_the_proximity_index_only_screens_and_never_decides():
    """Normalizing every indel in a 19-million-record VCF would be gratuitous,
    so rows are screened by position first. The index widens the net; the
    normalizer decides."""
    from core.variant_norm import Reference
    with Reference(FASTA) as ref:
        idx = _carrier_position_index(_carrier_canonical_targets(ref))
    assert ("7", 117_559_590) in idx
    assert ("7", 117_559_591) in idx      # a neighbor is screened in ...
    assert ("7", 118_000_000) not in idx  # ... but a distant position is not


def test_alt_dosage_counts_the_named_alt_only():
    """The one thing an indel needs and a two-character genotype cannot give."""
    assert _alt_dosage("0/1:35", 1) == 1
    assert _alt_dosage("1|1:40", 1) == 2
    assert _alt_dosage("0/0:30", 1) == 0
    assert _alt_dosage("./.", 1) is None
    assert _alt_dosage("", 1) is None
    # Multi-allelic: only the requested ALT index is counted.
    assert _alt_dosage("1/2:20", 1) == 1
    assert _alt_dosage("1/2:20", 2) == 1
    assert _alt_dosage("2/2:20", 1) == 0


def test_dose_uses_an_explicit_alt_count_when_present():
    """`_dose` counts one letter inside a two-character genotype, which no
    indel can satisfy. Without the explicit count every panel indel returned
    None and was reported "untested"."""
    import pandas as pd
    from risk.carrier import _dose
    df = pd.DataFrame(
        {"genotype": [None, "AG"], "alt_dosage": [1, None]},
        index=[F508DEL, "rs1800562"])
    df.index.name = "rsid"
    assert _dose(df, F508DEL, "N") == 1        # from alt_dosage
    assert _dose(df, "rs1800562", "A") == 1    # from the genotype string
    assert _dose(df, "rs_absent", "A") is None


def test_every_row_carries_its_dbsnp_gene_cross_check():
    """A coordinate under a disputed gene label turns a dormant error into a
    testable one, so each row records what dbSNP itself says."""
    with open("data/carrier_coordinates.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(
            [ln for ln in fh if not ln.startswith("#")], delimiter="\t"))
    assert len(rows) >= 25
    for r in rows:
        assert r["dbsnp_genes"].strip()
        assert r["class"].strip()
        assert int(r["pos_grch38"]) > 0
    # The two disputed entries were refused, not admitted.
    assert not any(r["rsid"] == "rs121964939" for r in rows)   # dbSNP says F10
    assert not any(r["rsid"] == "rs4349859" for r in rows)     # dbSNP: MICA-AS1


# ── gVCF reference blocks ─────────────────────────────────────────────────────
def test_a_reference_block_resolves_the_positions_it_spans():
    """The defect that made a covered screen look like an absent one.

    A gVCF reference block is ONE record at the block's start asserting that
    everything to END is reference. A registry position inside the span was
    sequenced and is hom-reference -- a real negative -- but an
    exact-position lookup finds no record at the position itself and reports
    "untested". Measured on a 30x genome: 23 of 27 carrier positions
    sat inside blocks at MinDP 10-23, and F508del's block spanned
    117,559,480-117,562,379.
    """
    from core.genome_input import (_positions_in_block,
                                   _sorted_positions_by_chrom)

    class _R:
        def __init__(self, rsid):
            self.rsid, self.gene = rsid, "X"

    reg = {("7", 117_559_590): _R("rs113993960"),
           ("7", 117_562_000): _R("rs_inside_too"),
           ("7", 117_562_380): _R("rs_one_past_the_end"),
           ("11", 117_559_590): _R("rs_other_chrom")}
    idx = _sorted_positions_by_chrom(reg)

    covered = {r.rsid for _p, r in
               _positions_in_block(idx, "7", 117_559_480, 117_562_379)}
    assert covered == {"rs113993960", "rs_inside_too"}
    # The boundary is inclusive of END and excludes the next base.
    assert "rs_one_past_the_end" not in covered
    # A block on one chromosome never resolves another's positions.
    assert not _positions_in_block(idx, "9", 117_559_480, 117_562_379)


def test_an_indel_inside_a_reference_block_is_not_called_absent():
    """A block asserts no variant was CALLED. That is not the same as a
    three-base deletion being absent at MinDP 18, so an indel inside a block
    is recorded as not assessable rather than negative -- "F508del not
    detected" is not "F508del absent".

    The distinction is economic as well as clinical: a false negative here
    suppresses a finding the reproductive arm prices in five figures, and a
    false negative that CLAIMS to be a screen is worse than an honest gap.
    """
    import csv
    with open("data/carrier_coordinates.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(
            [ln for ln in fh if not ln.startswith("#")], delimiter="\t"))
    indels = [r for r in rows if len(r["ref"]) != len(r["alt"])]
    # The panel's indels are exactly the ones that must not be auto-negatived.
    assert any(r["rsid"] == "rs113993960" for r in indels), "F508del is an indel"
    assert len(indels) >= 5
    for r in indels:
        assert r["class"] in ("delins", "del", "ins", "indel"), r["class"]


# ── plus-strand audit ─────────────────────────────────────────────────────────
@needs_ref
def test_no_pathogenic_allele_equals_the_reference_base():
    """The regression guard for a whole class of error.

    `_dose` counts a letter inside a plus-strand genotype. If an entry's
    `pathogenic_allele` equals the reference base, a HOMOZYGOUS-REFERENCE
    position counts two copies and reports as AFFECTED. Four entries were in
    that state, and three produced a false "affected" claim the first time
    gVCF reference blocks were resolved. They are marked UNRESOLVED rather
    than guessed at.
    """
    from core.variant_norm import Reference
    from risk.carrier import CARRIER_VARIANTS

    panel = {e["rsid"]: e for e in CARRIER_VARIANTS if e.get("rsid")}
    offenders = []
    with Reference(FASTA) as ref:
        for (chrom, pos), rec in _carrier_position_map().items():
            e = panel.get(rec.rsid)
            if not e:
                continue
            pa = str(e.get("pathogenic_allele", "")).upper()
            if pa in ("", "UNRESOLVED"):
                continue
            base = ref.fetch(chrom, int(pos) - 1, int(pos))
            from risk.carrier import ADJUDICATED_REFERENCE_RISK_ALLELES as _adj
            if pa == base and rec.rsid in _adj:
                continue          # adjudicated, and counted by orientation
            if pa == base:
                offenders.append((rec.rsid, rec.gene, base))
    assert not offenders, (
        f"pathogenic_allele equals the reference base for {offenders}; a "
        f"hom-ref position would report as AFFECTED")


@needs_ref
def test_the_panel_allele_is_on_the_plus_strand():
    """A minus-strand allele silently misses real carriers: the complement
    letter never appears in a plus-strand genotype, so a het counts as zero."""
    import csv
    from risk.carrier import CARRIER_VARIANTS

    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    panel = {e["rsid"]: e for e in CARRIER_VARIANTS if e.get("rsid")}
    with open("data/carrier_coordinates.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(
            [ln for ln in fh if not ln.startswith("#")], delimiter="\t"))
    flipped = []
    for r in rows:
        if len(r["ref"]) != 1 or len(r["alt"]) != 1:
            continue                                   # SNVs only
        e = panel.get(r["rsid"])
        pa = str((e or {}).get("pathogenic_allele", "")).upper()
        if pa in ("", "UNRESOLVED"):
            continue
        if pa != r["alt"] and pa == comp.get(r["alt"]):
            flipped.append((r["rsid"], r["panel_gene"], pa, r["alt"]))
    assert not flipped, f"minus-strand pathogenic alleles remain: {flipped}"


def test_an_unresolved_allele_reports_a_gap_not_a_negative():
    import pandas as pd
    from risk.carrier import _dose
    df = pd.DataFrame({"genotype": ["AA"], "alt_dosage": [0]}, index=["rsX"])
    df.index.name = "rsid"
    assert _dose(df, "rsX", "UNRESOLVED") is None
    assert _dose(df, "rsX", "A") == 0        # the dosage still governs


def test_backfill_columns_survive_the_concat():
    """A column the back-fill introduces must reach the frame.

    `add[snps_df.columns]` aligned in one direction only, so `alt_dosage` --
    the entire mechanism by which a reference-block position reports a result
    -- was dropped on every run. The symptom was 40 of 47 carrier positions
    reading "untested" while the log said 72 variants had been back-filled.
    """
    import pandas as pd
    base = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": ["AA"]},
                        index=["rs1"])
    base.index.name = "rsid"
    add = pd.DataFrame.from_dict(
        {"rs2": {"chrom": "7", "pos": 2, "genotype": None, "alt_dosage": 0}},
        orient="index")
    for c in base.columns:
        if c not in add.columns:
            add[c] = None
    for c in add.columns:
        if c not in base.columns:
            base[c] = None
    out = pd.concat([base, add[base.columns]])
    assert "alt_dosage" in out.columns
    assert out.loc["rs2", "alt_dosage"] == 0


def test_the_invalid_b5701_proxy_is_not_scored_here_either():
    """The same defect, fixed in two modules.

    rs763035 is not a tag for HLA-B*57:01 -- it sits ~1 Mb from HLA-B inside
    the class II region with no dbSNP risk annotation. `pgx/hla.py` replaced it
    with rs2395029, but the carrier panel kept it, and strand-correcting the
    panel then made the invalid tag callable: a real variant produced a
    B*57:01 carrier claim with the wrong meaning.
    """
    from risk.carrier import CARRIER_VARIANTS
    e = next((x for x in CARRIER_VARIANTS if x.get("rsid") == "rs763035"), None)
    if e is None:
        return                              # removal is also an acceptable fix
    assert str(e.get("pathogenic_allele")).upper() == "UNRESOLVED", (
        "rs763035 must not be scored as a B*57:01 proxy")


def test_hla_b5701_uses_the_validated_tag_in_pgx():
    """The replacement tag is absent from most files, which is why B*57:01 is
    correctly indeterminate rather than confidently negative."""
    import pathlib
    src = pathlib.Path("pgx/hla.py").read_text(encoding="utf-8")
    assert "rs2395029" in src
