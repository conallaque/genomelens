# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""mtDNA under block compression, oriented against the rCRS.

THE REFERENCE SEQUENCE IS THE TRAP. The revised Cambridge Reference Sequence
is itself a haplogroup-H mitochondrion, and H sits deep inside R. At five of
the eleven validated positions on this panel the rCRS therefore carries the
DERIVED allele, not the ancestral one. "Reference" and "ancestral" are not
synonyms here, and treating them as such would mark every block-resolved
marker ancestral and collapse sparse mitochondrial data toward H.

A reference block can only ever mean "this sample carries the rCRS base", so
the fixtures below write a block ONLY where the sample's base equals the rCRS
base. Anything else would be a fixture asserting two contradictory things.
"""
from __future__ import annotations

import pandas as pd
import pytest

import ancestry.mt_haplogroup as M
from core import mt_reference as R
from core.rsid_coordinates import lookup


def _frames(sample: dict[int, str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """sample: rCRS position -> the base this mitochondrion actually carries."""
    array_rows, wgs_rows = [], []
    for m in M.MTDNA_MARKERS:
        pos = m["pos"]
        base = sample.get(pos)
        if base is None:
            continue
        ref = R.reference_base(pos)
        is_ref = ref is not None and base == ref
        rid = f"mt_{pos}"
        array_rows.append({"rsid": rid, "chrom": "MT", "pos": pos, "genotype": base,
                           "alt_dosage": 0 if is_ref else 1,
                           "source": "array", "depth": 40})
        wgs_rows.append({"rsid": rid, "chrom": "MT", "pos": pos,
                         "genotype": None if is_ref else base,
                         "alt_dosage": 0 if is_ref else 1,
                         "source": "wgs_refblock" if is_ref else "explicit",
                         "depth": 40})
    f = lambda r: pd.DataFrame(r).set_index("rsid")
    return f(array_rows), f(wgs_rows)


def _all_reference() -> dict[int, str]:
    return {m["pos"]: R.reference_base(m["pos"]) for m in M.MTDNA_MARKERS
            if R.reference_base(m["pos"])}


# ── the registry itself ──────────────────────────────────────────────────────

def test_registry_is_present_and_sourced_to_the_rcrs() -> None:
    cov = R.coverage()
    assert cov["accession"] == "NC_012920.1"
    assert cov["validated"] >= 10


def test_the_rcrs_carries_derived_alleles_and_the_registry_knows_it() -> None:
    """The whole reason this registry exists. If every validated position
    carried the ancestral allele, "reference means ancestral" would have been
    a harmless shortcut and nothing here would be load-bearing."""
    cov = R.coverage()
    assert cov["rcrs_carries_derived"] > 0, (
        "no position where the rCRS carries the derived allele, so this "
        "test cannot detect the inversion it exists to guard"
    )


def test_a_position_outside_the_registry_is_unoriented_not_ancestral() -> None:
    state, base = R.orient(99_999, "G", "A")
    assert state == R.UNORIENTED and base is None


def test_a_marker_the_reference_contradicts_is_refused() -> None:
    """Four markers declare an ancestral/derived pair that the rCRS base
    matches neither of -- A4216G sits where the rCRS carries T. Voting from
    one would be a confident call built on a contradiction."""
    contradicted = [r for r in R._load().values() if not r.is_validated]
    assert contradicted, "no contradicted markers left to exercise this guard"
    for rec in contradicted:
        state, base = R.orient(rec.pos, rec.declared_derived, rec.declared_ancestral)
        assert state == R.UNORIENTED and base is None, (
            f"position {rec.pos} was oriented despite {rec.notes}"
        )


# ── equivalence ──────────────────────────────────────────────────────────────

@pytest.mark.parametrize("label,mutate", [
    ("all-rCRS", {}),
    ("derived at 10398", {10398: "G"}),
])
def test_array_and_block_compressed_mtdna_agree(label, mutate) -> None:
    sample = {**_all_reference(), **mutate}
    array, wgs = _frames(sample)
    n_blocks = int((wgs["source"] == "wgs_refblock").sum())
    assert n_blocks >= 9, f"{label}: fixture is not block-compressed"
    a = M.analyze_mt_haplogroup(array)
    w = M.analyze_mt_haplogroup(wgs)
    assert (w["haplogroup"], w["confidence"]) == (a["haplogroup"], a["confidence"])
    assert w["n_markers_derived"] == a["n_markers_derived"]


def test_an_all_reference_mitochondrion_is_haplogroup_h() -> None:
    """Not a tautology worth skipping: it is the sanity check that the
    orientation runs the right way round. The rCRS is an H sequence, so a
    sample matching it everywhere must come back H -- if "reference" were
    being read as "ancestral", this would come back as a root lineage."""
    _array, wgs = _frames(_all_reference())
    assert M.analyze_mt_haplogroup(wgs)["haplogroup"] == "H"


def test_absence_without_a_block_is_not_the_reference_allele() -> None:
    """A file that simply lacks a marker must not have the rCRS allele
    imputed into it -- that is how sparse data collapses to H.

    Measured as the matched-marker count rather than the confidence band:
    confidence is the module's own policy about how many derived markers it
    wants, whereas the count is the thing imputation would inflate.
    """
    array, _wgs = _frames(_all_reference())
    full = M.analyze_mt_haplogroup(array)
    sparse = M.analyze_mt_haplogroup(array.iloc[:2].copy())
    assert full["n_markers_matched"] >= 10          # non-vacuity
    assert sparse["n_markers_matched"] == 2, (
        f"a 2-row file matched {sparse['n_markers_matched']} markers; the "
        f"missing ones were imputed rather than left unresolved"
    )


def test_a_block_only_asserts_the_position_it_covers() -> None:
    _array, wgs = _frames(_all_reference())
    stripped = wgs[wgs["source"] != "wgs_refblock"].copy()
    marker = M.MTDNA_MARKERS[0]
    assert M._find_marker(stripped, marker) is None


def test_orientation_is_by_position_never_by_rsid() -> None:
    """A row's rsID label is not evidence about which locus it describes:
    8 of 10 mapped rsIDs in this table are placed elsewhere by dbSNP."""
    marker = next(m for m in M.MTDNA_MARKERS if R.reference_base(m["pos"]))
    frame = pd.DataFrame([{"rsid": "rs_TOTALLY_WRONG_LABEL", "chrom": "MT",
                           "pos": marker["pos"], "genotype": None, "alt_dosage": 0,
                           "source": "wgs_refblock", "depth": 40}]).set_index("rsid")
    hit = M._find_marker(frame, marker)
    assert hit is not None, "a covering block was ignored because of its label"
    assert hit["genotype"] == R.reference_base(marker["pos"]) * 2


# ── the marker-table defect this trace uncovered ─────────────────────────────

def _rsid_disagreements() -> list[str]:
    bad = []
    for m in M.MTDNA_MARKERS:
        for rsid in (m.get("rsids") or []):
            coord = lookup(rsid)
            if coord is None:
                bad.append(f"{m['name']}/{rsid}: unmapped")
            elif str(coord.chrom).strip().upper() not in ("MT", "M"):
                bad.append(f"{m['name']}/{rsid}: on chromosome {coord.chrom}")
            elif int(coord.pos) != int(m["pos"]):
                bad.append(f"{m['name']}/{rsid}: registry says rCRS {coord.pos}")
    return sorted(bad)


def test_the_marker_table_defects_are_pinned_and_cannot_grow() -> None:
    """Two pre-existing defects, pinned so neither widens while they wait to
    be corrected against PhyloTree/MITOMAP: rsIDs that dbSNP places at other
    loci, and four markers whose declared alleles the rCRS contradicts."""
    assert len(_rsid_disagreements()) <= 11, (
        "new mtDNA rsID/position disagreements:\n  "
        + "\n  ".join(_rsid_disagreements()))
    assert R.coverage()["unvalidated"] <= 4, (
        "new markers whose declared alleles the rCRS contradicts")


# ── row PRODUCTION, not just row interpretation ──────────────────────────────
#
# Every test above hands `analyze_mt_haplogroup` a frame this file built, with
# a row already present for all 20 markers. That proves array and block-
# compressed input agree GIVEN the rows, and cannot detect a failure to
# produce them. The tests below drive a real gVCF through the real ingestion
# path instead, which is where the rows actually come from.

import subprocess
import textwrap

_LENS38 = {"1": 248956422, "2": 242193529, "3": 198295559,
           "7": 159345973, "X": 156040895}


def _write_gvcf(path, muts):
    """A realistic 30x-style chrM gVCF: ID=. on every record, explicit records
    only where the sample differs from the rCRS, real END= reference blocks
    over everything else, and mixed chrM / MT contig spellings."""
    lines = ["##fileformat=VCFv4.2", "##reference=file:///ref/GRCh38.fa"]
    lines += [f"##contig=<ID=chr{c},length={n}>" for c, n in _LENS38.items()]
    lines += ["##contig=<ID=chrM,length=16569>",
              '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
              '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
              '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"]
    rows, cur, i = [], 1, 0
    for pos in sorted(muts):
        name = "chrM" if i % 2 == 0 else "MT"
        if cur <= pos - 1:
            rows.append((name, cur, ".", "N", ".", ".", "PASS",
                         f"END={pos - 1}", "GT:DP", "0:2150"))
            i += 1
        rows.append(("chrM" if i % 2 == 0 else "MT", pos, ".",
                     R.lookup(pos).ref_base, muts[pos], "5000", "PASS", ".",
                     "GT:DP", "1:2200"))
        i += 1
        cur = pos + 1
    if cur <= 16569:
        rows.append(("chrM" if i % 2 == 0 else "MT", cur, ".", "N", ".", ".",
                     "PASS", "END=16569", "GT:DP", "0:2100"))
    lines += ["\t".join(str(x) for x in r) for r in rows]
    path.write_text("\n".join(lines) + "\n")


def _ingest(path):
    """The real path: analyze.parse_dna_file -> enrich_and_profile_vcf."""
    import analyze
    from core import genome_input as gi
    _orig, analyze.log = analyze.log, lambda *a, **k: None
    try:
        df = analyze.parse_dna_file(str(path))
        build = gi.detect_build_from_vcf_header(str(path))
        df, profile = gi.enrich_and_profile_vcf(df, str(path), build,
                                                log=lambda *a, **k: None)
    finally:
        analyze.log = _orig
    return df, profile


def test_a_real_gvcf_reaches_this_module_with_mitochondrial_rows(tmp_path):
    """Non-vacuity guard for the test below: ingestion must produce SOMETHING
    mitochondrial, or the coverage assertion would pass for the wrong reason."""
    vcf = tmp_path / "chrM.g.vcf"
    _write_gvcf(vcf, {})
    df, _profile = _ingest(vcf)
    assert int(df["chrom"].map(M._is_mito).sum()) > 0, (
        "no mitochondrial row survived ingestion at all")


def test_marker_panel_coverage_through_real_ingestion_is_pinned(tmp_path):
    """HOW MANY DEFINING POSITIONS SURVIVE INGESTION.

    This is the seam the hand-built fixtures cannot see. `enrich_and_profile_vcf`
    materializes rows only at positions in the curated coordinate registry
    (`_registry_position_map`), and that registry is a CLINICAL panel: on
    GRCh38 it carries 15 mitochondrial positions, of which only 10398, 10463,
    13708 and 14766 are haplogroup-defining. 7028 (H) and 12308 (U) are not
    among them, so on a 30x whole genome those markers reach this module as
    "no data" even though the gVCF covers them at ~2000x.

    Pinned, not asserted-good: this number should GO UP when the ingestion gap
    is closed, and this test is what will notice.
    """
    vcf = tmp_path / "chrM.g.vcf"
    _write_gvcf(vcf, {})
    df, _profile = _ingest(vcf)
    mt_df = df[df["chrom"].map(M._is_mito)]
    panel = {m["pos"] for m in M.MTDNA_MARKERS}
    covered = sorted(set(mt_df["pos"].astype(int)) & panel)
    assert covered == [489, 4580, 4917, 6221, 7028, 8994, 10398, 10400,
                       10463, 11251, 12308, 12705, 13368, 13708, 14766,
                       14905, 15607, 15928, 16223], (
        f"marker-panel coverage through real ingestion changed: {covered}. "
        f"If it grew, the ingestion gap is being fixed — update this list. "
        f"If it shrank, mtDNA calling just lost further ground on WGS.")
    assert len(covered) < len(panel), (
        "coverage is complete; this test and the WGS caveat can be retired")


def test_an_all_reference_genome_through_real_ingestion_flags_under_resolution(
        tmp_path):
    """THE USER-VISIBLE FAILURE. The rCRS is a haplogroup-H mitochondrion, so
    an all-reference chrM IS haplogroup H, and the chip-shaped equivalent calls
    it H. Through real ingestion the marker at 7028 never materializes, so the
    walk halts at HV. That truncation is forced by missing data and the result
    must say so rather than presenting HV as the answer."""
    vcf = tmp_path / "chrM.g.vcf"
    _write_gvcf(vcf, {})
    df, _profile = _ingest(vcf)
    r = M.analyze_mt_haplogroup(df)
    # THE GAP IS CLOSED. 7028 now materializes, so H is tested rather than
    # inferred and the walk no longer halts at HV.
    # H, but at MODERATE -- this assertion previously said "high", which
    # pinned an overclaim I had introduced. Of the four derived markers on a
    # reference-matching genome only T7028C defines H; C12705T, T14766C and
    # T16223C define R and HV, confirming the lineage without discriminating
    # the terminal node. The rCRS is itself an H mitochondrion, so those
    # ancestral confirmations come for free, and "high" was counting them as
    # support for H.
    assert (r["haplogroup"], r["confidence"]) == ("H", "moderate"), (
        r["haplogroup"], r["confidence"])
    assert r["under_resolved"] is False
    assert r["not_tested_branches"] == []

    # The disclosure machinery must still fire when a marker really is
    # absent, or closing the ingestion gap would have quietly retired the
    # guard instead of satisfying it. Drop the H-defining row only.
    without_h = df[~((df["chrom"].map(M._is_mito))
                     & (df["pos"].astype(int) == 7028))]
    r2 = M.analyze_mt_haplogroup(without_h)
    assert r2["under_resolved"] is True, (
        f"called {r2['haplogroup']} from {r2['n_markers_matched']} markers "
        f"with no disclosure that H was never tested")
    assert "H" in {c["haplogroup"] for c in r2["not_tested_branches"]}
    assert r2["confidence"] != "high"


def test_the_no_data_message_does_not_blame_the_chip_on_wgs():
    """GRCh37 back-fill carries zero mitochondrial positions, so a GRCh37 WGS
    reaches this module with nothing. Telling that user "most autosomal arrays
    include few or no mtDNA markers" blames an assay they did not run."""
    from core import assay as A
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    empty.index.name = "rsid"
    A.stamp(empty, A.WGS)
    msg = M.analyze_mt_haplogroup(empty)["message"]
    assert "chip" not in msg.lower() and "array" not in msg.lower(), msg
    assert "whole-genome" in msg.lower() or "ingestion" in msg.lower()


def test_the_rendered_mtdna_section_does_not_call_a_30x_run_a_chip(tmp_path):
    """The analysis module learned the assay; the renderer had not.

    `build_mtdna_html` re-stated the limitation in its own words -- "No
    mitochondrial-DNA SNPs were detected on this chip", "N mtDNA SNPs
    available on this chip", "calls from autosomal-chip data are
    approximate" -- so the assay-aware message built in the module never
    reached the page. Where the constraint is really the 20-marker panel
    it is now attributed to the panel, which is true on either assay.
    """
    import report.renderers as R

    array, wgs = _frames(_all_reference())
    wgs_html = R.build_mtdna_html(M.analyze_mt_haplogroup(wgs))

    offenders = [ln.strip() for ln in wgs_html.split("\n")
                 if "chip" in ln.lower() and "23andMe" not in ln]
    assert not offenders, offenders
    assert "panel" in wgs_html.lower()

    # and the array path must still read naturally
    R.build_mtdna_html(M.analyze_mt_haplogroup(array))


def _variant_only_vcf(path, records=(("chrM", 3010, "G", "A"),)):
    """A 30x-style callset with NO reference blocks -- the shape a plain
    variant caller emits, as opposed to a gVCF."""
    lines = ["##fileformat=VCFv4.2", "##reference=file:///ref/GRCh38.fa",
             "##contig=<ID=chrM,length=16569>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"]
    for c, p, r, a in records:
        lines.append(f"{c}\t{p}\t.\t{r}\t{a}\t100\tPASS\t.\tGT:DP\t1:2100")
    path.write_text("\n".join(lines) + "\n")
    return path


def test_a_variant_only_callset_reports_untested_not_unknown(tmp_path):
    """"Unknown" reads as a result; this input cannot produce one.

    Materializing markers from reference blocks fixed the gVCF case. A
    plain variant-only callset has no blocks, so a marker at the rCRS
    base yields no row and is indistinguishable from a marker that was
    never covered. `core/callable_regions.py` is explicit that reading
    absence as reference requires an opt-in mask, "because 'this locus is
    confidently reference' is a claim the producer has to make, not one
    the pipeline may assume".

    So the honest output is that the lineage was not callable, with the
    cause named and the remedy stated -- not a haplogroup of Unknown
    sitting beside a confidence badge.
    """
    df, _profile = _ingest(_variant_only_vcf(tmp_path / "vo.vcf"))
    r = M.analyze_mt_haplogroup(df)

    assert r["not_callable_reason"] == "variant_only_callset"
    assert r["status"] == "no_data"          # routes to the explanatory panel
    assert "not callable from this input" in r["message"]
    assert "reference blocks" in r["message"]
    assert "not of the sequencing" in r["message"] or \
           "property of the callset" in r["message"]
    # it must not blame the assay the user did run
    assert "on this chip" not in r["message"]

    # and the gVCF path must be untouched by this branch
    _array, wgs = _frames(_all_reference())
    good = M.analyze_mt_haplogroup(wgs)
    assert good["haplogroup"] == "H"
    assert good.get("not_callable_reason") is None
