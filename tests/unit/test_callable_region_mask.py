# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External callable-region mask: what it may and may not conclude.

The mask exists to let an absent row mean "confidently reference" when a
producer has vouched for the region -- and to do that WITHOUT weakening the
rule that absence is otherwise not evidence. These tests pin both halves.
"""

import pandas as pd
import pytest

from core.callable_regions import CallableRegionMask
import core.locus_resolution as lr


MASK = CallableRegionMask.from_intervals(
    [("1", 1000, 2000)], name="test mask", assembly="GRCh38")


class _Entry:
    def __init__(self, chrom, pos, ref, alt=None):
        self.chrom, self.pos, self.ref, self.alt = chrom, pos, ref, alt


class _Registry:
    """Minimal stand-in so these tests do not depend on curated content."""

    def __init__(self, entries):
        self._e = entries

    def get(self, rsid):
        return self._e.get(rsid)


REG = _Registry({
    "rs_inside":  _Entry("1", 1500, "A", "G"),
    "rs_outside": _Entry("1", 5000, "C", "T"),
    "rs_indel":   _Entry("1", 1600, "ATTG", "A"),
    "rs_ins":     _Entry("1", 1700, "", "C"),
    "rs_otherchrom": _Entry("7", 1500, "G", "A"),
    "rs_lowedge": _Entry("1", 1000, "A", "G"),
    "rs_firstin": _Entry("1", 1001, "A", "G"),
    "rs_lastin":  _Entry("1", 2000, "A", "G"),
    "rs_firstout": _Entry("1", 2001, "A", "G"),
})


def _wgs_frame(rows=(), build="grch38"):
    """A WGS frame. Empty means 'no row for anything', the case under test.

    The build is declared because the mask backfill now requires it: the
    coordinate registry is GRCh38-only, so a mask lookup on any other build
    would be reading a GRCh38 position out of a genome that does not use
    it. These tests are about GRCh38 behavior, so they say so. A frame with
    no declared build is refused, which is covered in
    tests/unit/test_mask_build_gate.py.
    """
    df = pd.DataFrame(list(rows),
                      columns=["rsid", "chrom", "pos", "genotype", "source"])
    df = df.set_index("rsid")
    df.attrs["build"] = build
    return df


# ── the four required cases ──────────────────────────────────────────────

def test_absent_inside_mask_is_confident_reference():
    obs = lr.resolve_locus(_wgs_frame(), "rs_inside", registry=REG,
                           region_mask=MASK)
    assert obs.state == lr.MASK_CONFIDENT_HOM_REF
    assert obs.source_state == lr.SRC_CONFIDENT_REF
    assert obs.genotype == "AA", "hom-ref allele string comes from the registry ref"
    assert obs.dosage == 0


def test_absent_outside_mask_is_outside_scope_not_reference():
    obs = lr.resolve_locus(_wgs_frame(), "rs_outside", registry=REG,
                           region_mask=MASK)
    assert obs.state == lr.OUTSIDE_MASK
    assert obs.source_state == lr.SRC_OUTSIDE_SCOPE
    assert obs.genotype is None, "outside-scope must never carry a genotype"


def test_present_inside_mask_uses_the_explicit_record():
    """A mask is consulted only where there is no row; it cannot override one."""
    df = _wgs_frame([("rs_inside", "1", 1500, "AG", "wgs")])
    obs = lr.resolve_locus(df, "rs_inside", registry=REG, region_mask=MASK)
    assert obs.source_state == lr.SRC_EXPLICIT
    assert obs.genotype == "AG"


def test_present_outside_mask_still_uses_the_explicit_record():
    df = _wgs_frame([("rs_outside", "1", 5000, "CT", "wgs")])
    obs = lr.resolve_locus(df, "rs_outside", registry=REG, region_mask=MASK)
    assert obs.source_state == lr.SRC_EXPLICIT
    assert obs.genotype == "CT"


# ── the regression that protects ordinary runs ───────────────────────────

@pytest.mark.parametrize("rsid", ["rs_inside", "rs_outside", "rs_indel"])
def test_without_a_mask_behaviour_is_unchanged(rsid):
    """Production ingestion must not acquire confident-reference calls."""
    obs = lr.resolve_locus(_wgs_frame(), rsid, registry=REG)
    assert obs.state == lr.MISSING
    assert obs.source_state == lr.SRC_UNRESOLVED
    assert obs.genotype is None


def test_mask_cannot_be_acquired_implicitly():
    """The parameter defaults to None; no module-level default may exist."""
    import inspect
    sig = inspect.signature(lr.resolve_locus)
    assert sig.parameters["region_mask"].default is None


# ── what the mask must refuse ────────────────────────────────────────────

def test_mask_does_not_exclude_an_indel():
    """An absent row inside a confident region does not exclude an indel,
    exactly as a reference block does not."""
    obs = lr.resolve_locus(_wgs_frame(), "rs_indel", registry=REG,
                           region_mask=MASK)
    assert obs.state == lr.NO_CALL
    assert obs.source_state != lr.SRC_CONFIDENT_REF


def test_chromosome_the_mask_does_not_describe_is_silence_not_scope():
    """Absent from a chromosome the mask never covered is UNRESOLVED, not
    OUTSIDE_TRUTH_SCOPE -- the mask made no claim either way."""
    obs = lr.resolve_locus(_wgs_frame(), "rs_otherchrom", registry=REG,
                           region_mask=MASK)
    assert obs.state == lr.MISSING
    assert obs.source_state == lr.SRC_UNRESOLVED


# ── BED coordinate convention, at the edges ──────────────────────────────

@pytest.mark.parametrize("rsid,expected", [
    ("rs_lowedge",  lr.OUTSIDE_MASK),           # 1-based 1000 -> 0-based 999
    ("rs_firstin",  lr.MASK_CONFIDENT_HOM_REF), # first covered base
    ("rs_lastin",   lr.MASK_CONFIDENT_HOM_REF), # last covered base
    ("rs_firstout", lr.OUTSIDE_MASK),           # first base past the end
])
def test_half_open_bed_boundaries(rsid, expected):
    obs = lr.resolve_locus(_wgs_frame(), rsid, registry=REG, region_mask=MASK)
    assert obs.state == expected


def test_bed_parsing_matches_interval_construction(tmp_path):
    bed = tmp_path / "m.bed"
    bed.write_text("track name=x\n#c\nchr1\t1000\t2000\n")
    from_bed = CallableRegionMask.from_bed(bed, name="f", assembly="GRCh38")
    for pos in (1000, 1001, 2000, 2001):
        assert from_bed.covers("1", pos) == MASK.covers("1", pos)


def test_states_stay_distinct():
    """Collapsing any of these into one generic missing state is the defect."""
    distinct = {lr.SRC_EXPLICIT, lr.SRC_REFBLOCK, lr.SRC_CONFIDENT_REF,
                lr.SRC_OUTSIDE_SCOPE, lr.SRC_NOT_ASSAYED, lr.SRC_UNRESOLVED,
                lr.SRC_NO_CALL}
    assert len(distinct) == 7
    assert all(s in lr.SOURCE_STATES for s in distinct)


# ── indel inference is a separate, opt-in guarantee ──────────────────────

INDEL_MASK = CallableRegionMask.from_intervals(
    [("1", 1000, 2000)], name="benchmark mask", assembly="GRCh38",
    vouches_for_indels=True)


@pytest.mark.parametrize("rsid,vclass", [("rs_indel", "deletion"),
                                         ("rs_ins", "insertion")])
def test_indel_absent_inside_vouching_mask_is_confident_reference(rsid, vclass):
    obs = lr.resolve_locus(_wgs_frame(), rsid, registry=REG,
                           region_mask=INDEL_MASK)
    assert obs.state == lr.MASK_CONFIDENT_HOM_REF
    assert obs.source_state == lr.SRC_CONFIDENT_REF
    assert obs.dosage == 0, "evidence is carried by dosage for a length change"
    assert obs.genotype is None, \
        "an allele string cannot spell a length change and must not be invented"
    assert obs.detail["variant_class"] == vclass


@pytest.mark.parametrize("rsid", ["rs_indel", "rs_ins"])
def test_indel_absent_inside_non_vouching_mask_is_not_reference(rsid):
    obs = lr.resolve_locus(_wgs_frame(), rsid, registry=REG, region_mask=MASK)
    assert obs.source_state != lr.SRC_CONFIDENT_REF
    assert obs.dosage != 0 or obs.state == lr.NO_CALL


@pytest.mark.parametrize("mask", [MASK, INDEL_MASK])
def test_indel_outside_mask_is_outside_scope_whatever_it_vouches_for(mask):
    """Vouching for indels extends the guarantee's SUBJECT, not its RANGE."""
    reg = _Registry({"rs_far": _Entry("1", 9000, "ATTG", "A")})
    obs = lr.resolve_locus(_wgs_frame(), "rs_far", registry=reg,
                           region_mask=mask)
    assert obs.state == lr.OUTSIDE_MASK


def test_explicit_indel_record_beats_region_inference():
    df = _wgs_frame([("rs_indel", "1", 1600, "AT", "wgs")])
    obs = lr.resolve_locus(df, "rs_indel", registry=REG,
                           region_mask=INDEL_MASK)
    assert obs.source_state == lr.SRC_EXPLICIT
    assert obs.genotype == "AT"


def test_snv_inference_is_unaffected_by_the_indel_flag():
    for mask in (MASK, INDEL_MASK):
        obs = lr.resolve_locus(_wgs_frame(), "rs_inside", registry=REG,
                               region_mask=mask)
        assert obs.state == lr.MASK_CONFIDENT_HOM_REF
        assert obs.genotype == "AA"


def test_vouching_default_is_conservative():
    """Every construction path must default to refusing indel inference.

    The two classmethods carry their own defaults, which SHADOW the dataclass
    field default -- so asserting only through a classmethod leaves the field
    default untested, and flipping it would go unnoticed. All three paths are
    pinned here for that reason.
    """
    direct = CallableRegionMask(name="d", assembly="GRCh38")
    from_iv = CallableRegionMask.from_intervals([("1", 0, 10)], name="d",
                                                assembly="GRCh38")
    for m in (direct, from_iv):
        assert m.vouches_for_indels is False
        assert m.vouches_for_snvs is True
        assert m.vouches_for("insertion") is False
        assert m.vouches_for("deletion") is False


def test_bed_construction_also_defaults_conservative(tmp_path):
    bed = tmp_path / "d.bed"
    bed.write_text("chr1\t0\t100\n")
    m = CallableRegionMask.from_bed(bed, name="d", assembly="GRCh38")
    assert m.vouches_for_indels is False


def test_a_multiallelic_substitution_is_treated_as_a_substitution():
    """Several alternates do not make a site an indel site.

    Homozygous reference is REF/REF however many alternates exist, so an
    all-substitution multiallelic locus follows SNV semantics and yields a
    spellable allele string. Routing it through the indel guarantee withheld
    156 ordinary substitutions in the HG002 run.
    """
    reg = _Registry({"rs_multi": _Entry("1", 1500, "A", "G,T")})
    obs = lr.resolve_locus(_wgs_frame(), "rs_multi", registry=reg,
                           region_mask=MASK)
    assert obs.state == lr.MASK_CONFIDENT_HOM_REF
    assert obs.genotype == "AA"


def test_a_multiallelic_site_containing_an_indel_follows_the_indel_guarantee():
    """Mixed sites keep the conservative route: one alternate that changes
    length is enough to make absence an indel claim."""
    reg = _Registry({"rs_mixed": _Entry("1", 1500, "A", "G,ATT")})
    assert lr.resolve_locus(_wgs_frame(), "rs_mixed", registry=reg,
                            region_mask=MASK).source_state != lr.SRC_CONFIDENT_REF
    assert lr.resolve_locus(_wgs_frame(), "rs_mixed", registry=reg,
                            region_mask=INDEL_MASK).state == lr.MASK_CONFIDENT_HOM_REF


def test_an_unstated_alt_is_not_read_as_a_deletion():
    """A registry row with no ALT is a substitution unless REF says otherwise;
    reading it as a deletion withholds a call the mask could make."""
    reg = _Registry({"rs_noalt": _Entry("1", 1500, "A")})
    obs = lr.resolve_locus(_wgs_frame(), "rs_noalt", registry=reg,
                           region_mask=MASK)
    assert obs.state == lr.MASK_CONFIDENT_HOM_REF


# ── rs8176719: an insertion is validated as an insertion ─────────────────

def test_rs8176719_resolves_without_weakening_the_validation_gate():
    """The ABO O-allele indel must be visible to the resolver.

    It was withheld by `validation_status != "validated"` while carrying a
    correct coordinate, because the validator expects every entry to have a
    substitutable reference base and an insertion has none. Ensembl gives
    `-/C` at GRCh38 9:133257522-133257521, which is exactly what the registry
    stores, so the entry is validated AS AN INSERTION rather than the gate
    being loosened for everything.
    """
    from core.rsid_coordinates import lookup
    from core.callable_regions import classify_registry_variant, VC_INSERTION

    c = lookup("rs8176719")
    assert c is not None, "the O-allele indel must not be invisible"
    assert (c.chrom, c.pos) == ("9", 133257521)
    assert c.ref == "" and c.alt == "C"
    assert classify_registry_variant(c.ref, c.alt) == VC_INSERTION


def test_the_validation_gate_itself_is_unchanged():
    """Anti-regression: promoting one entry must not admit unvalidated ones."""
    import csv
    from core.rsid_coordinates import REGISTRY_PATH, lookup
    with open(REGISTRY_PATH) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    unresolved = [r["rsid"] for r in rows
                  if (r.get("validation_status") or "") == "unresolved"]
    assert unresolved, "fixture check: there must still be unresolved rows"
    for rsid in unresolved:
        assert lookup(rsid) is None, f"{rsid} is unresolved but was returned"


def test_a_single_base_deletion_is_never_spelled_as_a_genotype():
    """rs80359550 (BRCA2) is stored REF='T', ALT='' -- a deletion whose REF is
    one base. Spelling a genotype from REF length alone returns "TT", which
    asserts two copies of T at a locus whose reference state is "the deletion
    is absent". A fabricated allele string on a BRCA2 locus is the worst
    available outcome, so the variant class gates the string, not the length.
    """
    reg = _Registry({"rs_del1": _Entry("1", 1500, "T", "")})
    obs = lr.resolve_locus(_wgs_frame(), "rs_del1", registry=reg,
                           region_mask=INDEL_MASK)
    assert obs.state == lr.MASK_CONFIDENT_HOM_REF
    assert obs.dosage == 0
    assert obs.genotype is None, "a deletion must not be spelled as an allele pair"


# ── build safety: a mask over an empty frame vouches for everything ──────

@pytest.mark.parametrize("build", ["grch37", "grch38", "GRCh38", " grch38 "])
def test_mask_is_allowed_on_builds_that_back_fill(build):
    from core.callable_regions import mask_is_safe_for_build
    assert mask_is_safe_for_build(build) is True


@pytest.mark.parametrize("build", ["mixed", "unknown", "", None, "hg19"])
def test_mask_is_refused_when_back_fill_would_not_run(build):
    """Back-fill only runs for known builds. Without it every curated locus is
    absent, so a mask would call all of them confidently reference at once."""
    from core.callable_regions import mask_is_safe_for_build
    assert mask_is_safe_for_build(build) is False


def _run_with_mask(tmp_path, vcf_lines):
    """The real pipeline on a one-record callset and a one-interval mask; returns (exit code, combined output)."""
    import pathlib
    import subprocess
    import sys
    root = pathlib.Path(__file__).resolve().parents[2]
    vcf = tmp_path / "t.vcf"
    vcf.write_text("\n".join(vcf_lines) + "\n")
    bed = tmp_path / "m.bed"
    bed.write_text("chr6\t1\t1000000\n")
    r = subprocess.run([sys.executable, str(root / "analyze.py"), str(vcf), "--callable-regions", str(bed), "--no-ai",
                        "--output", str(tmp_path / "out" / "report.html")],
                       capture_output=True, text=True, timeout=600, cwd=str(root))
    return r.returncode, r.stdout + r.stderr


_REC = "chr6\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1"
_COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"


def test_the_pipeline_refuses_a_mask_when_the_build_cannot_be_detected(tmp_path):
    """The behavior, not the source text: a callset whose build is unknown plus a vouching mask must stop with exit code 2 and
    say why, because with no back-fill every curated locus is absent and the mask would call all of them confidently reference."""
    code, out = _run_with_mask(tmp_path, ["##fileformat=VCFv4.2", _COLS, _REC])
    assert code == 2 and "REGION MASK REFUSED" in out and "'unknown'" in out


def test_the_refusal_is_the_build_rule_and_not_the_mask_alone(tmp_path):
    """Control: the same mask on a callset whose contig lengths identify GRCh38 is NOT refused by that rule."""
    code, out = _run_with_mask(tmp_path, ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422,assembly=GRCh38>",
                                          "##contig=<ID=chr6,length=170805979,assembly=GRCh38>", _COLS, _REC])
    assert "REGION MASK REFUSED" not in out
    # ABSENCE OF A REFUSAL IS NOT EVIDENCE THAT THE MASK BRANCH RAN: a pipeline that died before reaching it would also print no
    # refusal. The positive half is the line the branch logs only after it has built the mask and installed it.
    assert "External callability evidence:" in out, "the mask branch was never reached, so 'not refused' proves nothing"
    assert "assembly grch38" in out.lower()


# ── unreconciled records must not look like absence ──────────────────────

def _write_vcf(tmp_path, records):
    p = tmp_path / "t.vcf"
    lines = ["##fileformat=VCFv4.2",
             "##contig=<ID=chr6,length=170805979,assembly=GRCh38>",
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]
    lines += ["\t".join(r) for r in records]
    p.write_text("\n".join(lines) + "\n")
    return p


def test_a_matched_but_unreconcilable_record_becomes_no_call_not_absence(tmp_path):
    """The real rs140803 defect, reproduced.

    A record EXISTS at a curated position but cannot be converted to a
    genotype -- here an indel, as in the benchmark, where the registry stores
    REF 'TTA' and the callset spells the same event 'T'. Writing no row made
    the locus indistinguishable from one the file never mentioned, and a
    vouching region mask then reported it as confidently homozygous
    reference: a representation failure promoted to a confident wrong call.
    """
    import pandas as pd
    from core.genome_input import enrich_and_profile_vcf
    from core.rsid_coordinates import lookup

    c = lookup("rs140803")
    vcf = _write_vcf(tmp_path, [
        (f"chr{c.chrom}", str(c.pos), ".", "T", "TAAT", "50", "PASS", ".",
         "GT", "1/1")])
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    empty.index.name = "rsid"
    df, profile = enrich_and_profile_vcf(empty, str(vcf), "grch38")

    assert profile["unreconciled_records"] >= 1, \
        "a record that could not be converted must be counted, not dropped"
    assert "rs140803" in df.index, \
        "the locus must be present in the frame so absence cannot be inferred"

    obs = lr.resolve_locus(df, "rs140803", region_mask=INDEL_MASK)
    assert obs.source_state == lr.SRC_NO_CALL
    assert obs.state != lr.MASK_CONFIDENT_HOM_REF, \
        "a vouching mask must not convert an unreconciled record to reference"
    assert obs.genotype is None


def test_the_marker_source_never_acquires_reference_block_semantics():
    """`allele_dose` tests for "refblock" as a SUBSTRING, so a marker named
    e.g. wgs_refblock_unreconciled would silently inherit block semantics."""
    import pathlib
    src = (pathlib.Path(__file__).resolve().parents[2]
           / "core" / "genome_input.py").read_text()
    assert '"wgs_unreconciled"' in src
    assert "refblock_unreconciled" not in src


def test_a_multibase_ref_locus_cannot_be_called_alt_from_an_allele_string():
    """A hom-ref call at a multi-base-REF locus must not become EXPLICIT_ALT.

    `set(gt) - {ref_base}` compares single letters against a set holding one
    multi-base string, so for rs333 (35-base CCR5 deletion), F508del or the
    ACE insertion nothing can ever match and every explicit call subtracts to
    a non-empty set. The locus was then stated EXPLICIT_ALT and
    `may_assert_presence` became true — reporting a deletion as PRESENT in
    someone who does not carry it.
    """
    reg = _Registry({"rs_long": _Entry("1", 1500, "ACAGTCAGTATCAATTCTGG", "A")})
    df = _wgs_frame([("rs_long", "1", 1500, "AA", "wgs")])
    obs = lr.resolve_locus(df, "rs_long", registry=reg)
    assert obs.state != lr.EXPLICIT_ALT, (
        "a multi-base REF locus must not be called ALT from an allele string")
    assert not obs.may_assert_presence


# ── the contract of the mask state (open_blockers MASK_CONFIDENT_HOM_REF_CONTRACT_CONTRADICTION; lane B, phase 3) ──

def test_a_vouched_mask_may_assert_absence_and_the_state_names_its_source():
    """Every consumer treats a vouched mask as the evidence that licenses a homozygous-reference call; the observation's own
    contract said it may not. One contract now: the mask may assert absence, its source is labeled, and it is still not an
    observation by the genome (`is_observed`) or a recorded reference (`is_hom_ref`)."""
    inside = lr.resolve_locus(_wgs_frame(), "rs_inside", registry=REG, region_mask=MASK)
    assert inside.state == lr.MASK_CONFIDENT_HOM_REF
    assert inside.may_assert_absence is True and inside.source_state == lr.SRC_CONFIDENT_REF
    assert inside.is_observed is False and inside.is_hom_ref is False and inside.may_assert_presence is False


def test_nothing_that_is_not_evidence_of_reference_may_assert_absence():
    outside = lr.resolve_locus(_wgs_frame(), "rs_outside", registry=REG, region_mask=MASK)
    assert outside.state == lr.OUTSIDE_MASK and outside.may_assert_absence is False
    nothing = lr.resolve_locus(_wgs_frame(), "rs_inside", registry=REG)             # no mask: silence is not evidence
    assert nothing.may_assert_absence is False
    explicit = lr.resolve_locus(_wgs_frame([("rs_inside", "1", 1500, "AG", "wgs")]), "rs_inside", registry=REG, region_mask=MASK)
    assert explicit.may_assert_absence is False and explicit.may_assert_presence is True      # a het call asserts presence, not absence
