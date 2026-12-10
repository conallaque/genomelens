# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ABO/Rh: honest gap wording, a registry-backed panel, and no promised screen
that does not run.

Three defects. The gap wording said "not on chip" on whole-genome input, which
is false and hid the real reason the O determinant is unresolvable. The Rh tag
panel contained a marker the coordinate registry places on a different
chromosome from the gene it claimed to tag. And a function named
`analyze_secretor_bombay`, plus two docstrings, asserted a Bombay-phenotype
screen for which no code and no locus ever existed.
"""

from __future__ import annotations

import pandas as pd
import pytest

from core import assay
from core.rsid_coordinates import lookup
from wellness import blood_type as bt

ABO_LOCI = ("rs8176719", "rs8176746", "rs8176747", "rs7853989")


def _frame(block: bool, omit: tuple = ()) -> pd.DataFrame:
    rows = []
    for rsid in ABO_LOCI:
        if rsid in omit:
            continue
        c = lookup(rsid)
        chrom = c.chrom if c else "9"
        pos = c.pos if c else 133_257_521
        ref = (c.ref.upper() if c and c.ref else "I")
        rows.append({"rsid": rsid, "chrom": chrom, "pos": pos, "depth": 30,
                     "genotype": None if block else ref * 2,
                     "alt_dosage": 0 if block else None,
                     "source": "wgs_refblock" if block else "explicit"})
    return assay.stamp(pd.DataFrame(rows).set_index("rsid"),
                       assay.WGS if block else assay.ARRAY)


# ── gap wording ───────────────────────────────────────────────────────────

def test_a_sequencing_callset_is_never_told_it_lacks_a_chip_probe():
    """Exercised with a backbone locus ABSENT, not merely unresolved.

    With every locus present the gap branch never runs: the single-base
    backbone SNPs all resolve from a reference block, so only the indel
    determinant produces a gap and the branch that used to say "not on chip"
    for an ordinary missing locus was never reached by this fixture.
    """
    dropped = "rs7853989"
    r = bt.analyze_abo(_frame(block=True, omit=(dropped,)))
    gaps = [e for e in r["evidence"] if e["rsid"] == dropped]
    assert gaps, f"{dropped} produced no evidence row, so no gap was reported"
    for e in r["evidence"]:
        assert "not on chip" not in e["interpretation"].lower(), e
    # and the absent locus is described in terms true of sequencing
    assert "chip" not in gaps[0]["interpretation"].lower()


def test_the_o_determinant_gap_names_the_real_reason():
    """rs8176719 is a frameshift indel. A reference block asserts only that no
    variant was called in its span, so it cannot exclude a deletion."""
    reason = bt._gap_reason(_frame(block=True), "rs8176719")
    assert "chip" not in reason.lower()
    assert any(w in reason.lower()
               for w in ("insertion/deletion", "reference block", "coordinate"))


def test_a_reduced_confidence_call_says_what_limited_it():
    """Silently downgrading confidence without naming the missing evidence is
    what made the array/WGS divergence invisible."""
    wgs = bt.analyze_abo(_frame(block=True))
    if wgs["confidence"] != "high":
        assert wgs["confidence_limited_by"], (
            "confidence was reduced with no stated reason")
        assert "rs8176719" in wgs["confidence_limited_by"]


def test_available_is_a_boolean():
    r = bt.analyze_abo(_frame(block=False))
    assert isinstance(r["available"], bool)


# ── the A/B backbone call is representation-invariant ─────────────────────

def test_the_backbone_evidence_agrees_across_representations():
    """The three A/B backbone SNPs are ordinary single-base loci and MUST
    resolve identically from an array and from a reference block. Only the
    indel determinant may legitimately differ."""
    a = {e["rsid"]: e["gt"] for e in bt.analyze_abo(_frame(False))["evidence"]}
    w = {e["rsid"]: e["gt"] for e in bt.analyze_abo(_frame(True))["evidence"]}
    backbone = [r for r in ABO_LOCI if r != "rs8176719"]
    assert backbone
    for rsid in backbone:
        assert a[rsid] == w[rsid], (rsid, a[rsid], w[rsid])
        assert a[rsid] not in ("—", None), f"{rsid} did not resolve at all"


def test_the_indel_determinant_is_the_only_divergence():
    """Anti-vacuity for the test above: if nothing diverged, the equivalence
    check would be trivially true and the real limitation undocumented."""
    a = bt.analyze_abo(_frame(False))
    w = bt.analyze_abo(_frame(True))
    assert a["o_allele_dose"] is not None
    assert w["o_allele_dose"] is None, (
        "the frameshift resolved from a reference block, which it must not")


# ── the Rh panel is registry-backed ───────────────────────────────────────

def test_every_rh_tag_marker_sits_in_the_rhd_region():
    """The defect: rs2280330 was listed as an RHD tag and the registry places
    it on chr11."""
    chrom, lo, hi = bt._RHD_LOCUS
    for rsid in bt._RHD_TAG_SNPS:
        c = lookup(rsid)
        assert c is not None, f"{rsid} has no canonical coordinate"
        assert str(c.chrom) == str(chrom), (
            f"{rsid} is on chr{c.chrom}, not chr{chrom} where RHD/RHCE is")
        assert lo - 500_000 <= c.pos <= hi + 500_000, (rsid, c.pos)


def test_the_withdrawn_markers_are_recorded_and_not_read():
    assert bt._RHD_WITHDRAWN, "vacuous: nothing was withdrawn"
    for rsid in bt._RHD_WITHDRAWN:
        assert rsid not in bt._RHD_TAG_SNPS, f"{rsid} is still in the panel"


def test_the_probe_call_rate_inference_is_not_applied_to_sequencing():
    """It infers 'RHD present' from probe call-rate. On a block-compressed
    callset an absent row means a reference block, not absent DNA."""
    r = bt.analyze_rhd(_frame(block=True))
    assert r["coverage_inference_applicable"] is False
    if not r["tag_hits"]:
        assert r["status"] == "Undetermined"
        assert "reference block" in r["method"]


def test_the_inference_is_still_available_on_an_array():
    r = bt.analyze_rhd(_frame(block=False))
    assert r["coverage_inference_applicable"] is True


# ── no promised screen that does not run ──────────────────────────────────

def test_bombay_is_declared_unscreened_rather_than_implied():
    r = bt.analyze_secretor_bombay(_frame(block=False))
    assert r["bombay_screened"] is False
    assert "NOT screened" in r["bombay_note"]


def test_the_function_name_no_longer_asserts_a_bombay_screen():
    """A name is a claim. `analyze_secretor_bombay` told every reader of the
    call site that a Bombay screen ran."""
    assert hasattr(bt, "analyze_secretor_status")
    # the old name survives only as a compatibility alias
    assert bt.analyze_secretor_bombay is bt.analyze_secretor_status


def test_no_prose_claims_a_bombay_screen_actually_runs():
    """Targets the CLAIM, not the vocabulary.

    An allowlist of permitted words fails the moment the disclaimer is
    reworded -- an earlier version of this test flagged the very sentence
    explaining why the screen is absent. What must not appear is language
    asserting that a screen happens.
    """
    import re

    src = open(bt.__file__).read()
    claims = (
        r"flags?\s+bombay",
        r"bombay[- ]phenotype\s+check",
        r"screens?\s+for\s+bombay",
        r"bombay\s+screen(?!ed\b)",
        r"check\s+for\s+bombay",
        r"detects?\s+bombay",
    )
    for pattern in claims:
        m = re.search(pattern, src, re.I)
        assert m is None, f"module asserts a Bombay screen: {m.group(0)!r}"


def test_the_claim_guard_can_actually_fire():
    """Positive control: the pattern set must catch the original wording."""
    import re

    original = ("Also flags Bombay phenotype (Hh) via FUT1 and secretor "
                "status via FUT2.")
    assert any(re.search(p, original, re.I) for p in
               (r"flags?\s+bombay", r"bombay[- ]phenotype\s+check")), (
        "the guard would not have caught the wording it exists to prevent")


# ── the Rh tag panel's ALLELES, not just its coordinates ──────────────────
#
# THE DEFECT THESE COVER, AND WHY THE EXISTING TESTS MISSED IT ENTIRELY.
# `test_every_rh_tag_marker_sits_in_the_rhd_region` checked each tag's
# CHROMOSOME and POSITION against the registry and passed. Nothing ever checked
# its ALLELES against that same registry, and two of the three markers stored
# a T/C pair at loci the registry spells G/A -- the minus-strand spelling of a
# plus-strand site. `gt.count("T")` there is zero for every human being, so
# those markers could only ever push the call toward Rh-positive.
#
# Combined with a decision rule of `n_neg_tags >= 2` and a bare
# `else: Rh-positive`, the tag branch became a CONSTANT function returning
# "Rh-positive (Rh+)" at "moderate" confidence. And it ran only on whole-genome
# input -- none of the tags is on a consumer array, so a chip fell through to
# the probe-call-rate inference and was right, while a 30x callset resolved all
# three tags, took the constant branch, and reported a homozygous
# RHD-deletion genome as Rh-POSITIVE.
#
# Every Rh test that existed before these built its fixture WITHOUT any tag
# locus, so `tag_hits` was empty in all of them and the whole branch was
# unexercised. The untested path was the broken one.

def _tag_alleles_at(rsid):
    """{alleles the registry says can occur at this locus}, plus-strand."""
    c = lookup(rsid)
    if c is None:
        return None
    got = set()
    if c.ref:
        got.add(c.ref.upper())
    got |= {a.strip().upper() for a in (c.alt or "").split(",") if a.strip()}
    return got


def test_every_rh_tag_allele_exists_at_its_own_registry_coordinate():
    """A stored allele that cannot occur at the locus is a dead marker.

    This is the check whose absence let rs676785 ('T'/'C' at a G/A site) sit in
    the panel looking as though it were being read.
    """
    for rsid, (_desc, rh_neg, rh_pos) in bt._RHD_TAG_SNPS.items():
        alleles = _tag_alleles_at(rsid)
        assert alleles, f"{rsid} has no canonical coordinate to check against"
        assert rh_neg.upper() in alleles, (
            f"{rsid}: the deletion-tagging allele {rh_neg!r} does not occur at "
            f"its registry coordinate (registry alleles: {sorted(alleles)}). "
            f"On plus-strand input it can never be counted.")
        assert rh_pos.upper() in alleles, (
            f"{rsid}: the RHD-present allele {rh_pos!r} does not occur at its "
            f"registry coordinate (registry alleles: {sorted(alleles)})")


def test_the_rh_panel_is_either_populated_or_wholly_accounted_for():
    """ANTI-VACUITY. The panel is currently EMPTY, which makes the two loops
    above (and the pre-existing coordinate check) trivially true. An empty
    panel is a legitimate state -- every marker was withdrawn for cause -- but
    it must not be reachable by quietly deleting a row. Emptiness is only
    acceptable when the withdrawal ledger explains it.
    """
    if bt._RHD_TAG_SNPS:
        return
    assert bt._RHD_WITHDRAWN, (
        "the Rh tag panel is empty and nothing is recorded in _RHD_WITHDRAWN, "
        "so the markers were deleted rather than withdrawn for cause")
    for rsid, why in bt._RHD_WITHDRAWN.items():
        assert why and len(why) > 20, (
            f"{rsid} was withdrawn without a usable reason: {why!r}")
    # The three markers whose removal this work is about must be named.
    for rsid in ("rs590787", "rs676785", "rs586178"):
        assert rsid in bt._RHD_WITHDRAWN, (
            f"{rsid} left the panel without a withdrawal note")


# ── the Rh decision rule, exercised with a panel installed ────────────────
#
# The panel is empty, so these install a synthetic marker to drive the
# machinery. Without this the decision rule would be dead code that nothing
# checks, and re-adding a verified marker later would silently reinstate
# whichever of these bugs had crept back.

#: A stand-in tag whose alleles really do occur at rs590787's coordinate
#: (registry: chr1:25303452 REF=A ALT=C,G), so the fixture is not itself
#: making the mistake these tests exist to catch.
_FAKE_TAG = {"rs590787": ("synthetic test tag — G tags the deletion", "G", "A")}


def _array_with_tag(tag_gt, rhd_calls=40, rhd_total=42):
    """An array frame carrying a genotype at the stand-in tag locus, plus
    enough RHD-gene-body probes for the coverage inference to be decisive."""
    c = lookup("rs590787")
    rows = [{"rsid": "rs590787", "chrom": c.chrom, "pos": c.pos,
             "genotype": tag_gt, "source": "chip"}]
    for i in range(rhd_total):
        rows.append({"rsid": f"rhd_probe_{i}", "chrom": "1",
                     "pos": 25_600_000 + i * 100,
                     "genotype": "AA" if i < rhd_calls else "--",
                     "source": "chip"})
    return assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.ARRAY)


def test_a_homozygous_deletion_tag_is_not_reported_rh_positive(monkeypatch):
    """THE HEADLINE REGRESSION. rs590787 G/G is the strongest Rh-negative
    observation this panel can make, and the old rule reported it Rh-POSITIVE
    at 'moderate' confidence, because a lone negative tag could not reach the
    `n_neg_tags >= 2` threshold and fell into the bare `else`.
    """
    monkeypatch.setattr(bt, "_RHD_TAG_SNPS", _FAKE_TAG)
    r = bt.analyze_rhd(_array_with_tag("GG"))
    assert not r["status"].startswith("Rh-positive"), (
        f"a homozygous deletion-tag genotype was reported {r['status']!r}")
    assert r["status"].startswith("Rh-negative"), r


def test_a_heterozygote_is_rh_positive_because_rhd_negative_is_recessive(
        monkeypatch):
    """One intact RHD copy expresses D antigen. The old rule counted a marker
    onto the negative side at `n_neg_allele >= 1`, i.e. it read a heterozygote
    as evidence of Rh-NEGATIVE -- backwards, on the side of the call that
    drives anti-D prophylaxis.
    """
    monkeypatch.setattr(bt, "_RHD_TAG_SNPS", _FAKE_TAG)
    r = bt.analyze_rhd(_array_with_tag("AG"))
    assert r["status"].startswith("Rh-positive"), (
        f"a heterozygote was reported {r['status']!r}; RhD-negative is "
        f"recessive, so one intact copy is Rh-positive")


def test_the_tag_call_does_not_depend_on_the_stored_strand(monkeypatch):
    """The whole defect was a pair stored in the wrong orientation. Counting
    through the canonical strand-aware dose helper means an orientation
    mismatch degrades to nothing worse than a correct answer.

    'CC' is the minus-strand spelling of 'GG' at an A/G site.
    """
    monkeypatch.setattr(bt, "_RHD_TAG_SNPS", _FAKE_TAG)
    plus = bt.analyze_rhd(_array_with_tag("GG"))["status"]
    minus = bt.analyze_rhd(_array_with_tag("CC"))["status"]
    assert plus == minus, (
        f"plus-strand 'GG' gave {plus!r} but its minus-strand spelling 'CC' "
        f"gave {minus!r}; the call is strand-dependent")
    # AGREEMENT ALONE IS NOT A TEST. The old code agreed too -- by answering
    # Rh-positive for both spellings, because neither could be counted. Pin the
    # shared answer to the CORRECT one, or this passes against the exact bug it
    # is named after.
    assert plus.startswith("Rh-negative"), (
        f"both spellings agreed on {plus!r}; a homozygous deletion-tag "
        f"genotype must read Rh-negative in either orientation")


def test_the_tag_branch_can_reach_both_answers(monkeypatch):
    """ANTI-CONSTANT-FUNCTION. The old branch could only ever emit
    Rh-positive, which is invisible to any test that checks one genotype.
    Assert the rule is actually a function of the genotype.
    """
    monkeypatch.setattr(bt, "_RHD_TAG_SNPS", _FAKE_TAG)
    seen = {bt.analyze_rhd(_array_with_tag(g))["status"]
            for g in ("GG", "AG", "AA")}
    assert len({s for s in seen if s.startswith("Rh-")}) >= 2, (
        f"the tag rule returned only {seen}; it is not reading the genotype")


def test_an_uninterpretable_tag_does_not_veto_the_coverage_inference(
        monkeypatch):
    """The old gate was `if tag_hits:` -- the presence of a ROW, not of an
    answer. A tag that resolved but could not be scored still entered the
    branch and suppressed the coverage inference, replacing a working result
    with a fabricated one.
    """
    monkeypatch.setattr(bt, "_RHD_TAG_SNPS", _FAKE_TAG)
    # A SINGLE-CHARACTER call, not "--". A no-call is filtered earlier by `_gt`
    # and so never reached the branch at all; the state that actually reached
    # it is a genotype that IS truthy but carries no diploid dose -- a
    # hemizygous or truncated call. Using "--" here made the test pass against
    # the old code, which is the definition of a decorative guard.
    r = bt.analyze_rhd(_array_with_tag("G", rhd_calls=3, rhd_total=42))
    hits = r["tag_hits"]
    assert hits and hits[0]["n_neg_allele"] is None, (
        "fixture no longer produces an unscorable tag hit, so this guards "
        f"nothing: {hits}")
    assert r["status"].startswith("Rh-negative"), (
        f"an unscorable tag suppressed the coverage inference: {r['status']!r} "
        f"via {r['method']!r}")
    assert "coverage-based" in r["method"]


# ── the modality regression: chip right, sequencing wrong ─────────────────

def test_sequencing_never_asserts_an_rh_sign_the_panel_cannot_support():
    """THE USER-VISIBLE BUG. Blood type was right on a chip and wrong on a 30x
    callset. On sequencing the probe-call-rate inference is (correctly)
    disabled, so with no scorable tag there is NO evidence left -- and the
    answer must be a refusal, not a confident sign.
    """
    r = bt.analyze_rhd(_frame(block=True))
    scored = [h for h in r["tag_hits"] if h["n_neg_allele"] is not None]
    if not scored:
        assert r["status"] == "Undetermined", (
            f"sequencing input produced {r['status']!r} at "
            f"{r['confidence']!r} confidence with no scorable evidence")
        assert r["available"] is False
        assert r["confidence"] == "none"


def test_an_undetermined_rh_does_not_reach_the_combined_blood_group():
    """`combined` is the string a reader acts on ('A+'). A refused Rh must
    leave it None rather than silently defaulting to a sign."""
    r = bt.analyze_blood_type(_frame(block=True))
    if r["rhd"]["status"] == "Undetermined":
        assert r["combined"] is None, (
            f"Rh was Undetermined but combined said {r['combined']!r}")


# ── row PRODUCTION, through real ingestion ───────────────────────────────
#
# Every other WGS test in this repo's blood-type suite -- including
# `test_abo_typed_evidence.py` -- HAND-BUILDS the frame: it writes a row per
# marker and models a reference block as `genotype=None, alt_dosage=0,
# source="wgs_refblock"`. That proves "given a row, the module reads it
# correctly" and is structurally incapable of catching a failure in row
# PRODUCTION. The user's real 30x run was wrong while all of those passed.
#
# These drive `core.genome_input.enrich_and_profile_vcf` over a real gVCF
# (ID=. everywhere, reference BLOCKS over the hom-ref marker positions, the
# O-determinant spelled as a proper VCF indel) so the ingestion path is inside
# the test rather than simulated by it.

_GVCF_HEADER = [
    "##fileformat=VCFv4.2", "##reference=GRCh38",
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
    "##contig=<ID=1,length=248956422>", "##contig=<ID=2,length=242193529>",
    "##contig=<ID=3,length=198295559>", "##contig=<ID=7,length=159345973>",
    "##contig=<ID=9,length=138394717>", "##contig=<ID=19,length=58617616>",
    "##contig=<ID=X,length=156040895>",
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE",
]

#: Hom-reference A-backbone, covered only by reference blocks -- the shape a
#: real gVCF has at an unremarkable position.
_ABO_BACKBONE_BLOCKS = [
    "9\t133255900\t.\tN\t.\t.\t.\tEND=133255999\tGT:DP\t0/0:32",
    "9\t133256100\t.\tN\t.\t.\t.\tEND=133256300\tGT:DP\t0/0:32",
]


def _ingest_gvcf(tmp_path, body):
    """Run a real gVCF through production ingestion and return the frame."""
    from core import genome_input

    p = tmp_path / "sample.g.vcf"
    p.write_text("\n".join(_GVCF_HEADER + body) + "\n")
    build = genome_input.detect_build_from_vcf_header(str(p))
    assert build == "grch38", f"fixture build misdetected as {build!r}"
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    empty.index.name = "rsid"
    df, profile = genome_input.enrich_and_profile_vcf(
        empty, str(p), build, log=lambda *a, **k: None)
    return assay.stamp(df, assay.WGS), profile


def test_ingestion_really_produces_rows_for_the_abo_backbone(tmp_path):
    """ANTI-SIMULATION ANCHOR. If reference-block back-fill ever stops
    reaching chr9, every hand-built WGS test in this suite keeps passing and
    only this one notices.
    """
    df, profile = _ingest_gvcf(tmp_path, list(_ABO_BACKBONE_BLOCKS))
    for rsid in ("rs8176746", "rs8176747", "rs7853989"):
        assert rsid in df.index, (
            f"{rsid} got NO ROW from a reference block covering its "
            f"coordinate; blood typing cannot see it at all")
    assert profile.get("refblock_resolved", 0) >= 3


def test_an_o_determinant_seen_only_as_a_reference_block_is_not_called_A(
        tmp_path):
    """THE DANGEROUS DIRECTION, END TO END.

    O1 is the A1 sequence minus the c.261 G, so an O/O person reads
    "A backbone, no B" at every locus this panel types. If the O determinant is
    unresolved, group O and group A are indistinguishable here -- and the
    module must not resolve that coin flip toward A.
    """
    df, _ = _ingest_gvcf(tmp_path, _ABO_BACKBONE_BLOCKS + [
        # The determinant covered by a reference block only. A block asserts
        # that nothing was CALLED, which cannot exclude an indel.
        "9\t133257400\t.\tN\t.\t.\t.\tEND=133257600\tGT:DP\t0/0:32",
    ])
    r = bt.analyze_abo(df)
    assert r["o_allele_dose"] is None, (
        "a reference block resolved the indel determinant, which it must not")
    assert not r["phenotype"].startswith("A ("), (
        f"phenotype {r['phenotype']!r} narrows to A while the O determinant is "
        f"unresolved; an O/O genome reads identically here")
    assert "O" in r["phenotype"], (
        f"phenotype {r['phenotype']!r} does not tell the reader O is still "
        f"possible")
    assert r["confidence"] == "low"
    assert "rs8176719" in r["confidence_limited_by"]


def test_an_unresolved_o_determinant_never_reaches_the_combined_group(
        tmp_path):
    """`combined` is the one string a reader acts on. The old letter scan was
    `ph.startswith(tok)`, so "A or O" collapsed straight back to "A"."""
    df, _ = _ingest_gvcf(tmp_path, _ABO_BACKBONE_BLOCKS + [
        "9\t133257400\t.\tN\t.\t.\t.\tEND=133257600\tGT:DP\t0/0:32",
        # RHD hom-ref blocks so Rh is exercised on the same frame.
        "1\t25408600\t.\tN\t.\t.\t.\tEND=25408800\tGT:DP\t0/0:32",
    ])
    r = bt.analyze_blood_type(df)
    assert r["combined"] is None, (
        f"combined said {r['combined']!r} from phenotype "
        f"{r['abo']['phenotype']!r} / Rh {r['rhd']['status']!r}")


def test_an_ambiguous_phenotype_never_yields_a_group_letter():
    """Unit-level companion to the above, over every hedge the module emits."""
    for ph in ("A or O", "B or O", "A or B", "A, B, or AB", "AB (rare)",
               "A (probably)", "inconclusive"):
        assert ph not in bt._DEFINITE_ABO, (
            f"{ph!r} is treated as naming a single blood group")
    for ph in ("A", "B", "AB", "O"):
        assert ph in bt._DEFINITE_ABO


def test_sequencing_does_not_assert_an_rh_sign_from_a_gvcf(tmp_path):
    """The user-visible bug, end to end: a 30x callset used to print a
    confident Rh sign that a chip contradicted."""
    df, _ = _ingest_gvcf(tmp_path, _ABO_BACKBONE_BLOCKS + [
        "1\t25303400\t.\tN\t.\t.\t.\tEND=25303500\tGT:DP\t0/0:32",
        "1\t25408600\t.\tN\t.\t.\t.\tEND=25408800\tGT:DP\t0/0:32",
        "1\t25420600\t.\tN\t.\t.\t.\tEND=25420900\tGT:DP\t0/0:32",
    ])
    r = bt.analyze_rhd(df)
    assert r["status"] == "Undetermined", (
        f"sequencing input produced {r['status']!r} at {r['confidence']!r} "
        f"confidence")
    assert r["available"] is False
