# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Frequency evidence must be evidence, and a predictor must not speak clinically.

The defect these guard against: `_rarity(None)` returned "unknown", and the
classifier bucketed "unknown" WITH genuinely rare variants —

    elif rar in ("rare", "very_rare", "unknown"):
        buckets["predicted_pathogenic_rare"].append(f)

— so on a machine with no gnomAD table, which is this repository's actual
shipped state, EVERY scanned variant was reported as rare. Absence of evidence
was published as evidence of rarity.
"""

from __future__ import annotations

import pytest

from risk import novel_variants as nv

pysam = pytest.importorskip("pysam")


# ── fixtures ──────────────────────────────────────────────────────────────

def _am_table(root, rows):
    d = root / "alphamissense"
    d.mkdir(parents=True, exist_ok=True)
    raw = d / "AlphaMissense_hg38.tsv"
    rows = sorted(rows, key=lambda r: (r[0], int(r[1])))
    with open(raw, "w") as f:
        for c, p, ref, alt, am, cls in rows:
            f.write(f"{c}\t{p}\t{ref}\t{alt}\thg38\tU1\tT1\tp.X\t{am}\t{cls}\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, seq_col=0, start_col=1, end_col=1, force=True)
    return d


def _gnomad_table(root, rows):
    """rows: (chrom, pos, ref, alt_field, af_field). A minimal sites VCF."""
    d = root / "gnomad"
    d.mkdir(parents=True, exist_ok=True)
    raw = d / "gnomad_hg38.vcf"
    rows = sorted(rows, key=lambda r: (r[0], int(r[1])))
    with open(raw, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for c, p, ref, alt, af in rows:
            f.write(f"{c}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\tAF={af}\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    return d


def _vcf(root, variants):
    p = root / "user.vcf"
    with open(p, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##contig=<ID=1,length=248956422>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
        for c, pos, ref, alt, gt in variants:
            f.write(f"{c}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")
    return str(p)


def _run(tmp_path, monkeypatch, am_rows, gnomad_rows, variants):
    _am_table(tmp_path, am_rows)
    if gnomad_rows is not None:
        _gnomad_table(tmp_path, gnomad_rows)
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    return nv.analyze_novel_variants(_vcf(tmp_path, variants), "grch38")


# ── the typed state itself ────────────────────────────────────────────────

def test_the_four_states_are_distinct_and_only_two_support_rarity():
    rare = nv.FrequencyEvidence(nv.CONFIRMED_RARE, 0.0001, "x")
    common = nv.FrequencyEvidence(nv.CONFIRMED_COMMON, 0.4, "x")
    absent = nv.FrequencyEvidence(nv.ABSENT_FROM_GNOMAD, None, "x")
    unres = nv.FrequencyEvidence(nv.FREQUENCY_UNRESOLVED, None, "x")

    assert rare.may_be_called_rare and absent.may_be_called_rare
    assert not common.may_be_called_rare
    assert not unres.may_be_called_rare, (
        "an unresolved frequency was treated as evidence of rarity")
    assert unres.is_evidenced is False
    assert absent.is_evidenced is True


def test_an_unresolved_state_cannot_carry_a_frequency():
    """Forgery guard: the state and the number cannot disagree."""
    with pytest.raises(ValueError):
        nv.FrequencyEvidence(nv.FREQUENCY_UNRESOLVED, 0.5, "x")
    with pytest.raises(ValueError):
        nv.FrequencyEvidence(nv.CONFIRMED_RARE, None, "x")


# ── the behavior the spec names ──────────────────────────────────────────

def test_gnomad_na_is_not_rare(tmp_path, monkeypatch):
    """THE defect. No gnomAD table -> no rarity claim about anything."""
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic")],
             gnomad_rows=None,
             variants=[("1", 1000, "C", "T", "0/1")])

    assert r["n_predicted_damaging"] == 1
    assert r["n_confirmed_rare"] == 0, "a variant was called rare with no table"
    assert r["n_absent_from_gnomad"] == 0
    assert r["n_frequency_unresolved"] == 1
    assert r["n_rare_or_absent_with_evidence"] == 0
    assert r["frequency_screen_performed"] is False

    f = r["buckets"][nv.B_UNRESOLVED][0]
    assert f["frequency_state"] == nv.FREQUENCY_UNRESOLVED
    assert "rare" not in f["frequency_label"]


def test_unresolved_frequency_cannot_enter_the_confirmed_rare_count(
        tmp_path, monkeypatch):
    """One rare, one unresolved. The counts must not merge them."""
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic"),
                      ("1", 2000, "G", "A", "0.95", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T", "0.0001")],
             variants=[("1", 1000, "C", "T", "0/1"),
                       ("1", 2000, "G", "A", "0/1")])

    assert r["frequency_screen_performed"] is True
    assert r["n_confirmed_rare"] == 1
    # position 2000 has no gnomAD record -> genuinely absent, not unresolved
    assert r["n_absent_from_gnomad"] == 1
    assert r["n_frequency_unresolved"] == 0
    assert r["n_rare_or_absent_with_evidence"] == 2


def test_a_common_high_scoring_variant_is_never_labeled_rare(
        tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.99", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T", "0.42")],
             variants=[("1", 1000, "C", "T", "1/1")])

    assert r["n_confirmed_common"] == 1
    assert r["n_confirmed_rare"] == 0
    assert r["n_rare_or_absent_with_evidence"] == 0
    f = r["buckets"][nv.B_COMMON][0]
    assert f["frequency_state"] == nv.CONFIRMED_COMMON
    assert f["gnomad_af"] == pytest.approx(0.42)


def test_unresolved_variants_are_bucketed_not_discarded(tmp_path, monkeypatch):
    """Point 14: they must be visible, in their own bucket."""
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic")],
             gnomad_rows=None,
             variants=[("1", 1000, "C", "T", "0/1")])
    assert len(r["buckets"][nv.B_UNRESOLVED]) == 1
    assert r["buckets"][nv.B_UNRESOLVED][0] in r["findings"]


def test_an_unresolved_variant_does_not_outrank_a_confirmed_rare_one(
        tmp_path, monkeypatch):
    """Point 9: a higher predictor score must not promote unevidenced above
    evidenced. The unresolved variant here scores HIGHER on purpose."""
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.60", "likely_pathogenic"),
                      ("1", 2000, "G", "A", "0.99", "likely_pathogenic")],
             # Position 2000 carries a gnomAD record with a DISAGREEING REF, so
             # it resolves to FREQUENCY_UNRESOLVED rather than ABSENT. Without
             # this the test compared two evidenced states and proved nothing.
             gnomad_rows=[("1", 1000, "C", "T", "0.0001"),
                          ("1", 2000, "C", "A", "0.5")],
             variants=[("1", 1000, "C", "T", "0/1"),
                       ("1", 2000, "G", "A", "0/1")])
    by_pos = {f["pos"]: f for f in r["findings"]}
    assert by_pos[1000]["frequency_state"] == nv.CONFIRMED_RARE
    assert by_pos[2000]["frequency_state"] == nv.FREQUENCY_UNRESOLVED, (
        "the unevidenced arm of this comparison is not actually unresolved")
    assert by_pos[2000]["am_score"] > by_pos[1000]["am_score"], (
        "the unevidenced variant must score HIGHER or this proves nothing")
    order = [f["pos"] for f in r["findings"]]
    assert order.index(1000) < order.index(2000), (
        "a variant with no frequency evidence was ranked above a confirmed-rare "
        "variant because its predictor score was higher")


# ── allele matching ───────────────────────────────────────────────────────

def test_multiallelic_matching_uses_the_correct_allele(tmp_path, monkeypatch):
    """The second ALT is the carried one, and it is COMMON. Matching the first
    ALT would report it as rare."""
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "G", "0.97", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T,G", "0.00001,0.31")],
             variants=[("1", 1000, "C", "T,G", "0/2")])

    assert r["n_predicted_damaging"] == 1
    f = r["findings"][0]
    assert f["alt"] == "G"
    assert f["gnomad_af"] == pytest.approx(0.31), (
        "the frequency of a different alternate allele was reported")
    assert f["frequency_state"] == nv.CONFIRMED_COMMON
    assert f["multiallelic"] is True
    assert any("multiallelic" in q for q in f["technical_qc"])


def test_a_short_af_list_fails_closed_rather_than_guessing(tmp_path, monkeypatch):
    """Two ALTs, one AF. Falling back to the first AF would attribute one
    allele's frequency to another."""
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "G", "0.97", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T,G", "0.00001")],
             variants=[("1", 1000, "C", "T,G", "0/2")])
    f = r["findings"][0]
    assert f["frequency_state"] == nv.FREQUENCY_UNRESOLVED
    assert "refusing to guess" in f["frequency_basis"]


def test_a_reference_allele_mismatch_fails_closed(tmp_path, monkeypatch):
    """gnomAD has a record here but with a different REF: a coordinate or
    build disagreement, which is not an observation about this allele."""
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "A", "T", "0.30")],
             variants=[("1", 1000, "C", "T", "0/1")])
    f = r["findings"][0]
    assert f["frequency_state"] == nv.FREQUENCY_UNRESOLVED
    assert "reference allele" in f["frequency_basis"]
    assert r["n_confirmed_rare"] == 0 and r["n_absent_from_gnomad"] == 0


# ── labeling ──────────────────────────────────────────────────────────────

def test_no_output_field_calls_a_prediction_pathogenic(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T", "0.0001")],
             variants=[("1", 1000, "C", "T", "0/1")])

    assert "pathogenic" not in " ".join(r["buckets"].keys()).lower()
    for label in r["bucket_labels"].values():
        assert "pathogenic" not in label.lower(), label
    f = r["findings"][0]
    assert f["predictor_category"] == "damaging"
    assert "pathogenic" not in f["evidence"].lower()
    assert "pathogenic" not in f["interpretation"].lower()


def test_clinical_significance_stays_unknown_without_clinical_evidence(
        tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.999", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T", "0.000001")],
             variants=[("1", 1000, "C", "T", "1/1")])
    f = r["findings"][0]
    assert f["clinical_significance"] == nv.CLINICAL_SIGNIFICANCE_UNKNOWN
    assert "UNKNOWN" in f["clinical_significance"]


def test_predictor_strength_is_not_worded_as_confidence(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T", "0.0001")],
             variants=[("1", 1000, "C", "T", "0/1")])
    s = r["findings"][0]["predictor_strength"]
    assert "predictor signal" in s
    assert s not in ("higher", "moderate", "low")


# ── splice ────────────────────────────────────────────────────────────────

def test_splice_is_not_claimed_without_a_splice_predictor(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic")],
             gnomad_rows=None,
             variants=[("1", 1000, "C", "T", "0/1")])
    assert r["splice_predictor_present"] is False
    assert r["buckets"][nv.B_SPLICE] == []
    assert "splice" not in r["screen_scope"].lower(), r["screen_scope"]
    # and no finding is credited to a splice call
    assert all(not f["splice_hit"] for f in r["findings"])


def test_a_missense_prediction_is_never_attributed_to_splice(
        tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.99", "likely_pathogenic")],
             gnomad_rows=None,
             variants=[("1", 1000, "C", "T", "0/1")])
    f = r["findings"][0]
    assert f["spliceai_delta"] is None
    assert f["splice_hit"] is False
    assert "SpliceAI" not in f["evidence"]


# ── QC scrutiny ───────────────────────────────────────────────────────────

def test_a_homozygous_rare_call_triggers_qc_scrutiny(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T", "0.00002")],
             variants=[("1", 1000, "C", "T", "1/1")])
    f = r["findings"][0]
    assert f["zygosity"] == "homozygous"
    assert f["needs_qc_review"] is True
    assert any("homozygous" in q for q in f["technical_qc"])


def test_a_heterozygous_rare_call_does_not_trigger_the_homozygous_flag(
        tmp_path, monkeypatch):
    """NEGATIVE CONTROL: a flag that fires on everything is not scrutiny."""
    r = _run(tmp_path, monkeypatch,
             am_rows=[("1", 1000, "C", "T", "0.97", "likely_pathogenic")],
             gnomad_rows=[("1", 1000, "C", "T", "0.00002")],
             variants=[("1", 1000, "C", "T", "0/1")])
    f = r["findings"][0]
    assert not any("homozygous" in q for q in f["technical_qc"])


@pytest.mark.parametrize("gene,needle", [
    ("HLA-B", "HLA"),
    ("OR4F5", "olfactory"),
    ("PMS2", "paralogue"),
])
def test_structurally_unreliable_genes_are_flagged(gene, needle):
    rec = {"gene": gene, "zygosity": "heterozygous",
           "frequency_state": nv.CONFIRMED_RARE, "gene_basis": "uniprot_accession"}
    flags = nv._technical_qc(rec)
    assert any(needle in f for f in flags), (gene, flags)


def test_an_ordinary_gene_is_not_flagged():
    rec = {"gene": "BRCA2", "zygosity": "heterozygous",
           "frequency_state": nv.CONFIRMED_RARE, "gene_basis": "uniprot_accession"}
    assert nv._technical_qc(rec) == []


def test_a_coordinate_window_gene_is_flagged_as_transcript_ambiguous():
    rec = {"gene": "SOMEGENE", "zygosity": "heterozygous",
           "frequency_state": nv.CONFIRMED_RARE, "gene_basis": "coordinate_window"}
    assert any("transcript is ambiguous" in f for f in nv._technical_qc(rec))


# ── the economics must not price absent evidence ──────────────────────────

def _variant(pos: int, score: float = 0.95) -> dict:
    return {"chrom": "1", "pos": pos, "gene": "BRCA2", "am_score": score,
            "predictor_strength": "strong predictor signal",
            "clinical_significance": nv.CLINICAL_SIGNIFICANCE_UNKNOWN}


def _voi(buckets: dict) -> dict:
    from econ.value_of_information import analyze_value_of_information
    return analyze_value_of_information(
        economics_result={"available": True, "findings": []},
        clinical_variants_result={"available": True, "buckets": {}},
        novel_variants_result={"available": True, "buckets": buckets},
        input_type="wgs", n_mc=200, seed=7)


def _predicted_count(result: dict) -> int:
    """How many predicted variants the economics actually took up.

    Counted from the locus label the economics attaches to every predicted
    variant, which is present whether or not the variant ends up priced.
    """
    return repr(result).count("1:100") + repr(result).count("1:200")


def test_a_frequency_unresolved_variant_is_not_priced():
    """Unsupported is unresolved, not zero and not assumed.

    The old bucket `predicted_pathogenic_rare` also held every variant whose
    frequency was never established, so on a machine with no gnomAD table the
    economics priced variants for which no population evidence existed.
    """
    priced = _voi({nv.B_RARE: [_variant(100)]})
    unpriced = _voi({nv.B_UNRESOLVED: [_variant(200)]})

    assert _predicted_count(priced) > 0, (
        "vacuous: the confirmed-rare arm was not priced either, so this "
        "comparison cannot show the unresolved arm being excluded")
    assert _predicted_count(unpriced) == 0, (
        "a variant with no population-frequency evidence was priced")


def test_an_absent_from_gnomad_variant_is_priced():
    """Absence FROM a database that was consulted IS evidence of rarity, and
    is the one unevidenced-looking state that legitimately carries value."""
    assert _predicted_count(_voi({nv.B_ABSENT: [_variant(100)]})) > 0
