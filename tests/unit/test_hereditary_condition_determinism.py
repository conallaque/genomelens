# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The hereditary-condition layer, tested without the AI stage.

WHY THIS FILE EXISTS. A public-genome run logged "32 failed categories",
including Hereditary Conditions, because a local LLM at localhost:11434 was
not running. Every clinical claim in that category therefore vanished from the
report — which means an inspection of the rendered artifact could not tell
whether the deterministic layer underneath was right or wrong. An unavailable
AI stage must never be able to hide a wrong genotype interpretation.

`analyze.tier1_lookup` is the deterministic seam: it takes a genotype frame and
the curated database and returns `risk_copies` per variant, with no model call
anywhere in it. These tests drive it directly.

THE DEFECT THEY GUARD. `risk_copies` is computed as
`genotype.count(risk_allele)` against a genotype that came from a VCF and is
therefore in GRCh38 plus-reference orientation. Curated rows stored
transcript-oriented alleles, in three distinct shapes, listed here to match the
three dictionaries below rather than the earlier draft of this docstring, which
named a locus that is not in the ref-equals set and gave it the wrong gene and
the wrong reference base:

  REF_EQUALS_HAZARD     the stored allele IS the plus-strand REF
    rs1800546    ALDOB  hereditary fructose intolerance   ref C, stored 'C'
    rs63750449   MLH1   Lynch syndrome                    ref A, stored 'A'
    rs80338686   BTD    biotinidase deficiency            ref C, stored 'C'

  INDEL_NEEDS_SENTINEL  no single base can represent the variant
    rs80357906   BRCA1  5382insC (T > TG)                 ref T, stored 'T'

  WRONG_ORIENTATION     the complement pair, so a real carrier is missed
    rs121912747  SLC4A1 hereditary spherocytosis          ref G, stored 'T'
                        (stored under gene ANK1, which is on chromosome 8;
                         this variant is SLC4A1 R589C on chromosome 17)

The first two shapes invent a disease rather than miss one, which is the worse
direction. The third only loses carriers.

STATUS, 2026-09-18. Three of the five are corrected in data/snp_database.json:
rs1800546 to ALT G, rs121912747 to ALT A under gene SLC4A1, and rs80357906 to
the INS sentinel. rs63750449 and rs80338686 are deliberately NOT corrected --
see the note on each below; for both, setting the allele the reconciliation
table recommends would assert something ClinVar does not support.
"""
from __future__ import annotations

import os

import pandas as pd
import pytest

from analyze import tier1_lookup

FASTA = "reference/genome/GRCh38.fa"
needs_ref = pytest.mark.skipif(not os.path.exists(FASTA),
                               reason="GRCh38 reference not present")

# Verified against GRCh38 via data/carrier_coordinates.tsv, whose REF column
# is REF-checked against the assembly. Coordinates are NOT guessed: an earlier
# draft of this file hardcoded 9:101421726 for ALDOB from memory and the
# assembly check below caught it.
#
# Substitutions whose stored risk_allele equals the reference base. Each is
# homozygous-reference in a gVCF block on the public genome (MinDP 12-16), so
# the two "pathogenic copies" are manufactured from an unremarkable genome.
REF_EQUALS_HAZARD = {
    "rs1800546": {"gene": "ALDOB", "chrom": "9", "pos": 101_427_574,
                  "plus_ref": "C", "plus_alt": "G",
                  "label": "hereditary fructose intolerance"},
    # NOT CORRECTED, and not a data-entry fix. This entry is named
    # "Lynch-associated splice", but ClinVar records this position as a
    # MISSENSE site whose three alternates are A>C p.Lys618Thr (Benign),
    # A>G p.Lys618Arg (Likely benign) and A>T p.Lys618Met (Conflicting).
    # No alternate here is pathogenic, so data/allele_reconciliation.tsv's
    # recommended action -- "set to the intended ALT C" -- would encode a
    # Benign polymorphism as a high-significance Lynch-syndrome risk allele.
    # That is a worse defect than the one it replaces. What this row should
    # say is a clinical-content question, not an allele-orientation one.
    "rs63750449": {"gene": "MLH1", "chrom": "3", "pos": 37_047_640,
                   "plus_ref": "A", "plus_alt": "C",
                   "label": "Lynch syndrome"},
    # NOT CORRECTED. The entry is named "Q456H", but ClinVar records this
    # position as R518: C>A p.Arg518Ser (Pathogenic/Likely pathogenic) and
    # C>T p.Arg518Cys (Pathogenic). Both alternates are pathogenic and
    # neither is the variant the row names, so picking one is choosing which
    # of two real variants the curator meant. BTD Q456H is a real biotinidase
    # variant carrying a different rsID, so this is either the wrong rsID for
    # the name or the wrong name for the rsID, and the data cannot say which.
    "rs80338686": {"gene": "BTD", "chrom": "3", "pos": 15_645_468,
                   "plus_ref": "C", "plus_alt": "A",
                   "label": "biotinidase deficiency"},
}

# BRCA1 5382insC is an INSERTION (T -> TG). No single base can represent it, so
# a letter-counting dosage path cannot assess it at all and the stored value
# must be a sentinel that the counter refuses. The value stored was 'T', which
# is both a single base and the reference base -- so the row asserted two
# pathogenic copies of a BRCA1 frameshift for a reference genome.
INDEL_NEEDS_SENTINEL = {
    "rs80357906": {"gene": "BRCA1", "chrom": "17", "pos": 43_057_062,
                   "plus_ref": "T", "plus_alt": "TG",
                   "label": "5382insC"},
}

# Stored alleles that are the complement PAIR of the real REF/ALT -- i.e. the
# transcript orientation. No false positive on this genome (it is hom-ref and
# the wrong letter simply never appears), but a real carrier would be missed.
WRONG_ORIENTATION = {
    "rs121912747": {"chrom": "17", "pos": 44_255_708,
                    "plus_ref": "G", "plus_alt": "A",
                    "label": "hereditary spherocytosis"},
}


def _frame(rows: dict[str, str]) -> pd.DataFrame:
    df = pd.DataFrame([{"rsid": k, "chrom": "1", "pos": 1, "genotype": v}
                       for k, v in rows.items()]).set_index("rsid")
    return df


def _entry(rsid: str, risk_allele: str, gene: str = "G", name: str = "v"):
    return {rsid: {"gene": gene, "name": name,
                   "category": "Hereditary Conditions",
                   "risk_allele": risk_allele, "significance": "high",
                   "summary": "s", "recommendation": "r"}}


def _copies(results, rsid):
    hit = [r for r in results if r["rsid"] == rsid]
    assert len(hit) == 1, f"{rsid} not returned once: {len(hit)}"
    return hit[0]["risk_copies"]


# ── the deterministic layer answers at all, with no AI available ────────────

def test_the_deterministic_layer_runs_without_any_model_call():
    """If this needed the LLM it would fail here, and every assertion below
    would be untested rather than passing."""
    res, _ = tier1_lookup(_frame({"rsX": "AG"}), _entry("rsX", "G"))
    assert _copies(res, "rsX") == 1


# ── homozygous reference must never read as affected ────────────────────────

@pytest.mark.parametrize("rsid", sorted(REF_EQUALS_HAZARD))
def test_homozygous_reference_is_never_two_pathogenic_copies(rsid):
    """THE CORE GUARD.

    Uses the REAL curated database, not a fixture, so it fails if the stored
    allele regresses to the reference base.
    """
    from analyze import load_snp_database
    db = load_snp_database()
    spec = REF_EQUALS_HAZARD[rsid]
    entry = db.get(rsid)
    if entry is None:
        pytest.skip(f"{rsid} not in the curated database")
    hom_ref = spec["plus_ref"] * 2
    res, _ = tier1_lookup(_frame({rsid: hom_ref}), {rsid: entry})
    copies = _copies(res, rsid)
    assert copies == 0, (
        f"{rsid} ({spec['gene']} {spec['label']}): genotype {hom_ref} is "
        f"homozygous for the GRCh38 REFERENCE base, yet the curated "
        f"risk_allele {entry['risk_allele']!r} yields {copies} pathogenic "
        f"copies. A reference genome must not report as affected.")


@pytest.mark.parametrize("rsid", sorted(REF_EQUALS_HAZARD))
def test_the_stored_risk_allele_is_not_the_reference_base(rsid):
    """The same defect stated as an invariant on the data rather than the
    computation, so it fails even if the dosage code changes."""
    from analyze import load_snp_database
    db = load_snp_database()
    entry = db.get(rsid)
    if entry is None:
        pytest.skip(f"{rsid} not in the curated database")
    spec = REF_EQUALS_HAZARD[rsid]
    assert str(entry["risk_allele"]).upper() != spec["plus_ref"], (
        f"{rsid} ({spec['gene']}): risk_allele equals the GRCh38 REF "
        f"{spec['plus_ref']!r}")


@pytest.mark.parametrize("rsid", sorted(REF_EQUALS_HAZARD))
def test_a_real_heterozygote_is_still_counted(rsid):
    """The correction must not silence genuine positives."""
    from analyze import load_snp_database
    db = load_snp_database()
    entry = db.get(rsid)
    if entry is None:
        pytest.skip(f"{rsid} not in the curated database")
    spec = REF_EQUALS_HAZARD[rsid]
    het = spec["plus_ref"] + spec["plus_alt"]
    res, _ = tier1_lookup(_frame({rsid: het}), {rsid: entry})
    assert _copies(res, rsid) == 1, (
        f"{rsid}: a genuine heterozygote {het} must count one copy")
    hom_alt = spec["plus_alt"] * 2
    res, _ = tier1_lookup(_frame({rsid: hom_alt}), {rsid: entry})
    assert _copies(res, rsid) == 2, f"{rsid}: {hom_alt} must count two"


@needs_ref
@pytest.mark.parametrize("rsid", sorted(
    {**REF_EQUALS_HAZARD, **INDEL_NEEDS_SENTINEL, **WRONG_ORIENTATION}))
def test_the_pinned_reference_bases_are_real(rsid):
    """Pinned constants are checked against the assembly, so a typo in this
    file cannot weaken the guards above."""
    from core.variant_norm import Reference
    spec = {**REF_EQUALS_HAZARD, **INDEL_NEEDS_SENTINEL,
            **WRONG_ORIENTATION}[rsid]
    with Reference(FASTA) as ref:
        got = ref.fetch(spec["chrom"], spec["pos"] - 1, spec["pos"])
    assert got.upper() == spec["plus_ref"], (
        f"{rsid}: pinned REF {spec['plus_ref']} but GRCh38 has {got}")
    assert spec["plus_alt"] != spec["plus_ref"]


@pytest.mark.parametrize("rsid", sorted(INDEL_NEEDS_SENTINEL))
def test_an_insertion_cannot_carry_a_single_base_risk_allele(rsid):
    """A letter count cannot assess an insertion, so the stored value must be
    a sentinel the counter refuses -- never a base, and least of all REF."""
    from analyze import load_snp_database
    db = load_snp_database()
    entry = db.get(rsid)
    if entry is None:
        pytest.skip(f"{rsid} not in the curated database")
    spec = INDEL_NEEDS_SENTINEL[rsid]
    ra = str(entry["risk_allele"]).upper()
    assert ra != spec["plus_ref"], (
        f"{rsid} ({spec['gene']} {spec['label']}): risk_allele equals the "
        f"GRCh38 REF {spec['plus_ref']!r}, so hom-reference reads as affected")
    assert ra in ("INS", "DEL", "I", "D", "INDEL", "UNRESOLVED"), (
        f"{rsid} ({spec['gene']} {spec['label']}) is an insertion "
        f"{spec['plus_ref']}>{spec['plus_alt']}; a single-base risk_allele "
        f"{ra!r} cannot represent it")
    # AND THE DOSAGE PATH MUST REFUSE IT rather than counting letters.
    #
    # THIS ASSERTED `== 0` AND THE CODE NOW RETURNS None, which is why it
    # was a standing failure. The code is the stronger of the two: zero
    # copies is a MEASUREMENT -- "assessed, none carried" -- and for a
    # BRCA1 founder insertion that is a false negative on a hereditary
    # cancer variant. None is the refusal, and the row carries
    # `unresolved=True` with a reason that says so in terms:
    # "it is not evidence of non-carriage".
    #
    # So the expectation is corrected rather than the behavior, and
    # tightened while it is being corrected: a bare `is None` would also
    # pass if the row silently lost its dosage, so the explanation is
    # asserted too.
    res, _ = tier1_lookup(_frame({rsid: spec["plus_ref"] * 2}), {rsid: entry})
    hit = [r for r in res if r["rsid"] == rsid]
    assert len(hit) == 1, f"{rsid} not returned once: {len(hit)}"
    row = hit[0]
    assert row["risk_copies"] is None, (
        f"{rsid}: an unassessable insertion reported "
        f"{row['risk_copies']!r} copies; 0 would assert a measured "
        f"non-carrier")
    assert row["unresolved"] is True, (
        f"{rsid}: dosage was withheld without the row being marked "
        f"unresolved, so a consumer cannot tell refusal from absence")
    assert row["unresolved_reason"], f"{rsid}: refused with no reason stated"
    assert "not evidence of non-carriage" in row["unresolved_reason"], (
        f"{rsid}: the reason must say what the withheld dosage does NOT "
        f"mean, not merely that it is missing")


@pytest.mark.parametrize("rsid", sorted(WRONG_ORIENTATION))
def test_a_transcript_oriented_pair_is_not_stored_for_a_genomic_allele(rsid):
    """No false positive from this one, but a real carrier would be missed:
    the stored letter never appears in a plus-strand genotype."""
    from analyze import load_snp_database
    db = load_snp_database()
    entry = db.get(rsid)
    if entry is None:
        pytest.skip(f"{rsid} not in the curated database")
    spec = WRONG_ORIENTATION[rsid]
    ra = str(entry["risk_allele"]).upper()
    assert ra in (spec["plus_ref"], spec["plus_alt"]) or ra in (
        "INS", "DEL", "I", "D", "INDEL", "UNRESOLVED"), (
        f"{rsid} ({spec['label']}): risk_allele {ra!r} is neither the GRCh38 "
        f"REF {spec['plus_ref']!r} nor the ALT {spec['plus_alt']!r} -- it is "
        f"the transcript-oriented complement, so a genuine "
        f"{spec['plus_alt']} carrier counts zero copies")
    res, _ = tier1_lookup(
        _frame({rsid: spec["plus_ref"] + spec["plus_alt"]}), {rsid: entry})
    assert _copies(res, rsid) == 1, (
        f"{rsid}: a genuine heterozygote must count one copy")


# ── the repository-wide invariant ───────────────────────────────────────────

def test_no_curated_row_stores_the_reference_base_as_its_risk_allele():
    """Repo-wide sweep against every locus with a verified plus-strand REF.

    Individual named guards catch the three loci already found; this catches
    the next one. Scoped to data/carrier_coordinates.tsv because those REF
    values are REF-verified against GRCh38.
    """
    from pathlib import Path

    from analyze import load_snp_database
    db = load_snp_database()
    root = Path(__file__).resolve().parent.parent.parent
    offenders = []
    for line in (root / "data" / "carrier_coordinates.tsv").read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        c = line.split("\t")
        if len(c) < 5 or not c[2].isdigit():
            continue
        rsid, ref = c[0], c[3].strip().upper()
        entry = db.get(rsid)
        if not entry:
            continue
        ra = str(entry.get("risk_allele", "")).upper()
        if len(ra) == 1 and len(ref) == 1 and ra == ref:
            offenders.append(
                f"{rsid} ({entry.get('gene')} {entry.get('name')}): "
                f"risk_allele {ra} == GRCh38 REF")
    assert not offenders, (
        "curated rows store the reference base as pathogenic, which turns a "
        "homozygous-reference genotype into an affected call:\n  "
        + "\n  ".join(offenders))


def test_no_dosage_counting_row_can_manufacture_a_pathogenic_call():
    """The invariant the named guards above are three instances of.

    The existing sweep is scoped to data/carrier_coordinates.tsv. That file is
    a carrier panel, so it does not list pharmacogenomic loci — and that gap is
    not hypothetical: DPYD rs67376798 stored the plus-strand REF 'T' as its
    risk allele, passed the orientability check, and returned TWO copies of a
    fluoropyrimidine-toxicity allele for a reference genome. No test saw it,
    because the sweep could not reach it.

    This states the property directly instead of enumerating a file. A row is
    dangerous when BOTH hold:

      * ``curated_row_is_orientable`` lets it through, so the dosage path
        actually counts letters rather than refusing, and
      * the counted allele is the authoritative plus-strand REF.

    Then a homozygous-reference genome — the overwhelmingly likely genotype at
    a rare pathogenic locus — scores two copies and reports as affected.

    Scoped to the rows data/allele_reconciliation.tsv triages as
    RARE_PATHOGENIC. Common GWAS loci are excluded deliberately, not for
    convenience: for a common variant the reference base genuinely can be the
    risk allele, so the same pattern there is correct biology rather than a
    defect, and including them would make this assert something false.
    """
    import csv
    from pathlib import Path

    from analyze import curated_row_is_orientable, load_snp_database

    root = Path(__file__).resolve().parent.parent.parent
    recon = root / "data" / "allele_reconciliation.tsv"
    if not recon.exists():
        pytest.skip("run tools/build_allele_reconciliation.py first")

    db = load_snp_database()
    checked, offenders = 0, []
    with recon.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row["source"] != "snp_database"
                    or row["field"] != "risk_allele"
                    or row["triage_population"] != "RARE_PATHOGENIC"):
                continue
            ref = (row["authoritative_ref"] or "").strip().upper()
            if len(ref) != 1:
                continue                      # indel site; a different guard
            entry = db.get(row["rsid"])
            if not entry:
                continue
            allele = str(entry.get("risk_allele", "")).strip().upper()
            if len(allele) != 1:
                continue                      # sentinel; the counter refuses it
            checked += 1
            orientable, _ = curated_row_is_orientable(
                row["rsid"], allele, entry.get("category", ""))
            if orientable and allele == ref:
                offenders.append(
                    f"{row['rsid']} ({entry.get('gene')} {entry.get('name')}): "
                    f"risk_allele {allele} is the GRCh38 REF and the row is "
                    f"orientable, so {ref * 2} counts 2 pathogenic copies")

    assert checked >= 20, (
        f"only {checked} rare-pathogenic rows were reachable; this guard is "
        f"not covering enough of the database to be meaningful")
    assert not offenders, (
        f"{len(offenders)} row(s) can manufacture a pathogenic call from a "
        f"reference genome:\n  " + "\n  ".join(offenders))
