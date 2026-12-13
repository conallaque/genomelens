# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CPIC's entry for the phenotype a person HAS has to reach their own drug card (E-278).

WHAT WENT WRONG. `scripts/build_cpic_cc0_tables.py` flattens CPIC's recommendation rows into one
`dosing_recommendation` string and caps it at six phenotype lines (`MAX_LINES`), appending "N further phenotype rows:
see the guideline". `pgx.core.analyze_drug_database` copied only that capped string onto the finding, and
`report.pages.pgx` re-parsed it. Its sort puts poor-metabolizer rows first, so the six that survived were about
phenotypes the reader does not have, and the person's own row was the one cut -- amitriptyline has 27 phenotype lines
and sertraline 34. A CYP2C9 intermediate metabolizer was shown no fluvastatin entry while CPIC publishes "prescribe
<=40mg per day"; a NUDT15 intermediate metabolizer was shown none while CPIC publishes a Strong 30-80% dose cut.

WHY THESE TESTS RUN THE WHOLE PATH. E-274 was shipped half-fixed because its two ends were tested and nothing drove
the span between them. The gap here is in that same middle: one `findings.append` dropping a field. So every case
below starts at `analyze_drug_database` with a real genotype frame, carries the real committed CPIC table, and ends at
the rendered HTML. Nothing is hand-built except the genotypes and the phenotype calls.

The expectations are CPIC's own text, read from `data/cpic_cc0/drug_table.json` at run time rather than pasted here,
so a table refresh updates them and a dropped row still fails.
"""
from __future__ import annotations

import re

import pandas as pd
import pytest

import pgx.core as pc
from report.pages.pgx import _build_drug_database_html

#: (drug, {gene: (printed phenotype, code)}, the CPIC entry label that must be shown as theirs)
#: Every row is one of the pairs Lane C's rc21 audit flagged as "no entry" on a non-normal call.
FLAGGED = [
    ("sertraline", {"CYP2C19": ("Rapid Metabolizer (RM)", "RM")}, "CYP2C19 Rapid Metabolizer"),
    ("sertraline", {"CYP2C19": ("Ultra-rapid Metabolizer (UM)", "UM")}, "CYP2C19 Ultrarapid Metabolizer"),
    ("sertraline", {"CYP2C19": ("Intermediate Metabolizer (IM)", "IM")}, "CYP2C19 Intermediate Metabolizer"),
    ("amitriptyline", {"CYP2C19": ("Rapid Metabolizer (RM)", "RM"), "CYP2D6": ("Intermediate Metabolizer (IM)", "IM")},
     "CYP2C19 Rapid Metabolizer + CYP2D6 Intermediate Metabolizer"),
    ("clomipramine", {"CYP2D6": ("Intermediate Metabolizer (IM)", "IM")}, "CYP2D6 Intermediate Metabolizer"),
    ("doxepin", {"CYP2D6": ("Intermediate Metabolizer (IM)", "IM")}, "CYP2D6 Intermediate Metabolizer"),
    ("imipramine", {"CYP2D6": ("Intermediate Metabolizer (IM)", "IM")}, "CYP2D6 Intermediate Metabolizer"),
    ("trimipramine", {"CYP2D6": ("Intermediate Metabolizer (IM)", "IM")}, "CYP2D6 Intermediate Metabolizer"),
    ("fluvastatin", {"CYP2C9": ("Intermediate Metabolizer (IM)", "IM"), "SLCO1B1": ("Normal Function", "NM")},
     "CYP2C9 Intermediate Metabolizer"),
    ("fluvastatin", {"CYP2C9": ("Normal Metabolizer (NM)", "NM"), "SLCO1B1": ("Poor Function", "PM")},
     "SLCO1B1 Poor Function"),
    ("fluvastatin", {"CYP2C9": ("Normal Metabolizer (NM)", "NM"), "SLCO1B1": ("Decreased Function", "IM")},
     "SLCO1B1 Decreased Function"),
    # Both genes away from normal at once. Replaying rc21's 50 genomes showed these two combinations are REAL and
    # were missing from the cases above, which is the gap a hand-built case list always has: 3 genomes carry
    # CYP2C9 IM with SLCO1B1 decreased function, and 3 carry CYP2C19 IM with CYP2D6 IM on the tricyclics.
    ("fluvastatin", {"CYP2C9": ("Intermediate Metabolizer (IM)", "IM"), "SLCO1B1": ("Decreased Function", "IM")},
     "CYP2C9 Intermediate Metabolizer + SLCO1B1 Decreased Function"),
    ("amitriptyline", {"CYP2C19": ("Intermediate Metabolizer (IM)", "IM"), "CYP2D6": ("Intermediate Metabolizer (IM)", "IM")},
     "CYP2C19 Intermediate Metabolizer + CYP2D6 Intermediate Metabolizer"),
    # rosuvastatin is NOT here: its dose depends on ABCG2, which this report genotypes but does not phenotype, so no
    # entry can be singled out for it. See the ABCG2 tests below.
    ("azathioprine", {"NUDT15": ("Intermediate Metabolizer (IM)", "IM"), "TPMT": ("Normal Metabolizer (NM)", "NM")},
     "NUDT15 Intermediate Metabolizer"),
    ("mercaptopurine", {"NUDT15": ("Intermediate Metabolizer (IM)", "IM"), "TPMT": ("Normal Metabolizer (NM)", "NM")},
     "NUDT15 Intermediate Metabolizer"),
    ("thioguanine", {"NUDT15": ("Intermediate Metabolizer (IM)", "IM"), "TPMT": ("Normal Metabolizer (NM)", "NM")},
     "NUDT15 Intermediate Metabolizer"),
    # CYP3A5's direction is inverted, so a non-expresser is the one who takes the STANDARD dose. Batch 21 gave the
    # band CPIC's name; this pins the entry that name now reaches.
    ("tacrolimus", {"CYP3A5": ("Poor Metabolizer (non-expressor)", "PM")}, "CYP3A5 Poor Metabolizer"),
    ("tacrolimus", {"CYP3A5": ("Intermediate Metabolizer (intermediate expressor)", "IM")},
     "CYP3A5 Intermediate Metabolizer"),
]


@pytest.fixture(autouse=True)
def _commercial_build(monkeypatch):
    """The default build reads CPIC's CC0 table, which is the one with structured rows."""
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)


@pytest.fixture(autouse=True)
def _entries_as_cpic_wrote_them(monkeypatch):
    """These tests check WHICH of CPIC's entries reaches each slot of the card (E-278), so each slot shows the entry's own text here.
    What a slot prints is the one display policy's business (DRUG-HIDE-01, `core/pgx_display_policy.py`): the pointer to the
    guideline by default, which `test_by_default_every_entry_prints_the_pointer` checks with the policy in place."""
    import report.pages.pgx as page
    monkeypatch.setattr(page, "display_text", lambda gene, drug, phenotype, source_text, **_kw: source_text or "")


def _cc0_records() -> list[dict]:
    recs = pc._load_drug_database()
    if not recs or {r.get("source") for r in recs} != {"CPIC (CC0)"}:
        pytest.skip("this build does not read the CPIC CC0 table")
    return recs


def _finding_for(drug: str) -> dict:
    """One finding for `drug`, built by `analyze_drug_database` from a frame that types its markers.

    The record chosen is the one with the most recommendation rows, which is the CPIC guideline row rather than a
    second entry for the same drug under another gene."""
    recs = [r for r in _cc0_records() if r["drug_name"] == drug and r.get("snp_markers")]
    if not recs:
        pytest.skip(f"no CPIC CC0 record with markers for {drug}")
    record = max(recs, key=lambda r: len(r.get("recommendations") or []))
    frame = pd.DataFrame({"genotype": {m: "AG" for m in record["snp_markers"]}})
    found = [f for f in pc.analyze_drug_database(frame)
             if f["drug"] == drug and len(f.get("recommendations") or []) == len(record["recommendations"])]
    assert found, f"analyze_drug_database returned no {drug} finding carrying its recommendation rows"
    return found[0]


def _render(drug: str, calls: dict) -> str:
    per_gene = {g: {"phenotype": p, "phenotype_code": c} for g, (p, c) in calls.items()}
    return _build_drug_database_html([_finding_for(drug)], per_gene)


def _yours(html: str) -> list[str]:
    """The entry labels shown under 'For your phenotype'."""
    block = re.search(r'db-drug-mine-h">For your phenotype</div><ul class="db-drug-recs">(.*?)</ul>', html, re.S)
    return re.findall(r"<strong>(.*?):</strong>", block.group(1), re.S) if block else []


def _nomatch(html: str) -> str:
    m = re.search(r'<div class="db-drug-nomatch">(.*?)</div>', html, re.S)
    return re.sub(r"<[^>]+>", "", m.group(1)) if m else ""


# ── the seam the defect sat in ────────────────────────────────────────────────

def test_by_default_every_entry_prints_the_pointer(monkeypatch):
    """DRUG-HIDE-01: with the display policy in place, the slot for the person's phenotype and every folded slot print the pointer to
    the guideline; the entry's phenotype label still says which slot is theirs."""
    import report.pages.pgx as page
    from core import pgx_display_policy as policy
    monkeypatch.setattr(page, "display_text", policy.display_text)
    html = _render("sertraline", {"CYP2C19": ("Intermediate Metabolizer (IM)", "IM")})
    advice = re.findall(r"<li><strong>[^<]*:</strong> (.*?)</li>", html, re.S)
    assert len(advice) > 1 and set(advice) == {policy.DRUG_TEXT_POINTER}
    assert _yours(html) == ["CYP2C19 Intermediate Metabolizer"]


def test_the_finding_carries_cpic_s_whole_recommendation_table():
    """`analyze_drug_database` must pass `recommendations` through, not only the capped summary.

    THIS IS THE LINE THAT WAS MISSING. Every test below would still pass with the page reading a complete list
    handed to it directly, which is how the defect survived two green tests either side of it."""
    recs = {r["drug_name"]: r for r in _cc0_records() if r.get("recommendations")}
    assert recs, "the CPIC table holds no structured recommendation rows"
    markers = sorted({m for r in recs.values() for m in (r.get("snp_markers") or [])})
    found = pc.analyze_drug_database(pd.DataFrame({"genotype": {m: "AG" for m in markers}}))
    carried = [f for f in found if f["drug"] in recs and f.get("recommendations")]
    assert carried, "no finding carried CPIC's recommendation rows"
    for f in carried:
        assert len(f["recommendations"]) == len(recs[f["drug"]]["recommendations"])


def test_every_phenotype_cpic_publishes_is_rendered_not_just_the_first_six():
    """The capped summary holds at most six phenotype lines; the card must show every one CPIC publishes."""
    big = [r for r in _cc0_records()
           if len({tuple(x["phenotypes"]) for x in (r.get("recommendations") or [])}) > 6 and r.get("snp_markers")]
    assert big, "no drug in the table has more than six phenotype combinations to lose"
    for record in big:
        html = _build_drug_database_html([_finding_for(record["drug_name"])], {})
        want = len({tuple(x["phenotypes"]) for x in record["recommendations"]})
        assert len(re.findall(r"<strong>.*?:</strong>", html, re.S)) == want, (
            f'{record["drug_name"]}: the card shows fewer entries than CPIC publishes')


# ── the pairs rc21 flagged ────────────────────────────────────────────────────

@pytest.mark.parametrize("drug,calls,label", FLAGGED, ids=[f"{d}-{'+'.join(c)}-{lab}" for d, c, lab in FLAGGED])
def test_cpic_s_entry_for_the_called_phenotype_is_shown_as_theirs(drug, calls, label):
    html = _render(drug, calls)
    assert label in _yours(html), (
        f"{drug}: CPIC publishes {label!r} and the card did not show it for this call; shown: {_yours(html)}")
    assert not _nomatch(html), f"{drug}: a card with a matching entry must not also say none was found"


@pytest.mark.parametrize("drug,calls,label", FLAGGED, ids=[f"{d}-{'+'.join(c)}" for d, c, _lab in FLAGGED])
def test_the_advice_shown_is_the_text_cpic_publishes_for_that_phenotype(drug, calls, label):
    """Not merely that an entry appears: that its advice is CPIC's own text for that phenotype."""
    finding = _finding_for(drug)
    rows = [r for r in finding["recommendations"] if " + ".join(r["phenotypes"]) == label]
    assert rows, f"{label} is not a phenotype combination CPIC publishes for {drug}"
    html = _build_drug_database_html([finding], {g: {"phenotype": p, "phenotype_code": c} for g, (p, c) in calls.items()})
    block = re.search(rf'<strong>{re.escape(label)}:</strong>(.*?)</li>', html, re.S)
    assert block, f"{drug}: {label} is not rendered"
    shown = re.sub(r"\s+", " ", block.group(1))
    head = re.sub(r"\s+", " ", rows[0]["text"])[:60].replace("<=", "&lt;=")
    assert head.split("(")[0].strip()[:40] in shown.replace("&le;", "<=").replace("&#8804;", "<="), (
        f"{drug} {label}: the advice shown is not CPIC's text")


# ── the two things that must stay different ───────────────────────────────────

def test_a_phenotype_cpic_declined_to_dose_shows_cpic_s_own_answer():
    """THIS TEST USED TO SAY venlafaxine held no entry for a CYP2D6 intermediate metabolizer, and that was false.

    It was the "one benign pair" of rc21's flagged set, and the premise came from the FILTERED table: CPIC's
    recommendation endpoint has, for that phenotype, "No action recommended based on genotype for venlafaxine because
    of minimal evidence", classified "No Recommendation". The builder dropped every such row, so the card said the
    guideline had no entry when the guideline had considered the phenotype and given its answer. Kept, the reader
    is shown that answer in CPIC's words, with its classification."""
    html = _render("venlafaxine", {"CYP2D6": ("Intermediate Metabolizer (IM)", "IM")})
    assert _yours(html) == ["CYP2D6 Intermediate Metabolizer"]
    assert "No action recommended based on genotype for venlafaxine" in html
    assert "(No Recommendation)" in html, "the classification must be shown, so it does not read as a dosing instruction"
    assert not _nomatch(html)


def test_every_phenotype_this_engine_can_call_has_a_row_on_every_card():
    """The coordinator's rule: say "no entry" only where CPIC truly publishes none.

    With the normal-label rows (E-280) and the No Recommendation rows kept, CPIC publishes a row for EVERY phenotype
    the engine can call, on every drug card it can produce -- measured at the 2026-12-01 snapshot. So the plain
    sentence below is unreachable from real data today, which is the rule enforced by construction. This pins that:
    if a refresh ever brings back a gap, it fails here and names it rather than printing a sentence nobody checked."""
    names = {"NM": ("Normal Metabolizer", "Normal Function"), "IM": ("Intermediate Metabolizer", "Decreased Function"),
             "PM": ("Poor Metabolizer", "Poor Function"), "RM": ("Rapid Metabolizer",),
             "UM": ("Ultrarapid Metabolizer",), "IF": ("Increased Function",)}
    gaps = []
    for r in _cc0_records():
        if not r.get("snp_markers") or not r.get("recommendations"):
            continue
        for gene in r["genes"]:
            for _act, _label, code, _cls in (pc.GENES.get(gene) or {}).get("phenotype_bins", []):
                want = {f"{gene} {n}" for n in names.get(code, ())}
                if want and not any(p in want for x in r["recommendations"] for p in x["phenotypes"]):
                    gaps.append((r["drug_name"], gene, code))
    assert not gaps, f"phenotypes the engine can call with no CPIC row at all: {gaps}"


def _synthetic(rows: list[dict], genes: list[str]) -> dict:
    """A finding built by hand, for the ONE branch real data cannot reach any more (see the test above)."""
    return {"drug": "synthetic", "genes": genes, "snp_markers": ["rs1"], "matched_snps": [{"rsid": "rs1", "genotype": "AG"}],
            "n_matched": 1, "n_markers": 1, "phenotypes": [], "source": "CPIC (CC0)",
            "recommendation": "CPIC guideline (synthetic), CPIC level A.", "recommendations": rows}


def test_the_plain_sentence_fires_only_where_no_row_names_the_phenotype():
    """Synthetic, and labeled so: the branch is a guard for future data, and nothing real reaches it today."""
    rows = [{"phenotypes": ["CYP2D6 Poor Metabolizer"], "populations": ["general"], "classification": "Strong",
             "text": "Avoid."}]
    html = _build_drug_database_html([_synthetic(rows, ["CYP2D6"])],
                                     {"CYP2D6": {"phenotype": "Intermediate Metabolizer (IM)", "phenotype_code": "IM"}})
    assert "This guideline table lists no entry for the phenotype called on this genome" in _nomatch(html)


def test_the_plain_sentence_is_never_said_off_a_capped_list():
    """E-279. On a capped summary the entries are incomplete, so "no entry covers this" cannot be said at all.

    Reverting the page to parse the capped string -- which is what `recommendations: []` reproduces here -- must bring
    back the sentence that sends the reader to the entries, not the one that claims there are none."""
    finding = dict(_finding_for("sertraline"), recommendations=[])
    assert "further phenotype rows" in finding["recommendation"], "this drug's summary is not capped"
    html = _build_drug_database_html([finding], {"CYP2C19": {"phenotype": "Rapid Metabolizer (RM)",
                                                             "phenotype_code": "RM"}})
    said = _nomatch(html)
    assert "read the entries against the call above" in said
    assert "no entry for the phenotype" not in said


def test_the_sentence_speaks_for_the_table_and_not_for_cpic():
    """Even where it is true, the sentence speaks for this table: a filter that creeps back into the build would
    make "CPIC publishes none" false again, and "this table lists none" would stay true."""
    rows = [{"phenotypes": ["CYP2D6 Poor Metabolizer"], "populations": ["general"], "classification": "Strong",
             "text": "Avoid."}]
    said = _nomatch(_build_drug_database_html(
        [_synthetic(rows, ["CYP2D6"])], {"CYP2D6": {"phenotype": "Intermediate Metabolizer (IM)", "phenotype_code": "IM"}}))
    assert "This guideline table" in said
    assert "CPIC" not in said


def test_a_row_naming_the_phenotype_alongside_an_unsettled_gene_names_that_gene():
    """Rows exist for the called phenotype, but every one also names a gene this genome did not settle. Saying "no
    entry" there would be false; the page says which gene would decide it."""
    rows = [{"phenotypes": ["CYP2B6 Normal Metabolizer", "CYP2C19 Normal Metabolizer"], "populations": ["general"],
             "classification": "Strong", "text": "Standard dose."}]
    said = _nomatch(_build_drug_database_html(
        [_synthetic(rows, ["CYP2B6", "CYP2C19"])],
        {"CYP2C19": {"phenotype": "Normal Metabolizer (NM)", "phenotype_code": "NM"}}))
    assert "CYP2B6 not determined on this genome" in said
    assert "no entry for the phenotype" not in said


# ── a card gene this panel never types ───────────────────────────────────────

def test_an_untyped_card_gene_takes_cpic_s_no_result_row():
    """E-280 brought back all-normal rows under their full names, and those name genes this panel never types. A
    CYP2C19 normal metabolizer on sertraline then matched NOTHING and was told the table held no entry for their
    phenotype, while it held exactly that phenotype. That was E-279's error again, made by the fix for E-280;
    rendering caught it. No module of this report reads a CYP2B6 site, so CPIC's "No Result" row is this genome's."""
    html = _render("sertraline", {"CYP2C19": ("Normal Metabolizer (NM)", "NM")})
    assert "CYP2B6 No Result + CYP2C19 Normal Metabolizer" in _yours(html), f"shown {_yours(html)}"
    assert "lists no entry" not in html


# ── a card gene the report GENOTYPES but does not phenotype ──────────────────

#: The rosuvastatin cards of two real genomes in a 50-genome run, by the rs2231142 copies their own report prints.
ABCG2_CARRIERS = [
    ("Q141K homozygote, SLCO1B1 normal", {"SLCO1B1": ("Normal Function", "NM")}),
    ("Q141K heterozygote, SLCO1B1 decreased", {"SLCO1B1": ("Decreased Function", "IM")}),
]


@pytest.mark.parametrize("who,calls", ABCG2_CARRIERS, ids=[w for w, _c in ABCG2_CARRIERS])
def test_rosuvastatin_singles_out_no_entry_without_abcg2_s_phenotype(who, calls):
    """THE CASE THAT FORCED THIS. ABCG2 is not untested here: rs2231142 is read for the uric-acid score and printed
    on the same report. Treated as untested, a Q141K homozygote was shown "ABCG2 No Result + SLCO1B1 Normal
    Function: prescribe desired starting dose" as their own row, while CPIC's row for ABCG2 poor function is
    "prescribe <=20mg as a starting dose" -- the hidden dose cap E-278 was about, put back by its own fix. Without
    ABCG2's phenotype no rosuvastatin entry can be singled out, so none is, and the page says why."""
    html = _render("rosuvastatin", calls)
    assert not _yours(html), f"{who}: an entry was singled out without ABCG2's phenotype: {_yours(html)}"
    said = _nomatch(html)
    assert "ABCG2 is genotyped on this genome (rs2231142)" in said and "dose depends on it" in said, said
    assert "<=20mg" in html or "≤20mg" in html, "the ABCG2 dose cap must still be among the entries listed"


def test_every_card_gene_without_a_pgx_card_is_classified():
    """No card gene may be treated as untested by default. A gene with no PGx gene card is either READ elsewhere and
    not phenotyped (then it blocks, like ABCG2), never read (then CPIC's "No Result" row applies, like CYP2B6), or an
    HLA gene whose condition each row now states in its own text (E-281). A new one fails here until it is decided."""
    from report.pages.pgx import _READ_NOT_PHENOTYPED
    unread = {"CYP2B6"}
    others = sorted({g for r in _cc0_records() if r.get("snp_markers") and r.get("recommendations")
                     for g in r["genes"] if g not in pc.GENES})
    unclassified = [g for g in others if g not in _READ_NOT_PHENOTYPED and g not in unread and not g.startswith("HLA")]
    assert not unclassified, f"card genes with no PGx card and no decision: {unclassified}"
    import pathlib
    root = pathlib.Path(pc.__file__).resolve().parents[1]
    readers = " ".join(p.read_text() for p in (root / "core" / "biomarkers.py", root / "wellness" / "bloodwork.py"))
    for gene, site in _READ_NOT_PHENOTYPED.items():
        assert site in readers, f"{gene}'s site {site} is no longer read; it may be untested after all"


def test_an_untyped_gene_named_as_normal_is_not_assumed():
    """The other side: a row naming the untyped gene as NORMAL assumes a result this genome does not have."""
    yours = _yours(_render("sertraline", {"CYP2C19": ("Normal Metabolizer (NM)", "NM")}))
    assert "CYP2B6 Normal Metabolizer + CYP2C19 Normal Metabolizer" not in yours


# ── E-280: a "Normal" label is not a synonym for "no action" ──────────────────

#: (drug, gene, the phrase CPIC's normal-metabolizer row must carry). Every one was dropped from the table by its
#: own phenotype label until E-280.
NORMAL_ROWS = [
    # The one that mattered. CYP3A5's direction is INVERTED: the expresser is the person who clears tacrolimus fast
    # and needs MORE drug, and the gene card already says "Increase initial dose ~2x". Dropping this row left the
    # drug block telling that same reader no entry applied.
    ("tacrolimus", "CYP3A5", "Increase starting dose 1.5 to 2 times"),
    ("atomoxetine", "CYP2D6", "increase to"),
    ("omeprazole", "CYP2C19", "Consider increasing dose by 50-100%"),
]


@pytest.mark.parametrize("drug,gene,phrase", NORMAL_ROWS, ids=[f"{d}-{g}" for d, g, _p in NORMAL_ROWS])
def test_a_normal_metabolizer_is_shown_the_row_cpic_publishes_for_them(drug, gene, phrase):
    html = _render(drug, {gene: ("Normal Metabolizer (NM)", "NM")})
    shown = _yours(html)
    assert f"{gene} Normal Metabolizer" in shown, f"{drug}: {gene} normal metabolizer was shown {shown}"
    assert phrase in html, f"{drug}: the advice shown is not the one CPIC publishes for a normal metabolizer"


def test_a_cyp3a5_expresser_called_by_the_engine_is_shown_the_increase():
    """E-280's headline case, driven from a GENOTYPE through the engine rather than from a hand-built call.

    No genome in the 50-genome cohort is rs776746 TT, so no replay reaches it; the call has to be made here. TT is
    *1/*1, an expresser, which CPIC names "Normal Metabolizer" for tacrolimus and gives a Strong 1.5-2x increase --
    the row the label filter used to drop, while the gene card above it already said to raise the dose."""
    call = pc._analyze_gene("CYP3A5", pc.GENES["CYP3A5"],
                            pd.DataFrame.from_dict({"rs776746": {"genotype": "TT"}}, orient="index"))
    assert call["phenotype_code"] == "NM", call["phenotype"]
    html = _build_drug_database_html([_finding_for("tacrolimus")], {"CYP3A5": call})
    assert _yours(html) == ["CYP3A5 Normal Metabolizer"], f"the expresser was shown {_yours(html)}"
    assert "Increase starting dose 1.5 to 2 times" in html
    gene_card_advice = next(r["NM"] for r in pc.GENES["CYP3A5"]["drug_recs"] if "acrolimus" in r["drug"])
    assert "Increase" in gene_card_advice, "the gene card and the drug block must point the same way"


def test_no_row_in_the_table_is_the_bare_placeholder():
    """Keeping all-normal rows also let through rows whose whole recommendation is the literal "n/a"
    (fluvastatin, three of them). They say nothing and must not reach a card."""
    bare = [(r["drug_name"], x["phenotypes"]) for r in _cc0_records()
            for x in (r.get("recommendations") or []) if x["text"].strip(" .").lower() == "n/a"]
    assert not bare, f"placeholder rows reached the table: {bare}"


# ── E-281: a row must carry the condition that selects it ─────────────────────

def test_a_row_conditioned_on_an_untyped_gene_says_so_in_its_advice():
    """CPIC keeps the HLA status in `lookupkey`, not in `phenotypes`, so two rows that say OPPOSITE things arrive
    under one phenotype name.

    On phenytoin, "CYP2C9 Intermediate Metabolizer" is both "No adjustments needed from typical dosing strategies"
    (HLA-B*15:02 negative) and "If patient is phenytoin-naive, do not use phenytoin" (positive). Merged with nothing
    to tell them apart, a reader cannot know which is theirs -- on the drugs where that costs the most. Each text now
    leads with its own condition."""
    for drug in ("phenytoin", "fosphenytoin"):
        rows = [x for r in _cc0_records() if r["drug_name"] == drug
                for x in (r.get("recommendations") or []) if "do not use phenytoin" in x["text"]]
        assert rows, f"{drug}: the phenytoin-naive row is missing"
        for x in rows:
            assert "[HLA-B *15:02 positive]" in x["text"], (
                f"{drug}: a 'do not use' row that applies only to HLA-B*15:02 carriers does not say so: {x['text'][:90]}")
    safe = [x for r in _cc0_records() if r["drug_name"] == "phenytoin"
            for x in (r.get("recommendations") or []) if "No adjustments needed" in x["text"]]
    assert safe and all("[HLA-B " in x["text"] for x in safe), (
        "the 'no adjustments needed' rows must state the HLA-B status they assume")


def test_every_row_whose_lookup_depends_on_an_unnamed_gene_states_it():
    """The general rule, so the two drugs above cannot be special-cased: no row may be selected by a gene its
    phenotype name does not mention without naming that gene in its advice."""
    missing = []
    for r in _cc0_records():
        named = {p.split(" ")[0] for x in (r.get("recommendations") or []) for p in x["phenotypes"]}
        for x in (r.get("recommendations") or []):
            own = {p.split(" ")[0] for p in x["phenotypes"]}
            for gene in sorted(set(r["genes"]) - own):
                if gene.startswith("HLA") and gene in named:
                    continue
                if gene.startswith("HLA") and f"[{gene} " not in x["text"]:
                    missing.append((r["drug_name"], x["phenotypes"], gene))
    assert not missing, f"rows selected by an unnamed gene that do not state it: {missing[:6]}"


# ── the rule that only bites once every row is shown ──────────────────────────

def test_an_entry_that_leaves_a_gene_out_is_not_yours_unless_that_gene_is_normal():
    """The builder strips a normal or indeterminate label from a row's name, so a row printed "CYP2D6 Intermediate
    Metabolizer" on a two-gene card means "CYP2C19 normal or undetermined, CYP2D6 intermediate".

    With six entries this never came up; with 27 it decides which one a person is shown. A CYP2C19 rapid metabolizer
    must be given the row that names their CYP2C19, not the one that assumes it away."""
    html = _render("amitriptyline", {"CYP2C19": ("Rapid Metabolizer (RM)", "RM"),
                                     "CYP2D6": ("Intermediate Metabolizer (IM)", "IM")})
    yours = _yours(html)
    assert "CYP2C19 Rapid Metabolizer + CYP2D6 Intermediate Metabolizer" in yours
    assert "CYP2D6 Intermediate Metabolizer" not in yours, (
        "the single-gene row assumes a normal CYP2C19 and is not this person's")


def test_a_gene_left_out_is_yours_when_yours_is_normal():
    """The other side of the same rule, so it cannot be satisfied by refusing every short row."""
    yours = _yours(_render("fluvastatin", {"CYP2C9": ("Intermediate Metabolizer (IM)", "IM"),
                                           "SLCO1B1": ("Normal Function", "NM")}))
    assert yours == ["CYP2C9 Intermediate Metabolizer"]


def test_an_undetermined_gene_still_singles_out_no_entry():
    """Unchanged behavior: a gene this genome could not call leaves the card unable to pick an entry."""
    said = _nomatch(_render("fluvastatin", {"CYP2C9": ("Intermediate Metabolizer (IM)", "IM"),
                                            "SLCO1B1": ("Indeterminate", "IND")}))
    assert "not determined on this genome" in said
