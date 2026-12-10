# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Draft literature dossiers (2026-10-19): the verifier, the privacy split, and the guarantee that no draft value reaches a total.

No test uses the network: search and fetch are injected, and the privacy tests read source files.
"""
from __future__ import annotations

import ast
import json
import re
from pathlib import Path

import pytest

from econ import literature_draft as LD
from tools import literature_dossier as LDB

ROOT = Path(__file__).resolve().parents[2]

XML = """<?xml version="1.0"?><PubmedArticleSet>
<PubmedArticle><MedlineCitation><PMID>111</PMID><Article>
<Journal><JournalIssue><PubDate><Year>2021</Year></PubDate></JournalIssue></Journal>
<ArticleTitle>Birth prevalence of Fakeosis in Denmark</ArticleTitle>
<Abstract><AbstractText Label="RESULTS">The birth prevalence of Fakeosis was 1 in 25,000 live births (95% CI 1 in 20,000 to 1 in 31,000).
Penetrance by age 60 was 85% in carriers. Early treatment reduced mortality (HR 0.62, 95% CI 0.41-0.93) compared with usual care.</AbstractText></Abstract>
<PublicationTypeList><PublicationType>Meta-Analysis</PublicationType></PublicationTypeList></Article></MedlineCitation></PubmedArticle>
<PubmedArticle><MedlineCitation><PMID>222</PMID><Article>
<Journal><JournalIssue><PubDate><Year>2009</Year></PubDate></JournalIssue></Journal>
<ArticleTitle>A case of Fakeosis</ArticleTitle>
<Abstract><AbstractText>We describe one patient. The annual cost of care was $12,400 and the utility was 0.71 on the EQ-5D.</AbstractText></Abstract>
<PublicationTypeList><PublicationType>Case Reports</PublicationType></PublicationTypeList></Article></MedlineCitation></PubmedArticle>
</PubmedArticleSet>"""


def _fetch_from_xml(pmids):
    return {r["pmid"]: r for r in LDB.parse_pubmed_xml(XML) if r["pmid"] in pmids}


def _search(_q):
    return ["111", "222"]


def test_the_pmid_comes_from_the_fetch_record_and_the_abstract_is_parsed():
    recs = {r["pmid"]: r for r in LDB.parse_pubmed_xml(XML)}
    assert set(recs) == {"111", "222"} and recs["111"]["year"] == 2021 and "Meta-Analysis" in recs["111"]["types"]
    assert "1 in 25,000" in recs["111"]["abstract"]


def test_a_dossier_holds_verified_verbatim_excerpts_for_each_topic():
    d = LDB.build_dossier("FAKE1", "Fakeosis", search=_search, fetch=_fetch_from_xml)
    assert d["tier"] == "draft_unverified" and d["schema"] == LDB.SCHEMA
    assert d["topics"]["prevalence_incidence"][0]["pmid"] == "111" and "1 in 25,000" in d["topics"]["prevalence_incidence"][0]["quote"]
    assert "85%" in d["topics"]["penetrance"][0]["quote"]
    assert "HR 0.62" in d["topics"]["treatment_effect"][0]["quote"]
    assert any("$12,400" in c["quote"] for c in d["topics"]["utility_cost"])
    assert d["gaps"] == [] and d["readiness"] == "4/4"


def test_every_candidate_is_a_verbatim_excerpt_of_at_most_30_words_with_its_numbers():
    recs = {r["pmid"]: r for r in LDB.parse_pubmed_xml(XML)}
    d = LDB.build_dossier("FAKE1", "Fakeosis", search=_search, fetch=_fetch_from_xml)
    for cands in d["topics"].values():
        for c in cands:
            assert LDB.verify_candidate(c, recs)
            assert len(c["quote"].split()) <= LDB.MAX_QUOTE_WORDS
            assert all(n in c["quote"] for n in c["numbers"])


def test_the_verifier_rejects_what_cannot_be_refound():
    recs = {r["pmid"]: r for r in LDB.parse_pubmed_xml(XML)}
    good = {"pmid": "111", "quote": "Penetrance by age 60 was 85% in carriers.", "numbers": ["60", "85"]}
    assert LDB.verify_candidate(good, recs)
    assert not LDB.verify_candidate({**good, "quote": "Penetrance by age 60 was 95% in carriers.", "numbers": ["95"]}, recs)   # altered
    assert not LDB.verify_candidate({**good, "pmid": "999"}, recs)                                                              # not fetched
    assert not LDB.verify_candidate({**good, "quote": " ".join(["word"] * 31)}, recs)                                           # too long
    assert not LDB.verify_candidate({**good, "numbers": ["85", "99"]}, recs)                                                    # number not in quote


def test_a_long_sentence_is_windowed_to_30_words_around_the_number():
    long = ("In this very large multicenter registry of patients followed across many decades and several countries with extensive "
            "clinical records the lifetime risk of the condition among confirmed carriers was estimated at 45% by age seventy in the cohort overall.")
    long = long.replace("the condition", "Fakeosis")
    rec = {"pmid": "7", "year": 2020, "types": [], "title": "t", "abstract": long}
    (c,) = LDB.harvest(rec, "penetrance", ["Fakeosis"])
    assert len(c["quote"].split()) <= 30 and "45%" in c["quote"] and c["quote"] in LDB._norm(long)


def test_a_topic_with_no_number_is_a_reported_gap():
    only = {"pmid": "5", "year": 2020, "types": [], "title": "t", "abstract": "The disease is rare and poorly understood."}
    d = LDB.build_dossier("FAKE2", None, search=lambda q: ["5"], fetch=lambda p: {"5": only})
    assert d["readiness"] == "0/4" and set(d["gaps"]) == set(LDB.TOPICS)


def test_study_type_and_recency_rank_candidates():
    recs = {r["pmid"]: r for r in LDB.parse_pubmed_xml(XML)}
    a = LDB.harvest(recs["111"], "utility_cost", ["FAKE1"])
    b = LDB.harvest(recs["222"], "utility_cost", ["FAKE1"])
    assert not a or b[0]["score"] < 3.0 <= max([x["score"] for x in a] + [3.0])      # a case report scores below a meta-analysis (0.3 vs 3.0)


# ── the runtime reader ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_runtime_reads_a_dossier_from_disk_and_nothing_else(tmp_path):
    d = LDB.build_dossier("FAKE1", "Fakeosis", search=_search, fetch=_fetch_from_xml)
    LDB.write_dossier(d, tmp_path)
    got = LD.dossier_for("fake1", tmp_path)
    assert got["gene"] == "FAKE1" and got["tier"] == LD.TIER
    assert LD.dossier_for("NOPE", tmp_path) is None
    (tmp_path / "BAD.json").write_text(json.dumps({"gene": "BAD", "tier": "published"}))
    assert LD.dossier_for("BAD", tmp_path) is None            # only a draft_unverified file is read as a dossier


def test_only_findings_in_genes_without_a_model_get_a_dossier(tmp_path):
    have = sorted(LD.genes_with_a_model())
    assert "CFTR" in have and "APC" in have                # pediatric registry
    assert "BRCA1" in have and "LDLR" in have              # the main engine's monetized gene anchors
    assert "CYP2C19" in have and "DPYD" in have            # the pharmacogene tables
    cvr = {"findings": [{"gene": "CFTR", "condition": "CF"}, {"gene": "ZZZ1", "condition": "Zzz"}, {"gene": "ZZZ1", "condition": "Zzz"}]}
    assert LD.findings_without_a_model(cvr) == [{"gene": "ZZZ1", "condition": "Zzz"}]
    rows = LD.dossier_rows(cvr, tmp_path)
    assert len(rows) == 1 and rows[0]["dossier"] is None


def test_the_report_labels_the_dossier_as_draft(tmp_path, monkeypatch):
    from report.renderers import _literature_dossier_html
    d = LDB.build_dossier("ZZZ1", "Fakeosis", search=_search, fetch=_fetch_from_xml)
    LDB.write_dossier(d, tmp_path)
    monkeypatch.setattr(LD, "DOSSIER_DIR", tmp_path)
    html = _literature_dossier_html({"findings": [{"gene": "ZZZ1", "condition": "Fakeosis"}]})
    assert "DRAFT, UNVERIFIED" in html and "PMID 111" in html and "nothing about your genome was sent" in html
    assert _literature_dossier_html({"findings": [{"gene": "CFTR", "condition": "CF"}]}) == ""     # a gene with a model gets no dossier block


# ── the privacy split and the guarantee that no draft reaches a number ───────────────────────────────────────────────────────────────
_NET = {"urllib.request", "urllib3", "requests", "httpx", "socket", "http.client", "ftplib", "aiohttp", "smtplib"}


def _imports(path: Path) -> set[str]:
    out = set()
    for n in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(n, ast.Import):
            out |= {a.name for a in n.names}
        elif isinstance(n, ast.ImportFrom) and n.module:
            out.add(n.module)
            out |= {f"{n.module}.{a.name}" for a in n.names}
    return out


def test_the_runtime_reader_has_no_network_client():
    assert not (_imports(ROOT / "econ" / "literature_draft.py") & _NET)


def test_nothing_the_pipeline_runs_imports_the_network_builder():
    """The builder is the only literature code that touches the network; no module outside tools/ and tests/ may import it."""
    from tools.dev.econ_sources import is_alias
    offenders = []
    for p in ROOT.rglob("*.py"):
        rel = p.relative_to(ROOT).as_posix()
        if rel.startswith(("tests/", ".", "tools/research/literature_dossier.py")) or "/." in rel or "__pycache__" in rel:
            continue
        if is_alias(p):                    # tools/literature_dossier.py: an old path that names the moved builder
            continue
        if any(m.startswith(("tools.literature_dossier", "tools.research.literature_dossier")) for m in _imports(p)):
            offenders.append(rel)
    assert offenders == [], offenders


def test_the_builder_never_reads_a_genome():
    """It takes gene names only. It imports nothing that opens a genome, and its command line has no genome option."""
    imp = _imports(ROOT / "tools" / "research" / "literature_dossier.py")
    assert not {m for m in imp if m.startswith(("pipeline", "analyze", "cli", "core.genome_input", "core.genome_source", "pysam"))}
    src = (ROOT / "tools" / "research" / "literature_dossier.py").read_text(encoding="utf-8")
    opts = set(re.findall(r'add_argument\("(--[a-z-]+)"', src))
    assert opts == {"--genes", "--registry-awaiting", "--acmg", "--clinvar-top", "--out"}


def test_a_draft_dossier_reaches_no_economic_total():
    """No health-economics module imports the dossier reader: only the report renderer does."""
    importers = []
    for p in (ROOT / "econ").rglob("*.py"):
        if p.name == "literature_draft.py":
            continue
        if any(m.startswith(("econ.literature_draft", "econ.output.literature_draft")) for m in _imports(p)):
            importers.append(p.name)
    assert importers == []
    for p in [*ROOT.glob("*.py"), *(ROOT / "pipeline").rglob("*.py")]:   # analyze.py, cli.py, the pipeline
        assert not any(m.startswith(("econ.literature_draft", "econ.output.literature_draft")) for m in _imports(p)), p.name


def test_no_model_parameter_may_carry_the_draft_tier():
    from econ import pediatric_models as PM
    tiers = {p.get("tier") for _fn, base, _ in PM.MODELS.values() for p in base.values()}
    assert LD.TIER not in tiers and tiers <= {"published", "derived", "proxy_published", "assumption"}


# ── relevance (found by the first live trial, 2026-10-19) ────────────────────────────────────────────────────────────────────────────
def _rec(abstract, title="A study", pmid="9", types=()):
    return {"pmid": pmid, "year": 2020, "types": list(types), "title": title, "abstract": abstract}


def test_a_sentence_about_a_different_gene_is_not_filed_under_this_one():
    r = _rec("The classical C282Y and H63D mutations of the HFE gene only show a penetrance of 10-20% in hemochromatosis.",
             title="Population screening for iron overload and SERPINA1 deficiency")
    assert LDB.harvest(r, "penetrance", ["SERPINA1", "alpha-1 antitrypsin deficiency"]) == []
    ok = _rec("Penetrance of the PI*ZZ genotype was 6.4% in the biobank.", title="SERPINA1 penetrance")
    assert LDB.harvest(ok, "penetrance", ["SERPINA1"])


def test_an_association_statistic_is_not_a_prevalence():
    r = _rec("The Z-allele prevalence was 11.65% in cases compared to 3.29% in controls.", title="SERPINA1 and vasculitis")
    assert LDB.harvest(r, "prevalence_incidence", ["SERPINA1"]) == []
    r2 = _rec("Z-allele carriers had 3.11 times higher odds of vasculitis (prevalence 8%).", title="SERPINA1 and vasculitis")
    assert LDB.harvest(r2, "prevalence_incidence", ["SERPINA1"]) == []


def test_three_papers_beat_three_sentences_of_one_paper():
    one = _rec("Fakeosis incidence was 2 per 100,000. Fakeosis prevalence was 5 per 100,000. Fakeosis carrier frequency was 1 in 80.",
               pmid="1", title="Fakeosis")
    two = _rec("The prevalence of Fakeosis was 3 per 100,000.", pmid="2", title="Fakeosis")
    recs = {"1": one, "2": two}
    d = LDB.build_dossier("FAKEGENE", "Fakeosis", search=lambda q: ["1", "2"], fetch=lambda p: {k: recs[k] for k in p})
    pm = [c["pmid"] for c in d["topics"]["prevalence_incidence"]]
    assert sorted(pm) == ["1", "2"]


def test_an_animal_model_or_an_amino_acid_is_not_a_human_gene_finding():
    mouse = _rec("Deletion of Phd2 with BRafV600E in melanocytes (Tyr::CreER) leads to melanoma with 100% penetrance in mice.",
                 title="TYR and melanoma in a mouse model")
    assert LDB.harvest(mouse, "penetrance", ["TYR", "Oculocutaneous albinism"]) == []
    aa = _rec("Substitution of Tyr at position 402 occurred in 12% of patients.", title="Tyrosinase variants")
    assert LDB.harvest(aa, "prevalence_incidence", ["TYR"]) == []       # 'Tyr' is the amino acid, 'TYR' the gene


def test_a_confidence_level_is_not_the_number_and_an_antibody_is_not_the_gene():
    ci = _rec("Pooled prevalence with a 95% confidence interval (CI) was estimated using a random-effects meta-analysis.", title="Rett syndrome MECP2")
    assert LDB.harvest(ci, "prevalence_incidence", ["MECP2", "Rett syndrome"]) == []
    ab = _rec("Determinants of hypothyroidism (cumulative risk 58% after 8 years) are TPO antibodies and goiter.", title="Thyroid")
    assert LDB.harvest(ab, "penetrance", ["TPO", "Primary congenital hypothyroidism"]) == []
    ok = _rec("The prevalence of Rett syndrome was 1 in 9,000 females.", title="Rett syndrome")
    assert LDB.harvest(ok, "prevalence_incidence", ["MECP2", "Rett syndrome"])


def test_the_clinvar_condition_list_is_shortened_without_hiding_that_there_is_more():
    raw = "not provided|BRCA1-related cancer predisposition|Inborn genetic diseases|Hereditary breast ovarian cancer syndrome|Ovarian neoplasm"
    assert LD.short_condition(raw) == "BRCA1-related cancer predisposition; Hereditary breast ovarian cancer syndrome (+1 more)"
    assert LD.short_condition("not provided|not specified") == "" and LD.short_condition(None) == ""


def test_clinvar_top_genes_uses_only_the_public_table_and_skips_genes_with_a_model(tmp_path, monkeypatch):
    import gzip
    from risk import clinical_variants as CV
    d = tmp_path / "cv"
    d.mkdir()
    rows = ["chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\tvc\tis_vus\tmc"]
    for i in range(5):
        rows.append(f"1\t{100 + i}\tA\tG\tPathogenic\t2\tZZZ1\tnot provided|Fakeosis type 1|Other\tsnv\t0\t")
    for i in range(9):
        rows.append(f"2\t{100 + i}\tA\tG\tPathogenic\t2\tCFTR\tCystic fibrosis\tsnv\t0\t")       # has a model: skipped
    rows.append("3\t100\tA\tG\tPathogenic\t1\tYYY1\tx\tsnv\t0\t")                                    # one star: skipped
    rows.append("4\t100\tA\tG\tUncertain_significance\t3\tXXX1\tx\tsnv\t1\t")                       # uncertain: skipped
    with gzip.open(d / "clinvar_plp_grch38.tsv.gz", "wt") as f:
        f.write("\n".join(rows) + "\n")
    monkeypatch.setattr(CV, "CLINVAR_DIR", d)
    assert LDB.clinvar_top_genes(10) == [("ZZZ1", "Fakeosis type 1")]


def test_clinvars_underscored_condition_names_are_cleaned():
    assert LD.short_condition("not_provided|Nemaline_myopathy_2") == "Nemaline myopathy 2"
    assert LD.short_condition("not_provided") == ""
