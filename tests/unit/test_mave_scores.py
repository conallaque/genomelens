# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The optional MaveDB assay-score pack (`core/mave_scores.py`, `report/mave_context.py`, `tools/builders/build_mavedb_pack.py`, `setup.py --mavedb`).

What is held here: only CC0 and CC BY 4.0 score sets are kept, and a set whose license changed between the search and the install-time re-read of its own
record is refused before its scores are fetched; a row is kept only where MaveDB's own mapping places it exactly (never by the assayed fragment's own
numbering); the investigators' own ranges are kept and nobody else's, and none carrying an ACMG code; the scores appear beside the variants the pages
already list (positive control), matched by protein change on the MANE Select transcript or by exact GRCh38 allele, with the set's URN, license and
publication and a plain caveat, and with no directive or drug wording; the flag runs only when named (never under --all); a bot challenge or the
download cap stops the install with nothing written.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON, AND NOT REAL MAVEDB DATA. The score sets, URNs (urn:mavedb:00000000-...), scores, titles and publications
below are made up; the MANE accessions are the public MANE v1.5 ones for the genes named. Nothing here touches the network: the builder is given a fake
client, and every test writes under a temporary GENOMELENS_HOME.
"""
from __future__ import annotations

import copy
import dataclasses
import gzip
import hashlib
import io
import json
import re
import sys
import urllib.error
from email.message import Message
from pathlib import Path

import pytest

import setup as S  # imported here, at collection: setup.py reads the reference folder once, when first imported
from core import evidence_packs as EP
from core import mave_scores as MV
from tools.builders import build_mavedb_pack as B

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_mave_scores_not_installed as BASE  # noqa: E402  (the not-installed test's synthetic inputs and baseline)

A, B_, C, D, E, F, G = (f"urn:mavedb:00000000-{x}-1" for x in "abcdefg")
TODAY = "2026-12-13"
MANE_HEADER = ("#NCBI_GeneID\tEnsembl_Gene\tHGNC_ID\tsymbol\tname\tRefSeq_nuc\tRefSeq_prot\tEnsembl_nuc\tEnsembl_prot\tMANE_status\tGRCh38_chr\tchr_start\t"
               "chr_end\tchr_strand\n")
MANE_ROWS = {"BRCA1": ("NM_007294.4", "NP_009225.1", "ENST00000357654.9", "ENSP00000350283.3"),
             "VHL": ("NM_000551.4", "NP_000542.1", "ENST00000256474.3", "ENSP00000256474.3"),
             "MLH1": ("NM_000249.4", "NP_000240.1", "ENST00000231790.8", "ENSP00000231790.3")}
MANE = {g: {"refseq_nuc": a, "refseq_prot": b, "ensembl_nuc": c, "ensembl_prot": d} for g, (a, b, c, d) in MANE_ROWS.items()}
PROTEIN_HEAD = ("accession,hgvs_pro,scores.score,mavedb.post_mapped_hgvs_g,mavedb.post_mapped_hgvs_p,mavedb.post_mapped_hgvs_c,"
                "mavedb.post_mapped_hgvs_at_assay_level,mavedb.post_mapped_vrs_id\n")
NUCLEOTIDE_HEAD = ("accession,hgvs_nt,scores.score,mavedb.post_mapped_hgvs_g,mavedb.post_mapped_hgvs_p,mavedb.post_mapped_hgvs_c,"
                   "mavedb.post_mapped_hgvs_at_assay_level,mavedb.post_mapped_vrs_id\n")


def mane_bytes() -> bytes:
    lines = [MANE_HEADER] + [f"GeneID:{i}\tENSG{i}\tHGNC:{i}\t{g}\tname\t{a}\t{b}\t{c}\t{d}\tMANE Select\tNC_000017.11\t1\t2\t-\n"
                             for i, (g, (a, b, c, d)) in enumerate(MANE_ROWS.items(), 1)]
    return gzip.compress("".join(lines).encode())


def protein_csv(urn: str = A) -> str:
    """Set A: protein-level. The assayed fragment counts from 1 a residue early, so its own names are one lower than the protein's (p.Met17Thr is p.Met18Thr)."""
    rows = [("1", "p.Met17Thr", "-1.5", "NP_009225.1:p.Met18Thr"), ("2", "p.Cys60Gly", "0.2", "NP_009225.1:p.Cys61Gly"),
            ("3", "p.Ala1Val", "0.5", "NA"), ("4", "p.Arg1Ala", "0.3", "NP_001245203.1:p.Arg246Ala"),
            ("5", "p.[Ala2Val;Arg3Lys]", "0.1", "NP_009225.1:p.[Ala2Val;Arg3Lys]"), ("6", "p.Leu22Ser", "NA", "NP_009225.1:p.Leu23Ser"),
            ("7", "p.Ile20Thr", "0.9", "NP_009225.1:p.Ile21Thr"), ("8", "p.Ile20Thr", "0.1", "NP_009225.1:p.Ile21Thr")]
    return PROTEIN_HEAD + "".join(f"{urn}#{n},{raw},{score},NA,{p},NA,{p},ga4gh:VA.x\n" for n, raw, score, p in rows)


def nucleotide_csv(urn: str = B_) -> str:
    """Set B: nucleotide-level (saturation genome editing style), BRCA1 and VHL alleles."""
    rows = [("1", "NM_007294.3:c.53T>C", "-2.1", "NC_000017.11:g.43124044A>G", "NP_009225.1:p.Met18Thr", "NM_007294.3:c.53T>C"),
            ("2", "NM_007294.3:c.54G>A", "-0.4", "NC_000017.11:g.43124043C>T", "NP_009225.1:p.Met18Ile", "NM_007294.3:c.54G>A"),
            ("3", "NM_007294.3:c.1_2delinsTT", "0.0", "NC_000017.11:g.43124095_43124096delinsAA", "NP_009225.1:p.Met1?", "NM_007294.3:c.1_2delinsTT"),
            ("4", "ENST00000256474.3:c.111G>C", "0.22", "NC_000003.12:g.10141958G>C", "ENSP00000256474.3:p.Glu37Asp", "ENST00000256474.3:c.111G>C"),
            ("5", "NM_007294.3:c.4097-5000T>G", "0.1", "NA", "NA", "NA"),
            ("6", "NM_007294.3:c.60T>C", "0.3", "NC_000017.10:g.41276113A>G", "NP_009225.1:p.Ile20=", "NM_007294.3:c.60T>C")]
    return NUCLEOTIDE_HEAD + "".join(f"{urn}#{n},{nt},{score},{g},{p},{c},{c},ga4gh:VA.x\n" for n, nt, score, g, p, c in rows)


def calibration(title: str, investigator: bool, labels=(("Functional", -0.748, None), ("Intermediate", -1.328, -0.748), ("Non-functional", None, -1.328)),
                acmg: bool = False) -> dict:
    classes = [{"label": lab, "functionalClassification": "normal", "range": [lo, hi], "inclusiveLowerBound": True, "inclusiveUpperBound": False,
                "acmgClassification": {"criterion": "PS3", "evidenceStrength": "SUPPORTING"} if acmg else None, "oddspathsRatio": None}
               for lab, lo, hi in labels]
    return {"title": title, "investigatorProvided": investigator, "private": False, "researchUseOnly": False, "functionalClassifications": classes}


def score_set(urn: str, lic: str, *, n: int, title: str = "", policy: str | None = None, calibrations=()) -> dict:
    version = {"CC0": "1.0"}.get(lic, "4.0")
    return {"urn": urn, "title": title or f"SECRET-TITLE {urn}", "shortDescription": f"SECRET-DESCRIPTION {urn}", "numVariants": n, "private": False,
            "targetGenes": [{"name": "BRCA1"}], "license": {"shortName": lic, "version": version, "longName": lic, "link": "https://example.org"}, "dataUsagePolicy": policy,
            "publishedDate": "2026-01-01", "modificationDate": "2026-02-01", "scoreCalibrations": list(calibrations), "doiIdentifiers": [],
            "primaryPublicationIdentifiers": [{"identifier": "0000001", "dbName": "PubMed", "publicationYear": 2026, "publicationJournal": "Test J",
                                               "doi": "10.0000/synthetic.1", "authors": [{"name": "Synthetic, Author", "primary": True}]}]}


RECORDS = {
    A: score_set(A, "CC0", n=8, calibrations=[calibration("ExCALIBR calibration", False), calibration("Investigator-provided", True, acmg=True)]),
    B_: score_set(B_, "CC BY 4.0", n=6, calibrations=[calibration("Investigator-provided functional classes", True)]),
    C: score_set(C, "CC BY-SA 4.0", n=3),
    D: score_set(D, "CC BY-NC-SA 4.0", n=3),          # the search still lists it as CC0: its license changed after the search
    E: score_set(E, "CC0", n=3, policy="We reserve the right to publish first."),
    F: score_set(F, "CC0", n=3, title="Scores from SGE of BRCA1 exon 2 with olaparib drug selection"),
    G: dict(score_set(G, "CC0", n=3), mappingState="failed"),        # MaveDB could not map it: its scores are never fetched
}


def short(urn: str, lic: str | None = None) -> dict:
    r = RECORDS[urn]
    return {"urn": urn, "title": r["title"], "numVariants": r["numVariants"], "private": False,
            "license": dict(r["license"], shortName=lic, version={"CC0": "1.0"}.get(lic, "4.0")) if lic else r["license"], "targetGenes": [{"name": "BRCA1"}]}


class FakeClient:
    """The MaveDB API as the builder calls it, offline: two search pages, each set's record, each set's score table, the MANE file."""

    def __init__(self, tables=None):
        self.calls: list[tuple] = []
        self.probes: list[str] = []
        self.bytes = 12345
        self.tables = tables or {A: protein_csv(), B_: nucleotide_csv()}
        self.search = [short(A), short(B_), short(C), short(D, lic="CC0"), short(E), short(F), short(G)]

    def fetch(self, url, data=None):
        self.calls.append(("FETCH", url))
        return mane_bytes()

    def get_json(self, path, params=()):
        self.calls.append(("GET", path))
        if path == "/target-genes/names":
            return ["BRCA1", "BRCA1 RING domain", "RASA4 Zinc finger, Btk motif domain", "TP53"]
        urn = path.removeprefix("/score-sets/")
        return copy.deepcopy(RECORDS[urn])

    def post_json(self, path, body):
        self.calls.append(("POST", path, body["offset"], tuple(body["targets"])))
        page = self.search[body["offset"]:body["offset"] + body["limit"]]          # the real API returns 100 to a page; the fixture's 4 makes two pages
        return {"scoreSets": page, "numScoreSets": len(self.search)}

    def get_text(self, path, params=()):
        p = dict(params)
        self.calls.append(("PROBE" if "limit" in p else "GET", path))
        window = {k: p.pop(k) for k in ("start", "limit") if k in p}          # the one-row probe that tells a protein-level table from a nucleotide-level one
        assert p == {"namespaces": "mavedb", "drop_unused_hgvs_columns": "true"} and ("namespaces", "scores") in params
        table = self.tables[path.removeprefix("/score-sets/").removesuffix("/variants/data")]
        if window:
            assert window == {"start": "0", "limit": "1"}
            self.probes.append(path)
            return "".join(table.splitlines(keepends=True)[:2])
        return table


@pytest.fixture
def home(tmp_path, monkeypatch):
    h = tmp_path / "home"
    (h / "reference").mkdir(parents=True)
    monkeypatch.setenv("GENOMELENS_HOME", str(h))
    data = mane_bytes()
    monkeypatch.setitem(EP.PACKS, "mane", dataclasses.replace(EP.PACKS["mane"], sha256=hashlib.sha256(data).hexdigest(), size=len(data)))
    monkeypatch.setattr(B, "SEARCH_PAGE", 4)
    MV.clear_cache()
    yield h
    MV.clear_cache()


def install(client=None) -> tuple[bool, str, FakeClient]:
    client = client or FakeClient()
    ok, msg = B.build(client=client, genes={"test": ["BRCA1", "VHL", "MLH1"], "protein_display": ["BRCA1", "VHL", "MLH1"]}, log=lambda *a: None, today=TODAY)
    return ok, msg, client


# ── licenses ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_only_cc0_and_cc_by_4_are_allowed():
    assert MV.license_allowed({"shortName": "CC0", "version": "1.0"})[0] and MV.license_allowed({"shortName": "CC BY 4.0", "version": "4.0"})[0]
    for bad in ("CC BY-SA 4.0", "CC BY-NC-SA 4.0", "Other - See Data Usage Guidelines", None, ""):
        ok, why = MV.license_allowed({"shortName": bad, "version": "4.0"})
        assert not ok and "only CC0 and CC BY 4.0" in why, bad
    assert not MV.license_allowed({"shortName": "CC BY 4.0", "version": "3.0"})[0], "another version of the license is not the one reviewed"
    assert MV.set_refusal(RECORDS[A]) == "" and MV.set_refusal(RECORDS[B_]) == ""
    assert [MV.set_refusal(RECORDS[u]) for u in (C, D, E, F)] == ["license", "license", "usage_policy", "drug_arm"]
    assert MV.set_refusal(dict(RECORDS[A], private=True)) == "private" and MV.set_refusal(dict(RECORDS[A], supersedingScoreSet={"urn": "x"})) == "superseded"


def test_the_install_skips_other_licenses_and_rereads_each_kept_sets_license_before_its_scores(home):
    ok, msg, client = install()
    assert ok, msg
    rec = json.loads((home / "reference" / "mavedb" / MV.RECORD_NAME).read_text())
    assert sorted(rec["sets"]) == [A, B_]
    assert rec["counts"]["skipped"] == {"drug_arm": [F], "license": [C], "license_changed": [D], "mapping_failed": [G], "usage_policy": [E]}
    assert rec["counts"]["skipped_by_license"] == 2 and rec["counts"]["license_of_skipped"] == {C: "CC BY-SA 4.0", D: "CC BY-NC-SA 4.0"}
    gets = [c[1] for c in client.calls if c[0] == "GET"]
    assert f"/score-sets/{C}" not in gets, "a set the search already shows under another license is not fetched at all"
    assert f"/score-sets/{D}" in gets and f"/score-sets/{D}/variants/data" not in gets, "the re-read record refused D before its scores were fetched"
    assert f"/score-sets/{G}/variants/data" not in gets, "a set MaveDB could not map has no row that could be kept, so its scores are not fetched"
    for urn in (A, B_):
        assert gets.index(f"/score-sets/{urn}") < gets.index(f"/score-sets/{urn}/variants/data"), "the record is read right before the scores"
        assert rec["sets"][urn]["license_checked"] == TODAY
    assert rec["sets"][A]["license"]["short"] == "CC0" and rec["sets"][B_]["license"]["short"] == "CC BY 4.0"
    assert "SECRET-TITLE" not in json.dumps(rec) and "SECRET-DESCRIPTION" not in json.dumps(rec), "no free text of a set is kept"


def test_a_record_listing_a_set_under_another_license_is_not_installed(home):
    assert install()[0]
    path = home / "reference" / "mavedb" / MV.RECORD_NAME
    rec = json.loads(path.read_text())
    rec["sets"][A]["license"]["short"] = "CC BY-NC-SA 4.0"
    path.write_text(json.dumps(rec))
    MV.clear_cache()
    state, why = MV.status()
    assert state == "damaged" and "only CC0 and CC BY 4.0" in why and MV.protein_scores("BRCA1", "p.Met18Thr", "NM_007294.4") == []


# ── distilling: exact mappings only ──────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_protein_level_row_is_kept_only_on_the_mane_select_protein_by_mavedbs_own_mapping():
    rows, stats = MV.distill_rows(A, protein_csv(), MANE, expected_rows=8)
    assert rows == [("BRCA1", "p", "p.Cys61Gly", "0.2", A), ("BRCA1", "p", "p.Met18Thr", "-1.5", A)]
    assert not any(r[2] == "p.Met17Thr" for r in rows), "the fragment's own numbering is never used"
    assert stats == {"rows": 8, "unscored": 1, "unmapped": 1, "not_mane": 1, "not_grch38": 0, "not_single": 1, "ambiguous": 1, "not_displayed": 0,
                     "kept_protein": 2, "kept_allele": 0}


def test_a_protein_level_row_of_a_gene_no_page_shows_is_not_stored():
    rows, stats = MV.distill_rows(A, protein_csv(), MANE, expected_rows=8, protein_genes={"VHL"})
    assert rows == [] and stats["not_displayed"] == 4 and stats["kept_protein"] == 0, "BRCA1 protein changes have no display path here, so none is kept"
    rows, stats = MV.distill_rows(B_, nucleotide_csv(), MANE, expected_rows=6, protein_genes=set())
    assert len(rows) == 3 and stats["not_displayed"] == 0, "a nucleotide-level row shows by exact allele whatever the protein list says"


def test_a_set_maveDB_did_not_map_keeps_no_row_and_no_position_is_taken_from_the_assayed_numbering():
    """The TPMT VAMP-seq set and the NUDT15 combined set have names (hgvs_pro, an assayed numbering with an offset) but no post-mapped HGVS: nothing is kept."""
    unmapped = PROTEIN_HEAD + "".join(f"{A}#{n},p.Met17Thr,-1.{n},NA,NA,NA,NA,NA\n" for n in range(1, 6))
    rows, stats = MV.distill_rows(A, unmapped, MANE, expected_rows=5, protein_genes={"BRCA1"})
    assert rows == [] and stats["unmapped"] == 5 and stats["kept_protein"] == 0
    src = (ROOT / "core" / "mave_scores.py").read_text()
    assert "hgvs_pro" not in src.replace("`hgvs_pro`", ""), "the set's own protein names are never read"


def test_drug_selection_arms_are_refused_by_name_and_by_what_the_record_says():
    """00001268-0-1 and 00001222-a-2 are refused outright; any set whose title, short description or method text names a drug is refused too."""
    for urn in ("urn:mavedb:00001268-0-1", "urn:mavedb:00001222-a-2"):
        assert MV.set_refusal(dict(RECORDS[A], urn=urn)) == "drug_arm", urn
    assert MV.set_refusal(RECORDS[A]) == ""
    for field, text in (("title", "Scores with olaparib selection"), ("shortDescription", "growth under cisplatin resistance as a selection"),
                        ("methodText", "Scores are the fold change between nutlin-3a-treated and DMSO-treated cells."),
                        ("methodText", "a pooled, growth-based triple-drug selection"), ("shortDescription", "response to veratridine+brevetoxin+ouabain"),
                        ("methodText", "the smaller of the thiopurine-cytotoxicity and stability scores")):
        assert MV.set_refusal(dict(RECORDS[A], **{field: text})) == "drug_arm", (field, text)
    for text in ("Variant abundance by DHFR-PCA, selecting on methotrexate medium.", "Scores of drugging-resistant yeast", "abundance of the protein"):
        assert MV.set_refusal(dict(RECORDS[A], methodText=text)) == "", text
    assert MV.set_refusal(dict(RECORDS[A], experiment={"abstractText": "responses to cisplatin and olaparib"})) == "", "only the set's own fields are read, not its experiment's"


def test_a_nucleotide_level_row_is_kept_only_as_its_exact_grch38_allele():
    rows, stats = MV.distill_rows(B_, nucleotide_csv(), MANE, expected_rows=6)
    assert rows == [("BRCA1", "g", "17:43124043:C:T", "-0.4", B_), ("BRCA1", "g", "17:43124044:A:G", "-2.1", B_), ("VHL", "g", "3:10141958:G:C", "0.22", B_)]
    assert stats["not_single"] == 1 and stats["unmapped"] == 1 and stats["not_grch38"] == 1 and stats["kept_allele"] == 3 and stats["kept_protein"] == 0


def test_a_table_that_is_not_the_sets_own_or_is_short_is_refused():
    with pytest.raises(ValueError, match="lists 9"):
        MV.distill_rows(A, protein_csv(), MANE, expected_rows=9)
    with pytest.raises(ValueError, match="another score set"):
        MV.distill_rows(B_, protein_csv(), MANE)
    with pytest.raises(ValueError, match="columns missing"):
        MV.distill_rows(A, "accession,score\n", MANE)


def test_a_set_whose_table_does_not_match_its_record_is_left_out_and_the_rest_install(home):
    client = FakeClient(tables={A: protein_csv(), B_: nucleotide_csv() + f"{B_}#7,NM_007294.3:c.9A>G,0.1,NA,NA,NA,NA,NA\n"})
    ok, msg, _ = install(client)
    rec = json.loads((home / "reference" / "mavedb" / MV.RECORD_NAME).read_text())
    assert ok and sorted(rec["sets"]) == [A] and "lists 6" in rec["counts"]["table_refused"][B_]


# ── the investigators' own ranges ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_only_one_clean_investigator_calibration_is_kept():
    ranges, title = MV.own_thresholds(RECORDS[B_])
    assert title == "Investigator-provided functional classes" and [r["label"] for r in ranges] == ["Functional", "Intermediate", "Non-functional"]
    assert MV.own_thresholds(RECORDS[A]) == ([], ""), "an outside calibration and one carrying an ACMG code are both left out"
    coded = calibration("Investigator", True, labels=(("PS3 Supporting (1)", None, -1.0), ("Normal", -1.0, None)))
    two = [calibration("one", True), calibration("two", True)]
    for cals in ([coded], two, [dict(calibration("x", True), researchUseOnly=True)], [dict(calibration("x", True), private=True)]):
        assert MV.own_thresholds({"scoreCalibrations": cals}) == ([], "")


# ── the positive control: the pages show the scores ──────────────────────────────────────────────────────────────────────────────────────

_DIRECTIVE = re.compile(r"(?i)\b(avoid|consider|should|must|recommend\w*|dose|dosing|drug\w*|medication\w*|treat\w*|therap\w*|take)\b")


def test_the_pages_show_each_score_beside_the_variant_it_belongs_to_and_nothing_else_changes(home, tmp_path):
    from report import mave_context as MC
    assert install()[0]
    base = BASE._baseline()
    pages = BASE.render_all(tmp_path, "grch38")
    gd, cv, nv = pages["gene_detection"], pages["clinical"], pages["novel_variants"]
    # the exact lines each page added, from the same inputs
    (tmp_path / "again").mkdir()
    cond = BASE.gene_detection_result(tmp_path / "again")["conditions"]["brca1"]
    gd_block = MC.condition_html(cond, "grch38")
    findings = [f for items in BASE.clinical_result()["buckets"].values() for f in items]
    cv_lines = [MC.allele_html(f, "grch38") for f in findings]
    nv_line = MC.allele_html(next(iter(BASE.novel_result()["buckets"].values()))[0], "grch38")
    src = MC.sources_html()
    assert gd_block and cv_lines[0] and not cv_lines[1] and nv_line and src, "BRCA1 is scored; HFE is not"
    # removing them gives back the page as it was, byte for byte: nothing else moved
    assert gd.replace(gd_block, "", 1) == base["gene_detection"]
    assert cv.replace(cv_lines[0], "", 1).replace(src, "", 1) == base["clinical"]
    assert nv.replace(nv_line, "", 1).replace(src, "", 1) == base["novel_variants"]
    # gene detection: the protein-level set by p.Met18Thr on NM_007294.4, the nucleotide-level set by the GRCh38 allele
    assert "Experimental functional-assay scores (MaveDB)" in gd_block and "BRCA1 c.53T&gt;C (p.Met18Thr)" in gd_block
    assert f"score -1.5 in score set {A} (CC0; Synthetic et al. 2026 (PMID 0000001))" in gd_block
    assert (f"score -2.1 in score set {B_} (CC BY 4.0; Synthetic et al. 2026 (PMID 0000001)), in the range its investigators published as "
            "&ldquo;Non-functional&rdquo;") in gd_block
    # the ClinVar card: by allele only (the card names no protein change); the novel-variant row likewise
    assert f"score -2.1 in score set {B_}" in cv_lines[0] and f"score set {A}" not in cv_lines[0]
    assert f"score -0.4 in score set {B_}" in nv_line and "&ldquo;Functional&rdquo;" in nv_line
    for frag in (gd_block, cv_lines[0], nv_line):
        assert "not a classification of the variant" in frag and "it changes no call, status or value in this report" in frag
    for text in (gd_block, src):
        assert "PMID 31679514" in text and "PMID 39838450" in text and "https://creativecommons.org/licenses/by/4.0/" in text
        assert "Changes: only the rows MaveDB maps" in text
    for frag in (gd_block, cv_lines[0], nv_line, src):
        assert not _DIRECTIVE.search(frag), _DIRECTIVE.search(frag)
        assert "SECRET-TITLE" not in frag and "SECRET-DESCRIPTION" not in frag, "a set's title and descriptions are never printed"


def test_on_grch37_the_allele_matched_lines_stay_off_and_the_pages_are_unchanged(home, tmp_path):
    assert install()[0]
    nv37 = BASE.novel_result(build="grch37")
    from report.pages.clinical import build_clinical_variants_html, build_novel_variants_html
    base = BASE._baseline()
    assert build_clinical_variants_html(BASE.clinical_result(), build="grch37") == base["clinical"]
    assert build_clinical_variants_html(BASE.clinical_result()) == base["clinical"], "no build given: nothing is matched by position"
    assert build_novel_variants_html(nv37) == base["novel_variants"]


def test_a_protein_change_is_matched_only_on_the_mane_select_transcript_version_exact(home):
    assert install()[0]
    assert [h["urn"] for h in MV.protein_scores("BRCA1", "p.Met18Thr", "NM_007294.4")] == [A]
    assert [h["urn"] for h in MV.protein_scores("brca1", "p.Met18Thr", "ENST00000357654.9")] == [A]
    assert MV.protein_scores("BRCA1", "p.Met18Thr", "NM_007294.3") == [], "another version of the transcript may count residues differently"
    assert MV.protein_scores("BRCA1", "p.Met18Thr", "") == [] and MV.protein_scores("BRCA1", "p.Met17Thr", "NM_007294.4") == []
    assert MV.allele_scores("chr17", 43124044, "A", "G", "grch38")[0]["urn"] == B_
    assert MV.allele_scores("17", 43124044, "A", "G", "grch37") == [] and MV.allele_scores("17", 43124044, "AT", "G", "grch38") == []


def test_rendering_with_the_pack_installed_never_changes_the_results(home, tmp_path):
    assert install()[0]
    res, cv, nv = BASE.gene_detection_result(tmp_path), BASE.clinical_result(), BASE.novel_result()
    before = copy.deepcopy((res, cv, nv))
    from report.gene_detection_html import build_gene_detection_html
    from report.pages.clinical import build_clinical_variants_html, build_novel_variants_html
    assert "mave-scores" in build_gene_detection_html(res) + build_clinical_variants_html(cv, build="grch38") + build_novel_variants_html(nv)
    assert (res, cv, nv) == before


# ── the builder: stops, caps, discovery ──────────────────────────────────────────────────────────────────────────────────────────────────

def test_discovery_pages_through_the_search_and_adds_target_names_that_name_a_scoped_gene(home):
    ok, _msg, client = install()
    posts = [c for c in client.calls if c[0] == "POST"]
    assert ok and [p[2] for p in posts] == [0, 4], "the search is read page by page (7 sets, 4 to a page here)"
    assert posts[0][3] == ("BRCA1", "MLH1", "VHL", "BRCA1 RING domain"), "a domain's target name is a lead; RASA4's 'Btk motif' names no scoped gene"


def test_a_bot_challenge_stops_the_install_and_nothing_is_written(home):
    class Challenged(FakeClient):
        def post_json(self, path, body):
            raise B.BotChallenge(B.MV.API + path)
    ok, msg, _ = install(Challenged())
    assert not ok and "bot challenge" in msg and "does not try to get past" in msg
    assert not (home / "reference" / "mavedb" / MV.RECORD_NAME).exists() and not MV.installed()


class _Response:
    def __init__(self, body: bytes, headers: dict):
        self._body, self.headers = io.BytesIO(body), headers

    def read(self, n=-1):
        return self._body.read(n)

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def test_the_client_names_a_challenge_counts_every_byte_and_decodes_gzip():
    def challenged(req, timeout):
        hdrs = Message()
        hdrs["cf-mitigated"] = "challenge"
        raise urllib.error.HTTPError(req.full_url, 403, "Forbidden", hdrs, io.BytesIO(b""))
    with pytest.raises(B.BotChallenge):
        B.Client(opener=challenged, sleep=lambda s: None).fetch("https://api.mavedb.org/api/v1/licenses/")
    body = gzip.compress(b'{"ok": true}')
    client = B.Client(opener=lambda req, timeout: _Response(body, {"Content-Encoding": "gzip"}), sleep=lambda s: None)
    assert client.get_json("/licenses/") == {"ok": True} and client.bytes == len(body)
    small = B.Client(cap=10, opener=lambda req, timeout: _Response(b"x" * 50, {}), sleep=lambda s: None)
    with pytest.raises(B.DownloadCapReached):
        small.fetch("https://api.mavedb.org/api/v1/licenses/")


def test_the_download_cap_stops_the_install(home):
    class Capped(FakeClient):
        def get_text(self, path, params=()):
            raise B.DownloadCapReached("the install would download more than 150 MB")
    ok, msg, _ = install(Capped())
    assert not ok and "150 MB" in msg and not MV.installed()


def test_the_mane_file_is_refused_unless_it_is_the_pinned_one(home, monkeypatch):
    monkeypatch.setitem(EP.PACKS, "mane", dataclasses.replace(EP.PACKS["mane"], sha256="0" * 64))
    ok, msg, _ = install()
    assert not ok and "does not match its pin" in msg and not MV.installed()


def test_a_protein_level_set_of_a_gene_no_page_shows_is_not_downloaded_but_a_nucleotide_level_one_is(home, monkeypatch):
    H, K, J = (f"urn:mavedb:00000000-{x}-1" for x in "hkj")
    for urn, gene in ((H, "NOTSHOWN1"), (K, "NOTSHOWN2"), (J, "VHL")):
        monkeypatch.setitem(RECORDS, urn, dict(score_set(urn, "CC0", n=6 if urn == K else 8), targetGenes=[{"name": gene}]))
    client = FakeClient({A: protein_csv(), B_: nucleotide_csv(), H: protein_csv(H), K: nucleotide_csv(K), J: protein_csv(J)})
    client.search += [dict(short(u), targetGenes=[{"name": g}]) for u, g in ((H, "NOTSHOWN1"), (K, "NOTSHOWN2"), (J, "VHL"))]
    ok, msg, _ = install(client)
    assert ok, msg
    rec = json.loads((home / "reference" / "mavedb" / MV.RECORD_NAME).read_text())
    assert H not in rec["sets"] and rec["counts"]["skipped"]["no_display_path"] == [H], "no page shows a protein change for that gene"
    assert K in rec["sets"] and rec["sets"][K]["kind"] == "nucleotide", "a nucleotide-level set shows by exact allele for any scoped gene"
    assert J in rec["sets"] and rec["sets"][J]["counts"]["not_displayed"] == 0
    full = [c[1] for c in client.calls if c[0] == "GET" and c[1].endswith("/variants/data")]
    assert f"/score-sets/{H}/variants/data" not in full and client.probes.count(f"/score-sets/{H}/variants/data") == 1, "H: probed with one row, never downloaded"
    assert f"/score-sets/{K}/variants/data" in full, "K: nucleotide-level, so it is downloaded"
    assert f"/score-sets/{A}/variants/data" not in client.probes, "a set whose gene is shown needs no probe"
    assert "protein_display" in rec["scope"]["rule"] and "no_display_path" in str(rec["counts"])


def test_the_scope_is_the_genes_the_program_reports_on():
    scope = B.scope_genes()
    assert set(scope) == {"protein_display", "gene_detection", "acmg_sf", "clinvar_screen_maps", "pgx"}
    assert {"BRCA1", "MYH7"} <= set(scope["gene_detection"]) and "VHL" in scope["acmg_sf"] and {"CYP2C9", "TPMT", "NUDT15"} <= set(scope["pgx"])
    assert len({g for gs in scope.values() for g in gs}) < 400, "scoped to the program's genes, not the whole database"


# ── setup.py ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _stub_setup(monkeypatch, tmp_path, ret=True):
    calls: dict[str, list] = {}
    for name in dir(S):
        if name.startswith("setup_") and callable(getattr(S, name)):         # EVERY setup function, so no test of --all can download for real
            monkeypatch.setattr(S, name, (lambda n: (lambda *a, **k: calls.setdefault(n, []).append(k) or ret))(name))
    for name in ("check_java", "check_python_packages", "check_disk_space", "write_manifest", "write_predictor_licenses"):
        monkeypatch.setattr(S, name, lambda *a, **k: True)
    monkeypatch.setattr(S, "REF_DIR", tmp_path / "reference")
    monkeypatch.setattr(S, "ARCHAIC_DIR", tmp_path / "reference" / "archaic")
    return calls


def test_the_flag_runs_only_when_named_and_never_under_all(monkeypatch, tmp_path):
    calls = _stub_setup(monkeypatch, tmp_path)
    for argv, expect in ((["--mavedb"], [{"force": False}]), (["--mavedb-refresh"], [{"force": True}]), (["--all"], None)):
        calls.clear()
        monkeypatch.setattr(sys, "argv", ["setup.py", *argv])
        assert S.main() == 0, argv
        assert calls.get("setup_mavedb") == expect, argv
    calls = _stub_setup(monkeypatch, tmp_path, ret=False)
    monkeypatch.setattr(sys, "argv", ["setup.py", "--mavedb"])
    assert S.main() == 1, "asked for by name, a failed install is a failure"
    src = (ROOT / "setup.py").read_text()
    assert 'help="Run --beagle, --pgs, --pgs-af, --ancestry, --clinvar and --evidence-packs, and --archaic when its files are in reference/archaic/source/")' in src


def test_an_installed_pack_is_skipped_unless_refreshed(home, monkeypatch):
    assert install()[0]
    built = []
    monkeypatch.setattr(B, "build", lambda **k: built.append(k) or (True, "ok"))
    assert S.setup_mavedb() is True and built == []
    assert S.setup_mavedb(force=True) is True and len(built) == 1


def test_the_manifest_records_the_pack_and_never_lists_it_missing(home, monkeypatch):
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    rec = S._mavedb_record(absent := [])
    assert rec == {"name": "MaveDB experimental functional-assay scores", "state": "not installed"} and absent == []
    assert install()[0]
    rec = S._mavedb_record(absent)
    assert rec["state"] == "installed" and rec["score_sets"] == 2 and rec["scores"] == 5 and rec["licenses"] == ["CC BY 4.0", "CC0"] and absent == []
    assert rec["files"][0]["file"] == "reference/mavedb/mavedb_scores.tsv.gz"


def test_the_pack_writes_the_same_bytes_for_the_same_scores(home, tmp_path):
    rows, _ = MV.distill_rows(A, protein_csv(), MANE)
    a, b = MV.write_pack(tmp_path / "a", rows, {"sets": {}}), MV.write_pack(tmp_path / "b", list(reversed(rows)), {"sets": {}})
    assert (tmp_path / "a" / MV.TABLE_NAME).read_bytes() == (tmp_path / "b" / MV.TABLE_NAME).read_bytes() and a["files"] == b["files"]


# ── the documents ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_documents_and_the_registry_carry_the_packs_row():
    from core.data_licence import ASSETS, CommercialUse, usable
    a = ASSETS[MV.ASSET]
    assert a.commercial_use is CommercialUse.PERMITTED_WITH_ATTRIBUTION and a.disposition == "FETCH_OR_USER_SUPPLIED" and a.runtime_loaded
    assert usable(MV.ASSET, commercial=True)[0] and "CC0 1.0 or CC BY 4.0" in a.licence and "AGPL" in a.licence
    rights = (ROOT / "docs" / "USE-RIGHTS.md").read_text(encoding="utf-8")
    notices = (ROOT / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
    line = next((ln for ln in rights.splitlines() if ln.startswith("| M1 |")), "")
    assert "MaveDB" in line and "--mavedb" in line and "CC0" in line and "CC BY 4.0" in line
    assert re.search(r"^\| M1 \| .*MaveDB", notices, re.M)
    rows = [ln for ln in rights.split("## Counts")[0].splitlines() if re.match(r"^\| [A-Z]+\d+[a-z]? \|", ln)]
    stated = int(re.search(r"Counts are rows in the tables above: (\d+) rows", rights)[1])
    assert stated == len(rows), "the stated row count is the rows in the tables"
