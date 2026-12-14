# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The optional evidence packs (`core/evidence_packs.py`, `report/evidence_context.py`, `setup.py --evidence-packs`).

Five packs add gene-level context beside findings the program already reports: ClinGen dosage sensitivity, ClinGen gene-disease validity, Gene2Phenotype, MANE and GenCC.
Each test builds its pack from a small file written here (made-up scores, made-up diseases, the public gene symbols a page needs), installs it with the program's own
installer, and renders the real report builders. A positive control per pack, the installer's refusals, the license rows, and the promise that nothing is fetched while a
page is written. (That a machine WITHOUT the packs sees exactly the old pages is `test_evidence_packs_not_installed.py`.)

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON, and no row of any downloaded table is copied into this file.
"""
from __future__ import annotations

import copy
import dataclasses
import gzip
import hashlib
import json
import re
import socket
import sys
from pathlib import Path

import pytest

import setup as S
from core import evidence_packs as EP
from core.data_licence import ASSETS, CommercialUse, usable
from core.sv_identity import SvConsequence, SvIdentity, SvType, classify_consequence
from report.gene_detection_html import build_gene_detection_html
from report.pages.clinical import build_clinical_variants_html

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_evidence_packs_not_installed import clinical_result, gene_detection_result

ROOT = Path(__file__).resolve().parents[2]

# ── synthetic source files ─────────────────────────────────────────────────────────────────────────────────────────────────────────────

DOSAGE_HEADER = ("#Gene Symbol\tGene ID\tcytoBand\tGenomic Location\tHaploinsufficiency Score\tHaploinsufficiency Description\tHaploinsufficiency PMID1\t"
                 "Triplosensitivity Score\tTriplosensitivity Description\tTriplosensitivity PMID1\tDate Last Evaluated\tHaploinsufficiency Disease ID\tTriplosensitivity Disease ID\n")


def _dosage_row(gene, hi, hi_text, ts, ts_text, date="2020-01-01"):
    return f"{gene}\t1\t1p1.1\tchr1:1-2\t{hi}\t{hi_text}\t\t{ts}\t{ts_text}\t\t{date}\t\t\n"


def write_dosage(path: Path) -> Path:
    path.write_text("#ClinGen Gene Curation Results\n#1 Jan,2030\n" + DOSAGE_HEADER
                    + _dosage_row("BRCA1", "3", "Sufficient evidence for dosage pathogenicity", "0", "No evidence available", "2019-05-05")
                    + _dosage_row("TSGENE", "0", "No evidence available", "3", "Sufficient evidence for dosage pathogenicity")
                    + _dosage_row("RECGENE", "30", "Gene associated with autosomal recessive phenotype", "Not yet evaluated", "Not yet evaluated")
                    + _dosage_row("ODDGENE", "40", "", "-1", ""), encoding="utf-8")
    return path


G2P_HEADER = ("g2p id,gene symbol,gene mim,hgnc id,previous gene symbols,disease name,disease mim,disease MONDO,allelic requirement,cross cutting modifier,confidence,"
              "variant consequence,variant types,molecular mechanism,molecular mechanism support,phenotypes,publications,panel,comments,date of last review,review\n")
MIM_GENE, MIM_DISEASE, OMIM_COMMENT = "910011", "910022", "see OMIM entry 910033"


def write_g2p(path: Path, n_filler: int = 120) -> Path:
    rows = [f"G2P00001,BRCA1,{MIM_GENE},1100,,hereditary cancer syndrome (synthetic),{MIM_DISEASE},MONDO:0000001,monoallelic_autosomal,,definitive,absent gene product,,loss of function,inferred,"
            f"HP:1,1,Cancer,{OMIM_COMMENT},2025-01-01 00:00:00+00:00,\n",
            f"G2P00002,BRCA1,{MIM_GENE},1100,,<script>alert(1)</script> disorder,,,biallelic_autosomal,,limited,uncertain,,undetermined,inferred,HP:2,2,DD,,2024-02-02 00:00:00+00:00,\n"]
    rows += [f"G2P{i + 10:05d},FILL{i},{i},{i},,filler disease {i},,,monoallelic_autosomal,,strong,absent gene product,,loss of function,inferred,HP:3,3,DD,,2023-03-03 00:00:00+00:00,\n"
             for i in range(n_filler)]
    with gzip.open(path, "wt", encoding="utf-8", newline="") as f:
        f.write(G2P_HEADER + "".join(rows))
    return path


MANE_HEADER = "#NCBI_GeneID\tEnsembl_Gene\tHGNC_ID\tsymbol\tname\tRefSeq_nuc\tRefSeq_prot\tEnsembl_nuc\tEnsembl_prot\tMANE_status\tGRCh38_chr\tchr_start\tchr_end\tchr_strand\n"


def write_mane(path: Path, brca1_select="NM_007294.4") -> Path:
    def row(gene, nm, enst, status):
        return f"GeneID:1\tENSG1\tHGNC:1\t{gene}\tname\t{nm}\tNP_1\t{enst}\tENSP1\t{status}\tNC_000017.11\t1\t2\t-\n"
    with gzip.open(path, "wt", encoding="utf-8", newline="") as f:
        f.write(MANE_HEADER + row("BRCA1", brca1_select, "ENST0000SYN.1", "MANE Select") + row("BRCA1", "NM_007300.4", "ENST0000SYP.1", "MANE Plus Clinical")
                + row("TWOGENE", "NM_000002.3", "ENST0000SY2.1", "MANE Select"))
    return path


GENCC_COLUMNS = ("sgc_id", "version_number", "gene_curie", "gene_symbol", "disease_curie", "disease_title", "disease_original_curie", "disease_original_title", "classification_curie",
                 "classification_title", "moi_curie", "moi_title", "submitter_curie", "submitter_title", "submitted_as_hgnc_id", "submitted_as_hgnc_symbol", "submitted_as_disease_id",
                 "submitted_as_disease_name", "submitted_as_moi_id", "submitted_as_moi_name", "submitted_as_submitter_id", "submitted_as_submitter_name", "submitted_as_classification_id",
                 "submitted_as_classification_name", "submitted_as_date", "submitted_as_public_report_url", "submitted_as_notes", "submitted_as_pmids", "submitted_as_assertion_criteria_url",
                 "submitted_as_submission_id", "submitted_run_date")
#: identifiers and text the export carries in columns the pack must never keep (made up here, each a sentinel the tests look for)
OMIM_CURIE, OMIM_TITLE, SUBMITTER_NOTE = "OMIM:910044", "SYNTHETIC ORIGINAL TITLE 910055", "free text 910066"


def _gencc_row(gene, hgnc, mondo, disease, classification, moi, submitter, **over):
    row = dict.fromkeys(GENCC_COLUMNS, "")
    row.update(sgc_id="SGC-1", version_number="1", gene_curie=hgnc, gene_symbol=gene, disease_curie=mondo, disease_title=disease, disease_original_curie=OMIM_CURIE,
               disease_original_title=OMIM_TITLE, classification_title=classification, moi_title=moi, submitter_title=submitter, submitted_as_disease_id=OMIM_CURIE,
               submitted_as_disease_name="910077 original name", submitted_as_notes=SUBMITTER_NOTE, submitted_run_date="2030-01-01")
    row.update(over)
    return "\t".join(row[c] for c in GENCC_COLUMNS) + "\n"


def write_gencc(path: Path) -> Path:
    """A made-up GenCC export: one gene with two diseases and several submitters (one classification has five, to cross the 'and N more' cut) and an unrelated gene."""
    rows = [_gencc_row("BRCA1", "HGNC:1100", "MONDO:0000001", "synthetic cancer syndrome", c, "Autosomal dominant", n)
            for c, names in (("Definitive", ("Submitter Alpha", "Submitter Beta")), ("Strong", ("Submitter Gamma",)),
                             ("Limited", ("Submitter Delta", "Submitter Epsilon", "Submitter Zeta", "Submitter Eta", "Submitter Theta"))) for n in names]
    rows.append(_gencc_row("BRCA1", "HGNC:1100", "MONDO:0000002", "<b>bold</b> disorder", "Disputed Evidence", "Autosomal recessive", "Submitter Alpha"))
    rows.append(_gencc_row("BRCA1", "HGNC:1100", "MONDO:0000002", "<b>bold</b> disorder", "Disputed Evidence", "Autosomal recessive", "Submitter Alpha"))     # the same submitter twice counts once
    rows.append(_gencc_row("OTHERG", "HGNC:2", "MONDO:0000003", "another disorder", "Supportive", "X-linked", "Submitter Beta"))
    path.write_text("\t".join(GENCC_COLUMNS) + "\n" + "".join(rows), encoding="utf-8")
    return path


def pin(monkeypatch, pack: str, path: Path, **over) -> None:
    """Point the pack's pin at a synthetic file (the real pins name the real downloads)."""
    spec = dataclasses.replace(EP.PACKS[pack], sha256=hashlib.sha256(path.read_bytes()).hexdigest(), size=path.stat().st_size, **over)
    monkeypatch.setitem(EP.PACKS, pack, spec)


@pytest.fixture
def home(tmp_path, monkeypatch):
    h = tmp_path / "home"
    (h / "reference").mkdir(parents=True)
    monkeypatch.setenv("GENOMELENS_HOME", str(h))
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
    monkeypatch.setattr(EP, "MIN_ROWS", {"clingen_dosage": 3, "mane": 2, "g2p": 100, "gencc": 3})
    return h


@pytest.fixture
def src(tmp_path):
    d = tmp_path / "src"
    d.mkdir()
    return d


def install(monkeypatch, src, pack: str):
    path = {"clingen_dosage": lambda: write_dosage(src / "dosage.tsv"), "g2p": lambda: write_g2p(src / "g2p.csv.gz"), "mane": lambda: write_mane(src / "mane.txt.gz"),
            "gencc": lambda: write_gencc(src / "gencc.tsv")}[pack]()
    pin(monkeypatch, pack, path)
    ok, msg = EP.install_downloaded(pack, path)
    assert ok, msg
    return path


# ── ClinGen dosage sensitivity ────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_dosage_pack_installs_and_reads_the_scores_as_categories(home, src, monkeypatch):
    assert EP.dosage_for("BRCA1") is None and EP.status("clingen_dosage") == ("not installed", "")
    install(monkeypatch, src, "clingen_dosage")
    assert EP.status("clingen_dosage")[0] == "installed"
    row = EP.dosage_for("brca1")
    assert (row["hi_score"], row["ts_score"], row["evaluated"]) == ("3", "0", "2019-05-05")
    assert EP.dosage_for("RECGENE")["hi_score"] == "30" and EP.score_text("30") == "Gene associated with autosomal recessive phenotype"
    assert EP.score_text("40", "") == "Dosage sensitivity unlikely" and EP.score_text("-1") == "no description in the file"
    assert EP.triplosensitivity_established("TSGENE") and not EP.triplosensitivity_established("BRCA1")
    assert not EP.triplosensitivity_established("RECGENE") and not EP.triplosensitivity_established("NOSUCHGENE")
    rec = json.loads((EP.pack_dir("clingen_dosage") / "pack.json").read_text())
    assert rec["matches_pinned_copy"] is True and rec["files"][0]["sha256"] == hashlib.sha256((EP.pack_dir("clingen_dosage") / EP.PACKS["clingen_dosage"].stored).read_bytes()).hexdigest()


def test_dosage_shows_the_loss_score_beside_a_deletion_and_the_gain_score_beside_a_gain(home, src, monkeypatch, tmp_path):
    install(monkeypatch, src, "clingen_dosage")
    html = build_gene_detection_html(gene_detection_result(tmp_path, True))
    block = html[html.index('class="ev-pack ev-dosage"'):]
    assert "not a classification of any variant or event" in block
    assert "haploinsufficiency score 3 (Sufficient evidence for dosage pathogenicity); evaluated 2019-05-05" in block      # the whole-gene deletion (a loss)
    assert "triplosensitivity score 0 (No evidence available)" in block                                                    # the partial gain
    assert "Clinical Genome Resource. https://clinicalgenome.org (accessed " in block and "PMID 26014595" in block and "PMID 39404758" in block
    assert "logo" not in block.lower()
    cv = build_clinical_variants_html(clinical_result(True))
    assert "haploinsufficiency score 3" in cv and "ev-dosage" in cv


def test_dosage_says_so_when_clingen_has_not_curated_the_gene_and_stays_off_a_page_with_no_structural_call(home, src, monkeypatch, tmp_path):
    from report import evidence_context as ev
    install(monkeypatch, src, "clingen_dosage")
    none = ev.dosage_html([{"gene": "NOCURATED", "direction": "loss"}])
    assert "<strong>NOCURATED</strong>: ClinGen has no dosage-sensitivity curation of this gene in the installed file" in none
    odd = ev.dosage_html([{"gene": "ODDGENE", "direction": None}])
    assert "haploinsufficiency score 40 (Dosage sensitivity unlikely)" in odd and "triplosensitivity score -1 (no description in the file)" in odd
    assert ev.dosage_html([]) == "" and ev.dosage_html(None) == ""
    assert "ev-dosage" not in build_gene_detection_html(gene_detection_result(tmp_path, False))


def test_the_dosage_scores_answer_the_declared_parameter_of_classify_consequence(home, src, monkeypatch):
    """core/sv_identity.py had a `dosage_sensitive` argument nothing filled. With the pack installed a whole-gene duplication of a gene ClinGen scores triplosensitive 3 reads
    as a dosage-sensitive CNV; a gene it scores otherwise, a caller's own True or False, and a pack that is not installed leave the answer as it was."""
    dup = SvIdentity(chrom="1", start=1000, end=9000, svtype=SvType.DUP)
    del_ = SvIdentity(chrom="1", start=1000, end=9000, svtype=SvType.DEL)
    kw = {"gene_start": 2000, "gene_end": 5000}
    before = classify_consequence(dup, gene="TSGENE", **kw)
    assert before[0] is SvConsequence.WHOLE_GENE_DUPLICATION
    install(monkeypatch, src, "clingen_dosage")
    got, why = classify_consequence(dup, gene="TSGENE", **kw)
    assert got is SvConsequence.DOSAGE_SENSITIVE_CNV and "triplosensitivity score 3" in why
    assert classify_consequence(dup, gene="BRCA1", **kw)[0] is SvConsequence.WHOLE_GENE_DUPLICATION            # ClinGen scores it 0
    assert classify_consequence(dup, gene="RECGENE", **kw)[0] is SvConsequence.WHOLE_GENE_DUPLICATION
    assert classify_consequence(dup, gene="TSGENE", dosage_sensitive=False, **kw)[0] is SvConsequence.WHOLE_GENE_DUPLICATION
    assert classify_consequence(dup, gene="TSGENE", dosage_sensitive=True, **kw) == (SvConsequence.DOSAGE_SENSITIVE_CNV, "TSGENE is triplosensitive and the event spans it")
    assert classify_consequence(del_, gene="TSGENE", **kw)[0] is SvConsequence.WHOLE_GENE_DELETION            # a loss is never read against triplosensitivity


# ── ClinGen gene-disease validity ───────────────────────────────────────────────────────────────────────────────────────────────────────

def test_validity_pack_downloads_nothing_and_shows_what_the_shipped_extract_holds(home, tmp_path):
    assert EP.validity_for("BRCA1") == []
    ok, msg = EP.install_bundled("clingen_validity")
    assert ok and "no download" in msg and EP.status("clingen_validity")[0] == "installed"
    rows = EP.validity_for("BRCA1")
    assert rows and rows[0]["classification"] == "Definitive" and all(r["snapshot"] in ("2026-12-01", "2026-10-05") for r in rows)
    assert EP.validity_for("NOTAGENE") == []
    page = build_clinical_variants_html(clinical_result(False))
    assert "ClinGen gene-disease validity</strong> for BRCA1: Definitive:" in page and "autosomal dominant" in page
    assert page.count("ev-sources") == 1 and "extracts of 2026-10-05 and 2026-12-01" in page and "PMID 26014595" in page
    gd = build_gene_detection_html(gene_detection_result(tmp_path, False))
    assert 'class="ev-pack ev-condition"' in gd and "ClinGen gene-disease validity</strong> for BRCA1: Definitive: BRCA1-related cancer predisposition" in gd and "expert panel:" in gd


def test_validity_context_appears_only_beside_a_condition_that_reports_a_finding(home, tmp_path):
    from report import evidence_context as ev
    EP.install_bundled("clingen_validity")
    assert ev.condition_context_html({"status": "none_detected", "genes": ["BRCA1"], "clingen": {"BRCA1": {"state": "matched", "classification": "Definitive", "disease": "d"}}}) == ""
    quiet = {"status": "carrier_detected", "genes": ["G1", "G2", "G3"],
             "clingen": {"G1": {"state": "not_curated"}, "G2": {"state": "not_synced"}, "G3": {"state": "not_curated_for_this_disease", "other_curations": ["Definitive: other disease <b>"]}}}
    out = ev.condition_context_html(quiet)
    assert "no gene-disease validity curation of G1" in out and "G2" not in out and "other diseases only: Definitive: other disease &lt;b&gt;" in out


# ── Gene2Phenotype ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_g2p_keeps_no_omim_or_mim_column_and_nothing_free_text(home, src, monkeypatch):
    install(monkeypatch, src, "g2p")
    stored = EP.pack_dir("g2p") / EP.PACKS["g2p"].stored
    text = gzip.decompress(stored.read_bytes()).decode("utf-8")
    header = text.splitlines()[0].split("\t")
    assert header == list(EP.G2P_KEEP) and not [c for c in header if "mim" in c.lower() or "comment" in c.lower()]
    for banned in (MIM_GENE, MIM_DISEASE, OMIM_COMMENT, "omim"):
        assert banned not in text.lower(), banned
    assert not (EP.pack_dir("g2p") / EP.PACKS["g2p"].filename).exists(), "the raw download is not kept"
    rows = EP.g2p_for("BRCA1")
    assert [r["confidence"] for r in rows] == ["definitive", "limited"] and rows[0]["allelic_requirement"] == "monoallelic_autosomal"
    assert rows[0]["variant_consequence"] == "absent gene product" and rows[0]["molecular_mechanism"] == "loss of function"


def test_g2p_ingest_is_repeatable_to_the_byte(home, src, tmp_path):
    raw = write_g2p(src / "g2p.csv.gz")
    a, b = tmp_path / "a.tsv.gz", tmp_path / "b.tsv.gz"
    assert EP.distill_g2p(raw, a) == EP.distill_g2p(raw, b) == 122
    assert a.read_bytes() == b.read_bytes()


def test_g2p_context_is_beside_a_reported_finding_escaped_and_cited(home, src, monkeypatch, tmp_path):
    install(monkeypatch, src, "g2p")
    page = build_clinical_variants_html(clinical_result(False))
    assert "Gene2Phenotype</strong> for BRCA1: definitive: hereditary cancer syndrome (synthetic) (allelic requirement: monoallelic autosomal; mutation consequence: absent gene product; mechanism: loss of function)" in page
    assert "<script>" not in page and "&lt;script&gt;alert(1)&lt;/script&gt; disorder" in page
    assert "Gene2Phenotype (G2P), EMBL-EBI" in page and "PMID 31147538" in page
    assert "Gene2Phenotype</strong> for HFE" not in page                                                         # the pack has no HFE entry, so no line
    gd = build_gene_detection_html(gene_detection_result(tmp_path, False))
    assert "Gene2Phenotype</strong> for BRCA1" in gd


# ── GenCC ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_gencc_keeps_only_the_named_columns_and_groups_submitters_by_disease(home, src, monkeypatch):
    install(monkeypatch, src, "gencc")
    stored = EP.pack_dir("gencc") / EP.PACKS["gencc"].stored
    text = gzip.decompress(stored.read_bytes()).decode("utf-8")
    assert text.splitlines()[0].split("\t") == list(EP.GENCC_KEEP)
    for banned in (OMIM_CURIE, OMIM_TITLE, SUBMITTER_NOTE, "910077", "omim"):
        assert banned.lower() not in text.lower(), banned
    assert not (EP.pack_dir("gencc") / EP.PACKS["gencc"].filename).exists(), "the raw export is not kept"
    first, second = EP.gencc_for("brca1")
    assert first["disease"] == "synthetic cancer syndrome" and first["mondo"] == "MONDO:0000001" and first["moi"] == ["Autosomal dominant"] and first["n_submitters"] == 8
    assert [(c["classification"], len(c["submitters"])) for c in first["classifications"]] == [("Definitive", 2), ("Strong", 1), ("Limited", 5)]
    assert first["classifications"][0]["submitters"] == ["Submitter Alpha", "Submitter Beta"]
    assert second["disease"] == "<b>bold</b> disorder" and second["n_submitters"] == 1 and second["classifications"] == [{"classification": "Disputed Evidence", "submitters": ["Submitter Alpha"]}]
    assert EP.gencc_for("NOSUCHGENE") == [] and EP.gencc_for("otherg")[0]["classifications"][0]["classification"] == "Supportive"


def test_gencc_ingest_is_repeatable_to_the_byte_and_records_the_files_own_date(home, src, tmp_path, monkeypatch):
    raw = write_gencc(src / "gencc.tsv")
    a, b = tmp_path / "a.tsv.gz", tmp_path / "b.tsv.gz"
    assert EP.distill_gencc(raw, a) == EP.distill_gencc(raw, b) == 11
    assert a.read_bytes() == b.read_bytes()
    pin(monkeypatch, "gencc", raw)
    ok, _msg = EP.install_downloaded("gencc", raw, last_modified="Sun, 13 Dec 2030 06:01:32 GMT")
    rec = json.loads((EP.pack_dir("gencc") / "pack.json").read_text())
    assert ok and rec["source"]["last_modified"] == "Sun, 13 Dec 2030 06:01:32 GMT" and rec["source"]["sha256"] == hashlib.sha256(raw.read_bytes()).hexdigest()
    assert rec["source"]["url"] == EP.PACKS["gencc"].url and rec["matches_pinned_copy"] is True and "GenCC" in rec["attribution"] and "thegencc.org" in rec["attribution"]


def test_gencc_context_is_beside_a_reported_finding_escaped_and_cited(home, src, monkeypatch, tmp_path):
    install(monkeypatch, src, "gencc")
    page = build_clinical_variants_html(clinical_result(False))
    assert ("GenCC</strong> for BRCA1: synthetic cancer syndrome (Autosomal dominant): Definitive (2 submitters: Submitter Alpha; Submitter Beta), Strong (1 submitter: Submitter Gamma), "
            "Limited (5 submitters: Submitter Delta; Submitter Epsilon; Submitter Eta; Submitter Theta; and 1 more)") in page
    assert "&lt;b&gt;bold&lt;/b&gt; disorder (Autosomal recessive): Disputed Evidence (1 submitter: Submitter Alpha)" in page and "<b>bold</b>" not in page
    assert "GenCC</strong> for HFE" not in page                                                                  # the made-up export has no HFE entry, so no line
    assert "GenCC, the Gene Curation Coalition, https://thegencc.org, and its contributing submitters" in page and "PMID 35507016" in page and "MONDO" in page
    gd = build_gene_detection_html(gene_detection_result(tmp_path, False))
    assert "GenCC</strong> for BRCA1" in gd and 'class="ev-pack ev-condition"' in gd


def test_gencc_refuses_a_kept_column_that_holds_an_omim_identifier_and_a_file_that_is_not_its_export(home, src, monkeypatch):
    path = write_gencc(src / "gencc.tsv")
    path.write_text(path.read_text().replace("synthetic cancer syndrome", "disorder OMIM:123456", 1))
    pin(monkeypatch, "gencc", path)
    ok, msg = EP.install_downloaded("gencc", path)
    assert not ok and "OMIM identifier" in msg and "nothing was installed" in msg and not (EP.pack_dir("gencc") / "pack.json").exists()
    for bad in ("gene_symbol\tdisease_curie\nBRCA1\tMONDO:1\n", "<html>Please log in</html>"):
        path.write_text(bad)
        pin(monkeypatch, "gencc", path)
        assert not EP.install_downloaded("gencc", path)[0]
    path = write_gencc(src / "short.tsv")
    monkeypatch.setattr(EP, "MIN_ROWS", {**EP.MIN_ROWS, "gencc": 50})
    pin(monkeypatch, "gencc", path)
    assert "this is not the GenCC export" in EP.install_downloaded("gencc", path)[1]


def test_gencc_is_the_one_download_over_five_megabytes_and_has_its_own_cap(home, src, monkeypatch):
    assert EP.PACKS["gencc"].size > EP.MAX_DOWNLOAD_BYTES and EP.PACKS["gencc"].max_bytes == 30 * 1024 * 1024 > EP.PACKS["gencc"].size
    assert all(s.max_bytes == EP.MAX_DOWNLOAD_BYTES for k, s in EP.PACKS.items() if k != "gencc")
    big = src / "big.tsv"
    big.write_bytes(b"x" * (EP.PACKS["gencc"].max_bytes + 1))
    ok, msg = EP.install_downloaded("gencc", big)
    assert not ok and "over the 31,457,280-byte limit" in msg


# ── MANE ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_mane_names_the_select_transcript_and_says_when_a_page_names_another(home, src, monkeypatch, tmp_path):
    install(monkeypatch, src, "mane")
    assert EP.mane_check("BRCA1", "NM_007294.4")["state"] == "select"
    assert EP.mane_check("BRCA1", "NM_007300.4")["state"] == "plus_clinical"
    other = EP.mane_check("BRCA1", "NM_007294.3")
    assert other["state"] == "other" and other["select"] == "NM_007294.4" and other["plus_clinical"] == ["NM_007300.4"]
    assert EP.mane_check("BRCA1", "NM_007294")["state"] == "select"                                              # a name with no version is compared by accession
    assert EP.mane_check("NOSUCHGENE", "NM_1.1") is None and EP.mane_check("BRCA1", "") is None
    page = build_gene_detection_html(gene_detection_result(tmp_path, False))
    assert "(the standard MANE Select transcript)." in page                                                      # the page's own sentence is untouched
    assert "MANE check (MANE v1.5 (GRCh38 summary)): BRCA1 NM_007294.4 is the MANE Select transcript (Ensembl ENST0000SYN.1); MANE Plus Clinical transcripts for BRCA1: NM_007300.4." in page
    assert "PMID 35388217" in page and "National Library of Medicine" in page


def test_mane_that_lists_another_select_transcript_says_so(home, src, monkeypatch, tmp_path):
    path = write_mane(src / "mane.txt.gz", brca1_select="NM_007294.9")
    pin(monkeypatch, "mane", path)
    assert EP.install_downloaded("mane", path)[0]
    page = build_gene_detection_html(gene_detection_result(tmp_path, False))
    assert ("lists NM_007294.9 (Ensembl ENST0000SYN.1) as the MANE Select transcript of BRCA1; the transcript named here, NM_007294.4, is not it, so for BRCA1 the sentence above "
            "that calls this the standard MANE Select transcript does not hold in this release") in page


# ── the installer's refusals ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_release_named_file_that_differs_from_its_pin_is_refused_and_the_installed_copy_is_kept(home, src, monkeypatch):
    first = install(monkeypatch, src, "mane")
    kept = (EP.pack_dir("mane") / "pack.json").read_text()
    changed = write_mane(src / "changed.txt.gz", brca1_select="NM_007294.7")                       # still pinned to the first file
    ok, msg = EP.install_downloaded("mane", changed)
    assert not ok and "does not match its pin" in msg and hashlib.sha256(first.read_bytes()).hexdigest() in msg and hashlib.sha256(changed.read_bytes()).hexdigest() in msg
    assert (EP.pack_dir("mane") / "pack.json").read_text() == kept and EP.mane_check("BRCA1", "NM_007294.4")["state"] == "select"


def test_a_file_the_source_rewrites_daily_is_installed_when_its_columns_check_out_and_flagged(home, src, monkeypatch):
    path = write_dosage(src / "d.tsv")
    pin(monkeypatch, "clingen_dosage", path)
    newer = write_dosage(src / "newer.tsv")
    newer.write_text(newer.read_text() + _dosage_row("NEWGENE", "3", "x", "3", "y"))
    ok, msg = EP.install_downloaded("clingen_dosage", newer)
    assert ok and "differs from the copy reviewed" in msg
    assert json.loads((EP.pack_dir("clingen_dosage") / "pack.json").read_text())["matches_pinned_copy"] is False and EP.dosage_for("NEWGENE")["hi_score"] == "3"


@pytest.mark.parametrize("pack,writer,bad", [
    ("clingen_dosage", write_dosage, lambda p: p.write_text("<html>Please log in</html>")),
    ("clingen_dosage", write_dosage, lambda p: p.write_text("#Gene Symbol\tGene ID\nX\t1\n")),
    ("mane", write_mane, lambda p: p.write_bytes(gzip.compress(b"#NCBI_GeneID\tsymbol\nGeneID:1\tX\n"))),
    ("g2p", write_g2p, lambda p: p.write_bytes(gzip.compress(b"g2p id,gene symbol\nG1,X\n"))),
    ("g2p", write_g2p, lambda p: p.write_bytes(b"not gzip at all")),
])
def test_a_file_that_is_not_the_table_is_refused_before_anything_is_written(home, src, monkeypatch, pack, writer, bad):
    path = writer(src / "bad")
    bad(path)
    pin(monkeypatch, pack, path)                                                                    # even a file that matches its pin must read as the table
    ok, msg = EP.install_downloaded(pack, path)
    assert not ok and "nothing was installed" in msg
    assert not (EP.pack_dir(pack) / "pack.json").exists() and not list(EP.pack_dir(pack).glob("*.part"))


def test_a_download_over_five_megabytes_is_refused_unread(home, src, monkeypatch):
    path = src / "big.tsv"
    path.write_bytes(b"x" * (EP.MAX_DOWNLOAD_BYTES + 1))
    ok, msg = EP.install_downloaded("clingen_dosage", path)
    assert not ok and "over the 5,242,880-byte limit" in msg


def test_a_damaged_pack_counts_as_not_installed(home, src, monkeypatch):
    install(monkeypatch, src, "clingen_dosage")
    data = EP.pack_dir("clingen_dosage") / EP.PACKS["clingen_dosage"].stored
    original = data.read_bytes()
    data.write_bytes(original.replace(b"BRCA1", b"BRCB1"))                                         # same size, different content
    assert EP.dosage_for("BRCA1") is None and EP.status("clingen_dosage")[0] == "damaged" and "SHA-256" in EP.status("clingen_dosage")[1]
    data.write_bytes(original)
    assert EP.dosage_for("BRCA1") is not None
    data.write_bytes(original[:-5])
    assert EP.status("clingen_dosage")[0] == "damaged"


def test_a_record_that_names_a_path_outside_its_folder_is_refused(home):
    folder = EP.pack_dir("mane")
    folder.mkdir(parents=True)
    (folder / "pack.json").write_text(json.dumps({"schema": EP.SCHEMA, "pack": "mane", "files": [{"name": "../escape", "bytes": 1, "sha256": "0"}]}))
    assert EP.record("mane") is None and EP.status("mane")[0] == "damaged"


def test_the_license_row_decides_whether_a_build_may_use_a_pack(home, src, monkeypatch):
    install(monkeypatch, src, "clingen_dosage")
    assert EP.dosage_for("BRCA1")
    forbidden = dataclasses.replace(ASSETS["evidence_pack_clingen_dosage"], commercial_use=CommercialUse.FORBIDDEN)
    monkeypatch.setitem(ASSETS, "evidence_pack_clingen_dosage", forbidden)
    assert EP.dosage_for("BRCA1") is None                                                           # the default build is commercial
    state, why = EP.status("clingen_dosage")
    assert state == "refused" and "license row" in why, "a refusal is its own state, not damage"
    monkeypatch.setenv("GENOMELENS_BUILD", "research")
    assert EP.dosage_for("BRCA1") is not None


# ── nothing is fetched or stored while a page is written ───────────────────────────────────────────────────────────────────────────────

def test_a_page_with_every_pack_installed_makes_no_network_call_and_changes_no_result(home, src, monkeypatch, tmp_path):
    for pack in ("clingen_dosage", "g2p", "mane", "gencc"):
        install(monkeypatch, src, pack)
    EP.install_bundled("clingen_validity")

    def refuse(*a, **k):
        raise AssertionError("a report page tried to open a network connection")
    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)
    res = gene_detection_result(tmp_path, True)
    cv = clinical_result(True)
    before = (copy.deepcopy(res), copy.deepcopy(cv))
    gd, clin = build_gene_detection_html(res), build_clinical_variants_html(cv)
    assert (res, cv) == before, "the packs add lines to the page, never keys to a result"
    for needle in ("ev-dosage", "ev-condition", "ev-finding", "MANE check"):
        assert needle in gd + clin, needle


def test_the_context_lines_never_carry_a_dollar_value_or_a_drug_instruction(home, src, monkeypatch, tmp_path):
    for pack in ("clingen_dosage", "g2p", "mane", "gencc"):
        install(monkeypatch, src, pack)
    EP.install_bundled("clingen_validity")
    pages = build_gene_detection_html(gene_detection_result(tmp_path, True)) + build_clinical_variants_html(clinical_result(True))
    context = " ".join(_ev_blocks(pages))
    assert len(context) > 2000 and "$" not in context, "the whole of each context block is scanned"
    assert not re.search(r"\b(?:dose|doses|dosing|prescrib\w*|recommend\w*|should take|treat with)\b", re.sub(r"dosage (?:sensitivity|pathogenicity)", "", context, flags=re.I), re.I)


def _ev_blocks(page: str) -> list[str]:
    """The full text of every `ev-pack` block on a page, nested divs included (a block ends at its own closing tag)."""
    out = []
    for m in re.finditer(r'<div class="ev-pack', page):
        depth, i = 0, m.start()
        for tag in re.finditer(r"<(/?)div\b", page[i:]):
            depth += -1 if tag.group(1) else 1
            if depth == 0:
                out.append(page[i:i + tag.end() + 1])
                break
    return out


# ── the license rows ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_every_pack_has_a_registered_license_row_that_agrees_with_its_pin():
    for spec in EP.PACKS.values():
        a = ASSETS[spec.asset]
        assert a.commercial_use is CommercialUse.PERMITTED_WITH_ATTRIBUTION and usable(spec.asset, commercial=True)[0] and usable(spec.asset, commercial=False)[0]
        assert a.attribution and a.version and a.retrieval_date and a.runtime_loaded and not a.share_alike
        assert a.disposition == ("BUNDLE" if spec.url is None else "FETCH_OR_USER_SUPPLIED")
        if spec.url:
            assert spec.sha256[:12] in a.version and f"{spec.size:,} bytes" in a.version and spec.url in a.notes and spec.retrieved == a.retrieval_date
            assert a.bundle_paths == () and "gitignored" in a.path
        else:
            assert a.bundle_paths == ("data/clingen/",) and (ROOT / "data" / "clingen" / "gene_validity.json").is_file()
    assert "OMIM" in ASSETS["evidence_pack_g2p"].notes and "no MIM column" in ASSETS["evidence_pack_g2p"].notes


def test_the_pins_are_the_files_named_and_each_is_within_its_cap():
    assert EP.PACKS["clingen_dosage"].url == "https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv"
    assert EP.PACKS["g2p"].url == "https://ftp.ebi.ac.uk/pub/databases/gene2phenotype/G2P_data_downloads/2026_11_28/allG2P_2026-11-28.csv.gz"
    assert EP.PACKS["mane"].url == "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz"
    assert EP.PACKS["gencc"].url == "https://thegencc.org/download/action/submissions-export-tsv?format=new"
    for spec in EP.PACKS.values():
        assert spec.size <= spec.max_bytes and (spec.url is None) == (not spec.sha256) and re.fullmatch(r"[0-9a-f]{64}|", spec.sha256)


def test_the_documents_carry_each_packs_row():
    rights = (ROOT / "docs" / "USE-RIGHTS.md").read_text(encoding="utf-8")
    notices = (ROOT / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
    for row, needle in (("E1", "ClinGen dosage sensitivity"), ("E2", "ClinGen gene-disease validity"), ("E3", "Gene2Phenotype"), ("E4", "MANE"), ("E5", "GenCC")):
        line = next((ln for ln in rights.splitlines() if ln.startswith(f"| {row} |")), "")
        assert needle in line and "evidence-packs" in line, row
        assert re.search(rf"^\| {row} \|", notices, re.M), row
    for row in ("E3", "E5"):
        assert "OMIM" in next(ln for ln in rights.splitlines() if ln.startswith(f"| {row} |")), row
    assert "73 rows" in rights and "| Allowed | 55 |" in rights, "the counts include E1 to E8, P1 and M1"


# ── setup.py ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_setup_installs_the_packs_from_the_pinned_urls_and_records_them(home, src, monkeypatch, tmp_path):
    monkeypatch.setattr(EP, "PACK_ORDER", ("clingen_dosage", "clingen_validity", "g2p", "mane", "gencc"))      # the five packs this test serves; the second wave's are in test_evidence_packs_wave2.py
    served = {}
    for pack, writer, name in (("clingen_dosage", write_dosage, "dosage.tsv"), ("g2p", write_g2p, "g2p.csv.gz"), ("mane", write_mane, "mane.txt.gz"),
                               ("gencc", write_gencc, "gencc.tsv")):
        path = writer(src / name)
        pin(monkeypatch, pack, path)
        served[EP.PACKS[pack].url] = path
    fetched = []

    def fake_download(url, dest, label="", attempts=4, headers_out=None, **kw):
        fetched.append(url)
        dest.write_bytes(served[url].read_bytes())
        if headers_out is not None:
            headers_out["last-modified"] = "Sun, 13 Dec 2030 06:01:32 GMT"
        return True
    monkeypatch.setattr(S, "download_to", fake_download)
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    assert S.setup_evidence_packs() is True
    assert sorted(fetched) == sorted(served) and all(EP.installed(p) for p in EP.PACK_ORDER)
    assert not list((home / "reference" / "evidence_packs").rglob(".incoming")), "the staging folder is removed"
    fetched.clear()
    assert S.setup_evidence_packs() is True and fetched == [], "an installed pack is skipped"
    assert S.setup_evidence_packs(force=True) is True and len(fetched) == 4 and "clingen_validity" not in fetched
    absent: list[str] = []
    rec = S._evidence_packs_record(absent)
    assert [rec[p]["state"] for p in EP.PACK_ORDER] == ["installed"] * 5 and absent == [], "optional packs are never reported as absent"
    assert rec["g2p"]["files"][0]["file"] == "reference/evidence_packs/g2p/g2p_gene_disease.tsv.gz"
    assert json.loads((EP.pack_dir("gencc") / "pack.json").read_text())["source"]["last_modified"] == "Sun, 13 Dec 2030 06:01:32 GMT", "the file's own date is kept"
    assert '("evidence_packs", _evidence_packs_record)' in (ROOT / "setup.py").read_text(), "the manifest names the section"


def test_a_failed_or_refused_download_keeps_the_installed_copy_and_fails_the_run(home, src, monkeypatch):
    install(monkeypatch, src, "mane")
    kept = (EP.pack_dir("mane") / "pack.json").read_text()
    bad = write_mane(src / "other.txt.gz", brca1_select="NM_007294.8")
    monkeypatch.setattr(S, "download_to", lambda url, dest, label="", attempts=4, headers_out=None, **kw: dest.write_bytes(bad.read_bytes()) or True)
    assert S.setup_evidence_packs(force=True) is False
    assert (EP.pack_dir("mane") / "pack.json").read_text() == kept
    monkeypatch.setattr(S, "download_to", lambda *a, **k: False)
    assert S.setup_evidence_packs(force=True) is False and EP.installed("mane")


def test_the_flag_is_in_the_parser_in_all_and_in_the_early_exit_list(home, monkeypatch):
    src_text = (ROOT / "setup.py").read_text()
    assert 'ap.add_argument("--evidence-packs"' in src_text and 'ap.add_argument("--evidence-packs-refresh"' in src_text
    assert "args.evidence_packs, args.evidence_packs_refresh, args.archaic, args.all" in src_text
    assert "Run --beagle, --pgs, --pgs-af, --ancestry, --clinvar and --evidence-packs" in src_text
    calls = []
    monkeypatch.setattr(S, "setup_evidence_packs", lambda force=False: calls.append(force) or True)
    for name in ("check_java", "check_python_packages", "check_disk_space"):
        monkeypatch.setattr(S, name, lambda *a, **k: True)
    for name in ("setup_beagle", "setup_pgs_catalog", "setup_pgs_af", "setup_ancestry", "write_manifest"):
        monkeypatch.setattr(S, name, lambda *a, **k: None)
    monkeypatch.setattr(S, "setup_clinvar", lambda force=False: True)
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    for argv, expect in ((["setup.py", "--evidence-packs"], [False]), (["setup.py", "--evidence-packs-refresh"], [True]), (["setup.py", "--all"], [False])):
        calls.clear()
        monkeypatch.setattr(sys, "argv", argv)
        assert S.main() == 0 and calls == expect, argv


def test_check_lists_each_pack_without_calling_a_missing_one_missing_assets(home, monkeypatch, capsys):
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    monkeypatch.setattr(S, "GENOME_FASTA", home / "reference" / "genome" / "GRCh38.fa")
    status = S.check_reference_assets()
    out = capsys.readouterr().out
    assert "Optional evidence packs (setup.py --evidence-packs):" in out and "[not installed] ClinGen dosage sensitivity" in out
    assert not [k for k in status if "evidence" in k.lower()]


# ── review additions: the validity merge, the dates, the read-depth line ─────────────────────────────────────────────────────────────

def test_the_validity_pack_loses_no_curation_either_file_holds(home):
    """Both extracts are read and united per gene by (disease, mode of inheritance); the later, fuller file wins where both name the same one. (Before this check the later file
    shadowed the earlier one for every gene it named, which dropped 114 entries of 102 genes.)"""
    EP.install_bundled("clingen_validity")
    later, earlier = EP.validity_dates()
    modes = json.loads((ROOT / "data" / "clingen" / "inheritance_modes.json").read_text(encoding="utf-8"))
    rows = json.loads((ROOT / "data" / "clingen" / "gene_validity.json").read_text(encoding="utf-8"))["rows"]
    want: dict[str, set] = {}
    for block in ("genes", "limited_recessive"):
        for gene, entries in modes[block].items():
            want.setdefault(gene.upper(), set()).update((e["mondo"], e["moi"]) for e in entries)
    for r in rows:
        want.setdefault(r["gene"].upper(), set()).add((r["mondo"], r["moi"]))
    table = EP.validity_table()
    assert set(table) == set(want)
    for gene, keys in want.items():
        assert {(e["mondo"], e["moi"]) for e in table[gene]} == keys, gene
    by_key = {(r["gene"].upper(), r["mondo"], r["moi"]): r for r in rows}
    for gene, entries in table.items():
        for e in entries:
            hit = by_key.get((gene, e["mondo"], e["moi"]))
            assert e["snapshot"] == (later if hit else earlier) and (not hit or e["classification"] == hit["classification"]), (gene, e)


def test_the_validity_line_says_when_it_rests_on_the_earlier_file(home):
    from report import evidence_context as ev
    EP.install_bundled("clingen_validity")
    later, earlier = EP.validity_dates()
    only_early = next(g for g, es in EP.validity_table().items() if all(e["snapshot"] == earlier for e in es))
    note = f"The ClinGen file of {earlier} behind some of these entries lists only Definitive, Strong and Moderate curations"
    assert note in ev.finding_context_html(only_early)
    only_late = next((g for g, es in EP.validity_table().items() if all(e["snapshot"] == later for e in es)), None)
    assert only_late is None or note not in ev.finding_context_html(only_late)


def test_the_validity_dates_are_read_from_the_files_and_agree_with_the_registry_row():
    later, earlier = EP.validity_dates()
    assert (later, earlier) == ("2026-12-01", "2026-10-05")
    a = ASSETS["evidence_pack_clingen_validity"]
    assert later in a.version and earlier in a.version and later in a.retrieval_date and earlier in a.retrieval_date


def test_a_gene_whose_read_depth_suggests_one_copy_gets_the_loss_score(home, src, monkeypatch):
    from report import evidence_context as ev
    c = {"genes": ["BRCA1", "TSGENE"], "gene_depth": {"BRCA1": {"state": "one_copy_consistent", "gene": "BRCA1", "ratio": 0.5},
                                                      "TSGENE": {"state": "two_copies_consistent", "gene": "TSGENE", "ratio": 1.0}}}
    assert ev.depth_dosage_html(c) == ""                                                            # no pack, no line
    install(monkeypatch, src, "clingen_dosage")
    out = ev.depth_dosage_html(c)
    assert "BRCA1" in out and "haploinsufficiency score 3" in out and "TSGENE" not in out and "triplosensitivity" not in out
    assert ev.depth_dosage_html({"genes": ["BRCA1"], "gene_depth": {"BRCA1": {"state": "three_copies"}}}) == "" and ev.depth_dosage_html({"genes": ["BRCA1"]}) == ""


def test_download_to_hands_back_the_files_own_headers_without_a_second_request(tmp_path):
    """`setup.download_to(headers_out=...)` fills a dict from the one response, so the pack record can keep the file's own Last-Modified. A local server on the loopback only."""
    import http.server
    import threading
    hits = []

    class Handler(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            hits.append(self.command)
            body = b"synthetic body"
            self.send_response(200)
            self.send_header("Last-Modified", "Sun, 13 Dec 2030 06:01:32 GMT")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, *a):
            pass
    server = http.server.HTTPServer(("127.0.0.1", 0), Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        got: dict = {}
        dest = tmp_path / "out.bin"
        assert S.download_to(f"http://127.0.0.1:{server.server_port}/f", dest, headers_out=got)
        assert dest.read_bytes() == b"synthetic body" and got["last-modified"] == "Sun, 13 Dec 2030 06:01:32 GMT" and hits == ["GET"]
        again: dict = {}
        assert S.download_to(f"http://127.0.0.1:{server.server_port}/f", dest, headers_out=again) and again == {} and hits == ["GET"], "a file already there is not fetched again"
    finally:
        server.shutdown()
        server.server_close()
