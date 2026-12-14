# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The second wave of optional evidence packs: ClinGen clinical actionability, CIViC germline evidence and regional missense constraint, and what the follow-up added to them.

Three packs, four downloads (`core/evidence_packs.py`, `report/evidence_context.py`, `setup.py --evidence-packs`):

  actionability_adult, actionability_pediatric   ClinGen's overall score and its record address for a released gene-condition topic, beside a finding the program reports as
                                                pathogenic or likely pathogenic for the person (never a carrier, a limited-review finding or one not reportable). The exports'
                                                outcome and intervention text, component scores, curators and OMIM numbers are never carried, and no assertion is shown or
                                                derived (the exports hold none).
  civic                                         CIViC evidence of a Rare or Common Germline variant, matched exactly (a protein change, a frameshift only by its full notation, or
                                                a dbSNP number against the file's own genotype, or by class for a variant reported as pathogenic for the person): Predisposing items beside a variant a page reports as pathogenic and for a
                                                genotype in the file, and drug-response (Predictive) items for a variant the gene screen read or a genotype in the file, worded
                                                by `core/pgx_display_policy.py` (drug names, level, disease, citation and a pointer; never the statement or the significance), left
                                                out for a gene the pharmacogenomics module covers, and on the emergency card at level A or B for a variant of the gene screen only.
  rmc                                           The region of a transcript's regional missense constraint that holds a missense variant's amino acid, matched by Ensembl
                                                transcript and checked against the program's own protein.

and the installer's handling of a host that refuses a download (an HTTP 403 bot challenge, a timeout, a web page in place of the file), with `--evidence-packs-from FOLDER` to install
from a file saved in a browser.

Every source file here is made up in this file (made-up scores, diseases, drugs, citations and counts; the public gene symbols and variant names a page needs; sentinel strings in the
columns a pack must never keep), installed with the program's own installer into a temporary home, and rendered through the real report builders. No test downloads anything:
a socket that tries to connect fails the test, and every test runs with `GENOMELENS_HOME` pointing into its own temporary folder, so nothing is written to the checkout.
That a machine WITHOUT the packs sees the pages it saw before is proved against `tests/fixtures/evidence_packs/baseline_pages_wave2.json`, pages written by an unmodified export
of public main (commit cab55b3f4) before these packs existed.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON, and no row of any downloaded table is copied into this file.
"""
from __future__ import annotations

import dataclasses
import gzip
import hashlib
import json
import pathlib
import re
import socket
import sys
import tempfile

import pytest

import setup as S
from core import evidence_packs as EP
from core.data_licence import ASSETS, CommercialUse, usable
from report.gene_detection_html import build_gene_detection_html
from report.pages.clinical import build_clinical_variants_html

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
# the same made-up clinical-variants result the first wave's proof renders
from test_evidence_packs_not_installed import clinical_result

ROOT = pathlib.Path(__file__).resolve().parents[2]
BASELINE_FILE = ROOT / "tests" / "fixtures" / "evidence_packs" / "baseline_pages_wave2.json"

#: text a pack must never carry: it sits in the columns the installers leave behind, and the tests look for it in the stored tables and on every page
SENTINELS = ("SENTINEL INTERVENTION", "SENTINEL OUTCOME", "SENTINEL STATEMENT", "910101", "910202", "Synthetic Curator", "SENTINEL PHENOTYPE", "SENTINEL SOMATIC DRUG",
             "SENTINEL NA DRUG", "SENTINEL UNKNOWN DRUG", "SENTINEL MIXED DRUG", "SENTINEL DNS DRUG", "SENTINEL FLAGGED DRUG", "SENTINEL PREDISPOSING DRUG")
#: the words of CIViC's significance column for a drug-response item: printed nowhere
SIGNIFICANCE_WORDS = ("sensitivity", "resistance", "adverse response", "reduced sensitivity")

# ── the pages the baseline holds (written at the commit before the packs, by an unmodified export) ──────────────────────────────────────────────

HDR = ("##fileformat=VCFv4.2\n##reference=GRCh38\n##contig=<ID=chr13,length=114364328>\n##contig=<ID=chr17,length=83257441>\n##contig=<ID=chr18,length=80373285>\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
#: four variants of the vendored ClinVar snapshots that the screen reports as pathogenic: two BRCA1 missense changes (p.Tyr1853Cys, p.Ala1843Pro), one BRCA1 frameshift (p.Pro968fs)
#: and one SMAD4 missense change (p.Arg361Cys); each of the last two is a variant name CIViC uses
VARIANT_ROWS = ("chr17\t43045712\t.\tT\tC", "chr17\t43045743\t.\tC\tG", "chr17\t43092628\t.\tG\tGGA", "chr18\t51065548\t.\tC\tT")


def gene_detection_wave2(tmp: pathlib.Path) -> dict:
    """The screen's own result for the BRCA1 and hereditary hemorrhagic telangiectasia conditions on a file with the four variants above."""
    from risk.gene_detection import analyze_gene_detection
    vcf = tmp / "w2.vcf"
    vcf.write_text(HDR + "".join(r + "\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n" for r in VARIANT_ROWS))
    return analyze_gene_detection(str(vcf), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, conditions=["brca1", "hht"])


def clinical_result_wave2() -> dict:
    cv = clinical_result(False)
    f = dict(cv["buckets"]["carrier"][0])
    cv["buckets"]["dominant_risk"] = [{**f, "gene": "SMAD4", "condition": "juvenile polyposis syndrome", "category": "dominant_risk", "inheritance": "AD"}]
    cv["n_plp"] = 3
    return cv


#: what the baseline's emergency card is built from (the card prints today's date, so the date is replaced before pages are compared)
CARD_KW = {"apoe_genotype": "E4/E4", "carrier_result": {"carriers": [{"disease": "Factor V Leiden thrombophilia", "gene": "F5", "variant": "Leiden", "dosage": 1,
                                                                    "carrier_implication": "synthetic text"}], "affected": []}}


def _normalized(card: str) -> str:
    return re.sub(r"Generated [A-Za-z]+ \d{2}, \d{4}", "Generated <date>", card)


def render_wave2(tmp: pathlib.Path) -> dict[str, str]:
    """The pages the baseline holds: the gene-detection section for the four variants, a clinical-variants page with three findings, and an emergency card."""
    from core.emergency_card import build_emergency_card
    return {"gene_detection_wave2": build_gene_detection_html(gene_detection_wave2(tmp)), "clinical_wave2": build_clinical_variants_html(clinical_result_wave2()),
            "emergency_card_wave2": _normalized(build_emergency_card("sample.txt", "abcd1234", "v-test", **CARD_KW))}


def _baseline() -> dict[str, str]:
    return json.loads(BASELINE_FILE.read_text(encoding="utf-8"))["pages"]


def _write_baseline() -> None:
    with tempfile.TemporaryDirectory() as t:
        pages = render_wave2(pathlib.Path(t))
    what = ("The report pages the gene-detection and clinical-variants builders wrote from the synthetic inputs of tests/unit/test_evidence_packs_wave2.py at commit cab55b3f4 "
            "(public main), before the second wave of evidence packs existed, by an unmodified export of that commit. A machine with no pack installed must still write exactly "
            "these. No real person's data.")
    BASELINE_FILE.write_text(json.dumps({"what": what, "pages": pages}, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    for name, html in pages.items():
        print(f"wrote {name}: {len(html):,} characters")


# ── made-up source files ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────

ACT_HEADER = ["# docId", "topicIri", "curationType", "latestSearchDate", "lastUpdated", "lastAuthor", "context", "contextIri", "release", "releaseDate", "geneOrVariant", "geneOmim",
              "disease", "omim", "status-overall", "status-stg1", "status-stg2", "status-scoring", "outcome", "outcomeScoringGroup", "intervention", "interventionScoringGroup",
              "severity", "likelihood", "natureOfIntervention", "effectiveness", "overall"]


def _act_row(doc, genes, disease, overall, context, *, status="Released", ctype="Gene-Condition", link=None, date="Wed, 28 Jun 2023 00:00:00 -0000"):
    cells = dict.fromkeys(ACT_HEADER, "")
    cells.update({"# docId": doc, "topicIri": f"/{doc}", "curationType": ctype, "lastAuthor": "Synthetic Curator", "context": context,
                  "contextIri": link if link is not None else f"https://actionability.clinicalgenome.org/ac/{context}/api/sepio/doc/{doc}", "release": "1.0.0", "releaseDate": date,
                  "geneOrVariant": genes, "geneOmim": "910101", "disease": disease, "omim": "910202", "status-overall": status, "status-stg1": "Complete", "status-stg2": "Complete",
                  "status-scoring": "Complete", "outcome": "SENTINEL OUTCOME text", "outcomeScoringGroup": "GroupA", "intervention": "SENTINEL INTERVENTION text",
                  "interventionScoringGroup": "GroupA", "severity": "2", "likelihood": "3C", "natureOfIntervention": "3", "effectiveness": "2B", "overall": overall})
    return "\t".join(cells[c] for c in ACT_HEADER) + "\n"


def write_actionability(path: pathlib.Path, context: str = "Adult") -> pathlib.Path:
    """A made-up export: a topic of two genes with two scored rows, a topic whose only score is 'IN', a retracted topic, a topic with no overall score, a variant-condition topic,
    a topic naming no gene, and a topic whose link is not on ClinGen's host."""
    rows = [_act_row("AC9001", "BRCA1,BRCA2", "synthetic hereditary cancer topic", "10CB", context), _act_row("AC9001", "BRCA1,BRCA2", "synthetic hereditary cancer topic", "8AA", context),
            _act_row("AC9002", "HFE", "synthetic iron topic", "IN", context, date="Thu, 05 Jan 2023 00:00:00 -0000"),
            _act_row("AC9003", "SMAD4", "synthetic retracted topic", "9CC", context, status="Retracted"),
            _act_row("AC9004", "TP53", "synthetic unscored topic", "", context),
            _act_row("AC9005", "GRCh38 (chrX:1-2)x2", "synthetic variant topic", "8AA", context, ctype="Variant-Condition"),
            _act_row("AC9006", "(ERR: No gene(s) listed for topic?)", "synthetic gene-less topic", "7AA", context),
            _act_row("AC9007", "PTEN", "<script>alert(1)</script> topic", "9AB", context, link="https://evil.example/doc/AC9007")]
    path.write_text("\t".join(ACT_HEADER) + "\n" + "".join(rows), encoding="utf-8")
    return path


CIVIC_HEADER = ["molecular_profile", "molecular_profile_id", "disease", "doid", "phenotypes", "therapies", "therapy_interaction_type", "evidence_type", "evidence_direction",
                "evidence_level", "significance", "evidence_statement", "citation_id", "source_type", "citation", "nct_ids", "rating", "evidence_status",
                "evidence_id", "variant_origin", "last_review_date", "evidence_civic_url", "molecular_profile_civic_url", "is_flagged"]


def _civic_row(profile, disease, eid, *, etype="Predisposing", direction="Supports", level="C", significance="Predisposition", origin="Rare Germline", therapies="", flagged="false",
               status="accepted", link=None, rating="4", citation="Madeup et al., 2020", pmid="11111111"):
    cells = dict.fromkeys(CIVIC_HEADER, "")
    cells.update({"molecular_profile": profile, "disease": disease, "phenotypes": "SENTINEL PHENOTYPE", "therapies": therapies, "evidence_type": etype, "evidence_direction": direction,
                  "evidence_level": level, "significance": significance, "evidence_statement": "SENTINEL STATEMENT: take the drug", "citation_id": pmid, "source_type": "PubMed",
                  "citation": citation, "rating": rating, "evidence_status": status, "evidence_id": str(eid), "variant_origin": origin, "last_review_date": "2023-01-09 21:46:26 UTC",
                  "evidence_civic_url": link if link is not None else f"https://civicdb.org/links/evidence_items/{eid}", "is_flagged": flagged})
    return "\t".join(cells[c] for c in CIVIC_HEADER) + "\n"


def write_civic(path: pathlib.Path) -> pathlib.Path:
    """A made-up CIViC release: germline evidence for variants a page reports, for rsIDs a file may hold, drug-response items of every kind of origin, and every kind of row the
    pack must leave out."""
    rows = [_civic_row("BRCA1 Y1853C", "Breast Cancer", 9001),
            _civic_row("BRCA1 Y1853C", "Ovarian Cancer", 9002, direction="Does Not Support", significance="Uncertain Significance", level="B", rating="2", origin="Common Germline"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9003, etype="Predictive", therapies="Madeupnib,Testdrugamab", level="B", significance="Sensitivity/Response"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9004, origin="Somatic"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9005, flagged="true"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9006, origin="N/A"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9007, status="rejected"),
            _civic_row("BRCA1 P968LfsTer33 (c.2901_2902dup)", "Breast Cancer", 9008, level="B", rating="5"),
            _civic_row("SMAD4 R361C", "Juvenile Polyposis Syndrome", 9009, link="https://evil.example/links/evidence_items/9009"),
            _civic_row("SMAD4 Exon 3 Deletion", "Juvenile Polyposis Syndrome", 9010),
            _civic_row("BRCA2 Loss-of-function", "Breast Cancer", 9011),
            _civic_row("VHL E55= (c.165G>A)", "Von Hippel-Lindau Syndrome", 9012),
            _civic_row("BRAF V600E AND NRAS Q61K", "Melanoma", 9013),
            _civic_row("BRCA2 RS144848", "Breast Cancer", 9014),
            _civic_row("TP53 R248Q", "Li-Fraumeni Syndrome", 9015, etype="Prognostic"),
            _civic_row("<b>X</b> R1H", "Breast Cancer", 9016),
            # a frameshift named by its first changed residue only, and two near misses of the program's p.Pro968LeufsTer33: another new residue and length, and the same residue one longer
            _civic_row("BRCA1 P968FS", "Breast Cancer", 9017),
            _civic_row("BRCA1 P968HfsTer5", "Breast Cancer", 9018),
            _civic_row("BRCA1 P968LfsTer34", "Breast Cancer", 9019),
            # common variants named by their dbSNP number, a name that adds a genotype, a class name, a methylation, an insertion, a stop written with X, a change that changes nothing
            _civic_row("TERT RS2736100", "Telomere Test Disease", 9020, level="B", origin="Common Germline", significance="Predisposition"),
            _civic_row("GADD45A rs681673", "Madeup Cancer", 9021, level="C", origin="Common Germline", direction="Supports", significance="Protective"),
            _civic_row("ZZGENE RS777 HOMOZYGOSITY", "Breast Cancer", 9022, origin="Common Germline"),
            _civic_row("ZZGENE TRUNCATING MUTATION", "Breast Cancer", 9023),
            _civic_row("ZZGENE Methylation", "Breast Cancer", 9024),
            _civic_row("ZZGENE R186X", "Breast Cancer", 9025),
            _civic_row("ZZGENE I1145I", "Breast Cancer", 9026),
            _civic_row("ZZGENE c.123_124insA", "Breast Cancer", 9027),
            # a predisposing item that names a drug is not a predisposing item
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9028, therapies="SENTINEL PREDISPOSING DRUG"),
            # drug-response (Predictive) items: germline ones that are kept, and one of every kind that is not
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9030, etype="Predictive", therapies="Otherdrugamab", level="C", significance="Resistance"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9031, etype="Predictive", therapies="SENTINEL SOMATIC DRUG", level="A", origin="Somatic", significance="Sensitivity/Response"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9032, etype="Predictive", therapies="SENTINEL NA DRUG", level="A", origin="N/A"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9033, etype="Predictive", therapies="SENTINEL UNKNOWN DRUG", level="A", origin="Unknown"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9034, etype="Predictive", therapies="SENTINEL MIXED DRUG", level="A", origin="Mixed"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9035, etype="Predictive", therapies="SENTINEL DNS DRUG", level="A", direction="Does Not Support"),
            _civic_row("BRCA1 Y1853C", "Breast Cancer", 9036, etype="Predictive", therapies="SENTINEL FLAGGED DRUG", level="A", flagged="true"),
            _civic_row("BRCA1 Mutation", "Breast Cancer", 9037, etype="Predictive", therapies="Classmutdrug", level="A"),
            _civic_row("BRCA1 Loss-of-function", "Breast Cancer", 9038, etype="Predictive", therapies="Classlofdrug", level="A"),
            _civic_row("DPYD D949V", "Cancer", 9040, etype="Predictive", therapies="Pgxcoveredmab", level="A", significance="Adverse Response", origin="Common Germline"),
            _civic_row("RET V804M", "Thyroid Madeup Carcinoma", 9041, etype="Predictive", therapies="Retdrugamab", level="A", significance="Sensitivity/Response"),
            _civic_row("RET V804M", "Thyroid Madeup Carcinoma", 9042, etype="Predictive", therapies="Retlowdrug", level="C", significance="Sensitivity/Response"),
            _civic_row("RET V804M", "Somatic Madeup Carcinoma", 9043, etype="Predictive", therapies="SENTINEL SOMATIC DRUG", level="A", origin="Somatic"),
            _civic_row("WEE1 RS999001", "Lung Madeup Carcinoma", 9044, etype="Predictive", therapies="Rsiddrugamab,Rsidtwodrug", level="B", significance="Resistance", origin="Common Germline"),
            _civic_row("WEE1 RS999001", "Lung Madeup Carcinoma", 9045, etype="Predictive", therapies="Rsidlowdrug", level="C", origin="Common Germline"),
            _civic_row("WEE1 rs999001", "Lung Madeup Carcinoma", 9046, etype="Predictive", therapies="", level="B", origin="Common Germline"),
            _civic_row("RET V804M", "Thyroid Madeup Carcinoma", 9047, etype="Predictive", therapies="Retdrugamab", level="A", origin="Rare Germline", pmid="22222222", citation="Other et al., 2021")]
    rows += [_civic_row(f"FILL{i} R{i + 10}Q", "Breast Cancer", 9100 + i, etype="Diagnostic") for i in range(6)]          # enough rows overall for the file to read as CIViC's
    path.write_text("\t".join(CIVIC_HEADER) + "\n" + "".join(rows), encoding="utf-8")
    return path


RMC_HEADER = ["transcript", "gene_name", "gene_id", "start_coordinate", "stop_coordinate", "start_aa", "stop_aa", "obs", "exp", "oe", "chisq", "p_value"]


def _rmc_row(transcript, gene, start_aa, stop_aa, obs, exp, oe, p):
    return "\t".join([transcript, gene, "ENSG00000000000", "17:100", "17:200", start_aa, stop_aa, f"{obs}", f"{exp:.4e}", f"{oe:.4e}", "1.0000e+01", f"{p:.4e}"]) + "\n"


def _brca1_edge_residues() -> tuple[str, str, str]:
    """The residue names at positions 1, 1849 and 1863 of the program's own BRCA1 protein: the edges the made-up regions use, so that they agree with the model."""
    from risk.gene_detection.detect import load_model
    prot = load_model("BRCA1").protein
    return tuple(EP.AA1_TO_3[prot[i - 1]] for i in (1, 1849, 1863))


def write_rmc(path: pathlib.Path, *, bad_edge: bool = False, brca1_transcript: str = "ENST00000357654") -> pathlib.Path:
    """A made-up regional-constraint table: BRCA1's transcript in two regions (written from the high amino acid to the low one, as a minus-strand gene's are, and sharing the residue
    at 1849), a transcript the program does not use, and a transcript with a single tolerant region."""
    first, mid, last = _brca1_edge_residues()
    if bad_edge:
        mid = "Gly" if mid != "Gly" else "Ala"
    rows = [_rmc_row(brca1_transcript, "BRCA1", f"{mid}1849", f"{first}1", 600, 969.0, 0.6192, 0.0032),
            _rmc_row(brca1_transcript, "BRCA1", f"{last}1863", f"{mid}1849", 6, 51.2, 0.1172, 2.7e-10),
            _rmc_row("ENST00000000111", "OTHERG", "Met1", "Ala50", 3, 20.0, 0.15, 1e-6),
            _rmc_row("ENST00000000222", "THIRDG", "Met1", "Ala80", 70, 69.0, 1.0145, 0.8)]
    path.write_text("\t".join(RMC_HEADER) + "\n" + "".join(rows), encoding="utf-8")
    return path


# ── fixtures ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    """Every test runs in its own temporary setup home, so no pack is read from or written to the checkout, with the sanity floors lowered for the made-up files and no network."""
    h = tmp_path / "home"
    (h / "reference").mkdir(parents=True)
    monkeypatch.setenv("GENOMELENS_HOME", str(h))
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
    monkeypatch.setattr(EP, "MIN_ACTIONABILITY_ROWS", 3)
    monkeypatch.setattr(EP, "MIN_CIVIC_FILE_ROWS", 10)
    monkeypatch.setattr(EP, "MIN_CIVIC_ROWS", 3)
    monkeypatch.setattr(EP, "MIN_RMC_ROWS", 3)

    def refuse(*a, **k):
        raise AssertionError("a test tried to open a network connection")
    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)
    return h


@pytest.fixture
def src(tmp_path):
    d = tmp_path / "src"
    d.mkdir()
    return d


def pin(monkeypatch, pack: str, path: pathlib.Path, **over) -> None:
    """Point the pack's pin at a made-up file (the real pins name the real downloads)."""
    spec = dataclasses.replace(EP.PACKS[pack], sha256=hashlib.sha256(path.read_bytes()).hexdigest(), size=path.stat().st_size, **over)
    monkeypatch.setitem(EP.PACKS, pack, spec)


WRITERS = {"actionability_adult": lambda p: write_actionability(p, "Adult"), "actionability_pediatric": lambda p: write_actionability(p, "Pediatric"),
           "civic": write_civic, "rmc": write_rmc}


def install(monkeypatch, src, pack: str, **kw):
    path = WRITERS[pack](src / f"{pack}.tsv")
    pin(monkeypatch, pack, path)
    ok, msg = EP.install_downloaded(pack, path)
    assert ok, msg
    return path


def install_all(monkeypatch, src):
    for pack in WRITERS:
        install(monkeypatch, src, pack)


def _stored_text(pack: str) -> str:
    return gzip.decompress((EP.pack_dir(pack) / EP.PACKS[pack].stored).read_bytes()).decode("utf-8")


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


def _text(html_block: str) -> str:
    """The visible text of a block, with the spaces a tag leaves before punctuation taken out."""
    import html as _h
    t = re.sub(r"\s+", " ", _h.unescape(re.sub(r"<[^>]+>", " ", html_block)))
    return re.sub(r"\(\s+", "(", re.sub(r"\s+([:;,.)])", r"\1", t)).strip()


# ── the pages a machine without the second wave of packs writes ─────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("name", ["gene_detection_wave2", "clinical_wave2", "emergency_card_wave2"])
def test_no_pack_installed_the_pages_are_the_pages_they_were(tmp_path, name):
    """The baseline pages were written by an unmodified export of public main (cab55b3f4); these inputs reach the missense, frameshift and CIViC-named variant rows and the
    clinical cards that the first wave's baseline does not."""
    assert render_wave2(tmp_path)[name] == _baseline()[name]


def test_a_damaged_second_wave_pack_is_the_same_as_none(tmp_path, home):
    """A record with no data, a record that is not JSON, a record naming another pack, a data file with no record and a record whose size is wrong each count as not installed."""
    root = home / "reference" / "evidence_packs"
    for pack in WRITERS:
        (root / pack).mkdir(parents=True)
    (root / "actionability_adult" / "pack.json").write_text("{not json")
    (root / "actionability_pediatric" / "pack.json").write_text('{"schema": "genomelens-evidence-pack/1", "pack": "civic", "files": []}')
    (root / "civic" / EP.PACKS["civic"].stored).write_bytes(b"data with no record")
    (root / "rmc" / "pack.json").write_text('{"schema": "genomelens-evidence-pack/1", "pack": "rmc", "files": [{"name": "rmc_regions.tsv.gz", "bytes": 5, "sha256": "0"}]}')
    got = render_wave2(tmp_path)
    for name, html in got.items():
        assert html == _baseline()[name], name
    assert [EP.status(p)[0] for p in WRITERS] == ["damaged", "damaged", "not installed", "damaged"]


def test_rendering_with_every_second_wave_pack_installed_changes_no_result_and_opens_no_connection(tmp_path, src, monkeypatch):
    import copy
    install_all(monkeypatch, src)
    res, cv = gene_detection_wave2(tmp_path), clinical_result_wave2()
    before = (copy.deepcopy(res), copy.deepcopy(cv))
    gd, clin = build_gene_detection_html(res), build_clinical_variants_html(cv)
    assert (res, cv) == before, "the packs add lines to a page, never keys to a result"
    assert "ev-variants" in gd and "actionability" in gd + clin       # the autouse fixture makes any connection attempt fail the test
    context = " ".join(_ev_blocks(gd + clin))
    assert len(context) > 3000
    for word in ("intervention", "surveillance", "treatment", "therapy", "therapies", "drug", "referral", "should", "recommend", "dose", "dosing", "prescrib"):
        assert not re.search(rf"\b{word}\w*\b", context, re.I), word
    assert "$" not in context
    for banned in SENTINELS:
        assert banned not in gd + clin, banned


# ── ClinGen clinical actionability ──────────────────────────────────────────────────────────────────────────────────────────────────────

def test_actionability_keeps_the_overall_score_and_the_link_and_nothing_directive(src, monkeypatch):
    install(monkeypatch, src, "actionability_adult")
    text = _stored_text("actionability_adult")
    assert text.splitlines()[0].split("\t") == list(EP.ACTIONABILITY_KEEP)
    for banned in SENTINELS:
        assert banned not in text, banned
    rows = [r.split("\t") for r in text.splitlines()[1:]]
    assert {r[2] for r in rows} == {"BRCA1", "BRCA2", "HFE", "PTEN"}, "retracted, unscored, variant-condition and gene-less topics are not kept"
    assert sorted((r[1], r[4]) for r in rows if r[2] == "BRCA1") == [("AC9001", "10CB"), ("AC9001", "8AA")]
    assert [r[6] for r in rows if r[2] == "BRCA1"] == ["https://actionability.clinicalgenome.org/ac/Adult/api/sepio/doc/AC9001"] * 2
    assert [r[6] for r in rows if r[2] == "PTEN"] == [""], "a link that is not on ClinGen's host is not kept"
    assert [r[5] for r in rows if r[2] == "HFE"] == ["2023-01-05"]
    assert not (EP.pack_dir("actionability_adult") / EP.PACKS["actionability_adult"].filename).exists(), "the raw export is not kept"


def test_actionability_takes_the_highest_score_of_a_topic_and_shows_adult_before_pediatric(src, monkeypatch):
    assert EP.actionability_for("BRCA1") == []
    install(monkeypatch, src, "actionability_pediatric")
    install(monkeypatch, src, "actionability_adult")
    got = EP.actionability_for("brca1")
    assert [(e["context"], e["doc_id"], e["overall"], e["n_scored"]) for e in got] == [("Adult", "AC9001", "10CB", 2), ("Pediatric", "AC9001", "10CB", 2)]
    assert EP.actionability_for("HFE")[0]["overall"] == "IN" and EP.actionability_for("SMAD4") == [] and EP.actionability_for("NOSUCHGENE") == []
    assert EP._overall_rank("10CB") == 10 and EP._overall_rank("IN") == -1 and EP._overall_rank("") == -1


def _finding(gene: str, category: str, **over) -> dict:
    """A ClinVar-page finding as `risk/clinical_variants.py` writes one (made up): pathogenic with two review stars, in the bucket `category`."""
    return {"gene": gene, "condition": f"{gene} synthetic condition", "stars": 2, "interpretation": "P/LP variant found.", "chrom": "1", "pos": 100, "ref": "A", "alt": "G",
            "significance": "Pathogenic", "zygosity": "het", "inheritance": "AD", "category": category, **over}


def _clinical(*findings: dict) -> dict:
    buckets: dict[str, list] = {}
    for f in findings:
        buckets.setdefault(f["category"], []).append(f)
    return {**clinical_result(False), "buckets": buckets, "n_plp": len(findings)}


def _hfe_screen(tmp: pathlib.Path, genotype: str) -> dict:
    """The gene screen's own result for HFE C282Y (chr6:26092913 G>A) read as heterozygous or homozygous."""
    from risk.gene_detection import analyze_gene_detection
    vcf = tmp / f"hfe_{genotype.replace('/', '_').replace(':', '_')}.vcf"
    vcf.write_text(HDR.replace("chr13", "chr6") + f"chr6\t26092913\t.\tG\tA\t50\tPASS\t.\tGT:AD:DP:GQ\t{genotype}\n")
    return analyze_gene_detection(str(vcf), "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, conditions=["hfe_hh"])


def test_actionability_shows_a_score_and_a_pointer_beside_a_pathogenic_finding_and_never_what_to_do(src, monkeypatch, tmp_path):
    install(monkeypatch, src, "actionability_adult")
    install(monkeypatch, src, "actionability_pediatric")
    page = build_clinical_variants_html(_clinical(_finding("BRCA1", "actionable"), _finding("HFE", "affected", inheritance="AR", zygosity="hom"), _finding("SMAD4", "dominant_risk")))
    text = _text(" ".join(_ev_blocks(page)))
    assert ("ClinGen clinical actionability for BRCA1: adult context, synthetic hereditary cancer topic: overall score 10CB (ClinGen's notation; the highest of the 2 scores the "
            "topic carries); released 2023-06-28; ClinGen record AC9001") in text
    assert "pediatric context, synthetic hereditary cancer topic: overall score 10CB" in text
    assert "See the ClinGen actionability report for what each score rests on." in text
    assert 'href="https://actionability.clinicalgenome.org/ac/Adult/api/sepio/doc/AC9001"' in page
    assert "ClinGen clinical actionability for HFE" in text and "overall score IN (ClinGen's notation)" in text, "two recessive alleles are a person who has the condition"
    assert "ClinGen clinical actionability for SMAD4" not in text, "a retracted topic is not shown"
    assert 'class="ev-pack ev-sources"' in page and "(clinical actionability, adult context; accessed " in page and "(clinical actionability, pediatric context; accessed " in page
    assert "PMID 26014595" in page and "logo" not in page.lower()
    gd = build_gene_detection_html(gene_detection_wave2(tmp_path))
    assert "ClinGen clinical actionability for BRCA1" in _text(" ".join(_ev_blocks(gd))) and 'class="ev-pack ev-condition"' in gd
    context = " ".join(_ev_blocks(page + gd))
    for word in ("intervention", "surveillance", "treatment", "therapy", "referral", "should", "recommend"):
        assert not re.search(rf"\b{word}\w*\b", context, re.I), word
    for banned in SENTINELS:
        assert banned not in page + gd, banned


#: findings the score must not sit beside, each with why: a carrier, a possible compound heterozygote, an X-linked or dual-mode finding, one the program marks limited-review
#: (under two review stars), not reportable or unchecked for the secondary-findings list, possible clonal hematopoiesis, and one whose inheritance is not settled
_WITHHELD = [("a carrier of a recessive condition", "HFE", "carrier", {"inheritance": "AR"}),
             ("a carrier whose card says AD (the bucket decides)", "HFE", "carrier", {}),
             ("a possible compound heterozygote", "HFE", "possible_compound_het", {"inheritance": "AR"}),
             ("an X-linked finding", "BRCA1", "xlinked", {"inheritance": "XL"}),
             ("a finding whose inheritance is not settled", "BRCA1", "uncertain_inheritance", {"inheritance": "unknown"}),
             ("a dual-mode gene", "BRCA1", "dominant_risk", {"inheritance": "AR/AD"}),
             ("a limited-review finding (one review star)", "BRCA1", "actionable", {"stars": 1}),
             ("a finding not reportable for the secondary-findings list", "BRCA1", "actionable", {"acmg_sf_reportable": False}),
             ("a finding unchecked for the secondary-findings list", "BRCA1", "actionable", {"acmg_sf_reportable": None}),
             ("a possible clonal hematopoiesis finding", "BRCA1", "actionable", {"possible_clonal_hematopoiesis": True}),
             ("a dominant finding filed as affected", "BRCA1", "affected", {}),
             ("a recessive finding filed as dominant risk", "HFE", "dominant_risk", {"inheritance": "AR"})]


@pytest.mark.parametrize("why,gene,category,over", _WITHHELD, ids=[w[0] for w in _WITHHELD])
def test_actionability_is_withheld_beside_a_finding_that_is_not_pathogenic_for_the_person(src, monkeypatch, why, gene, category, over):
    from report import evidence_context as ev
    install(monkeypatch, src, "actionability_adult")
    assert ev.actionability_applies(_finding(gene, category, **over)) is False, why
    assert "clinical actionability" not in ev.finding_context_html(gene, _finding(gene, category, **over)), why
    page = build_clinical_variants_html(_clinical(_finding(gene, category, **over)))
    assert "clinical actionability" not in page and 'class="ev-pack' not in page, "the page has no pack line and no source line at all"


def test_actionability_shows_beside_the_findings_it_is_about_and_only_with_a_finding(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "actionability_adult")
    for gene, category, over in (("BRCA1", "actionable", {}), ("BRCA1", "dominant_risk", {}), ("HFE", "affected", {"inheritance": "AR"}), ("BRCA1", "actionable", {"acmg_sf_reportable": True}),
                                 ("BRCA1", "actionable", {"stars": 4})):
        f = _finding(gene, category, **over)
        assert ev.actionability_applies(f) is True and "clinical actionability for" in _text(ev.finding_context_html(gene, f)), (gene, category, over)
    assert "clinical actionability" not in ev.finding_context_html("BRCA1"), "no finding, no score"
    assert ev.actionability_applies(None) is False and ev.actionability_applies({}) is False and ev.actionability_applies("BRCA1") is False


def test_the_carrier_keeps_its_gene_disease_lines_and_loses_only_the_score(src, monkeypatch):
    """The withheld score is the only line that goes: ClinGen's gene-disease validity still prints beside a carrier, and the page's source line names no actionability pack."""
    from report import evidence_context as ev
    install(monkeypatch, src, "actionability_adult")
    EP.install_bundled("clingen_validity")
    carrier = _finding("BRCA1", "carrier", inheritance="AR")
    both = ev.finding_context_html("BRCA1", _finding("BRCA1", "actionable"))
    only_gene = ev.finding_context_html("BRCA1", carrier)
    assert "ClinGen gene-disease validity for BRCA1" in _text(only_gene) and "clinical actionability" not in only_gene and "clinical actionability for BRCA1" in _text(both)
    assert "clinical actionability" not in ev.finding_sources_html([carrier]) and "clinical actionability" in ev.finding_sources_html([carrier, _finding("BRCA1", "actionable")])
    assert "clinical actionability" not in ev.finding_sources_html(["BRCA1"]), "a bare gene name never earns the score"


def test_actionability_is_withheld_from_a_heterozygous_carrier_on_the_gene_screen_page_and_shown_for_two_alleles(src, monkeypatch, tmp_path):
    install(monkeypatch, src, "actionability_adult")
    het, hom = _hfe_screen(tmp_path, "0/1:20,20:40:99"), _hfe_screen(tmp_path, "1/1:0,40:40:99")
    assert het["conditions"]["hfe_hh"]["status"] == "carrier_detected" and hom["conditions"]["hfe_hh"]["status"] == "genotype_detected"
    page_het, page_hom = build_gene_detection_html(het), build_gene_detection_html(hom)
    assert "clinical actionability" not in page_het and 'class="ev-pack' not in page_het, "a heterozygous C282Y carrier gets no score and no source line"
    assert "ClinGen clinical actionability for HFE" in _text(" ".join(_ev_blocks(page_hom))) and "overall score IN" in _text(" ".join(_ev_blocks(page_hom)))


def test_actionability_is_withheld_for_the_condition_statuses_that_are_not_a_finding_for_the_person(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "actionability_adult")
    row = {"gene": "BRCA1", "pathogenic": True, "inheritance": "AD", "zygosity_class": "heterozygous"}
    base = {"status": "pathogenic_detected", "headline_state": "affected", "kind": "mendelian", "genes": ["BRCA1"], "attention": [row]}
    assert "ClinGen clinical actionability for BRCA1" in _text(ev.condition_context_html(base))
    two = {**base, "attention": [{**row, "gene": "BRCA1", "inheritance": "AR", "zygosity_class": "homozygous"}]}
    assert "ClinGen clinical actionability for BRCA1" in _text(ev.condition_context_html(two)), "two recessive alleles"
    for over in ({"status": "limited_review"}, {"status": "carrier_detected"}, {"status": "reading_only"}, {"status": "genotype_detected", "headline_state": "carrier"},
                 {"status": "genotype_detected", "headline_state": "affected-possible"}, {"kind": "susceptibility"}, {"attention": [{**row, "pathogenic": False}]},
                 {"attention": [{**row, "inheritance": "AR"}]}, {"attention": [{**row, "inheritance": "XL"}]}, {"attention": [{**row, "inheritance": None}]}, {"attention": []}):
        assert ev.condition_context_html({**base, **over}) == "", over
    assert ev._actionability_genes({**base, "attention": [row, {**row, "gene": "PTEN"}, dict(row)]}) == ["BRCA1", "PTEN"]


def test_the_actionability_star_floor_is_the_gene_screens():
    from report import evidence_context as ev
    from risk.gene_detection.detect import PATHOGENIC_MIN_STARS
    assert ev.PATHOGENIC_MIN_STARS == PATHOGENIC_MIN_STARS


def test_actionability_line_escapes_text_and_drops_a_link_off_the_resource_host(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "actionability_adult")
    line = ev.finding_context_html("PTEN", _finding("PTEN", "actionable"))
    assert "&lt;script&gt;alert(1)&lt;/script&gt; topic" in line and "<script>" not in line and "evil.example" not in line and "<a " not in line
    assert ev._safe_href("https://evil.example/x") == "" and ev._safe_href("http://actionability.clinicalgenome.org/x") == ""
    assert ev._safe_href("https://actionability.clinicalgenome.org/ac/Adult/api/sepio/doc/AC1") != ""


def test_actionability_refuses_the_other_contexts_export_a_missing_column_and_a_small_file(src, monkeypatch, tmp_path):
    adult = write_actionability(src / "adult.tsv", "Adult")
    pin(monkeypatch, "actionability_pediatric", adult)
    ok, msg = EP.install_downloaded("actionability_pediatric", adult)
    assert not ok and "this is not the Pediatric export" in msg and not (EP.pack_dir("actionability_pediatric") / "pack.json").exists()
    short = src / "short.tsv"
    short.write_text("\t".join(ACT_HEADER) + "\n" + _act_row("AC1", "BRCA1", "d", "9AA", "Adult"))
    monkeypatch.setattr(EP, "MIN_ACTIONABILITY_ROWS", 50)
    with pytest.raises(ValueError, match="only 1 rows"):
        EP.distill_actionability(short, tmp_path / "o.gz", "Adult")
    nocol = src / "nocol.tsv"
    nocol.write_text("\t".join(c for c in ACT_HEADER if c != "overall") + "\nAC1\n")
    with pytest.raises(ValueError, match="columns missing"):
        EP.distill_actionability(nocol, tmp_path / "o.gz", "Adult")
    omim = src / "omim.tsv"
    omim.write_text("\t".join(ACT_HEADER) + "\n" + "".join(_act_row(f"AC{i}", f"GENE{i}", "disease OMIM:123456" if i == 0 else "disease", "9AA", "Adult") for i in range(5)))
    with pytest.raises(ValueError, match="OMIM"):
        EP.distill_actionability(omim, tmp_path / "o.gz", "Adult")


def _civic_rows(text: str) -> list[dict]:
    return [dict(zip(EP.CIVIC_KEEP, r.split("\t"), strict=True)) for r in text.splitlines()[1:]]


#: what the made-up release keeps (see `write_civic`): predisposing and drug-response items of a Rare or Common Germline variant named exactly, and nothing else
KEPT_PREDISPOSING = ["9001", "9002", "9008", "9009", "9011", "9014", "9018", "9019", "9020", "9021", "9023"]
KEPT_PREDICTIVE = ["9003", "9030", "9037", "9038", "9040", "9041", "9042", "9044", "9045", "9047"]


def test_civic_keeps_exact_germline_items_and_nothing_else(src, monkeypatch):
    install(monkeypatch, src, "civic")
    text = _stored_text("civic")
    assert text.splitlines()[0].split("\t") == list(EP.CIVIC_KEEP)
    for banned in SENTINELS:
        assert banned not in text, banned
    rows = _civic_rows(text)
    assert sorted(r["evidence_id"] for r in rows if r["evidence_type"] == "Predisposing") == sorted(KEPT_PREDISPOSING)
    assert sorted(r["evidence_id"] for r in rows if r["evidence_type"] == "Predictive") == sorted(KEPT_PREDICTIVE)
    assert {r["variant_origin"] for r in rows} == {"Rare Germline", "Common Germline"}, "no somatic, N/A, unknown or mixed item"
    by_id = {r["evidence_id"]: r for r in rows}
    assert by_id["9001"]["link"] == "https://civicdb.org/links/evidence_items/9001" and by_id["9009"]["link"] == "", "a link off the resource host is not kept"
    for r in rows:
        if r["evidence_type"] == "Predictive":
            assert r["significance"] == "" and r["evidence_direction"] == "Supports" and r["therapies"], "a drug-response item keeps its drugs and not its significance"
        else:
            assert r["therapies"] == "" and r["significance"], "a predisposing item names no drug"
    assert by_id["9003"]["therapies"] == "Madeupnib|Testdrugamab" and by_id["9044"]["therapies"] == "Rsiddrugamab|Rsidtwodrug"
    for word in SIGNIFICANCE_WORDS:
        assert not [r for r in rows if r["evidence_type"] == "Predictive" and word in " ".join(r.values()).lower()], word
    assert not (EP.pack_dir("civic") / EP.PACKS["civic"].filename).exists(), "the raw release file is not kept"


def test_civic_leaves_out_every_name_that_is_not_an_exact_protein_change_a_bare_dbsnp_number_or_a_matched_class(src, monkeypatch):
    install(monkeypatch, src, "civic")
    left = {"9010": "an exon deletion", "9012": "a synonymous change", "9013": "a combination", "9017": "a frameshift named by its first residue only",
            "9022": "a dbSNP number with a genotype added", "9024": "a methylation", "9025": "a stop written with X",
            "9026": "a change that changes nothing", "9027": "a cDNA insertion"}
    held = {r["evidence_id"] for r in _civic_rows(_stored_text("civic"))}
    assert not set(left) & held, [(i, why) for i, why in left.items() if i in held]


@pytest.mark.parametrize("hgvs_p,key", [("p.Tyr1853Cys", "Y1853C"), ("p.(Tyr1853Cys)", "Y1853C"), ("p.Arg186Ter", "R186*"), ("p.Arg186*", "R186*"),
                                        ("p.Pro968Hisfs*5", "P968HFSTER5"), ("p.Pro968LeufsTer33", "P968LFSTER33"), ("p.Pro968Leufs*33", "P968LFSTER33"),
                                        ("p.Gln1756Profs*74", "Q1756PFSTER74"), ("p.Pro968HisfsTer?", "P968HFSTER?"),
                                        ("p.Pro968fs", ""), ("p.Pro968fsTer33", ""), ("p.Pro968Hisfs", ""), ("p.Met1?", ""), ("p.Leu10=", ""), ("p.Tyr12Tyr", ""),
                                        ("p.Glu746_Ala750del", ""), ("p.Lys2_Gln3insHis", ""), ("p.Lys1200del", ""), ("c.5558A>G", ""), ("", ""), (None, ""), ("p.Xyz12Ala", "")])
def test_a_protein_change_is_named_the_way_civic_names_it(hgvs_p, key):
    assert EP.protein_change_key(hgvs_p) == key


@pytest.mark.parametrize("civic_name,key", [("P968FS", ""), ("P968FS*12", ""), ("E55RfsTer11 (c.163delG)", "E55RFSTER11"), ("E55Rfs*11", "E55RFSTER11"), ("R135FSX177", ""),
                                            ("A56fs (c.164_165insG)", ""), ("K706FS*19", ""), ("R186*", "R186*"), ("R186Ter", "R186*"), ("R186X", ""), ("P25L (c.74C>T)", "P25L"),
                                            ("V 600 E", "V600E"), ("I1145I", ""), ("A12Z", ""), ("B12A", ""), ("Exon 3 Deletion", ""), ("Loss-of-function", ""),
                                            ("TRUNCATING MUTATION", ""), ("RS2736100", ""), ("E55= (c.165G>A)", ""), ("", "")])
def test_a_civic_variant_name_is_read_into_the_same_form(civic_name, key):
    assert EP._civic_variant_key(civic_name) == key


@pytest.mark.parametrize("name,key", [("RS2736100", "rs2736100"), ("rs681673", "rs681673"), (" Rs5 ", "rs5"), ("RS67376798 HOMOZYGOSITY", ""), ("rs", ""), ("rs12a", ""),
                                      ("R186*", ""), ("RS1 (C>A)", ""), ("", ""), (None, "")])
def test_a_dbsnp_number_alone_names_a_variant(name, key):
    assert EP.civic_rsid_key(name) == key


def test_civic_matches_by_gene_and_exact_protein_change_strongest_evidence_first(src, monkeypatch):
    assert EP.civic_for("BRCA1", "p.Tyr1853Cys") == []
    install(monkeypatch, src, "civic")
    got = EP.civic_for("brca1", "p.Tyr1853Cys")
    assert [(e["evidence_id"], e["evidence_level"], e["rating"]) for e in got] == [("9002", "B", "2"), ("9001", "C", "4")], "level first, then rating; predisposing items only"
    assert [e["evidence_id"] for e in EP.civic_for("BRCA1", "p.Pro968LeufsTer33")] == ["9008"], "a frameshift matches by its full notation"
    assert [e["evidence_id"] for e in EP.civic_for("BRCA1", "p.Pro968Leufs*33")] == ["9008"]
    for gene, change in (("BRCA2", "p.Tyr1853Cys"), ("BRCA1", "p.Tyr1853Ser"), ("BRCA1", "p.Tyr1854Cys"), ("NOSUCHGENE", "p.Tyr1853Cys"), ("BRCA1", ""), ("BRCA1", "c.5558A>G")):
        assert EP.civic_for(gene, change) == [], (gene, change)


def test_a_near_miss_frameshift_does_not_match(src, monkeypatch, tmp_path):
    """CIViC names three frameshifts at BRCA1 residue 968: the program's own (p.Pro968LeufsTer33, written in full), one with another new residue and length, and one that ends a base later
    (and a fourth, 'P968FS', that names only the first changed residue). The program's frameshift matches the first and none of the others, and the others match nothing else."""
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    assert [e["evidence_id"] for e in EP.civic_for("BRCA1", "p.Pro968LeufsTer33")] == ["9008"]
    for near in ("p.Pro968LeufsTer32", "p.Pro968LeufsTer34x", "p.Pro968Leufs*35", "p.Pro968fs", "p.Pro968fsTer33", "p.Pro968Hisfs", "p.Pro968AlafsTer33", "p.Pro969LeufsTer33", "p.Pro967LeufsTer33"):
        assert EP.civic_for("BRCA1", near) == [], near
    assert [e["evidence_id"] for e in EP.civic_for("BRCA1", "p.Pro968HisfsTer5")] == ["9018"], "each is matched only by its own notation"
    assert [e["evidence_id"] for e in EP.civic_for("BRCA1", "p.Pro968LeufsTer34")] == ["9019"]
    page = build_gene_detection_html(gene_detection_wave2(tmp_path))
    text = _text(" ".join(_ev_blocks(page)))
    assert "BRCA1 p.Pro968LeufsTer33 CIViC" in text and "CIViC evidence 9008" in text
    for left in ("9017", "9018", "9019"):
        assert f"CIViC evidence {left}" not in text, "a near-miss frameshift is not printed beside the program's frameshift"
    assert ev.variant_context_html([{"gene": "BRCA1", "hgvs_p": "p.Pro968LeufsTer32", "variant_type": "frameshift", "pathogenic": True}]) == ""


def test_civic_evidence_shows_beside_a_pathogenic_variant_as_civic_states_it(src, monkeypatch, tmp_path):
    install(monkeypatch, src, "civic")
    page = build_gene_detection_html(gene_detection_wave2(tmp_path))
    blocks = [b for b in _ev_blocks(page) if "ev-variants" in b[:60]]
    assert len(blocks) >= 1
    text = _text(" ".join(blocks))
    assert "BRCA1 p.Tyr1853Cys CIViC (the variant CIViC names BRCA1 Y1853C; CIViC's numbering follows its own reference transcript)" in text
    assert ("CIViC evidence 9002: Ovarian Cancer; significance Uncertain Significance; evidence direction Does Not Support; evidence level B (clinical); rating 2 of 5; origin Common "
            "Germline; a common-variant association; variants this common typically have small effects (Madeup et al., 2020, PMID 11111111)") in text, (
        "direction and significance are printed exactly as CIViC gives them, and a common variant is labeled as one")
    assert "CIViC evidence 9001: Breast Cancer; significance Predisposition; evidence direction Supports; evidence level C (case study); rating 4 of 5; origin Rare Germline" in text
    assert "common-variant association" not in text.split("CIViC evidence 9001")[1].split("CIViC evidence")[0], "a rare variant carries no such label"
    assert "SMAD4 p.Arg361Cys CIViC" in text and "CIViC evidence 9009" in text and 'href="https://civicdb.org/links/evidence_items/9001"' in page
    assert 'href="https://evil.example' not in page
    assert "CIViC, the Clinical Interpretation of Variants in Cancer, https://civicdb.org" in text and "PMID 28138153" in text
    assert "BRCA1 p.Ala1843Pro" not in text, "a variant CIViC does not name gets no line"
    for drug in ("Madeupnib", "Testdrugamab", "Otherdrugamab"):
        assert drug not in page, "the gene screen page prints predisposing items only; a drug-response item is the file section's"
    for banned in SENTINELS:
        assert banned not in page, banned


def test_variant_context_is_for_pathogenic_rows_only(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    row = {"gene": "BRCA1", "hgvs_p": "p.Tyr1853Cys", "variant_type": "missense", "pathogenic": True}
    assert "CIViC evidence 9001" in ev.variant_context_html([row])
    for off in ({"pathogenic": False}, {"hgvs_p": ""}, {"hgvs_p": None}, {"gene": ""}):
        assert ev.variant_context_html([{**row, **off}]) == "", off
    assert ev.variant_context_html([]) == "" and ev.variant_context_html(None) == ""
    assert ev.variant_context_html([row, dict(row)]).count("CIViC evidence 9001") == 1, "one variant is printed once"


# ── CIViC drug-response items (Predictive) of a germline variant ────────────────────────────────────────────────────────────────────────────

def test_drug_response_items_come_only_from_a_germline_variant_that_supports_its_association(src, monkeypatch):
    install(monkeypatch, src, "civic")
    got = EP.civic_treatment_for("RET", "p.Val804Met")
    assert [(e["evidence_id"], e["evidence_level"], e["drugs"]) for e in got] == [("9041", "A", ["Retdrugamab"]), ("9047", "A", ["Retdrugamab"]), ("9042", "C", ["Retlowdrug"])]
    held = " ".join(" ".join(map(str, e.values())) for e in got)
    assert "SENTINEL SOMATIC DRUG" not in held, "a somatic item with the same protein name is never used: the origin filter, not the name, leaves it out"
    brca1 = EP.civic_treatment_for("BRCA1", "p.Tyr1853Cys")
    assert [(e["evidence_id"], e["drugs"]) for e in brca1] == [("9003", ["Madeupnib", "Testdrugamab"]), ("9030", ["Otherdrugamab"])]
    for e in brca1 + got:
        assert set(e) == {"gene", "variant", "drugs", "disease", "evidence_level", "citation", "pmid", "evidence_id", "variant_origin", "link"}, "no significance, direction, rating or statement is returned"
    for none in (("BRCA1", "p.Tyr1853Ser"), ("RET", "p.Val804Leu"), ("NOSUCHGENE", "p.Val804Met"), ("BRCA1", ""), ("BRCA1", "p.Pro968LeufsTer33")):
        assert EP.civic_treatment_for(*none) == [], none
    assert EP.civic_treatment_for("BRCA1", "p.Pro968LeufsTer33") == [] and [e["evidence_id"] for e in EP.civic_for("BRCA1", "p.Pro968LeufsTer33")] == ["9008"]


def test_a_gene_the_pgx_module_covers_gets_no_second_drug_statement(src, monkeypatch):
    """A DPYD protein change CIViC names exactly is held in the pack and used nowhere: the pharmacogenomics module already speaks to DPYD (the real DPYD names carry a genotype
    or a star allele and would fail the name rule first, so this one is made up to reach the covered-gene rule)."""
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    assert [e["evidence_id"] for e in EP.civic_table()["protein"][("DPYD", "D949V")]] == ["9040"], "the pack holds it"
    assert EP.civic_treatment_for("DPYD", "p.Asp949Val") == []
    res = {"available": True, "conditions": {"c": {"attention": [{"gene": "DPYD", "hgvs_p": "p.Asp949Val", "zygosity_class": "heterozygous", "quality_flags": []}], "other": []}}}
    assert ev.file_matches(res, None) == [] and ev.card_evidence(res) == []
    monkeypatch.setattr(EP._policy, "pgx_covers", lambda gene: False)
    assert [e["evidence_id"] for e in EP.civic_treatment_for("DPYD", "p.Asp949Val")] == ["9040"], "it is the rule that leaves it out"


def test_an_item_named_by_a_dbsnp_number_matches_only_that_number(src, monkeypatch):
    install(monkeypatch, src, "civic")
    assert EP.civic_rsids() == ["rs144848", "rs681673", "rs999001", "rs2736100"], "numeric order; each has an item a page may show"
    assert [e["evidence_id"] for e in EP.civic_rsid_for("RS2736100")] == ["9020"] and [e["evidence_id"] for e in EP.civic_rsid_for("rs681673")] == ["9021"]
    assert [(e["evidence_id"], e["evidence_level"], e["drugs"]) for e in EP.civic_treatment_rsid_for("rs999001")] == [("9044", "B", ["Rsiddrugamab", "Rsidtwodrug"]),
                                                                                                                     ("9045", "C", ["Rsidlowdrug"])]
    assert EP.civic_rsid_for("rs999001") == [] and EP.civic_treatment_rsid_for("rs2736100") == []
    assert EP.civic_rsid_for("rs1") == [] and EP.civic_rsid_for("") == [] and EP.civic_rsid_for("RS777") == [], "a name with a genotype added is not held"


def test_a_genotype_is_one_or_two_bases_or_it_is_not_one():
    assert [EP.genotype_letters(g) for g in ("ag", "CC", "A", " t ", "--", "00", "NN", "DI", "ACG", "", None, "A/G")] == ["AG", "CC", "A", "T", "", "", "", "", "", "", "", ""]


def _snps(genotypes, index=None, **extra):
    """A frame like the one the program reads a file into: indexed by rsID, with a `genotype` column (`genotypes` is a dict, or a list with its `index`)."""
    import pandas as pd
    names, calls = (list(genotypes), list(genotypes.values())) if isinstance(genotypes, dict) else (list(index), list(genotypes))
    frame = pd.DataFrame({"genotype": calls}, index=pd.Index(names, name="rsid"))
    for column, values in extra.items():
        frame[column] = values
    return frame


def test_the_files_genotype_at_a_dbsnp_number_is_read_only_from_a_called_row_of_the_file():
    from report import evidence_context as ev
    frame = _snps({"rs2736100": "CC", "rs681673": "AG", "rs999001": "--", "rs144848": "DI"}, source=["chip", "imp_high_r2", "chip", "chip"])
    want = ["rs2736100", "rs681673", "rs999001", "rs144848", "rs5"]
    assert ev.file_genotypes(frame, want) == {"rs2736100": "CC"}, "an imputed row, a no-call, an insertion/deletion code and an absent number are not genotypes of the file"
    assert ev.file_genotypes(_snps({"rs2736100": "CC", "rs681673": "AG"}), want) == {"rs2736100": "CC", "rs681673": "AG"}, "a frame with no source column is the file as parsed"
    dup = _snps(["AG", "AG", "CC", "--"], ["rs1", "rs1", "rs2", "rs2"])
    assert ev.file_genotypes(dup, ["rs1", "rs2"]) == {"rs1": "AG"}, "a number listed twice with differing calls is not read"
    no_column = _snps(["AG"], ["rs1"]).rename(columns={"genotype": "calls"})
    assert ev.file_genotypes(None, want) == {} and ev.file_genotypes(no_column, ["rs1"]) == {} and ev.file_genotypes(frame, []) == {}


def _entries(matches: list[dict], kind: str) -> dict[str, dict]:
    return {(m["rsid"] if kind == "rsid" else f"{m['gene']} {m['hgvs_p']}"): m for m in matches if m["kind"] == kind}


def test_an_item_named_by_a_dbsnp_number_shows_with_the_genotype_and_only_when_the_file_has_one(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    with_genotypes = _snps({"rs2736100": "CC", "rs681673": "AG", "rs999001": "TT"})
    matches = ev.file_matches(None, with_genotypes)
    assert list(_entries(matches, "rsid")) == ["rs681673", "rs999001", "rs2736100"] and not _entries(matches, "protein")
    text = _text(ev.file_evidence_html(matches))
    assert "rs2736100 (genotype in this file: CC, as the file states it)" in text and "rs681673 (genotype in this file: AG, as the file states it)" in text
    assert "TERT RS2736100" in text and "Telomere Test Disease" in text and "significance Predisposition" in text and "evidence level B (clinical)" in text
    assert "a common-variant association; variants this common typically have small effects" in text, "a common-variant item is labeled as one"
    assert "rs999001 (genotype in this file: TT, as the file states it)" in text and "WEE1 RS999001" not in text, "a drug-response item is worded by the policy, not as CIViC states it"
    # without the genotype the item is not shown: not in the file, a no-call, an imputed row
    for frame in (_snps({"rs5": "AA"}), _snps({"rs2736100": "--", "rs681673": "--", "rs999001": "--"}), _snps({"rs2736100": "CC"}, source=["imp_high_r2"]), None):
        assert ev.file_matches(None, frame) == [] and ev.file_evidence_html(ev.file_matches(None, frame)) == "", frame
    only_one = _text(ev.file_evidence_html(ev.file_matches(None, _snps({"rs2736100": "CC"}))))
    assert "rs2736100" in only_one and "rs681673" not in only_one and "rs999001" not in only_one, "an item shows for the number the file holds and for no other"


def test_an_item_whose_allele_cannot_be_read_says_so_and_implies_no_risk_either_way(src, monkeypatch):
    """CIViC's export has no field for the allele (none of its 25 columns), and the evidence statement is never mined for one, so every item named by a dbSNP number gets the same plain
    sentence: the page does not say whether the genotype includes the allele, and does not suggest a higher or a lower risk."""
    from report import evidence_context as ev
    assert not [c for c in EP.CIVIC_READ + EP.CIVIC_KEEP if "allele" in c.lower()], "no allele column is read or kept"
    install(monkeypatch, src, "civic")
    html = ev.file_evidence_html(ev.file_matches(None, _snps({"rs2736100": "CC", "rs681673": "AG", "rs999001": "TT", "rs144848": "GG"})))
    text = _text(html)
    sentence = ("CIViC does not state the allele these items are about in a form this program can check, so this does not say whether the genotype above includes it, "
                "and it does not suggest a higher or a lower risk, or any effect of a drug, either way")
    assert sentence in text and text.count(sentence) == 4, "one sentence for each of the four genotypes"
    for implied in (r"\bcarr(y|ies|ier)\b", r"\brisk allele\b", r"\bprotective allele\b", r"\byou have\b", r"\bat (higher|increased|lower) risk\b", r"\bpredispos\w+ you\b"):
        assert not re.search(implied, text.replace(sentence, ""), re.I), implied


def test_a_drug_response_item_for_a_variant_the_gene_screen_read_shows_as_the_policy_words_it(src, monkeypatch, tmp_path):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    res = gene_detection_wave2(tmp_path)
    matches = ev.file_matches(res, None)
    assert list(_entries(matches, "protein")) == ["BRCA1 p.Tyr1853Cys"], "the screen read four variants; CIViC names a drug for one of them"
    html = ev.file_evidence_html(matches)
    text = _text(html)
    pointer = "See the guideline for this drug and cancer type."
    assert ("Cancer-treatment evidence from CIViC (evidence level B, clinical): Madeupnib, Testdrugamab; Breast Cancer; Madeup et al., 2020, PMID 11111111, CIViC evidence 9003. " + pointer) in text
    assert ("Cancer-treatment evidence from CIViC (evidence level C, case study): Otherdrugamab; Breast Cancer; Madeup et al., 2020, PMID 11111111, CIViC evidence 9030. " + pointer) in text
    assert "BRCA1 p.Tyr1853Cys (read by the gene screen; heterozygous)" in text and "does not state the allele" not in text, "a protein change names its allele: the sentence is for a dbSNP number"
    for word in SIGNIFICANCE_WORDS:
        assert word not in text.lower(), word
    for banned in SENTINELS:
        assert banned not in html, banned
    assert "BRCA1 p.Pro968LeufsTer33" not in list(_entries(matches, "protein")), "CIViC names no drug for its exact change: only the class items reach it (below)"


def test_a_row_the_screen_flags_or_calls_unclearly_gets_no_drug_response_line():
    from report import evidence_context as ev
    base = {"gene": "BRCA1", "hgvs_p": "p.Tyr1853Cys", "zygosity_class": "heterozygous", "quality_flags": []}

    def res(**over):
        return {"available": True, "conditions": {"c": {"attention": [{**base, **over}], "other": []}}}
    assert ev.gene_screen_variants(res()) == [{"gene": "BRCA1", "hgvs_p": "p.Tyr1853Cys", "zygosity": "heterozygous"}]
    assert ev.gene_screen_variants({"available": True, "conditions": {"c": {"attention": [], "other": [{**base, "zygosity_class": "homozygous"}]}}})[0]["zygosity"] == "homozygous"
    for over in ({"quality_flags": ["depth 3"]}, {"zygosity_class": "discordant_heterozygous"}, {"zygosity_class": "sex_unresolved_heterozygous"}, {"hgvs_p": ""}, {"hgvs_p": None}, {"gene": ""}):
        assert ev.gene_screen_variants(res(**over)) == [], over
    assert ev.gene_screen_variants(None) == [] and ev.gene_screen_variants({"available": False, "conditions": {}}) == []
    assert len(ev.gene_screen_variants({"available": True, "conditions": {"a": {"attention": [dict(base)], "other": []}, "b": {"attention": [dict(base)], "other": []}}})) == 1


def test_the_drug_response_line_never_names_a_somatic_item_or_an_item_the_file_does_not_hold(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    res = {"available": True, "conditions": {"c": {"attention": [{"gene": "RET", "hgvs_p": "p.Val804Met", "zygosity_class": "heterozygous", "quality_flags": []}], "other": []}}}
    html = ev.file_evidence_html(ev.file_matches(res, _snps({"rs999001": "TT"})))
    text = _text(html)
    assert "Retdrugamab" in text and "Retlowdrug" in text and "Rsiddrugamab, Rsidtwodrug" in text and "Rsidlowdrug" in text
    for banned in SENTINELS:
        assert banned not in html, banned
    assert text.count("See the guideline for this drug and cancer type.") == 5, "every drug-response item ends with the pointer"
    assert ev.file_evidence_html([]) == "" and ev.inject_file_evidence("<html><body>x</body></html>", "") == "<html><body>x</body></html>"
    assert ev.inject_file_evidence("<html><body>x</body></html>", "<section>y</section>") == "<html><body>x<section>y</section>\n</body></html>"
    assert ev.inject_file_evidence("<p>no body</p>", "<section>y</section>") == "<p>no body</p><section>y</section>"


def test_with_no_civic_pack_the_file_section_reads_nothing_from_the_file(tmp_path):
    from report import evidence_context as ev

    class Bomb:
        columns = ("genotype",)

        @property
        def index(self):
            raise AssertionError("the file was read although no pack is installed")
    assert ev.file_matches(gene_detection_wave2(tmp_path), Bomb()) == [] and ev.card_evidence(gene_detection_wave2(tmp_path)) == []
    assert EP.civic_file_matches([{"gene": "BRCA1", "hgvs_p": "p.Tyr1853Cys"}], {"rs2736100": "CC"}) == [] and EP.civic_rsids() == []
    assert EP.civic_for("BRCA1", "p.Tyr1853Cys") == [] and EP.civic_treatment_for("BRCA1", "p.Tyr1853Cys") == [] and EP.civic_rsid_for("rs2736100") == []


def test_civic_refuses_a_changed_release_a_file_with_no_germline_evidence_and_a_file_that_is_not_civics(src, monkeypatch, tmp_path):
    path = write_civic(src / "civic.tsv")
    pin(monkeypatch, "civic", path)
    other = src / "other.tsv"
    other.write_text(path.read_text().replace("Madeup et al., 2020", "Madeup et al., 2021"))
    ok, msg = EP.install_downloaded("civic", other)
    assert not ok and "does not match its pin" in msg and hashlib.sha256(path.read_bytes()).hexdigest() in msg and not (EP.pack_dir("civic") / "pack.json").exists()
    with pytest.raises(ValueError, match="only 0 germline evidence rows"):
        EP.distill_civic(_no_germline_file(src), tmp_path / "o.gz")
    monkeypatch.setattr(EP, "MIN_CIVIC_FILE_ROWS", 10_000)
    with pytest.raises(ValueError, match="this is not the CIViC evidence export"):
        EP.distill_civic(path, tmp_path / "o.gz")
    nocol = src / "nocol.tsv"
    nocol.write_text("molecular_profile\tdisease\nBRCA1 Y1853C\tx\n")
    with pytest.raises(ValueError, match="columns missing"):
        EP.distill_civic(nocol, tmp_path / "o.gz")


def _no_germline_file(src):
    """A file of twenty Diagnostic evidence items: it reads as CIViC's, and holds no germline evidence of the two kinds the pack keeps."""
    p = src / "no_germline.tsv"
    p.write_text("\t".join(CIVIC_HEADER) + "\n" + "".join(_civic_row("BRCA1 Y1853C", "Breast Cancer", 1 + i, etype="Diagnostic") for i in range(20)))
    return p


# ── regional missense constraint ────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_rmc_keeps_amino_acid_spans_and_counts_only(src, monkeypatch):
    install(monkeypatch, src, "rmc")
    text = _stored_text("rmc")
    assert text.splitlines()[0].split("\t") == list(EP.RMC_KEEP)
    assert "17:100" not in text and "ENSG0000" not in text and "BRCA1" not in text, "no genomic coordinate, no gene id or name"
    assert not (EP.pack_dir("rmc") / EP.PACKS["rmc"].filename).exists(), "the raw table is not kept"
    regions = EP.rmc_table()["ENST00000357654"]
    assert sorted((g["lo"], g["hi"]) for g in regions) == [(1, 1849), (1849, 1863)], "a region written high to low is read as its low and high ends"


def test_rmc_finds_the_region_of_an_amino_acid_and_both_regions_at_a_shared_edge(src, monkeypatch):
    assert EP.rmc_for("ENST00000357654", 1853) == []
    install(monkeypatch, src, "rmc")
    first, mid, last = _brca1_edge_residues()
    (g,) = EP.rmc_for("ENST00000357654.9", 1853)
    assert (g["lo"], g["hi"], g["obs"], g["exp"], g["below_preprint_cutoff"]) == (1849, 1863, 6.0, 51.2, True)
    (g,) = EP.rmc_for("ENST00000357654", 1843)
    assert (g["lo"], g["hi"], g["below_preprint_cutoff"]) == (1, 1849, False)
    assert len(EP.rmc_for("ENST00000357654", 1849)) == 2 and len(EP.rmc_for("ENST00000357654", 1849, ref_aa=mid)) == 2
    assert EP.rmc_for("ENST00000357654", 1849, ref_aa="Trp" if mid != "Trp" else "Gly") == [], "an edge whose residue is not the variant's own is dropped"
    assert EP.rmc_for("ENST00000357654", 1864) == [] and EP.rmc_for("ENST00000357654", 0) == [] and EP.rmc_for("ENST99999999999", 5) == [] and EP.rmc_for("", 5) == []


def test_rmc_numbering_is_checked_against_the_programs_own_protein(src, monkeypatch):
    install(monkeypatch, src, "rmc")
    from risk.gene_detection.detect import load_model
    protein = load_model("BRCA1").protein
    assert EP.rmc_numbering_agrees("ENST00000357654.9", protein)
    first, mid, last = _brca1_edge_residues()
    other = next(one for one, three in EP.AA1_TO_3.items() if three not in (mid, last) and one != "M")
    assert not EP.rmc_numbering_agrees("ENST00000357654", "M" + other * 1900), "a protein numbered differently disagrees"
    assert not EP.rmc_numbering_agrees("ENST00000357654", protein[:1500]) and not EP.rmc_numbering_agrees("ENST00000357654", "") and not EP.rmc_numbering_agrees("ENST99999999999", protein)


def test_rmc_shows_the_counts_and_labels_only_the_preprints_cutoff(src, monkeypatch, tmp_path):
    install(monkeypatch, src, "rmc")
    page = build_gene_detection_html(gene_detection_wave2(tmp_path))
    text = _text(" ".join(b for b in _ev_blocks(page) if "ev-variants" in b[:60]))
    assert ("BRCA1 p.Tyr1853Cys Regional missense constraint (transcript ENST00000357654): reduced missense tolerance, amino acids 1849 to 1863: 6 missense variants observed, "
            "51.2 expected (observed/expected 0.117; the file's p-value for the region 2.7e-10): fewer than 20% of the expected missense variants, the cutoff the preprint names") in text
    assert "BRCA1 p.Ala1843Pro Regional missense constraint (transcript ENST00000357654): amino acids 1 to 1849: 600 missense variants observed, 969.0 expected (observed/expected 0.619; the file's p-value for the region 0.0032)." in text
    assert text.count("reduced missense tolerance") == 1, "a region at or above the preprint's cutoff gets numbers only"
    assert "includes data from the gnomAD v2.1.1 release" in text and "PMID 38645134" in text
    assert "p.Pro968" not in text and "SMAD4" not in text, "a frameshift or a gene with no table gets no regional line"


def test_rmc_prints_nothing_for_another_transcript_a_disagreeing_numbering_or_a_non_missense_row(src, monkeypatch, tmp_path):
    from report import evidence_context as ev
    row = {"gene": "BRCA1", "hgvs_p": "p.Tyr1853Cys", "variant_type": "missense", "pathogenic": True}
    path = write_rmc(src / "other_transcript.tsv", brca1_transcript="ENST00000999999")
    pin(monkeypatch, "rmc", path)
    assert EP.install_downloaded("rmc", path)[0]
    assert ev.variant_context_html([row]) == "", "the program's transcript is not in the table: absence says nothing, so nothing is printed"
    path = write_rmc(src / "bad_edge.tsv", bad_edge=True)
    pin(monkeypatch, "rmc", path)
    assert EP.install_downloaded("rmc", path)[0]
    assert ev.variant_context_html([row]) == "", "a table whose edge residues disagree with the program's protein is not used"
    install(monkeypatch, src, "rmc")
    assert ev.variant_context_html([row]) != ""
    for off in ({"variant_type": "frameshift", "hgvs_p": "p.Tyr1853Cysfs*3"}, {"hgvs_p": "p.Tyr1853Ter"}, {"hgvs_p": "p.Cys1853Tyr"}, {"hgvs_p": "p.Tyr9999Cys"}, {"gene": "NOSUCHGENE"}):
        assert ev.variant_context_html([{**row, **off}]) == "", off


def test_rmc_refuses_a_changed_release_a_non_numeric_count_and_a_small_table(src, monkeypatch, tmp_path):
    path = write_rmc(src / "rmc.tsv")
    pin(monkeypatch, "rmc", path)
    other = write_rmc(src / "changed.tsv")
    other.write_text(other.read_text().replace("OTHERG", "CHANGED"))
    ok, msg = EP.install_downloaded("rmc", other)
    assert not ok and "does not match its pin" in msg
    bad = src / "bad.tsv"
    assert "\t6\t" in path.read_text()
    bad.write_text(path.read_text().replace("\t6\t", "\tsix\t"))
    pin(monkeypatch, "rmc", bad)
    ok, msg = EP.install_downloaded("rmc", bad)
    assert not ok and "not numbers" in msg and "nothing was installed" in msg
    bad.write_text(path.read_text().replace("ENST00000000111", "NOT-AN-ID"))
    with pytest.raises(ValueError, match="does not name an Ensembl transcript"):
        EP.distill_rmc(bad, tmp_path / "o.gz")
    monkeypatch.setattr(EP, "MIN_RMC_ROWS", 5_000)
    with pytest.raises(ValueError, match="this is not the regional missense constraint table"):
        EP.distill_rmc(path, tmp_path / "o.gz")


# ── the three slim tables are written the same way every time ──────────────────────────────────────────────────────────────────────────────

def test_every_second_wave_table_is_repeatable_to_the_byte(src, tmp_path):
    for name, fn, writer in (("act", lambda a, b: EP.distill_actionability(a, b, "Adult"), lambda p: write_actionability(p, "Adult")), ("civic", EP.distill_civic, write_civic),
                             ("rmc", EP.distill_rmc, write_rmc)):
        raw = writer(src / f"{name}.tsv")
        a, b = tmp_path / f"{name}_a.gz", tmp_path / f"{name}_b.gz"
        assert fn(raw, a) == fn(raw, b) and a.read_bytes() == b.read_bytes(), name
        assert a.read_bytes()[3] == 0 and a.read_bytes()[4:8] == b"\x00\x00\x00\x00", "no file name and no timestamp in the gzip header"


# ── the license rows, the pins and the documents ────────────────────────────────────────────────────────────────────────────────────────

def test_every_second_wave_pack_has_a_registered_license_row_that_agrees_with_its_pins():
    for pack in WRITERS:
        spec = EP.PACKS[pack]
        a = ASSETS[spec.asset]
        assert a.commercial_use is CommercialUse.PERMITTED_WITH_ATTRIBUTION and usable(spec.asset, commercial=True)[0] and usable(spec.asset, commercial=False)[0]
        assert spec.sha256[:12] in a.version and f"{spec.size:,} bytes" in a.version and spec.url in a.notes and spec.retrieved == a.retrieval_date
        assert a.disposition == "FETCH_OR_USER_SUPPLIED" and a.bundle_paths == () and "gitignored" in a.path and spec.max_bytes == EP.MAX_DOWNLOAD_BYTES and spec.size < spec.max_bytes
    assert EP.PACKS["actionability_adult"].asset == EP.PACKS["actionability_pediatric"].asset == "evidence_pack_clingen_actionability"
    assert "includes data from the gnomAD v2.1.1 release" in ASSETS["evidence_pack_rmc"].attribution and "PMID 38645134" in ASSETS["evidence_pack_rmc"].attribution
    assert "PMID 28138153" in ASSETS["evidence_pack_civic"].attribution
    assert "no actionability-assertion field" in ASSETS["evidence_pack_clingen_actionability"].notes


def test_the_second_wave_pins_name_the_files_and_none_is_over_five_megabytes():
    assert EP.PACKS["actionability_adult"].url == "https://actionability.clinicalgenome.org/ac/Adult/api/summ?format=tsv"
    assert EP.PACKS["actionability_pediatric"].url == "https://actionability.clinicalgenome.org/ac/Pediatric/api/summ?format=tsv"
    assert EP.PACKS["civic"].url == "https://civicdb.org/downloads/01-Dec-2026/01-Dec-2026-ClinicalEvidenceSummaries.tsv"
    assert EP.PACKS["rmc"].url == "https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/regional_missense_constraint/gnomAD_v2.1.1_transcripts_with_rmc.tsv"
    assert [EP.PACKS[p].rolling for p in WRITERS] == [True, True, False, False], "the actionability exports are rewritten in place; the CIViC release and the table are dated files"
    assert list(EP.PACK_ORDER)[-4:] == list(WRITERS)


def test_gnomad_is_in_no_flag_pack_function_or_module_name_of_the_second_wave():
    import ast
    text = (ROOT / "setup.py").read_text()
    assert "--rmc" not in text and "--gnomad-rmc" not in text and 'add_argument("--evidence-packs"' in text
    names = set()
    for rel in ("core/evidence_packs.py", "report/evidence_context.py"):
        for node in ast.walk(ast.parse((ROOT / rel).read_text())):
            if isinstance(node, ast.FunctionDef | ast.ClassDef):
                names.add(node.name)
            elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
                names.add(node.id)
            elif isinstance(node, ast.arg):
                names.add(node.arg)
    assert not [n for n in names if "gnomad" in n.lower()], "no function, class, variable or argument name carries the data source's name"
    assert not [p for p in EP.PACKS if "gnomad" in p.lower()] and "rmc" in EP.PACKS and not [f for f in (ROOT / "tests" / "unit").glob("*gnomad*wave2*")]


def test_the_documents_carry_the_second_waves_rows():
    rights = (ROOT / "docs" / "USE-RIGHTS.md").read_text(encoding="utf-8")
    notices = (ROOT / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
    for row, needle in (("E6", "ClinGen clinical actionability"), ("E7", "CIViC"), ("E8", "Regional missense constraint")):
        line = next((ln for ln in rights.splitlines() if ln.startswith(f"| {row} |")), "")
        assert needle in line and "evidence-packs" in line and "Allowed, with attribution" in line, row
        assert re.search(rf"^\| {row} \|", notices, re.M), row
    assert "includes data from the gnomAD v2.1.1 release" in next(ln for ln in rights.splitlines() if ln.startswith("| E8 |"))
    assert "OMIM numbers" in next(ln for ln in rights.splitlines() if ln.startswith("| E6 |"))
    assert "73 rows" in rights and "| Allowed | 55 |" in rights      # E1 to E8, P1 and M1


# ── setup.py installs all nine packs, from stubs, into a temporary home ─────────────────────────────────────────────────────────────────

def test_setup_installs_every_pack_from_stubbed_downloads_and_never_touches_the_checkout(home, src, monkeypatch):
    # the first wave's made-up sources, so that all eight downloads are stubbed
    import test_evidence_packs as first_wave
    before = sorted(p.name for p in (ROOT / "reference").iterdir())
    monkeypatch.setattr(EP, "MIN_ROWS", {"clingen_dosage": 3, "mane": 2, "g2p": 100, "gencc": 3})
    served = {}
    for pack, writer in (("clingen_dosage", first_wave.write_dosage), ("g2p", first_wave.write_g2p), ("mane", first_wave.write_mane), ("gencc", first_wave.write_gencc), *WRITERS.items()):
        path = writer(src / f"{pack}.src")
        pin(monkeypatch, pack, path)
        served[EP.PACKS[pack].url] = path
    fetched: list[str] = []

    def fake_download(url, dest, label="", attempts=4, headers_out=None, **kw):
        fetched.append(url)
        dest.write_bytes(served[url].read_bytes())
        if headers_out is not None:
            headers_out["last-modified"] = "Sun, 13 Dec 2030 06:01:32 GMT"
        return True
    monkeypatch.setattr(S, "download_to", fake_download)
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    assert S.setup_evidence_packs() is True
    assert sorted(fetched) == sorted(served) and len(fetched) == 8 and all(EP.installed(p) for p in EP.PACK_ORDER) and len(EP.PACK_ORDER) == 9
    assert not list((home / "reference" / "evidence_packs").rglob(".incoming")), "the staging folder is removed"
    for pack in WRITERS:
        rec = json.loads((EP.pack_dir(pack) / "pack.json").read_text())
        assert rec["source"]["last_modified"] == "Sun, 13 Dec 2030 06:01:32 GMT" and rec["matches_pinned_copy"] is True and rec["source"]["url"] == EP.PACKS[pack].url
        assert [f["name"] for f in rec["files"]] == [EP.PACKS[pack].stored]
    fetched.clear()
    assert S.setup_evidence_packs() is True and fetched == [], "an installed pack is skipped"
    assert S.setup_evidence_packs(force=True) is True and len(fetched) == 8
    absent: list[str] = []
    rec = S._evidence_packs_record(absent)
    assert [rec[p]["state"] for p in EP.PACK_ORDER] == ["installed"] * 9 and absent == []
    assert sorted(p.name for p in (ROOT / "reference").iterdir()) == before, "the checkout's reference folder is untouched"


def test_a_refused_second_wave_download_keeps_the_installed_copy_and_fails_the_run(home, src, monkeypatch):
    install(monkeypatch, src, "civic")
    kept = (EP.pack_dir("civic") / "pack.json").read_text()
    bad = write_civic(src / "bad.tsv")
    bad.write_text(bad.read_text().replace("Madeup et al., 2020", "Madeup et al., 2099"))
    only = {p: EP.PACKS[p] for p in ("civic",)}
    monkeypatch.setattr(EP, "PACK_ORDER", tuple(only))
    monkeypatch.setattr(S, "download_to", lambda url, dest, label="", attempts=4, headers_out=None, **kw: dest.write_bytes(bad.read_bytes()) or True)
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    assert S.setup_evidence_packs(force=True) is False
    assert (EP.pack_dir("civic") / "pack.json").read_text() == kept and EP.civic_for("BRCA1", "p.Tyr1853Cys")
    monkeypatch.setattr(S, "download_to", lambda *a, **k: False)
    assert S.setup_evidence_packs(force=True) is False and EP.installed("civic")


@pytest.mark.parametrize("pack", list(WRITERS))
def test_the_license_row_decides_whether_a_build_may_use_a_second_wave_pack(src, monkeypatch, pack):
    install(monkeypatch, src, pack)
    assert EP.installed(pack)
    asset = EP.PACKS[pack].asset
    monkeypatch.setitem(ASSETS, asset, dataclasses.replace(ASSETS[asset], commercial_use=CommercialUse.FORBIDDEN))
    assert not EP.installed(pack) and EP.status(pack)[0] == "refused"
    monkeypatch.setenv("GENOMELENS_BUILD", "research")
    assert EP.installed(pack)


# ── the emergency card and the policy that words CIViC's drug-response evidence ─────────────────────────────────────────────────────────────

FORBIDDEN_ON_THE_CARD = ("sensitivity", "resistance", "consider", "avoid", "use", "recommend", "dose")
CARD_CATEGORY = "Cancer Treatment Evidence (CIViC)"


def _card(**kw) -> str:
    from core.emergency_card import build_emergency_card
    return build_emergency_card("sample.txt", "abcd1234", "v-test", **kw)


def _card_entries(card: str) -> list[tuple[str, str, str]]:
    """(category, title, detail) of every finding block of a card, unescaped."""
    import html as _h
    return [tuple(_h.unescape(x) for x in m.groups()) for m in re.finditer(
        r'<div class="ec-finding [a-z\-]+">\s*<div class="ec-cat">(.*?)</div>\s*<div class="ec-title">(.*?)</div>\s*<div class="ec-detail">(.*?)</div>', card, re.S)]


def _screen(*variants: tuple[str, str]) -> dict:
    """A gene-screen result with the given (gene, protein change) rows, each read as heterozygous with no quality flag."""
    rows = [{"gene": g, "hgvs_p": hp, "zygosity_class": "heterozygous", "quality_flags": []} for g, hp in variants]
    return {"available": True, "conditions": {"c": {"attention": rows, "other": []}}}


def test_the_card_lists_a_germline_level_a_or_b_match_with_the_pointer_and_nothing_else(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    items = ev.card_evidence(_screen(("RET", "p.Val804Met"), ("BRCA1", "p.Tyr1853Cys")))
    assert [(i["gene"], i["variant"], i["level"], i["drugs"]) for i in items] == [("RET", "p.Val804Met", "A", ["Retdrugamab"]), ("BRCA1", "p.Tyr1853Cys", "B", ["Madeupnib", "Testdrugamab"])]
    entries = [e for e in _card_entries(_card(cancer_treatment_evidence=items)) if e[0] == CARD_CATEGORY]
    assert entries == [(CARD_CATEGORY, "RET p.Val804Met — Retdrugamab", "CIViC evidence level A (validated). See the guideline for this drug and cancer type."),
                       (CARD_CATEGORY, "BRCA1 p.Tyr1853Cys — Madeupnib, Testdrugamab", "CIViC evidence level B (clinical). See the guideline for this drug and cancer type.")]
    for category, title, detail in entries:
        for word in FORBIDDEN_ON_THE_CARD:
            assert not re.search(rf"\b{word}\b", f"{category} {title} {detail}", re.I), (word, title)
        assert "$" not in title + detail


def test_a_level_c_item_shows_in_the_report_and_not_on_the_card(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    screen = _screen(("RET", "p.Val804Met"))
    assert "Retlowdrug" in _text(ev.file_evidence_html(ev.file_matches(screen, None))), "the report holds the level C item"
    card = _card(cancer_treatment_evidence=ev.card_evidence(screen))
    assert "Retlowdrug" not in card and "level C" not in card and "case study" not in card
    # and a level C item handed to the card directly is refused by the card itself
    assert [e for e in _card_entries(_card(cancer_treatment_evidence=[{"gene": "RET", "variant": "p.Val804Met", "level": "C", "level_word": "case study", "drugs": ["Retlowdrug"]}]))
            if e[0] == CARD_CATEGORY] == []


def test_a_somatic_item_never_shows_on_the_report_or_the_card(src, monkeypatch):
    """RET V804M has a somatic drug-response item of level A in the made-up release, named exactly like the germline ones: only the origin separates them."""
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    screen = _screen(("RET", "p.Val804Met"), ("BRCA1", "p.Tyr1853Cys"))
    page = ev.file_evidence_html(ev.file_matches(screen, _snps({"rs999001": "TT"})))
    card = _card(cancer_treatment_evidence=ev.card_evidence(screen))
    for banned in ("SENTINEL SOMATIC DRUG", "SENTINEL NA DRUG", "SENTINEL UNKNOWN DRUG", "SENTINEL MIXED DRUG", "Somatic Madeup Carcinoma"):
        assert banned not in page and banned not in card, banned
    assert "9043" not in page and "9031" not in page


def test_a_drug_response_item_of_a_gene_the_pgx_module_covers_is_skipped_on_the_report_and_the_card(src, monkeypatch):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    screen = _screen(("DPYD", "p.Asp949Val"), ("RET", "p.Val804Met"))
    page, card = ev.file_evidence_html(ev.file_matches(screen, None)), _card(cancer_treatment_evidence=ev.card_evidence(screen))
    assert "Pgxcoveredmab" not in page + card and "DPYD" not in card and "Retdrugamab" in card


def test_a_dbsnp_number_match_is_never_listed_on_the_card(src, monkeypatch):
    """CIViC does not state the allele, so the card cannot show the person carries it: an item named by a dbSNP number is a report line only."""
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    genotypes = _snps({"rs999001": "TT"})
    assert "Rsiddrugamab" in ev.file_evidence_html(ev.file_matches(None, genotypes))
    assert ev.card_evidence(None) == [] and "Rsiddrugamab" not in _card(cancer_treatment_evidence=EP.civic_card_items(ev.file_matches(None, genotypes)))
    assert EP.civic_card_items(ev.file_matches(None, genotypes)) == []


def test_with_no_civic_item_the_card_is_the_card_it_was(src, monkeypatch, tmp_path):
    from report import evidence_context as ev
    kw = CARD_KW
    plain = _normalized(_card(**kw))
    assert _normalized(_card(**kw, cancer_treatment_evidence=None)) == _normalized(_card(**kw, cancer_treatment_evidence=[])) == plain
    assert plain == json.loads(BASELINE_FILE.read_text(encoding="utf-8"))["pages"]["emergency_card_wave2"], "the card an unmodified export of public main wrote"
    assert CARD_CATEGORY not in plain and ev.card_evidence(gene_detection_wave2(tmp_path)) == []
    install(monkeypatch, src, "civic")
    assert _normalized(_card(**kw, cancer_treatment_evidence=ev.card_evidence(_screen(("TP53", "p.Arg175His"))))) == plain, "no item for what the file carries: no change"


def test_the_pipeline_stage_passes_the_card_argument_only_when_something_matches():
    text = (ROOT / "pipeline" / "stages" / "documents.py").read_text(encoding="utf-8")
    assert '**({"cancer_treatment_evidence": _cancer_evidence} if _cancer_evidence else {})' in text and "_card_evidence(gene_detection_result)" in text


def test_the_render_stage_adds_the_civic_section_only_when_the_mode_holds_it_and_something_matches(src, monkeypatch, capsys):
    from pipeline.stages import render
    from report import evidence_context as ev
    html = "<html><body><p>report</p></body></html>"
    frame = _snps({"rs2736100": "CC"})
    assert render._with_civic_section(html, "comprehensive", None, frame) == html, "no pack installed: the report is as it was"
    install(monkeypatch, src, "civic")
    out = render._with_civic_section(html, "comprehensive", None, frame)
    assert out.startswith('<html><body><p>report</p><section id="evidence-packs-variants"') and out.endswith("</section>\n</body></html>") and "rs2736100" in out
    assert render._with_civic_section(html, "professional", None, frame) == out, "the professional report holds the condition detection section"
    assert render._with_civic_section(html, "summary", None, frame) == html, "the summary report does not"
    assert render._with_civic_section(html, "comprehensive", None, _snps({"rs5": "AA"})) == html, "nothing in the file matches: nothing is added"

    def boom(*a, **k):
        raise RuntimeError("synthetic failure")
    monkeypatch.setattr(ev, "file_matches", boom)
    assert render._with_civic_section(html, "comprehensive", None, frame) == html
    assert "WARNING: CIViC evidence section failed: synthetic failure" in capsys.readouterr().out


def test_the_policy_words_drug_response_evidence_as_a_label_the_facts_and_a_pointer():
    import inspect

    from core import pgx_display_policy as P
    text = P.cancer_treatment_text(["Alphadrug", "Betadrug"], "B", "Some Cancer", "Cite et al., 2020, PMID 1", level_word="clinical")
    assert text == "Cancer-treatment evidence from CIViC (evidence level B, clinical): Alphadrug, Betadrug; Some Cancer; Cite et al., 2020, PMID 1. See the guideline for this drug and cancer type."
    assert text.endswith(P.CANCER_TREATMENT_POINTER) and P.CANCER_TREATMENT_POINTER == "See the guideline for this drug and cancer type."
    assert P.cancer_treatment_text(["Alphadrug"], "") == "Cancer-treatment evidence from CIViC: Alphadrug. See the guideline for this drug and cancer type."
    assert P.cancer_treatment_text([], "B") == "" and P.cancer_treatment_text(["", " "], "B") == ""
    assert not {"significance", "statement", "direction", "recommendation", "mode"} & set(inspect.signature(P.cancer_treatment_text).parameters), "nothing that could print what the item says"
    assert P.cancer_treatment_card("RET", "p.Val804Met", ["Alphadrug"], "A", level_word="validated") == (
        "RET p.Val804Met — Alphadrug", "CIViC evidence level A (validated). See the guideline for this drug and cancer type.")
    for level in ("C", "D", "E", "", "a"):
        assert P.cancer_treatment_card("RET", "p.Val804Met", ["Alphadrug"], level) == ("", ""), level
    assert P.cancer_treatment_card("RET", "p.Val804Met", [], "A") == ("", "")


def test_the_policy_names_the_genes_the_pgx_module_and_the_card_cover(tmp_path):
    import pgx.core
    import pgx.drug_phenotypes
    import pgx.extra_genes
    from core import pgx_display_policy as P
    names = {g.split("*")[0] for g in (*pgx.core.GENES, *pgx.extra_genes.GENES, *pgx.drug_phenotypes.GENES)}
    assert names and all(P.pgx_covers(g) for g in names), sorted(g for g in names if not P.pgx_covers(g))
    assert P.pgx_covers("DPYD") and P.pgx_covers("dpyd") and P.pgx_covers(" UGT1A1 ") and P.pgx_covers("MTHFR"), "CPIC's table adds the genes it lists a pair for"
    assert not P.pgx_covers("BRCA1") and not P.pgx_covers("RET") and not P.pgx_covers("") and not P.pgx_covers(None)
    assert P.pgx_covers("DPYD", pairs=tmp_path / "missing.json") and not P.pgx_covers("MTHFR", pairs=tmp_path / "missing.json"), "the card's own genes stay covered without CPIC's file"


def test_no_other_module_loads_the_cancer_treatment_pointer_or_keeps_a_copy_of_its_words():
    import ast
    offenders = []
    for top in ("core", "pgx", "report", "pipeline", "interpret", "serve", "risk", "econ"):
        for p in (ROOT / top).rglob("*.py"):
            if p.name == "pgx_display_policy.py":
                continue
            tree = ast.parse(p.read_text(encoding="utf-8"))
            offenders += [f"{p.relative_to(ROOT)}:{n.lineno}" for n in ast.walk(tree) if isinstance(n, ast.Name) and n.id == "CANCER_TREATMENT_POINTER" and isinstance(n.ctx, ast.Load)]
            offenders += [f"{p.relative_to(ROOT)}:{n.lineno}" for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str) and "for this drug and cancer type" in n.value]
    assert not offenders, offenders


# ── a host that refuses the download ────────────────────────────────────────────────────────────────────────────────────────────────────────

class _Reply:
    """What `urllib.request.urlopen` returns for a 200: a context manager with a status, headers and a body read in chunks."""

    def __init__(self, body: bytes, headers: dict | None = None):
        import io
        self._b, self.status = io.BytesIO(body), 200
        self.headers = {"Content-Length": str(len(body)), **(headers or {})}

    def read(self, n: int = -1) -> bytes:
        return self._b.read(n)

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def _http_error(url: str, code: int, body: bytes = b"<html>challenge</html>"):
    import io
    import urllib.error
    return urllib.error.HTTPError(url, code, "refused", {}, io.BytesIO(body))


def _serve(monkeypatch, behave):
    """Replace `urllib.request.urlopen` (and the sleep between attempts) with `behave(request)`; returns the list of requests made."""
    import urllib.request
    calls: list = []
    sleeps: list = []

    def fake(req, timeout=None):
        calls.append(req)
        out = behave(req)
        if isinstance(out, BaseException):
            raise out
        return out
    monkeypatch.setattr(urllib.request, "urlopen", fake)
    monkeypatch.setattr(S.time, "sleep", sleeps.append)
    return calls


def _only(monkeypatch, *packs: str) -> None:
    monkeypatch.setattr(EP, "PACK_ORDER", packs)


def test_a_403_bot_challenge_is_reported_in_plain_words_naming_the_url_and_asked_once(home, monkeypatch, capsys):
    _only(monkeypatch, "civic")
    spec = EP.PACKS["civic"]
    calls = _serve(monkeypatch, lambda req: _http_error(req.full_url, 403))
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    assert S.setup_evidence_packs() is False
    out = capsys.readouterr().out
    assert len(calls) == 1, "a refusal is final: the host is not asked again"
    assert spec.name in out and "could not be downloaded (the host refused the download (HTTP 403); it may block automated downloads)" in out
    assert f"open {spec.url} in a browser, save the file as {spec.filename} in a folder, and run: python setup.py --evidence-packs-from FOLDER" in out
    assert "Nothing was installed and any installed copy is kept" in out and "Traceback" not in out
    assert not EP.pack_dir("civic").exists(), "no partial pack and no empty folder is left behind"


def test_a_timeout_is_reported_in_plain_words_naming_the_url(home, monkeypatch, capsys):
    _only(monkeypatch, "mane")
    spec = EP.PACKS["mane"]
    calls = _serve(monkeypatch, lambda req: TimeoutError("timed out"))
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    assert S.setup_evidence_packs() is False
    out = capsys.readouterr().out
    assert len(calls) == 4, "a host that does not answer is asked again, as every download is"
    assert "could not be downloaded (the host did not answer in time)" in out and f"open {spec.url} in a browser" in out and "--evidence-packs-from FOLDER" in out
    assert not EP.pack_dir("mane").exists()


def test_a_web_page_in_place_of_the_file_is_refused_in_plain_words_and_the_installed_copy_is_untouched(home, src, monkeypatch, capsys):
    install(monkeypatch, src, "civic")
    folder = EP.pack_dir("civic")
    before = {p.name: p.read_bytes() for p in folder.iterdir()}
    _only(monkeypatch, "civic")
    page = b"<!DOCTYPE html><html><head><title>Just a moment...</title></head><body>challenge</body></html>"
    calls = _serve(monkeypatch, lambda req: _Reply(page))
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    assert S.setup_evidence_packs(force=True) is False
    out = capsys.readouterr().out
    assert len(calls) == 1
    assert "the host sent a web page instead of the file (a bot challenge or an error page looks like this)" in out
    assert f"open {EP.PACKS['civic'].url} in a browser, save the file as {EP.PACKS['civic'].filename}" in out and "--evidence-packs-from FOLDER" in out
    assert {p.name: p.read_bytes() for p in folder.iterdir()} == before, "the installed copy, its record and everything else in the folder are as they were"
    assert EP.civic_for("BRCA1", "p.Tyr1853Cys"), "and it still answers"


@pytest.mark.parametrize("body,why", [(b"<?xml version='1.0'?><error>no</error>", "web page"), (b"  <html lang=en><body>x</body></html>", "web page"),
                                      (b"this is not a table at all\njust some words\n", "could not be read")])
def test_a_body_that_is_not_the_table_is_refused_and_leaves_no_pack(home, monkeypatch, capsys, body, why):
    _only(monkeypatch, "actionability_adult")
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    _serve(monkeypatch, lambda req: _Reply(body))
    assert S.setup_evidence_packs() is False
    out = capsys.readouterr().out
    assert why in out and "nothing was installed" in out.lower() and not EP.pack_dir("actionability_adult").exists()


def test_a_download_that_is_over_the_size_limit_is_refused_and_not_asked_again(home, monkeypatch, capsys):
    _only(monkeypatch, "mane")
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    spec = EP.PACKS["mane"]
    calls = _serve(monkeypatch, lambda req: _Reply(b"x" * 10, {"Content-Length": str(spec.max_bytes + 1)}))
    assert S.setup_evidence_packs() is False
    out = capsys.readouterr().out
    assert len(calls) == 1 and f"over the {spec.max_bytes:,}-byte limit" in out and f"open {spec.url} in a browser" in out and not EP.pack_dir("mane").exists()


def test_the_evidence_packs_ask_with_a_plain_user_agent_and_every_other_download_is_as_it_was(home, tmp_path, monkeypatch):
    ua = S.EVIDENCE_PACK_USER_AGENT
    assert ua.startswith("reference-data-downloader/") and len(ua) < 200
    for word in ("genomelens", "conall", "aque", "mozilla", "chrome", "safari", "anthropic", "claude", "@", "http"):
        assert word not in ua.lower(), f"the user agent names nothing of anyone's and is not a browser's string: {word}"
    seen: list = []
    _serve(monkeypatch, lambda req: (seen.append(req.get_header("User-agent")), _Reply(b"abc"))[1])
    assert S.download_to("http://127.0.0.1/x", tmp_path / "plain.bin") is True and seen == [None], "a download that asks for no user agent sends urllib's own"
    seen.clear()
    assert S.download_to("http://127.0.0.1/x", tmp_path / "named.bin", user_agent=ua) is True and seen == [ua]
    calls = _serve(monkeypatch, lambda req: _http_error(req.full_url, 403))
    assert S.download_to("http://127.0.0.1/y", tmp_path / "refused.bin") is False and len(calls) == 4, "without fail_fast a 403 is retried four times, as before"
    calls = _serve(monkeypatch, lambda req: _http_error(req.full_url, 403))
    err: dict = {}
    assert S.download_to("http://127.0.0.1/y", tmp_path / "refused2.bin", fail_fast=True, error_out=err) is False and len(calls) == 1
    assert err["status"] == 403 and err["too_big"] is False and err["timeout"] is False
    assert not list(tmp_path.glob("refused*")), "no file and no .part is left by a refusal"
    # the packs' own downloads carry it
    _only(monkeypatch, "mane")
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    seen.clear()
    _serve(monkeypatch, lambda req: (seen.append(req.get_header("User-agent")), _http_error(req.full_url, 403))[1])
    S.setup_evidence_packs()
    assert seen == [ua]


# ── installing from a file saved in a browser ───────────────────────────────────────────────────────────────────────────────────────────────

def _saved(folder: pathlib.Path, monkeypatch, pack: str, *, pinned: bool = True) -> pathlib.Path:
    """A made-up source file saved under the pack's expected name in `folder` (pinned when `pinned`: a rolling file may differ from its pin and still install)."""
    path = WRITERS[pack](folder / EP.PACKS[pack].filename)
    if pinned:
        pin(monkeypatch, pack, path)
    return path


def _no_network(monkeypatch):
    def refuse(*a, **k):
        raise AssertionError("--evidence-packs-from must not fetch anything")
    monkeypatch.setattr(S, "download_to", refuse)


def test_a_saved_file_installs_exactly_as_a_download_does(home, src, monkeypatch, capsys):
    folder = src / "saved"
    folder.mkdir()
    for pack in ("civic", "actionability_adult", "rmc"):
        _saved(folder, monkeypatch, pack)
    _only(monkeypatch, "civic", "actionability_adult", "rmc")
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    _no_network(monkeypatch)
    assert S.setup_evidence_packs(source=folder) is True
    assert all(EP.installed(p) for p in ("civic", "actionability_adult", "rmc")) and EP.civic_for("BRCA1", "p.Tyr1853Cys")
    rec = json.loads((EP.pack_dir("civic") / "pack.json").read_text())
    assert rec["matches_pinned_copy"] is True and rec["source"]["url"] == EP.PACKS["civic"].url and rec["source"]["name"] == EP.PACKS["civic"].filename
    assert (folder / EP.PACKS["civic"].filename).exists(), "the saved file is read, not moved or changed"
    assert S.setup_evidence_packs(source=folder) is True, "an installed pack is skipped"
    assert "[skip]" in capsys.readouterr().out


def test_a_saved_file_of_a_file_the_source_rewrites_installs_when_its_columns_check_out(home, src, monkeypatch):
    folder = src / "saved"
    folder.mkdir()
    path = _saved(folder, monkeypatch, "actionability_adult", pinned=False)          # not the pinned copy: the source rewrites it in place
    _only(monkeypatch, "actionability_adult")
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    _no_network(monkeypatch)
    assert S.setup_evidence_packs(source=str(folder)) is True
    rec = json.loads((EP.pack_dir("actionability_adult") / "pack.json").read_text())
    assert rec["matches_pinned_copy"] is False and rec["source"]["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.mark.parametrize("pack,content,why", [("civic", None, "does not match its pin"), ("actionability_adult", b"not the table\nat all\n", "could not be read"),
                                              ("mane", b"<!DOCTYPE html><html><body>Just a moment</body></html>", "is a web page, not the"),
                                              ("rmc", b"", "does not match its pin")])
def test_a_wrong_file_in_the_folder_is_refused_and_the_installed_copy_is_untouched(home, src, monkeypatch, capsys, pack, content, why):
    if pack in WRITERS:
        install(monkeypatch, src, pack)
    kept = {p.name: p.read_bytes() for p in EP.pack_dir(pack).iterdir()} if EP.pack_dir(pack).exists() else {}
    folder = src / "saved"
    folder.mkdir()
    good = WRITERS[pack](src / "good.src") if pack in WRITERS else None
    target = folder / EP.PACKS[pack].filename
    if content is None:
        target.write_text(good.read_text().replace("Madeup et al., 2020", "Madeup et al., 2022"))        # one citation changed: a file the pin does not name
    else:
        target.write_bytes(content)
    _only(monkeypatch, pack)
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    _no_network(monkeypatch)
    assert S.setup_evidence_packs(source=folder, force=True) is False
    out = capsys.readouterr().out
    assert why in out and "nothing was installed" in out.lower() and "INCOMPLETE" in out
    if kept:
        assert {p.name: p.read_bytes() for p in EP.pack_dir(pack).iterdir()} == kept, "the installed copy is as it was"
    else:
        assert not EP.pack_dir(pack).exists(), "a first install that is refused leaves no folder"


def test_a_file_missing_from_the_folder_is_named_with_where_to_get_it(home, src, monkeypatch, capsys):
    folder = src / "saved"
    folder.mkdir()
    _only(monkeypatch, "civic")
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    _no_network(monkeypatch)
    assert S.setup_evidence_packs(source=folder) is False
    out = capsys.readouterr().out
    spec = EP.PACKS["civic"]
    assert f"{spec.filename} is not in {folder}" in out and f"Save the file from {spec.url} under that name there" in out and not EP.pack_dir("civic").exists()
    assert S.setup_evidence_packs(source=src / "not-a-folder") is False and "is not a folder; nothing was installed" in capsys.readouterr().out


def test_the_whole_way_a_refused_download_is_installed_from_the_saved_file(home, src, monkeypatch, capsys):
    """The refusal names the file; the file is saved under that name; the same pack installs from it; nothing was fetched the second time."""
    _only(monkeypatch, "civic")
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    saved = _saved(src, monkeypatch, "civic")                                       # what the person's browser saved
    _serve(monkeypatch, lambda req: _http_error(req.full_url, 403))
    assert S.setup_evidence_packs() is False
    said = capsys.readouterr().out
    assert EP.PACKS["civic"].url in said and f"save the file as {saved.name}" in said and not EP.installed("civic")
    _no_network(monkeypatch)
    assert S.setup_evidence_packs(source=src) is True and EP.installed("civic") and EP.civic_for("BRCA1", "p.Tyr1853Cys")


# ── the exit code: a named flag fails, --all does not ───────────────────────────────────────────────────────────────────────────────────────

def _main_with_stubs(monkeypatch, home, argv: list[str]) -> int:
    for name in ("check_java", "check_python_packages", "check_disk_space"):
        monkeypatch.setattr(S, name, lambda *a, **k: True)
    for name in ("setup_beagle", "setup_pgs_catalog", "setup_pgs_af", "setup_ancestry", "write_manifest"):
        monkeypatch.setattr(S, name, lambda *a, **k: None)
    monkeypatch.setattr(S, "setup_clinvar", lambda force=False: True)
    monkeypatch.setattr(S, "REF_DIR", home / "reference")
    monkeypatch.setattr(S, "ARCHAIC_DIR", home / "reference" / "archaic")
    monkeypatch.setattr(sys, "argv", ["setup.py", *argv])
    return S.main()


def test_a_named_evidence_flag_fails_the_run_when_a_pack_is_refused_and_all_does_not(home, src, monkeypatch):
    _only(monkeypatch, "civic")
    _serve(monkeypatch, lambda req: _http_error(req.full_url, 403))
    assert _main_with_stubs(monkeypatch, home, ["--evidence-packs"]) == 1
    assert _main_with_stubs(monkeypatch, home, ["--evidence-packs-refresh"]) == 1
    assert _main_with_stubs(monkeypatch, home, ["--all"]) == 0, "optional: a refusal under --all alone never changes the exit status"
    assert _main_with_stubs(monkeypatch, home, ["--all", "--evidence-packs"]) == 1, "asked for by name, it does"
    empty = src / "empty"
    empty.mkdir()
    assert _main_with_stubs(monkeypatch, home, ["--evidence-packs-from", str(empty)]) == 1, "the saved-file flag is a named flag"
    assert _main_with_stubs(monkeypatch, home, ["--all", "--evidence-packs-from", str(empty)]) == 1
    _saved(src / "empty", monkeypatch, "civic")
    _no_network(monkeypatch)
    assert _main_with_stubs(monkeypatch, home, ["--evidence-packs-from", str(empty)]) == 0 and EP.installed("civic")


def test_the_saved_file_flag_is_in_the_parser_the_early_exit_list_and_the_help(home, monkeypatch, capsys):
    text = (ROOT / "setup.py").read_text(encoding="utf-8")
    assert 'ap.add_argument("--evidence-packs-from"' in text and "args.evidence_packs_from" in text and "args.evidence_packs, args.evidence_packs_refresh, args.archaic, args.all" in text
    calls: list = []
    monkeypatch.setattr(S, "setup_evidence_packs", lambda force=False, source=None: calls.append((force, source)) or True)
    assert _main_with_stubs(monkeypatch, home, ["--evidence-packs-from", str(home)]) == 0 and calls == [(False, str(home))], "the flag alone is enough to run the installer"
    calls.clear()
    assert _main_with_stubs(monkeypatch, home, ["--evidence-packs"]) == 0 and calls == [(False, None)]
    monkeypatch.setattr(sys, "argv", ["setup.py", "--help"])
    with pytest.raises(SystemExit):
        S.main()
    help_text = re.sub(r"-\s+(?=[a-z])", "-", re.sub(r"\s+", " ", capsys.readouterr().out))          # argparse wraps a long flag at its hyphen
    assert "--evidence-packs-from FOLDER" in help_text and "files you saved yourself" in help_text and "Fetches nothing" in help_text
    assert "If a host refuses a download" in help_text and "open it in a browser, save the file under the name given, and install it with --evidence-packs-from" in help_text


# ── the baseline is written only by an unmodified export of the commit before the packs ─────────────────────────────────────────────────

if __name__ == "__main__":
    if "--write-baseline" not in sys.argv:
        sys.exit("usage: python tests/unit/test_evidence_packs_wave2.py --write-baseline   (only from an unmodified export of public main cab55b3f4)")
    sys.path.insert(0, str(ROOT))
    _write_baseline()


# ── CIViC items named by class (owner, 2026-12-13) ──────────────────────────────────────────────────────────────────────

def _pscreen(*rows: dict, status="pathogenic_detected") -> dict:
    """A gene-screen result with one condition whose attention rows are the given ones: each a pathogenic dominant-gene variant, heterozygous, with no quality flag, unless overridden."""
    base = {"pathogenic": True, "inheritance": "AD", "zygosity_class": "heterozygous", "quality_flags": [], "variant_type": "missense"}
    return {"available": True, "conditions": {"c": {"status": status, "kind": "mendelian", "attention": [{**base, **r} for r in rows], "other": []}}}


def _class_matches(monkeypatch, src, *rows, **kw):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    return ev.file_matches(_pscreen(*rows, **kw), None)


def test_a_pathogenic_frameshift_matches_both_class_names_and_a_pathogenic_missense_only_mutation(monkeypatch, src):
    fs = {"gene": "BRCA1", "hgvs_p": "p.Pro968fs", "hgvs_c": "c.2901dup", "variant_type": "frameshift"}
    mis = {"gene": "BRCA1", "hgvs_p": "p.Ala1843Pro", "hgvs_c": "c.5527G>C", "variant_type": "missense"}
    (m,) = [m for m in _class_matches(monkeypatch, src, fs) if m["kind"] == "class"]
    assert m["gene"] == "BRCA1" and m["variant"] == "p.Pro968fs" and {e["variant"] for e in m["treatment"]} == {"Mutation", "Loss-of-function"}
    assert {e["drugs"][0] for e in m["treatment"]} == {"Classmutdrug", "Classlofdrug"}
    (m,) = [m for m in _class_matches(monkeypatch, src, mis) if m["kind"] == "class"]
    assert {e["variant"] for e in m["treatment"]} == {"Mutation"} and [e["drugs"][0] for e in m["treatment"]] == ["Classmutdrug"], "a missense variant is not a loss-of-function class match"
    for vt, lof in (("nonsense", True), ("splice", True), ("start lost", False), ("inframe indel", False), ("splice region", False), ("synonymous", False)):
        (m,) = [m for m in _class_matches(monkeypatch, src, {**fs, "variant_type": vt}) if m["kind"] == "class"]
        assert ("Loss-of-function" in {e["variant"] for e in m["treatment"]}) is lof, vt


def test_a_class_name_matches_a_predisposing_item_of_the_gene_too(monkeypatch, src):
    (m,) = [m for m in _class_matches(monkeypatch, src, {"gene": "BRCA2", "hgvs_p": "p.Lys1Ter", "hgvs_c": "c.1A>T", "variant_type": "nonsense"}) if m["kind"] == "class"]
    assert [e["evidence_id"] for e in m["predisposing"]] == ["9011"] and m["treatment"] == []


def test_a_vus_a_recessive_carrier_and_every_other_not_for_the_person_finding_match_nothing(monkeypatch, src):
    fs = {"gene": "BRCA1", "hgvs_p": "p.Pro968fs", "hgvs_c": "c.2901dup", "variant_type": "frameshift"}
    for label, rows, kw in (("a VUS", [{**fs, "pathogenic": False}], {}),
                            ("a recessive carrier", [{**fs, "inheritance": "AR"}], {}),
                            ("a limited-review finding", [{**fs, "pathogenic": False, "plp_limited_review": True}], {}),
                            ("a susceptibility screen", [fs], {"status": "no_pathogenic"}),
                            ("not reportable", [{**fs, "acmg_sf_reportable": False}], {}),
                            ("a quality flag", [{**fs, "quality_flags": ["depth 3"]}], {}),
                            ("an uncalled genotype", [{**fs, "zygosity_class": "unknown"}], {})):
        assert [m for m in _class_matches(monkeypatch, src, *rows, **kw) if m["kind"] == "class"] == [], label
    assert [m["kind"] for m in _class_matches(monkeypatch, src, {**fs, "inheritance": "AR", "zygosity_class": "homozygous"})] == ["class"], "two alleles in a recessive gene count"


def test_a_class_match_says_it_is_by_class_and_names_the_reported_variant(monkeypatch, src):
    from report import evidence_context as ev
    matches = _class_matches(monkeypatch, src, {"gene": "BRCA1", "hgvs_p": "p.Pro968fs", "hgvs_c": "c.2901dup", "variant_type": "frameshift"})
    text = _text(ev.file_evidence_html([m for m in matches if m["kind"] == "class"]))
    assert "Matched by class: CIViC lists this evidence for Mutation variants and for Loss-of-function variants in BRCA1, and the reported variant is p.Pro968fs." in text
    assert "Cancer-treatment evidence from CIViC (evidence level A, validated): Classmutdrug; Breast Cancer;" in text and "See the guideline for this drug and cancer type." in text
    for word in SIGNIFICANCE_WORDS:
        assert word not in text.lower(), word
    assert "SENTINEL" not in text


def test_the_card_lists_a_level_a_or_b_class_match_with_the_pointer_and_no_forbidden_words(monkeypatch, src):
    from report import evidence_context as ev
    install(monkeypatch, src, "civic")
    screen = _pscreen({"gene": "BRCA1", "hgvs_p": "p.Pro968fs", "hgvs_c": "c.2901dup", "variant_type": "frameshift"})
    items = ev.card_evidence(screen)
    assert [(i["gene"], i["variant"], i["level"], sorted(i["drugs"])) for i in items] == [("BRCA1", "p.Pro968fs", "A", ["Classlofdrug", "Classmutdrug"])]
    entries = [e for e in _card_entries(_card(cancer_treatment_evidence=items)) if e[0] == CARD_CATEGORY]
    assert entries and all(e[2].endswith("See the guideline for this drug and cancer type.") for e in entries)
    for category, title, detail in entries:
        for word in FORBIDDEN_ON_THE_CARD:
            assert not re.search(rf"\b{word}\b", f"{category} {title} {detail}", re.I), (word, title)
        assert "$" not in title + detail
    assert ev.card_evidence(_pscreen({"gene": "BRCA1", "hgvs_p": "p.Pro968fs", "variant_type": "frameshift", "pathogenic": False})) == [], "a VUS reaches no card"


def test_other_class_names_stay_unmatched_and_the_class_names_are_read_as_documented():
    for name, key in (("Mutation", "mutation"), ("", "mutation"), ("MUTATION", "mutation"), ("Loss-of-function", "lof"), ("loss of function", "lof"), ("Truncating Mutation", "lof"),
                      ("TRUNCATING MUTATION", "lof"), ("Alu Insertion", ""), ("Promoter Methylation", ""), ("Deletion", ""), ("Amplification", ""), ("Mutation, Somatic", ""),
                      ("Exon 3 Deletion", ""), ("Fusion", ""), (None, "mutation")):
        assert EP.civic_class_key(name) == key, name
