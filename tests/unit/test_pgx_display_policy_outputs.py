# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Under the default display policy (DRUG-HIDE-01, `core/pgx_display_policy.py`), no output file of a synthetic run carries a drug
recommendation or guideline text.

THE RUNS. The committed synthetic inputs go through `analyze.py --no-ai` three times. They are not a person:
  - the consumer chip with the made-up bloodwork, the FHIR bundle, the carrier report and a medication list (the comprehensive
    report, the pharmacist list, the wallet card, the clinician packet, the emergency card, tier1_results.json and every other page);
  - the chip as the professional report (its compact pharmacogenomics table) with the FHIR bundle;
  - the synthetic sequencing gVCF with the FHIR bundle.

WHAT MAY NOT APPEAR. Every file each run wrote is read: HTML, JSON, text, and gzip text. None may hold any of these strings, raw,
HTML-escaped or JSON-escaped. They are read from where the program keeps them, not pasted here:
  - CPIC's per-phenotype rows and the summary built from them (data/cpic_cc0/drug_table.json);
  - the licensed drug database's summaries (data/drug_database.json);
  - each gene card's line for each phenotype (`pgx.core.GENES`);
  - the curated table's medicine-category "what to do" and cross-references into a medicine category (data/snp_database.json);
  - the simulation's dosing and interaction notes (`pgx.simulation.DRUG_MODELS`);
  - the HLA alleles' drug lines (`pgx.hla.HLA_TAGS`);
  - the medication review's notes (`pgx.medications.DRUG_GENES`);
  - CPIC's CYP4F2 warfarin sentence;
  - the MT-RNR1 aminoglycoside recommendation;
  - the emergency card's G6PD list of drugs to avoid (`core.emergency_card.G6PD_AVOID_TEXT`);
  - the citations of the chip's own drug-gene results.
A string shorter than 25 characters is left out, so a phrase as common as "Standard dosing." cannot match by chance. The program's
own dosing figures and labels are checked apart from that floor, case ignored: no file may say "dose factor" (the simulation's tile
and the emergency card's clause), "dose ×" followed by a figure (a gene's share of it), or "Standard dosing likely" (a Top Drugs fold).

WHAT MUST STILL APPEAR. The pointer appears where the text was. The diplotypes, phenotypes, CPIC levels and coverage caveats still
print, and each drug-gene result is still in the FHIR bundle, with its gene, drug and phenotype.

The same corpus over the outputs before this change found leaks in the Drug-Database Matches list, the FHIR bundle,
tier1_results.json, the emergency card, the simulation and medication sections, and a cross-referenced row's summary."""
from __future__ import annotations

import contextlib
import gzip
import html
import io
import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

from core.pgx_display_policy import DRUG_ADVICE_CATEGORIES, DRUG_TEXT_POINTER, hidden_drug_text

ROOT = Path(__file__).resolve().parents[2]
MIN_CHARS = 25
#: the program's own dosing figures and labels, matched case-insensitively whatever their length (DRUG-HIDE-01, owner's ruling)
DOSING_PHRASES = ("dose factor", "standard dosing likely")
DOSE_SHARE = re.compile(r"dose ×\d")
MEDICATIONS = "clopidogrel,codeine,warfarin,simvastatin,citalopram,abacavir,tamoxifen,atomoxetine"
RUNS = {
    "chip": ["data/test_genome.txt", "--bloodwork", "data/test_labs.json", "--height-cm", "178", "--weight-kg", "111",
             "--fhir", "--carrier-report", "--medications", MEDICATIONS],
    "professional": ["data/test_genome.txt", "--report-mode", "professional", "--fhir"],
    "gvcf": ["tests/fixtures/synthetic/matched_wgs/SYN-TESTGENOME-WGS.snp-indel.genome.vcf.gz", "--fhir"],
}


def _pieces(text: str | None) -> list[str]:
    """A flattened CPIC-style summary as its pieces of advice, without the guideline head, the phenotype labels, the population tag
    or the strength in parentheses."""
    import re
    out = []
    for part in re.split(r" \| | ; ", text or ""):
        part = re.sub(r"^CPIC guideline \([^)]*\)[^.]*\.\s*", "", part.strip())
        part = re.sub(r"^[A-Z0-9*:-]+ [A-Za-z ()-]+?(?: \+ [A-Z0-9*:-]+ [A-Za-z ()-]+?)*: ", "", part)
        part = re.sub(r"^\[[^\]]*\]\s*", "", part)
        out.append(re.sub(r"\s*\((Strong|Moderate|Optional|No Recommendation)\)\s*$", "", part))
    return out


def hidden_corpus() -> dict[str, set[str]]:
    """Every drug recommendation and guideline string the program holds, by where it is kept (25 characters or more)."""
    corpus: dict[str, set[str]] = {}

    def add(kind: str, s: str | None) -> None:
        s = (s or "").strip()
        if len(s) >= MIN_CHARS:
            corpus.setdefault(kind, set()).add(s)

    for d in json.loads((ROOT / "data/cpic_cc0/drug_table.json").read_text(encoding="utf-8"))["drugs"]:
        for r in d.get("recommendations") or ():
            add("CPIC rows", r.get("text"))
        for p in _pieces(d.get("dosing_recommendation")):
            add("CPIC summary", p)
    for d in json.loads((ROOT / "data/drug_database.json").read_text(encoding="utf-8"))["drugs"]:
        for p in _pieces(d.get("dosing_recommendation")):
            add("licensed drug database", p)
    import pgx.core as pc
    for gd in pc.GENES.values():
        for rec in gd.get("drug_recs") or ():
            for k, v in rec.items():
                if k != "drug":
                    add("gene card lines", v)
    for v in json.loads((ROOT / "data/snp_database.json").read_text(encoding="utf-8")).values():
        if v.get("category") in DRUG_ADVICE_CATEGORIES:
            add("curated what-to-do", v.get("recommendation"))
        for x in v.get("cross_references") or ():
            if isinstance(x, dict) and x.get("category") in DRUG_ADVICE_CATEGORIES:
                add("cross-reference", x.get("implication"))
    from pgx.simulation import DRUG_MODELS
    for m in DRUG_MODELS.values():
        for per in m["gene_pheno"].values():
            for ph in per.values():
                add("simulation note", ph.get("note"))
        for _label, note in m.get("ddi") or ():
            add("simulation interaction", note)
    from pgx.hla import HLA_TAGS
    for a in HLA_TAGS:
        for label, text in a.get("clinical") or ():
            if label.startswith("Drug"):
                add("HLA drug line", text)
    from pgx.medications import DRUG_GENES
    for entries in DRUG_GENES.values():
        for e in entries:
            add("medication note", e.get("note"))
    from pgx import extra_genes
    add("CYP4F2 sentence", extra_genes.CPIC_CYP4F2_SENTENCE)
    add("aminoglycoside", json.loads((ROOT / "data/mito/aminoglycoside.json").read_text(encoding="utf-8")).get("recommendation"))
    from core.emergency_card import G6PD_AVOID_TEXT
    add("emergency-card avoid list", G6PD_AVOID_TEXT)
    return corpus


@pytest.fixture(scope="module")
def chip_pgx() -> dict:
    with contextlib.redirect_stdout(io.StringIO()):
        from pgx.core import analyze_pgx
        from pipeline.common import parse_dna_file
        return analyze_pgx(parse_dna_file(str(ROOT / "data" / "test_genome.txt")))


@pytest.fixture(scope="module")
def runs(tmp_path_factory) -> dict[str, Path]:
    """The three synthetic runs, side by side; the console goes to a pipe, so every file in a folder is one the run wrote."""
    base = tmp_path_factory.mktemp("pgx_display_policy")
    procs = {}
    for name, args in RUNS.items():
        out = base / name
        out.mkdir()
        procs[name] = (out, subprocess.Popen([sys.executable, "analyze.py", *args, "--no-ai", "--output", str(out / "report.html")],
                                             cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True))
    done = {}
    for name, (out, proc) in procs.items():
        log, _ = proc.communicate(timeout=900)
        assert proc.returncode == 0, f"{name}: {log[-3000:]}"
        done[name] = out
    return done


def _texts(path: Path) -> list[str]:
    raw = gzip.decompress(path.read_bytes()).decode("utf-8", "replace") if path.suffix == ".gz" else path.read_text(encoding="utf-8", errors="replace")
    forms = [raw, html.unescape(raw)]
    if path.suffix == ".json":
        with contextlib.suppress(ValueError):
            forms.append(json.dumps(json.loads(raw), ensure_ascii=False))
    return forms


def test_the_corpus_holds_every_kind_of_hidden_text():
    corpus = hidden_corpus()
    assert set(corpus) == {"CPIC rows", "CPIC summary", "licensed drug database", "gene card lines", "curated what-to-do", "cross-reference",
                           "simulation note", "simulation interaction", "HLA drug line", "medication note", "CYP4F2 sentence", "aminoglycoside",
                           "emergency-card avoid list"}
    assert sum(map(len, corpus.values())) > 800


@pytest.mark.parametrize("run", sorted(RUNS))
def test_no_output_file_carries_a_drug_recommendation_or_guideline_text(runs, chip_pgx, run):
    corpus = hidden_corpus()
    if run != "gvcf":                                    # the chip's own drug-gene results: their citations are hidden too
        corpus["drug-gene result citation"] = {c for c in hidden_drug_text(chip_pgx)[2] if len(c) >= MIN_CHARS}
        assert corpus["drug-gene result citation"]
    files = sorted(p for p in runs[run].rglob("*") if p.is_file())
    assert len(files) > 25
    leaks = []
    for path in files:
        if path.suffix not in (".html", ".json", ".txt", ".gz", ".md", ".csv", ".tsv", ".bed"):
            continue
        forms = _texts(path)
        for kind, strings in corpus.items():
            for s in strings:
                if any(v in f for f in forms for v in {s, html.escape(s), html.escape(s, quote=False)}):
                    leaks.append(f"{path.name}: [{kind}] {s[:90]}")
        low = [f.lower() for f in forms]
        leaks += [f"{path.name}: [program dosing] {ph}" for ph in DOSING_PHRASES if any(ph in f for f in low)]
        leaks += [f"{path.name}: [program dosing] dose ×N" for f in forms[1:2] if DOSE_SHARE.search(f)]
    assert not leaks, "\n".join(leaks[:40])


def test_every_kind_of_output_was_read(runs):
    chip = {p.name for p in runs["chip"].iterdir()}
    assert {"report.html", "pgx_pharmacist_list.html", "pgx_wallet_card.html", "clinician_packet.html", "emergency_card.html",
            "carrier_report.html", "fhir_bundle.json", "tier1_results.json", "partner_export.json", "partner_export_v2.json",
            "economics-payload.json"} <= chip
    report = (runs["chip"] / "report.html").read_text(encoding="utf-8")
    assert "Drug-Database Matches (" in report and 'id="medication-review"' in report and 'id="pgx-simulation"' in report
    assert "pgx-compact" in (runs["professional"] / "report.html").read_text(encoding="utf-8")
    assert {"fhir_bundle.json", "tier1_results.json"} <= {p.name for p in runs["gvcf"].iterdir()}


def test_the_pointer_stands_where_the_text_was_and_the_facts_of_the_call_stay(runs, chip_pgx):
    report = html.unescape((runs["chip"] / "report.html").read_text(encoding="utf-8"))
    db = report[report.index("Drug-Database Matches ("):]
    assert DRUG_TEXT_POINTER in db and "For your phenotype" in db and "CPIC level A" in db
    assert "Your call: CYP2C19 Intermediate Metabolizer (IM)" in " ".join(db.split()).replace("<em>", "").replace("</em>", "")
    for page in ("pgx_pharmacist_list.html", "clinician_packet.html"):
        text = html.unescape((runs["chip"] / page).read_text(encoding="utf-8"))
        assert DRUG_TEXT_POINTER in text and "Intermediate Metabolizer (IM)" in text and "CPIC level" in text, page
    compact = html.unescape((runs["professional"] / "report.html").read_text(encoding="utf-8"))
    assert DRUG_TEXT_POINTER in compact[compact.index("Your genes, calls and findings"):]
    bundle = json.loads((runs["chip"] / "fhir_bundle.json").read_text(encoding="utf-8"))
    drug_obs = [e["resource"] for e in bundle["entry"] if e["resource"].get("code", {}).get("coding", [{}])[0].get("code") == "51963-7"]
    assert len(drug_obs) == len(chip_pgx["actionable_findings"]) and {o["valueString"] for o in drug_obs} == {DRUG_TEXT_POINTER}
    tier1 = json.loads((runs["chip"] / "tier1_results.json").read_text(encoding="utf-8"))
    drug_rows = [v for v in tier1["variants"] if v.get("category") in DRUG_ADVICE_CATEGORIES and v.get("recommendation")]
    assert drug_rows and {v["recommendation"] for v in drug_rows} == {DRUG_TEXT_POINTER}
    assert any(v.get("recommendation") and v["recommendation"] != DRUG_TEXT_POINTER for v in tier1["variants"])    # other advice is unchanged
