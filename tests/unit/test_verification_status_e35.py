# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E35 (the ranking's B4): the verification and validation status page is held to the ledger, the validation record and the tools it names.

`docs/VERIFICATION_STATUS.md` reports the economic engine's checks in the terms of two published checklists (AdViSHE, TECH-VER) and says "not done" where nothing has been done. Its statements about what the record
holds are read here from the outcome ledger, the validation record the HEOR dossier prints and the production-reachability record, so a model that one day is externally validated, or a predictive comparison that is one
day filed, makes the page wrong and this test fail. The page repeats no count that moves with the ledger (a lane adding an entry must not have to edit it), and a test says so. The checklists' own facts are
those of the two papers as read from PubMed Central; the tools it names exist and are what it says. Synthetic inputs only; nothing here runs the program.
"""
from __future__ import annotations

import ast
import json
import re
from pathlib import Path

from econ.audit import outcome_targets as O
from econ.qualification import validation_record as V

ROOT = Path(__file__).resolve().parents[2]
DOC = (ROOT / "docs" / "VERIFICATION_STATUS.md").read_text(encoding="utf-8")
INTENDED = (ROOT / "docs" / "INTENDED_USE.md").read_text(encoding="utf-8")


def _flat(text: str) -> str:
    return " ".join(text.split())


def _section(heading: str) -> str:
    return re.search(rf"^## {re.escape(heading)}\n(.*?)(?=^## |\Z)", DOC, re.S | re.M).group(1)


def _docstring(path: str) -> str:
    return _flat(ast.get_docstring(ast.parse((ROOT / path).read_text(encoding="utf-8"))) or "")


_NOT_PRODUCTION = {"tests", "tools", "validation", "benchmarks", "docs", "data", "reference", "private_runs", ".git", "build", "dist"}


def _production_importers_of(module: str) -> list[str]:
    """The production modules (everything outside tests, tools, validation, benchmarks and the data folders) that import `module`, by their import statements."""
    package, _, leaf = module.rpartition(".")
    own = ROOT / (module.replace(".", "/") + ".py")
    found = []
    for path in ROOT.rglob("*.py"):
        rel = path.relative_to(ROOT)
        if rel.parts[0] in _NOT_PRODUCTION or path == own or any(part.startswith(".") for part in rel.parts):
            continue
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Import):
                hit = any(a.name == module or a.name.startswith(module + ".") for a in node.names)
            elif isinstance(node, ast.ImportFrom):
                base = node.module or ""
                if node.level:   # a relative import: resolve it against the file's own package
                    parts = list(rel.with_suffix("").parts[:-1])
                    parts = parts[: len(parts) - (node.level - 1)] if node.level > 1 else parts
                    base = ".".join(parts + ([base] if base else []))
                hit = base == module or base.startswith(module + ".") or (base == package and any(a.name == leaf for a in node.names))
            else:
                continue
            if hit:
                found.append(str(rel))
                break
    return found


def test_the_page_says_what_it_is_and_has_its_sections_in_order():
    flat = _flat(DOC)
    assert flat.startswith("# Verification and validation status") and "As of 2026-11-27" in flat
    assert "It gives no score and no threshold" in flat and "does not reproduce either checklist's items" in flat
    assert "The repository holds no completed AdViSHE form and no completed TECH-VER checklist." in flat
    assert 'its By column names an "Opus check" and an "E-409 review" beside the builders\' lanes' in flat and "None of those used either checklist" in flat
    assert re.findall(r"^## (.+)$", DOC, re.M) == [
        "The two checklists", "Words used here", "Status by AdViSHE's four aspects", "Status by TECH-VER's five domains", "What would move a row",
        "What this page does not claim", "Sources", "Checks"]


def test_the_checklists_are_described_as_the_papers_describe_them():
    text = _flat(_section("The two checklists"))
    assert "It has 13 questions that cover four aspects of a model: the conceptual model, the input data, the implemented software program and the model outcomes." in text
    assert "It gives no score and no threshold, and it does not replace the user's own checks." in text
    assert ("It has five domains: input calculations, event-state (patient flow) calculations, result calculations, uncertainty analysis calculations, and other overall checks." in text)
    assert "going on to the next only when the one before fails" in text and all(w in text for w in ("black-box", "white-box", "replication"))
    sources = _section("Sources")
    for doi in ("10.1007/s40273-015-0327-2", "10.1007/s40273-019-00844-y", "10.1177/0272989X12454579"):
        assert doi in sources, doi
    assert "Vemer P" in sources and "Büyükkaramikli NC" in sources and "Eddy DM" in sources


def test_the_six_kinds_are_the_ledgers_and_a_calibration_is_never_counted():
    words = _section("Words used here")
    listed = re.findall(r"^- \*\*(.+?)\*\*:", words, re.M)
    assert listed == [k.replace("_", " ") for k in O.KINDS], listed
    assert "files each comparison under one of six kinds" in _flat(words) and "face validity" in words
    calibrations = [e for e in O.load() if e["kind"] == O.CALIBRATION_TARGET]
    assert calibrations and all(e.get("count_as") is None for e in calibrations), "a calibration target is never counted as a check"
    ledger = _docstring("econ/audit/outcome_targets.py")
    assert "nothing here is tuned toward its target" in ledger and "A miss is a recorded state, never an expected failure" in ledger
    assert "Eddy DM et al." in ledger and "Task Force-7" in ledger
    flat = _flat(INTENDED)
    for sentence in ("Verified* means the code does what its notes say, under tests.", "None of these is an outside validation, and no model has been validated against observed outcomes."):
        assert sentence in flat, sentence
    assert "*Verified* means the code does what its notes say, under tests." in _flat(words)


def test_what_the_page_says_the_record_holds_is_what_it_holds():
    counts, record = O.counts(), V.build()
    assert counts["predictive_validity"]["n"] == 0, "the page says the ledger holds no predictive-validity comparison"
    assert counts["external_validity"]["pass"] == 0 and record["counts"]["externally_validated_against_observed_outcomes"] == 0
    assert "No model has been externally validated against observed outcomes." in record["statement"]
    outcomes = _flat(_section("Status by AdViSHE's four aspects"))
    assert "No model has been externally validated against observed outcomes, and the ledger holds no predictive-validity comparison." in outcomes
    assert "This page does not claim that every registered value was checked against its source" in outcomes
    basis = V.model_basis_audit()["counts"]
    assert basis["HYPOTHETICAL"] > basis["PUBLISHED"] and "More values are hypothetical than published" in outcomes
    assert counts["verification"]["pass"] >= 1 and counts["verification"]["miss"] >= 1 and "some reproduce every printed number and some do not" in outcomes
    assert "Values with no published model are labeled hypothetical and assumption-based." in record["statement"]
    assert "A value with no published model is labeled hypothetical and assumption-based." in outcomes
    assert "inverted to their sources' printed terms" in record["statement"] and "how many do and how many do not" in outcomes


def test_the_uncertainty_row_is_what_the_modules_say():
    domain = _flat(_section("Status by TECH-VER's five domains"))
    reach = json.loads((ROOT / "validation" / "production_reachability.json").read_text(encoding="utf-8"))
    assert reach["module_seed_class"]["econ.lifecourse.uncertainty"] == "TEST_ONLY"
    assert "used by tests only" in (ROOT / "econ" / "lifecourse" / "uncertainty.py").read_text(encoding="utf-8")
    assert _production_importers_of("econ.lifecourse.uncertainty") == [], "the page says no production module imports the distributions"
    assert "the reachability record classes it `TEST_ONLY`, and no production module imports it" in domain
    hema = _docstring("econ/methods/hema.py")
    assert "computed from ONE set of PSA draws" in hema and "IDENTITIES, pinned in tests/unit/test_hema.py" in hema and (ROOT / "tests" / "unit" / "test_hema.py").is_file()
    for words in ("one set of probabilistic-sensitivity-analysis draws", "expected net benefit", "the probability that each option is best", "the expected loss of choosing each",
                  "the expected value of perfect information"):
        assert words in domain, words
    report = _docstring("report/uncertainty_report.py")
    assert report.startswith("uncertainty.html:") and "THE PROBABILITY LABEL" in report and "always printed; when that result is not evidence-qualified" in report
    assert "Calculated from published data" in (ROOT / "report" / "uncertainty_report.py").read_text(encoding="utf-8") or "COMPUTED_NOT_PUBLISHED" in (ROOT / "report" / "uncertainty_report.py").read_text(encoding="utf-8")
    assert "prints every probability statement, and when the pooled result is not evidence-qualified each carries the provenance label \"Calculated from published data\" with its basis" in domain
    eligibility = _docstring("econ/audit/psa_eligibility.py")
    assert "refuse to invent any" in eligibility and "the program does not invent a standard error for a value whose source publishes none" in domain
    alport = (ROOT / "econ" / "adapters" / "research_alport.py").read_text(encoding="utf-8")
    assert "MAPPING_PENDING" in alport and re.search(r"^LIFECOURSE_ROWS: .*= None$", alport, re.M) and "owner decision 4" in alport
    assert "records that the probabilistic analysis it is for is not installed until an owner decision (`MAPPING_PENDING`)" in domain
    assert "A probabilistic sensitivity analysis is not run" not in DOC, "the engine does run one for the pooled reference case: the page must not say otherwise"


def test_the_review_checks_the_page_cites_are_in_the_ledger_and_no_other_document_names_the_checklists():
    by = set()
    for line in (ROOT / "validation" / "error_ledger.md").read_text(encoding="utf-8").splitlines():
        cols = [c.strip() for c in line.strip().strip("|").split("|")]
        if len(cols) >= 6 and cols[0].startswith("E-"):
            by.add(cols[2])
    assert {"Opus check", "E-409 review"} <= by, sorted(by)
    documents = list(ROOT.glob("*.md")) + [p for p in (ROOT / "docs").rglob("*.md") if "reference" not in p.relative_to(ROOT / "docs").parts[:1]] + list((ROOT / "validation").glob("*.md"))
    elsewhere = [str(p.relative_to(ROOT)) for p in documents if p.name != "VERIFICATION_STATUS.md" and re.search(r"AdViSHE|TECH-VER", p.read_text(encoding="utf-8"))]
    assert not elsewhere, f"the page says the repository holds no completed form of either checklist, and these documents name them: {elsewhere}"
    assert "face validity" not in (ROOT / "data" / "validation" / "outcome_targets.json").read_text(encoding="utf-8").lower()


def test_the_absolute_claims_the_record_cannot_carry_are_not_on_the_page():
    flat = _flat(DOC)
    for pattern in (r"\bno outside (reader|expert|reviewer)", r"by no one else", r"\bno independent reviewer has", r"\bnot run on the path a report takes", r"\bhas not been (done|reviewed) by anyone"):
        assert not re.search(pattern, flat, re.I), pattern


def test_each_tool_and_page_it_names_exists_and_is_what_the_page_says():
    assert "Break each critical guard; a test must fail" in _docstring("tools/dev/mutation_gate.py") and "breaks each critical guard and requires a test to fail" in _flat(DOC)
    assert "every difference must be explained by a named cause" in _docstring("tools/dev/change_audit.py") and "requires a named cause for every difference between two builds" in _flat(DOC)
    assert "compares SHA-256 checksums with" in _docstring("tools/dev/golden.py") and "compares every output of a synthetic genome's run with a recorded run" in _flat(DOC)
    assert "must keep exactly" in _docstring("tools/dev/econ_invariants.py") and "`tools/dev/econ_invariants.py`" in DOC
    assert "May these modeled rows be added" in _docstring("econ/qualification/additivity.py") and "whether its rows may be added or would count something twice" in _flat(DOC)
    assert "CHEERS 2022 checklist" in _docstring("report/economic_cheers.py") and "from report import economic_cheers" in (ROOT / "report" / "economic_report.py").read_text(encoding="utf-8")
    assert '"Validation record"' in (ROOT / "report" / "economic_editions.py").read_text(encoding="utf-8")
    assert "from econ.qualification.validation_record import build" in (ROOT / "report" / "payload.py").read_text(encoding="utf-8")
    assert "tests/unit/test_outcome_targets_ledger.py" in DOC and (ROOT / "tests" / "unit" / "test_outcome_targets_ledger.py").is_file()
    assert "recomputes every entry on each run" in _docstring("econ/audit/outcome_targets.py")
    assert (ROOT / "tools" / "usability" / "summarize_sessions.py").is_file() and (ROOT / "CONNECTIONS.md").is_file() and "Connections](../CONNECTIONS.md)" in DOC


def test_the_page_repeats_no_count_that_moves_with_the_ledger():
    assert not re.search(r"\b\d+ (entries|misses|passes|comparisons|checks|models|values|rows|reproductions|cross-checks)\b", DOC), "a count the ledger can move must be read from the record, not repeated"
    assert "are not repeated here, because they move with the ledger" in _flat(DOC)


def test_the_reference_release_is_recorded_in_the_payload_and_printed_only_in_what_this_report_read_as_the_page_says():
    assert (ROOT / "econ" / "reference_versions.py").is_file() and "reference_versions" in (ROOT / "econ" / "totals" / "modeled_total.py").read_text(encoding="utf-8")
    printed = sorted(str(p.relative_to(ROOT)) for p in (ROOT / "report").rglob("*.py") if "reference_versions" in p.read_text(encoding="utf-8"))
    assert printed == ["report/assemble.py", "report/pages/provenance.py"], f"the page says the release is printed in the section \"What this report read\" and nowhere else, and these report modules read it: {printed}"
    assert "The reference data's release is recorded in a run's payload and printed in the report's \"What this report read\" section." in _flat(DOC)


def test_the_usability_folder_holds_only_the_blank_record_as_the_page_says():
    assert sorted(p.name for p in (ROOT / "docs" / "usability").iterdir()) == ["session-record-template.csv"]
    assert "the repository holds no scored reader session" in _flat(_section("Status by AdViSHE's four aspects"))


def test_the_pages_it_links_exist_and_it_is_in_the_docs_site_and_under_the_claims_guard():
    for target in re.findall(r"\]\(([A-Z_-]+\.md)\)", DOC):
        assert (ROOT / "docs" / target).is_file(), target
    pages = (ROOT / "tools" / "docs" / "pages.py").read_text(encoding="utf-8")
    assert '"docs/VERIFICATION_STATUS.md"' in pages and '"docs/PILOT_PROTOCOL.md"' in pages
    assert '"docs/VERIFICATION_STATUS.md"' in (ROOT / "tests" / "unit" / "test_claims_boundary_e11.py").read_text(encoding="utf-8")
    assert "tests/unit/test_verification_status_e35.py" in _section("Checks")
