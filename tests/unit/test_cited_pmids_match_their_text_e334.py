# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-334 (2026-11-28, review R8-14): a truncated PMID is restored, and no citation whose named author or year disagrees with PubMed goes unclassified.

`data/pediatric_registry/registry.json` ended a note "Bouzemane 2024 (PMID 378433" (the string was cut), so the generated sources sheet listed a 1979 cervical-test paper (PMID 378433, Novotna) as a cited source, in
`citations.json` and in the PubMed cache as well; the full text elsewhere in the same file reads PMID 37843399. The audit that compares each citation's author and year with PubMed's record was generated and nothing read
it, so the row sat among 66 others. The PMID is restored at its source and the orphan records removed; the audit's rows are now classified in `data/reference/citation_audit_reviewed.json` (18 parser artifacts, 23 findings
listed for the author of each citing file, none fixed here) and `python -m tools.dev.sources_index --check` fails for a row nobody has classified. Public bibliographic data only."""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from tools.dev import sources_index as si

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = (ROOT / "data" / "pediatric_registry" / "registry.json").read_text(encoding="utf-8")
CITATIONS = json.loads((ROOT / "data" / "pediatric_registry" / "citations.json").read_text(encoding="utf-8"))
CACHE = json.loads((ROOT / "data" / "reference" / "pubmed_metadata.json").read_text(encoding="utf-8"))["records"]
BOUZEMANE = "37843399"


def test_the_truncated_pmid_is_restored_in_the_registry_note_and_nowhere_else_is_it_left():
    assert not re.search(r"PMID 378433(?!\d)", REGISTRY)
    note = next(c for c in json.loads(REGISTRY)["conditions"] if c["original_rank"] == 52)["calculation"]["inputs"]["mortality"]["note"]
    assert note.endswith("Bouzemane 2024 (PMID 37843399) on cardiovascular risk in adults not opened.")
    assert "378433" not in CITATIONS["pubmed"] and "378433" not in CACHE                       # the 1979 cervical-test paper is no longer a source
    assert not re.search(r"(?<!\d)378433(?!\d)", json.dumps(CITATIONS) + json.dumps(CACHE))


def test_the_restored_pmid_resolves_to_the_paper_the_text_names():
    for rec in (CITATIONS["pubmed"][BOUZEMANE], CACHE[BOUZEMANE]):
        assert rec["year"] == "2024" and rec["journal"] == "J Clin Endocrinol Metab" and "X-linked Hypophosphatemia" in rec["title"]
    assert CITATIONS["pubmed"][BOUZEMANE]["first_author"] == "Bouzemane A" and CACHE[BOUZEMANE]["authors"][0] == "Bouzemane A"


def test_no_registry_string_ends_inside_an_open_pmid_citation():
    """The defect's shape: a note cut in the middle of "(PMID digits" with no closing bracket. Every string of the registry that opens one closes it."""
    cut = []

    def walk(node, path=""):
        if isinstance(node, dict):
            for k, v in node.items():
                walk(v, f"{path}.{k}")
        elif isinstance(node, list):
            for i, v in enumerate(node):
                walk(v, f"{path}[{i}]")
        elif isinstance(node, str) and re.search(r"\(PMID[ :]*\d+$", node.rstrip()):
            cut.append(path)

    walk(json.loads(REGISTRY))
    assert cut == [], cut


# ── the audit guard ─────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def flags():
    cites, cache = si.harvest(), si.load_cache()
    recs = cache["records"]
    prod = [c for c in cites if c.kind == "pmid" and not c.in_tests]
    by = {("pmid", p): [c for c in prod if c.key == p] for p in {c.key for c in prod}}
    found = sorted(p for p in {k[1] for k in by} if p in recs and "error" not in recs[p])
    return si.audit_flags(by, found, recs)


def test_every_row_the_audit_flags_is_classified_and_none_of_the_classifications_is_stale(flags):
    reviewed = si.load_reviewed()
    assert si.unreviewed(flags, reviewed) == []
    flagged = {si.review_key(p, cited) for p, _c, cited, _why in flags}
    assert set(reviewed) <= flagged, f"classified rows the audit no longer flags (remove them): {sorted(set(reviewed) - flagged)}"


def test_the_classifications_are_complete_and_the_findings_point_at_the_ledger():
    raw = json.loads(si.REVIEWED.read_text(encoding="utf-8"))["reviewed"]
    kinds = [r["disposition"] for r in raw.values()]
    assert sorted(set(kinds)) == ["artifact", "finding"] and kinds.count("artifact") == 18 and kinds.count("finding") == 23
    for key, r in raw.items():
        assert r["reason"].strip() and re.fullmatch(r"\d{6,9}\|.+ \d{4}", key), key
        assert (r["disposition"] == "finding") == bool(r.get("ledger")), key
    assert {r["ledger"] for r in raw.values() if r["disposition"] == "finding"} == {"E-127"}


def test_the_guard_is_not_vacuous_a_new_truncated_citation_is_flagged_and_an_unclassified_one_is_found(flags):
    """The shape of the defect, planted: PubMed's record for the wrong PMID against the text that names Bouzemane 2024."""
    wrong = {"authors": ["Novotna J", "Cizkova J"], "year": "1979", "title": "[Attempt at the use of the LAI test ...]"}
    assert si.audit_one("no childhood or treatment-specific mortality found. Bouzemane 2024 (PMID ", wrong) is not None
    right = CACHE[BOUZEMANE]
    assert si.audit_one("no childhood or treatment-specific mortality found. Bouzemane 2024 (PMID ", right) is None
    planted = [*flags, ("378433", flags[0][1], "Bouzemane 2024", "PubMed lists Novotna J")]
    assert si.unreviewed(planted, si.load_reviewed()) == ["378433|Bouzemane 2024"]
    partial = {k: v for k, v in si.load_reviewed().items() if not k.startswith("8326488|")}
    assert si.unreviewed(flags, partial) == ["8326488|Evans 1991"]


def test_the_generated_audit_shows_each_rows_classification_and_the_check_command_passes_when_current(flags):
    audit = (ROOT / "docs" / "reference" / "sources" / "audit.md").read_text(encoding="utf-8")
    assert "| Reviewed as |" in audit and "NOT REVIEWED" not in audit
    assert audit.count("finding: ") >= 23 and audit.count("artifact: ") >= 18 and "(E-127)" in audit
