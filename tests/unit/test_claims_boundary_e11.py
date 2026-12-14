# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E11 (the review's section 6, commercial positioning; Lane E's pilot-readiness ranking, item 1): the claims an outward-facing text may make, and the
statement of intended use that says what the product is for.

Two guards. (1) A closed set of outward-facing texts (the README, the glossary, the usage, report-modes, partner-API and local-web documents, the intended-use
document, and the two disclaimers the report prints, on its header and on the PDF cover) may use a claim word (clinical-grade, HIPAA, SOC 2, HITRUST,
certified, validated, proven, accredited, FDA) only in a sentence that disclaims it or recommends it of someone else ("not validated", "confirmed by a
CLIA/CAP-certified laboratory", "a board-certified genetic counselor"); and the disclosure scanner's commercial patterns (market size, ROI, superiority,
regulatory status) find nothing in the partner-facing ones. Today every such word is already in a disclaiming sentence; the guard keeps it so. (2) `docs/INTENDED_USE.md` quotes
nothing the program does not say: its grade names are the hierarchy's, its disclaimer phrases are in the report header, its state words are in the code, its
mode names are the modes'. No genome is read."""
from __future__ import annotations

import re
from pathlib import Path

from core import evidence_hierarchy as eh
from core import report_modes as modes
from tools.audit.partner_disclosure_scan import scan_commercial_claims

ROOT = Path(__file__).resolve().parents[2]
DOCUMENTS = ("README.md", "docs/OVERVIEW.md", "GLOSSARY.md", "docs/USAGE.md", "docs/REPORT_MODES.md", "docs/PARTNER_API.md", "docs/LOCAL_WEB.md", "docs/INTENDED_USE.md", "docs/LIMITATIONS.md", "docs/DATA_HANDLING.md", "docs/ACCESSIBILITY.md", "docs/CHECKING_AN_INSTALL.md", "docs/PILOT_PROTOCOL.md", "docs/VERIFICATION_STATUS.md")

#: the words that make a claim of grade, compliance, certification or validation
CLAIM_WORDS = re.compile(r"\b(?:clinical[- ]grade|HIPAA|SOC ?2|HITRUST|certified|validated|proven|accredited|FDA)\b", re.I)
#: a negation within eight words before the claim word makes its use a disclaimer ("not validated", "no model has been validated", "is not clinical-grade"); a
#: negation elsewhere in a long sentence does not
NEGATION = re.compile(r"\b(?:not|no|never|none|without|cannot|neither|nor|isn't|aren't|n't)\b", re.I)
#: the uses that recommend someone else, or name a state whose own name says the value is not yet validated (checked in the words around the claim word)
RECOMMENDS = re.compile(r"board-certified|\bcertified genetic counselor|\border(?:ed)? accredited|\bconfirm\w*\b[^.]{0,80}\bcertified|EXPECTED ONCE VALIDATED", re.I)
SENTENCE_END = re.compile(r"(?<=[.!?])\s+|\n\s*\n|\s\|\s")


def _plain(text: str) -> str:
    text = re.sub(r"<style.*?</style>|<script.*?</script>", " ", text, flags=re.S)
    text = re.sub(r"<[^>]+>", " ", text)
    for entity, char in (("&mdash;", "—"), ("&#9888;&#65039;", ""), ("&amp;", "&")):
        text = text.replace(entity, char)
    return re.sub(r"[ \t]+", " ", re.sub(r"[*_`]", "", text))


def _disclaims(sentence: str, claim: re.Match) -> bool:
    before = " ".join(sentence[:claim.start()].split()[-8:])
    around = sentence[max(0, claim.start() - 90):claim.end() + 40]
    return bool(NEGATION.search(before) or RECOMMENDS.search(around))


def claim_sentences(text: str) -> tuple[list[str], list[str]]:
    """(sentences with a claim word used as a claim, sentences whose claim words are all disclaimed or recommended of someone else)."""
    claims, disclaimed = [], []
    for sentence in SENTENCE_END.split(_plain(text)):
        found = list(CLAIM_WORDS.finditer(sentence))
        if not found:
            continue
        (disclaimed if all(_disclaims(sentence, m) for m in found) else claims).append(" ".join(sentence.split()))
    return claims, disclaimed


def _block(path: str, start: str, end: str) -> str:
    source = (ROOT / path).read_text(encoding="utf-8")
    i = source.index(start)
    return source[i:source.index(end, i)]


def outward_facing() -> dict[str, str]:
    texts = {name: (ROOT / name).read_text(encoding="utf-8") for name in DOCUMENTS}
    texts["the report header disclaimer"] = _block("report/assemble.py", '<div class="disc">', "</div>")
    texts["the PDF cover disclaimer"] = _block("core/pdf_export.py", '<div class="pdf-cover-disc">', "</div>")
    return texts


# ── the claims guard ─────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_guard_itself_flags_a_claim_and_passes_a_disclaimer():
    claims, disclaimed = claim_sentences("A clinical-grade, HIPAA compliant, validated platform. It is not clinical-grade. No model has been validated.")
    assert len(claims) == 1 and "HIPAA compliant" in claims[0] and len(disclaimed) == 2
    claims, disclaimed = claim_sentences("Confirm every finding in a CLIA/CAP-certified laboratory. Ask a board-certified genetic counselor.")
    assert not claims and len(disclaimed) == 2
    # E-986's disclaimer recommends "a certified genetic counselor"; a certified product is still a claim
    assert not claim_sentences("Take any result to a practicing physician or a certified genetic counselor before acting on it.")[0]
    assert claim_sentences("A certified genetic analysis.")[0]
    assert claim_sentences("Certified by an outside review.")[0] and claim_sentences("FDA cleared.")[0] and claim_sentences("Proven savings.")[0]
    # a negation far from the claim word, or beside another one, does not excuse it
    assert claim_sentences("Verified and validated: no cross-validation has been performed yet.")[0]
    assert claim_sentences("It is not a diagnostic test, and the whole analysis has been checked by independent reviewers, so the reports are clinical-grade.")[0]
    assert not claim_sentences("Verified, not validated: no external validation has been performed.")[0]


def test_no_outward_facing_text_claims_a_grade_compliance_certification_or_validation():
    texts = outward_facing()
    disclaimed_total = 0
    for name, text in texts.items():
        claims, disclaimed = claim_sentences(text)
        assert not claims, f"{name} makes a claim the program does not support:\n  " + "\n  ".join(claims)
        disclaimed_total += len(disclaimed)
    assert disclaimed_total >= 8, "non-vacuity: the texts do use these words, only to disclaim them, and the guard saw them"


#: the texts a partner or a public reader may be handed (the scanner's commercial firewall is for these): the other documents are internal pages of the docs
#: site, and the README's engineering prose ("ran only in tools or tests") matches the scanner's "only in" superiority pattern, which is a false positive there
PARTNER_FACING = ("docs/PARTNER_API.md", "docs/INTENDED_USE.md", "docs/REPORT_MODES.md", "the report header disclaimer", "the PDF cover disclaimer")


def test_the_disclosure_scanners_commercial_patterns_find_nothing_in_the_partner_facing_texts():
    texts = outward_facing()
    for name in PARTNER_FACING:
        found = scan_commercial_claims(texts[name])
        assert not found, f"{name}: {[(f.kind, f.detail) if hasattr(f, 'detail') else f for f in found][:3]}"


def test_the_two_disclaimers_the_report_prints_say_what_the_intended_use_says():
    header = _plain(_block("report/assemble.py", '<div class="disc">', "</div>"))
    cover = _plain(_block("core/pdf_export.py", '<div class="pdf-cover-disc">', "</div>"))
    for phrase in ("not a clinical diagnostic", "not a CLIA/CAP-certified clinical laboratory result", "confirmed by a clinical laboratory"):
        assert phrase in " ".join(header.split()), phrase
    assert "Not a Clinical Diagnostic" in cover and "confirmed by a CLIA/CAP-certified clinical laboratory" in " ".join(cover.split())


# ── the statement of intended use ────────────────────────────────────────────────────────────────────────────────────────
def _intended() -> str:
    return (ROOT / "docs" / "INTENDED_USE.md").read_text(encoding="utf-8")


def test_the_intended_use_has_its_sections_and_says_it_is_a_draft_for_counsel():
    text = _intended()
    for heading in ("## What it is for", "## What it is not", "## How to read each kind of output", "## Who may use it, and on what", "## Where the limits are written"):
        assert heading in text, heading
    assert "draft" in text.lower() and "counsel" in text.lower() and "not legal advice" in text.lower()


def test_its_grade_names_are_the_hierarchys_and_its_mode_names_are_the_modes():
    text = _intended()
    row = next(line for line in text.splitlines() if line.startswith("| An evidence grade:"))
    named = [p.strip() for p in re.split(r",| or ", row.split("|")[1].split(":", 1)[1])]
    assert [p for p in named if p] == [r.phrase for r in eh.RUNGS], named
    for mode in modes.MODES:
        assert f"`{mode}`" in text, mode


def test_every_state_word_it_quotes_is_one_the_program_prints():
    sources = "\n".join(p.read_text(encoding="utf-8", errors="replace") for d in ("report", "econ", "core") for p in (ROOT / d).rglob("*.py"))
    for words in ("Not established", "NOT AVAILABLE", "none supported", "A measured zero"):
        assert words in sources, words
    text = _intended()
    for words in ("Not established", "NOT AVAILABLE", "none supported", "A measured zero"):
        assert words in text, words


def test_what_it_says_about_validation_is_what_the_readme_and_the_glossary_say():
    text = " ".join(_intended().split())
    assert "validated against observed outcomes" in text
    assert "validated against observed outcomes" in " ".join((ROOT / "GLOSSARY.md").read_text(encoding="utf-8").split())
    assert "Verified, not validated" in (ROOT / "README.md").read_text(encoding="utf-8")
