# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reader wording at the write boundary (release review, 2026-09-28).

An independent review of the public package found internal vocabulary in the
rendered pages: a finding label's state token (" -- recessive_carrier"), and
phrases naming the engine's own tables, ledgers and routing ("in the
no-change table", "the detox panel's ... inference does not route a drug
decision", "no causal pair is authored for this decision; excluded from the
ledger"). They are correct inside the engine, where several of them are keys
that other components read back (a verdict's text maps to its state), so they
are NOT changed at their source. They are replaced here, in the finished page
only, by the same statement in reader words. The payload keeps the engine's
wording; every page written by the pipeline passes through `reader_text`.

The state badges ("EXPECTED / MODELED", "UNRESOLVED") are the framework's
published vocabulary and are left as they are.
"""
from __future__ import annotations

import re

from report.accessibility import focusable_scrollers, heading_levels, main_landmark

#: a finding label's internal state suffix, in plain words
STATE_WORDS = {
    "modifier_allele": "modifier allele",
    "recessive_carrier": "recessive carrier",
    "dominant_risk_het": "heterozygous, dominant risk",
    "susceptibility_allele": "susceptibility allele",
    "x_linked_homozygous_affected": "X-linked, homozygous",
    "uncertain": "uncertain",
}
_STATE_SUFFIX = re.compile(
    r"\s+--\s+(" + "|".join(sorted(STATE_WORDS, key=len, reverse=True))
    + r"|[a-z]+(?:_[a-z]+)+)\b")

#: (engine phrase, reader phrase), longest first where one contains another
PHRASES = (
    ("NAT2 is not called by the PGx module; the detox panel's three-marker "
     "(*5/*6/*7), phase-unaware inference does not route a drug decision. "
     "Missing input: a PGx-grade NAT2 genotype",
     "NAT2 is inferred here from three markers (*5/*6/*7) without phase, which "
     "is not a prescribing-grade genotype, so no drug decision is valued. "
     "Missing input: a prescribing-grade NAT2 genotype"),
    # THE SAME SENTENCE CUT AT ITS COLON (full public run, 2026-11-17): the model audit's table of unclassified reasons prints each reason
    # up to its first colon, so the sentence above never matched there, and the shorter phrases below rewrote half of it ("... without
    # phase; the three-marker panel's three-marker (*5/*6/*7), phase-unaware inference does not route a drug decision. Missing input")
    ("NAT2 is not called by the PGx module; the detox panel's three-marker "
     "(*5/*6/*7), phase-unaware inference does not route a drug decision. "
     "Missing input",
     "NAT2 is inferred here from three markers (*5/*6/*7) without phase, which "
     "is not a prescribing-grade genotype, so no drug decision is valued. "
     "Missing input"),
    # a search that found no source, in words (full public run, 2026-11-17: hu85ADFB's abacavir exposure row printed the constant)
    ("a verified NOT_FOUND rather than an unexamined gap", "searched for and not found, rather than left unexamined"),
    # second reading, 2026-10-23: the draws use the ranges a source prints and, for a model built here, the ranges its registry holds
    ("source-printed ranges", "ranges the sources print or the registry holds"),
    ("(detox panel)", "(three-marker inference)"),
    ("the detox panel's", "the three-marker panel's"),
    ("detox panel", "three-marker panel"),
    ("(guideline, in the no-change table)", "(a guideline: care does not change)"),
    ("in the no-change table", "care does not change (guideline)"),
    ("kept in the reproductive ledger; not a value to this person",
     "reported as reproductive information; not a value to this person"),
    ("in the reproductive ledger", "reported as reproductive information"),
    ("economic model; in the discovery queue", "economic model yet"),
    ("in the monetization discovery queue", "no economic model yet"),
    ("in the discovery queue", "no economic model yet"),
    ("hypothetical source panel: surfaced for visibility, deliberately not priced",
     "an illustrative panel row: shown, not priced"),
    ("top-drug actionable", "prescribing guidance applies"),
    ("phenotype does not route, so no row values it",
     "phenotype is not one that decision applies to, so no row values it"),
    ("no economic estimate for this phenotype is registered",
     "no economic estimate exists for this phenotype"),
    ("no causal pair is authored for this decision; excluded from the ledger",
     "its benefit pathway is not specified, so it enters no total"),
    # a code beside the sentence that already says it (external review, 2026-11-24, P2)
    ("Sex is not resolved from this input (SEX_UNRESOLVED), so", "Sex is not resolved from this input, so"),
)


#: applied after the state suffixes are in reader words (release review
#: 2026-09-28): a short form of a reason, and a label that named a disease
#: for a benign polymorphism
AFTER = (
    ("NAT2 is not called by the PGx module",
     "NAT2 is inferred here from three markers (*5/*6/*7) without phase"),
    ("Wilson Disease (variable) affected (uncertain)",
     "ATP7B rs1061472 (a benign polymorphism, not a Wilson disease finding)"),
    # THE CARRIER FORM OF THE SAME ROW (final review R9 M4, 2026-10-24): the heterozygous row read "Wilson Disease (variable) carrier
    # (uncertain)" beside its own reason that the allele is a ClinVar-benign polymorphism, and the finding label of a four-gene summary
    # counted it as a Wilson carrier. The row stays a supported zero ("the genotype does not change care"), like the other rows of that class.
    ("Wilson Disease (variable) carrier (uncertain)",
     "ATP7B rs1061472 (a benign polymorphism, not a Wilson disease finding)"),
    # the same label clipped at 40 characters in a list of findings reported without a value
    ("Wilson Disease (variable) carrier\u2026", "ATP7B rs1061472 (benign polymorphism)\u2026"),
    ("Wilson Disease (variable) affected\u2026", "ATP7B rs1061472 (benign polymorphism)\u2026"),
)


#: AMERICAN ENGLISH ON EVERY PAGE (project, 2026-10-23). The engine's own wording is American; what can still arrive in British spelling is
#: text it quotes from an outside record, for instance the ClinVar condition name "Paediatric disorders" (a Genomics England panel title
#: that ClinVar carries). The page respells such words here, in its visible text only (never a tag, an attribute, a link, a script, a
#: style or a comment), over a closed list of the clinical words the ontologies spell the British way. The payload and the data tables
#: keep the record exactly as it was published. "Haemophilus" is a genus name in every English and stays.
_BRITISH_CLINICAL = (
    (re.compile(r"\b([Pp])aed(?=iatri)"), lambda m: m.group(1) + "ed"),
    (re.compile(r"\b([Hh])aem(?!ophilus)"), lambda m: m.group(1) + "em"),
    (re.compile(r"\b([Aa])naem"), lambda m: m.group(1) + "nem"),
    (re.compile(r"\b([Aa])naesth"), lambda m: m.group(1) + "nesth"),
    (re.compile(r"(?<=\w)aemi(?=a|c)"), lambda m: "emi"),
    (re.compile(r"\b([Oo])e(?=dema|soph|str(?:ogen|ous|us|adiol))"), lambda m: "E" if m.group(1) == "O" else "e"),
    (re.compile(r"\b([Ff])oet(?=al|us|i)"), lambda m: m.group(1) + "et"),
    (re.compile(r"\b([Ff])aec(?=al|es)"), lambda m: m.group(1) + "ec"),
    (re.compile(r"\b([Aa])etiolog"), lambda m: ("E" if m.group(1) == "A" else "e") + "tiolog"),
    (re.compile(r"\b([Gg])ynaec"), lambda m: m.group(1) + "ynec"),
    (re.compile(r"\b([Dd])iarrhoea\b"), lambda m: m.group(1) + "iarrhea"),
    (re.compile(r"\b([Dd])yspnoea\b"), lambda m: m.group(1) + "yspnea"),
    (re.compile(r"\b([Aa])pnoea"), lambda m: m.group(1) + "pnea"),
    (re.compile(r"\b([Cc])oeliac\b"), lambda m: m.group(1) + "eliac"),
    (re.compile(r"\b([Tt])umour"), lambda m: m.group(1) + "umor"),
)
_ANY_BRITISH = re.compile(r"[Pp]aed|[Hh]aem|[Aa]naem|[Aa]naesth|aemi[ac]|[Oo]e(?:dema|soph|str)|[Ff]oet|[Ff]aec|[Aa]etiolog|[Gg]ynaec|"
                          r"[Dd]iarrhoea|[Dd]yspnoea|[Aa]pnoea|[Cc]oeliac|[Tt]umour")
_NOT_TEXT = re.compile(r"(<script\b.*?</script>|<style\b.*?</style>|<!--.*?-->|<[^>]+>)", re.S | re.I)


def american_visible(html: str) -> str:
    """`html` with the British clinical spellings of its visible text respelled; markup, links, scripts and styles are untouched."""
    if not html or not _ANY_BRITISH.search(html):
        return html
    parts = _NOT_TEXT.split(html)
    for i in range(0, len(parts), 2):                      # the even parts are text between tags
        t = parts[i]
        if t and _ANY_BRITISH.search(t):
            for rx, rep in _BRITISH_CLINICAL:
                t = rx.sub(rep, t)
            parts[i] = t
    return "".join(parts)


#: A MODULE PATH IS NOT A SOURCE (final correction, 2026-10-23). A row's setting or assumption text can name the engine module it was read from
#: in parentheses ("... derived on labeled treatment-share assumptions (econ/exposure_semantics.PROPOSED_TEN_YEAR_P_RX)", "... re-run at 3%
#: (econ/hfe_degraaff2017.py)"): implementation, not provenance, and never in a reader's document. The parenthetical goes, from the visible
#: text only (never a tag, an attribute, a link, a script, a style or a comment); the editions' and the public pages' own scrubs run earlier.
_MODULE_PAREN = re.compile(r"\s*\((?:econ|core|risk|report|wellness|tools|data|validation|research)/[A-Za-z0-9_./]+\)")


def scrub_modules_visible(html: str) -> str:
    """`html` without the parenthesized engine-module paths in its visible text."""
    if not html or "/" not in html or not _MODULE_PAREN.search(html):
        return html
    parts = _NOT_TEXT.split(html)
    for i in range(0, len(parts), 2):
        if parts[i] and _MODULE_PAREN.search(parts[i]):
            parts[i] = _MODULE_PAREN.sub("", parts[i])
    return "".join(parts)


#: AN IDENTITY STATUS IS NOT A CONSTANT IN A READER'S DOCUMENT (final correction rehearsal, 2026-10-23: the combined economics page of HG003 and NA12878
#: printed "identity is IDENTITY_CONFLICT: the biological event this would value is not established"). The refusal sentence is built in the engine
#: from the status; the reader gets the status in words.
_IDENTITY_STATUS_WORDS = {"verified": "verified", "partial": "only partly established", "unknown": "not established",
                          "conflict": "in conflict between sources", "retired": "retired (superseded)", "unstated": "not stated"}
# the tail is optional: a clip that cuts after the state name left the raw constant on the page (R4 L3, 2026-10-24)
_EVIDENCE_STATE = re.compile(r"sequence evidence state (?:'|&#x27;|&#39;|&quot;|\")([A-Za-z0-9_]+)(?:'|&#x27;|&#39;|&quot;|\")( does not establish the genotype)?", re.I)
_IDENTITY_IS = re.compile(r"\bidentity is (?:identity_)?(verified|partial|unknown|conflict|retired|unstated)\b", re.I)


#: AN ENGINE CONSTANT IS NOT A WORD IN A READER'S DOCUMENT (external review, 2026-11-24, P2: "replace internal identifiers with reader-friendly
#: explanations"). The canonical economics section printed "EXPECTED_COST_OFFSET: not valued", an arm "individual_health", a state "INFORMATION_ONLY",
#: a restriction "LICENSE_DISABLED" and a row titled "benefit:reproductive:partner_screening". They are keys other code reads back, so the engine
#: keeps them (and so do the data attributes the parity tools read); the visible text says the same thing in words. A CLOSED table, not a pattern:
#: a new constant must be written here, in a test that scans every page for any that is not, before it reaches a reader. F_ROH (the inbreeding
#: coefficient from runs of homozygosity) and the EFO_ ontology numbers are published notation, not engine vocabulary, and are not in it.
IDENTIFIER_WORDS = {
    "EXPECTED_COST_OFFSET": "expected cost offset",
    "NPV_BENEFIT_MINUS_SPEND": "net present value (benefit minus spending)",
    "SEX_UNRESOLVED": "sex not resolved",
    "LICENSE_DISABLED": "license restriction",
    "DO_NOT_BUNDLE": "not bundled, by license",
    "EVIDENCE_QUALIFIED": "EVIDENCE-QUALIFIED",
    # the economic states with an underscore, in the form their badges already print (`economic_category_badge`)
    "TRUE_ZERO": "TRUE ZERO",
    "ACTIONABLE_BUT_UNVALUED": "ACTIONABLE BUT UNVALUED",
    "INFORMATION_ONLY": "INFORMATION ONLY",
    "DIFFERENT_BENEFICIARY": "DIFFERENT BENEFICIARY",
    "CONTEXT_CONDITIONAL": "CONTEXT CONDITIONAL",
    "NO_ECONOMIC_PATHWAY": "NO ECONOMIC PATHWAY",
    # the arms of the qualification ledger
    "individual_health": "individual health",
    "replacement_testing": "replacement testing",
    "family_cascade": "family cascade",
    # the headline's key, which the interpretation sentence of the qualified economics names in backticks, and the surfaces the personal page names when it
    # replaces their own renderers (`Surface` in `econ/qualification/qualified_surface.py`; every value of that enum is here, held by a test) (E-452)
    "evidence_qualified_total": "the evidence-qualified total",
    "pgx_findings": "pharmacogenomic findings",
    "pooled_economics": "pooled economics",
    "value_of_information": "value of information",
    "prevent_economics": "prevention economics",
    "decision_layer": "decision layer",
    "wgs_decision": "whole-genome decision",
    "personal_items": "personal items",
    "modeled_total": "modeled total",
}
#: A KEY IN BACKTICKS LOSES ITS BACKTICKS WITH ITS NAME (E-452): the interpretation sentence of the qualified economics wrote "`evidence_qualified_total` admits only ...", markdown that a page does not render
_IDENTIFIER = re.compile(r"`?\b(" + "|".join(sorted(IDENTIFIER_WORDS, key=len, reverse=True)) + r")\b`?")
#: A STATE BADGE THAT IS A REFUSAL (E-452, external review: "REFUSED" in capitals beside findings). The badge is the whole text of its tag (`<span class="econ-badge">REFUSED</span>`, a ledger cell and the
#: state beneath it), so it is replaced only as the whole text of a tag, never inside a sentence that happens to use the word. The engine keeps `REFUSED` (a status other code reads and the data
#: attributes carry); the words are the enum's own definition, "deliberately not valued, with a ground", and `tools/audit/econ_parity.py` accepts them as that state.
BADGE_WORDS = {"REFUSED": "not valued, by design"}
#: the kinds of a benefit identity ("benefit:pgx:clopidogrel"), in words
BENEFIT_KIND_WORDS = {"pgx": "pharmacogenomic decision", "prevent": "prevention", "replace": "replacement", "reproductive": "reproductive",
                      "pooled": "pooled analysis", "meta": "analysis of the analysis", "ctx": "context", "modeled": "modeled",
                      "hla": "HLA decision", "carrier": "carrier", "lab": "laboratory", "supplement": "supplement"}
_BENEFIT_ID = re.compile(r"\bbenefit:([a-z]+):([A-Za-z0-9_.*+\-]+(?::[A-Za-z0-9_.*+\-]+)*)")


#: AN IDENTIFIER IN WORDS KEEPS ITS ACRONYMS AND GENE SYMBOLS IN CAPITALS ("long_qt" -> "long QT", not "long qt"). The boundary printed "provisional finding: apoe", "prevention: ascvd primary
#: prevention" and "pooled analysis: incremental qaly" (E26, ledger E-366). Only the words of an identifier, key or constant are looked up here; the rest of a text is left as written. The table was
#: in `report/pages/economics/research_models.py`, which the public form uses; it is here so that the write boundary and the public form share one.
ACRONYMS = {w.lower(): w for w in (
    "QT", "CFTR", "FH", "PGx", "HLA", "VHA", "PRS", "CAD", "CKD", "MCAD", "PKU", "SMA", "SCID", "DMD", "G6PD", "HFE", "DPYD",
    "TPMT", "NUDT15", "CYP2C19", "CYP2D6", "CYP2C9", "SLCO1B1", "BRCA1", "BRCA2", "MODY", "ASCVD", "NMB", "QALY", "QALYs", "ICER",
    "PSA", "LDL", "DNA", "ACS", "PCI", "CEA", "US", "UK")}
#: words that are also ordinary English, capitalized only inside an identifier of more than one word ("us" alone stays "us")
ACRONYM_NEEDS_COMPANY = {"us", "uk"}
#: the kinds of identity whose last part is a gene symbol: written in lower case in the identity, in capitals everywhere else in the report
_GENE_KINDS = {"monogenic"}
_LETTER_VITAMIN = re.compile(r"\bvitamin ([a-z])(\d*)\b")


def words(identifier: str) -> str:
    """An engine identifier in words: "long_qt" -> "long QT", "cftr_partner_screening" -> "CFTR partner screening"."""
    parts = [w for w in identifier.lower().split("_") if w]
    return " ".join(ACRONYMS[w] if w in ACRONYMS and (len(parts) > 1 or w not in ACRONYM_NEEDS_COMPANY) else w
                    for w in parts)


def _part_words(part: str) -> str:
    """One part of an identity in words, leaving what is already capitalized ("HFE-mild", "HLA-B*58") as it is: an acronym or a lettered vitamin in lower case gets its capitals."""
    pieces = [w for w in part.split("_") if w]
    text = " ".join(ACRONYMS[w.lower()] if w.lower() in ACRONYMS and (len(pieces) > 1 or w.lower() not in ACRONYM_NEEDS_COMPANY) else w for w in pieces)
    return _LETTER_VITAMIN.sub(lambda m: f"vitamin {m.group(1).upper()}{m.group(2)}", text)


#: a provisional finding's identity ("provisional:gene:monogenic:apoe", "provisional:trait:wellness_trait:nutrition"): the kind, the family and the name
_PROVISIONAL_ID = re.compile(r"\bprovisional:([a-z]+):([a-z_]+):([A-Za-z0-9_.*+\-]+)")


def _provisional_in_words(m: re.Match) -> str:
    kind, family, name = m.groups()
    shown = family.replace("_", " ")
    return f"provisional finding: {name.upper() if kind == 'gene' else _part_words(name)} ({shown if kind in family else shown + ' ' + kind})"


def _identity_parts(rest: str) -> list[str]:
    """The parts of an identity: its colons separate them, except the one inside an HLA allele name ("HLA-B*58:01" is one part, not "HLA-B*58, 01")."""
    parts: list[str] = []
    for part in rest.split(":"):
        if parts and part.isdigit() and re.search(r"\*\d+$", parts[-1]):
            parts[-1] += ":" + part
        else:
            parts.append(part)
    return parts


def _benefit_in_words(m: re.Match) -> str:
    kind, rest = m.group(1), m.group(2)
    parts = _identity_parts(rest)
    shown = [part.upper() if kind in _GENE_KINDS and i == len(parts) - 1 else _part_words(part) for i, part in enumerate(parts)]
    return f"{BENEFIT_KIND_WORDS.get(kind, kind)}: " + ", ".join(shown)


def _word(m: re.Match, text: str) -> str:
    """The words of one constant; a lower-case phrase opening a sentence or a cell keeps its capital."""
    w = IDENTIFIER_WORDS[m.group(1)]
    before = text[:m.start()].rstrip()
    if w[:1].islower() and (not before or before.endswith((".", "!", "?"))):
        return w[:1].upper() + w[1:]
    return w


def identifiers_in_words(html: str) -> str:
    """`html` with the engine constants of its visible text in reader words; markup, links, scripts, styles and attributes are untouched."""
    if not html or not (_IDENTIFIER.search(html) or "benefit:" in html or "provisional:" in html or any(b in html for b in BADGE_WORDS)):
        return html
    parts = _NOT_TEXT.split(html)
    for i in range(0, len(parts), 2):                      # the even parts are text between tags
        t = parts[i]
        if t:
            badge = BADGE_WORDS.get(t.strip())
            if badge is not None:
                parts[i] = t.replace(t.strip(), badge[:1].upper() + badge[1:])
                continue
            t = _IDENTIFIER.sub(lambda m, t=t: _word(m, t), t)
            if "benefit:" in t:
                t = _BENEFIT_ID.sub(_benefit_in_words, t)
            if "provisional:" in t:
                t = _PROVISIONAL_ID.sub(_provisional_in_words, t)
            parts[i] = t
    return "".join(parts)


def cut_at_word(text: str, n: int) -> str:
    """`text` cut to at most `n` characters at a word boundary, with an ellipsis when anything was dropped (E-04: verdict strings were cut mid-word,
    "...the model measured no effe"). An open parenthesis is closed by the cut, never left hanging."""
    t = " ".join(str(text or "").split())
    if len(t) <= n:
        return t
    head = t[:n]
    head = head.rsplit(" ", 1)[0] if " " in head and t[n] != " " else head
    head = head.rstrip(" ,;:-")
    if head.count("(") > head.count(")"):
        head = head.rsplit("(", 1)[0].rstrip(" ,;:-")
    return head + "\u2026"


#: a parenthesized code reference in a reason ("each with its own id (`pgx_pathways.SECONDARY_DECISIONS`)"): a module and a constant, not a reader's
#: words (E-12, 2026-12-02: raw internal identifiers in the report)
_CODE_REFERENCE = re.compile(r"\s*\(`[a-z_][a-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*)+`\)")


def reader_text(html: str) -> str:
    """The finished page with reader wording in place of engine vocabulary, its boxes that scroll sideways reachable by keyboard, and a main
    landmark when it has none (`report/accessibility.py`)."""
    if not html:
        return html
    # the opening "Identity" of a sentence keeps its capital (R4 L3, 2026-10-24)
    html = _IDENTITY_IS.sub(lambda m: m.group(0)[:len("identity is ")] + _IDENTITY_STATUS_WORDS[m.group(1).lower()], html)
    html = _CODE_REFERENCE.sub("", html)
    html = re.sub(r"\bevery 1 years\b", "every year", html)          # a strategy name built from its interval ("colonoscopy every 1 years")
    html = _EVIDENCE_STATE.sub(lambda m: f"sequence evidence ({m.group(1).replace('_', ' ').lower()})" + (m.group(2) or ""), html)
    for a0, b0 in PHRASES:
        # AN ESCAPED APOSTROPHE IS THE SAME PHRASE (full public run, 2026-11-17): a renderer that escapes quotes writes "panel&#x27;s",
        # which the phrase "panel's" never matched, so only the phrases without an apostrophe applied and left half a sentence
        for q in ("'", "&#x27;", "&#39;") if "'" in a0 else ("'",):
            a, b = a0.replace("'", q), b0.replace("'", q)
            if a in html:
                html = html.replace(a, b)
            # THE SAME PHRASE OPENING A SENTENCE (presentation fix, 2026-10-22): a reason printed as a sentence is capitalized before it
            # reaches this boundary ("In the monetization discovery queue"), and the replacement is case-sensitive
            A = a[:1].upper() + a[1:]
            if A != a and A in html:
                html = html.replace(A, b[:1].upper() + b[1:])
    html = _STATE_SUFFIX.sub(
        lambda m: f" ({STATE_WORDS.get(m.group(1), m.group(1).replace('_', ' '))})",
        html)
    for a, b in AFTER:
        if a in html:
            html = html.replace(a, b)
    return heading_levels(main_landmark(focusable_scrollers(american_visible(scrub_modules_visible(identifiers_in_words(html))))))
