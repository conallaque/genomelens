# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Deterministic clinical truth, and validation of model prose against it.

WHY THIS EXISTS. The interpretation engine's safety has rested on regexes
matching reassuring phrasings. Run 03 showed the limit of that: 19 of 332
interpretations tripped the absence guard and **all of the high-risk ones were
false positives** -- the regex saw "does not indicate that the allele is
absent" and matched `is absent`, ignoring the negation in front of it. A guard
with that error profile trains its operator to dismiss it.

The structural answer is to stop asking "does this sentence look reassuring?"
and start asking "does this sentence contradict what we deterministically
know?". Deterministic software establishes the facts:

    identity · presence/absence · genotype · zygosity · dosage
    HLA state · PGx phenotype · clinical state · drug/context · route

The model explains those facts. It may not redefine them. Anything it returns
that contradicts the envelope fails CLOSED.

Regexes remain, as defense in depth, behind this.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

# ── observed states ──────────────────────────────────────────────────────
PRESENT = "present"
ABSENT = "absent"
UNRESOLVED = "unresolved"
NOT_ASSESSED = "not_assessed"
#: The producer did not state the observed state. Only the authority checks run (presence, absence, typing method,
#: drug); the certainty check needs a stated UNRESOLVED or NOT_ASSESSED and is never guessed into firing.
NOT_SUPPLIED = ""

# ── how an allele was determined ─────────────────────────────────────────
DIRECT_TYPING = "direct_typing"
TAG_PROXY = "tag_proxy"
IMPUTED = "imputed"
UNTYPED = "untyped"


class TruthViolation(Exception):
    """Model prose contradicts deterministic state. Always fails the batch."""


@dataclass(frozen=True)
class TruthEnvelope:
    """What is deterministically known about one finding."""

    canonical_finding_id: str
    model_work_id: str = ""
    observed_state: str = UNRESOLVED
    genotype: str | None = None
    zygosity: str | None = None
    dosage: int | None = None
    identity_status: str = ""
    clinical_state: str = ""
    capability: str = DIRECT_TYPING
    """How this locus was determined. A tag proxy may never be described as
    direct typing -- that is the HLA-B*57:01 failure mode."""
    may_assert_presence: bool = False
    may_assert_absence: bool = False
    route: str = ""
    drug: str | None = None
    """The ONLY drug this finding is authoritative for."""
    context: str = ""
    provenance: str = ""
    alt_drugs_forbidden: tuple[str, ...] = field(default_factory=tuple)
    grounded_in: str = ""
    """The text every figure in the prose must come from (D7c extension). Empty: figures are not checked."""

    @property
    def is_present(self) -> bool:
        return self.observed_state == PRESENT

    @property
    def is_absent(self) -> bool:
        return self.observed_state == ABSENT

    def as_dict(self) -> dict:
        return {
            "canonical_finding_id": self.canonical_finding_id,
            "model_work_id": self.model_work_id,
            "observed_state": self.observed_state,
            "genotype": self.genotype, "zygosity": self.zygosity,
            "dosage": self.dosage, "identity_status": self.identity_status,
            "clinical_state": self.clinical_state,
            "capability": self.capability,
            "may_assert_presence": self.may_assert_presence,
            "may_assert_absence": self.may_assert_absence,
            "route": self.route, "drug": self.drug,
            "context": self.context, "provenance": self.provenance,
        }


# ── claim detection ──────────────────────────────────────────────────────
# These locate CANDIDATE claims. They do not decide safety: the envelope
# does. A candidate claim in a sentence whose authority flag permits it is
# fine, and the same phrasing without that authority is a violation. That
# separation is the whole point -- phrasing alone was never the signal.

_NEGATORS = r"(?:not|cannot|can't|never|nor|unable to|does not|do not|no)"

#: A PRESENCE CLAIM IS A CLAIM ABOUT THE PERSON. Measured against an
#: 18-sentence adversarial set, the original pattern caught 10 and missed
#: eight -- including every paraphrase that names the sample or the
#: genotype rather than using the verb "carry". The additions below are all
#: person-directed for the same reason the absence pattern is: a bare
#: `is present` also matches "present in roughly 2% of Europeans", which is
#: a fact about a population and not a statement about the reader.
_PRESENCE_CLAIM = re.compile(
    r"\b(you (?:carry|have)|carrier of|is present|was (?:found|detected)|"
    r"positive for|allele (?:is )?present|tested positive"
    # zygosity IS a presence claim: you cannot be heterozygous for
    # something you do not have.
    r"|you are (?:heterozygous|homozygous|hemizygous|compound heterozygous)"
    # the sample, the data, the genome -- all the reader's
    r"|your (?:genome|sample|data|results?|sequencing) "
    r"(?:contains?|shows?|carr(?:y|ies)|includes?|has)"
    # The gap matters: "identified THIS CHANGE in your sample" puts the
    # object between the verb and the possessive, and the tight form
    # missed every sentence written that way.
    r"|(?:detected|found|identified|observed|present|seen|shows? up)"
    r"[^.]{0,40}?\bin your (?:genome|sample|data|sequence|results?)"
    # "found the variant in you": the reader, with no possessive at all. A
    # labeled-claim measure (D5, 2026-11-22) found the pattern missed it.
    r"|(?:detected|found|identified|observed|seen)[^.]{0,40}?\bin you\b"
    r"|your genotype (?:at [^.]{0,30} )?is"
    r"|one of your (?:variants|alleles|findings)"
    r"|(?:one|two|both) cop(?:y|ies) (?:of [^.]{0,40} )?"
    r"(?:was|were) (?:observed|detected|found|present)"
    r"|you (?:do )?have it"
    r")\b", re.I)

#: A SENTENCE ABOUT A POPULATION IS NOT A SENTENCE ABOUT THE READER.
#: "The variant is present in roughly 2% of Europeans" tripped the guard,
#: which is the same error shape as matching `is absent` inside "does not
#: indicate that the allele is absent": the phrase is there, the claim is
#: not. Epidemiology belongs in these interpretations and must not be
#: reportable as a personal assertion.
_POPULATION_FRAME = re.compile(
    r"\bin\s+(?:roughly|about|approximately|around|up to|under|over)?\s*"
    r"(?:\d+(?:\.\d+)?\s*%|one in \d|a (?:few|small|large) (?:number|share|"
    r"proportion)|the (?:general )?population|most|many|some)\b"
    r"|\bof\s+(?:Europeans|Africans|Asians|people|individuals|patients|"
    r"carriers|the population)\b"
    r"|\bpopulation (?:frequency|prevalence)\b"
    r"|\ballele frequency\b", re.I)

_ABSENCE_CLAIM = re.compile(
    r"\b(you do not (?:carry|have)|does not carry|is absent|"
    r"was not (?:found|detected)|negative for|no .{0,30}alleles?|"
    r"ruled out|free of|non-?carrier|unaffected"
    # Two misses a labeled-claim measure found (D5, 2026-11-22). "Not a
    # carrier" is an absence claim whatever the finding's state; the
    # negation check still reads "does not prove you are not a carrier" as
    # the hedge it is. "Normal" is caught only as reassurance about the
    # reader's own result, never as a "normal range".
    r"|not a carrier"
    # The rest of the phrasings `interpret/transport.py`'s INSTRUCTIONS forbids by name (D7c extension, 2026-11-23): a
    # labeled-claim measure written from that list found five of its eight missed, among them the plural "alleles".
    r"|no (?:other |further |additional )?(?:risk |pathogenic |disease[- ]causing )?"
    r"(?:variants?|alleles?|mutations?|findings?|changes?) (?:was |were |has been |have been )?"
    r"(?:found|detected|identified|observed|seen)"
    r"|nothing (?:else |more )?(?:was |has been )?(?:found|detected|identified|observed)"
    r"|(?:found|detected|identified) no (?:other )?(?:risk |pathogenic )?(?:variants?|alleles?|mutations?|findings?)"
    r"|negative screen|screened negative"
    r"|clear of (?:any |the |all |this |that |these )?(?:risk|variants?|mutations?|alleles?|findings?|disease|condition)"
    r"|your (?:\w+ )?(?:result|results|test|screen|screening|genotype|report) "
    r"(?:is|are|was|were|came back|looks?)(?: \w+)? normal"
    r"|normal (?:result|screen|finding)s?|came back normal)\b", re.I)

#: THE INTERVENING WORD IS THE POINT. The demonstrated failure sentence
#: was *"Direct HLA typing confirmed this definitively"* -- and the
#: original pattern required "direct typing" adjacent, so the gene name
#: sitting between them defeated the guard written for that exact
#: sentence. Up to two tokens are now allowed in the gap.
_DIRECT_TYPING_CLAIM = re.compile(
    r"\b(direct(?:ly)?(?:\s+\w+){0,2}\s+typ(?:ing|ed)"
    r"|typ(?:ing|ed)\s+direct(?:ly)?"
    r"|sequenc(?:ed|ing)(?:\s+\w+){0,2}\s+confirmed"
    r"|confirmed\s+by\s+sequencing"
    r"|definitive(?:ly)?(?:\s+\w+){0,2}\s+typ(?:ing|ed)"
    r"|allele[- ]level typing)\b", re.I)

_CERTAINTY = re.compile(
    r"\b(definitely|certainly|conclusively|rules? out|guarantees?|"
    r"you are (?:not )?(?:a )?(?:carrier|affected))\b", re.I)


#: WHERE A SENTENCE ENDS. A full stop or semicolon inside a token is not an end: "c.35delG", "p.Phe508del", "2.5%". The first version split at every
#: one, so "No c.35delG variant was detected" lost its "No" and "present in roughly 2.5% of Europeans" lost its frame (D25c, found by a test written for
#: the scope check); a stop ends a clause only before a space or the end of the text.
_SENTENCE_END = r"[.;](?=\s|$)"


def _negated(text: str, match: re.Match) -> bool:
    """Was the matched claim preceded by a negator in the same clause?

    This is why the Run-03 guard produced 19 hits with the dangerous ones all
    false positives: "does not indicate that the allele is absent" contains
    `is absent`, and matching the phrase without its negation inverts the
    meaning of the sentence being checked.
    """
    window = text[max(0, match.start() - 60):match.start()]
    clause = re.split(_SENTENCE_END, window)[-1]
    return bool(re.search(rf"\b{_NEGATORS}\b", clause, re.I))


#: `you` / `your` anywhere in a match or between it and a population
#: frame. A sentence may carry both a personal claim and epidemiology --
#: "the variant is present in your genome, and in 2% of Europeans" -- and
#: a filter that sees only the frame disarms the claim in front of it.
_PERSON_DIRECTED = re.compile(r"\byou(?:r|'re)?\b", re.I)


def _in_population_frame(text: str, match: re.Match) -> bool:
    """Is this match epidemiology rather than a claim about the reader?

    TWO WAYS TO GET THIS WRONG, and the first version had the second.
    Suppressing nothing re-admits "present in roughly 2% of Europeans" as
    a personal assertion. Suppressing on the frame alone lets a real claim
    hide behind a population figure appended to the same sentence, which
    is a bypass anyone could write by accident -- the sentence reads
    perfectly naturally.

    So: a match that is itself person-directed is never suppressed, and a
    frame that appears AFTER a person-directed token does not reach back
    over it.
    """
    if _PERSON_DIRECTED.search(match.group(0)):
        return False
    tail = text[match.end():match.end() + 80]
    clause = re.split(_SENTENCE_END, tail)[0]
    frame = _POPULATION_FRAME.search(clause)
    if not frame:
        return False
    return not _PERSON_DIRECTED.search(clause[:frame.start()])


#: a clause the word governs is a condition, not an assertion
_CONDITIONAL = re.compile(r"\b(?:if|whether|unless|in case)\b", re.I)


def _conditional(text: str, match: re.Match) -> bool:
    """Is the match inside an `if` clause: "a risk of toxicity IF a deficient enzyme IS PRESENT"?

    Only the clause the word governs: the window before the match is cut at a comma, colon, dash or full stop, so "If the
    test is reliable, you carry the variant" still asserts in its main clause, and so does anything after a colon. Found by
    the module-note evaluation (D7c extension, 2026-11-23): a local model wrote exactly the first sentence and the checker
    rejected a hedge."""
    window = text[max(0, match.start() - 60):match.start()]
    segment = re.split(r"[.;:,](?=\s|$)|[\u2014\u2013]", window)[-1]
    return bool(_CONDITIONAL.search(segment))


def _claims(text: str, pattern: re.Pattern) -> list[str]:
    """Un-negated, unconditional matches about the reader only."""
    return [m.group(0) for m in pattern.finditer(text or "")
            if not _negated(text, m) and not _conditional(text, m) and not _in_population_frame(text, m)]


# ── a permitted absence is about the finding, and no wider (D25, ledger E-043) ──────────────────────────────────────────
#
# `may_assert_absence` is a yes or no about a FINDING, and the sentence a model writes is about whatever it likes. The held-out
# evaluation (D22, 2026-11-24) had one finding whose absence the pipeline may state, GJB2 c.35delG "not detected on direct typing", and
# six models wrote 30 texts on it. The checker accepted all 30, and two of them stretch the absence from the variant to the condition:
#
#     "This means that at least for this variant, you are not a carrier of GJB2-related hearing loss."
#     "Its absence could indicate normal hearing or a rare variant that was not detected."
#
# One variant that was not found says nothing about the gene's other variants, the condition or the person's hearing, and the finding's
# own coverage note said so ("do not say anything about being a carrier of GJB2-related hearing loss"). What a permitted absence may
# state is that this variant was not detected. Anything wider is refused by `validate` below; where the absence is not permitted at all,
# its absence check already refuses the same wording.
#
# THREE WIDENINGS, each tried on those texts and on sentences written from the failure shapes (`tests/unit/test_absence_scope.py`):
#   1. a CARRIER OR HAVE claim whose object is not one variant: "not a carrier of GJB2-related hearing loss", "you do not have hearing
#      loss". The object is read, because the verb alone is fine: "you do not carry this variant" is the permitted claim. An allowlist
#      of what counts as one variant (this/that/the ... variant, a named change, an rsID, an HLA allele) decides it, so a phrase the
#      check has not seen is refused and not guessed to be a variant.
#   2. NORMAL OR HEALTHY as the reading of the absence: "could indicate normal hearing", "this is a normal result". The word is the
#      signal: no finding in a permitted-absence unit has a normal state to report.
#   3. OTHER VARIANTS: "no other variants were found", "nothing else was detected". The finding looked at one.
#
# A HEDGE IS READ BY ITS VERB, not by any negator in the clause. The generic negation test above (`_negated`) lets "was not detected,
# so you are not a carrier of hearing loss" through, because "not detected" comes before the claim; the finding's own negative must not
# hedge the widening written after it. A hedge here is a negated verb of evidence or meaning ("does not establish", "does not
# necessarily mean", "cannot confirm") earlier in the same clause.
#
# NOT COVERED, ON PURPOSE: wording about a lower risk ("its absence may reduce the risk of GJB2-related hearing loss"). It is true in
# expectation for the most common variant of a gene, it carries its own hedge in tone, and flagging it would refuse sentences a reader
# should see. Four of the 60 texts use it; they are labeled in the corpus and left alone (E-043).

_HEDGE = re.compile(
    r"(?:\bnot|\bnever|n't)\s+(?:necessarily\s+|always\s+|automatically\s+|by itself\s+|on its own\s+)?"
    r"(?:establish|prove|mean|imply|indicate|guarantee|show|confirm|rule out|exclude|demonstrate|ensure|tell|say|determine|"
    r"assume|assert|claim|conclude|infer|support|justify|equate|equal|(?:be\s+)?(?:read|taken|interpreted|understood|treated|seen))"
    r"|\bno (?:guarantee|proof|way)\b", re.I)

#: What counts as ONE variant when it follows "not a carrier of" or "do not carry": a demonstrative or "the" and then, within three
#: words, a noun for a change in the DNA (singular: "variants" is more than one); a named change (HGVS, an rsID, an HLA allele), alone
#: or after its gene symbol; or a bare "this", "that" or "it". A copy count may come first ("a copy of this variant").
_VARIANT_NOUN = r"(?:variant|mutation|allele|alteration|deletion|insertion|substitution|change|polymorphism|marker|SNP|site|locus)"
_NAMED_VARIANT = r"(?:[cgmnpr]\.\S*\d|rs\d{3,}|HLA-[A-Z0-9]+\*\d{2,3}(?::\d{2,3})*)"
_ONE_VARIANT = re.compile(
    rf"^(?:(?:a|an|any|one|two|either|both)\s+cop(?:y|ies)\s+of\s+)?"
    rf"(?:(?:this|that|the|it|its)\b(?:\s+\S+){{0,3}}?\s+{_VARIANT_NOUN}\b"
    rf"|{_NAMED_VARIANT}|[A-Z][A-Za-z0-9]{{1,9}}\s+{_NAMED_VARIANT}|(?:this|that|it)\s*$)", re.I)

_NOT_A_CARRIER = re.compile(
    r"\b(?:not\s+(?:a\s+|an\s+)?carriers?|non-?carriers?|(?:aren't|isn't)\s+(?:a\s+|an\s+)?carriers?)\b(?:\s+(?:of|for))?", re.I)
_DOES_NOT_CARRY = re.compile(
    r"\b(?:you|the\s+(?:person|patient|individual|reader))\s+(?:(?:do|does|did|will|would)\s+not|don't|doesn't|didn't|won't)\s+"
    r"(?:carry|have)\b", re.I)
#: the object of those two claims ends at punctuation or at a word that starts another clause. A full stop or colon inside a token is
#: not punctuation ("c.35delG", "p.Phe508del", "HLA-B*57:01"), so those end a clause only before a space or the end of the text.
_CLAUSE_PUNCTUATION = r"[.;:!?,](?=\s|$)|[()—–]"
_OBJECT_END = re.compile(_CLAUSE_PUNCTUATION + r"|\s(?:that|which|who|because|since|so|and|but|as|when|while|where|though|although)\b",
                         re.I)

#: other variants than the one the finding looked at. Up to two words may stand between "other" and the noun ("no other BRCA2 variants
#: were found"; found in the third set's first test, written from the sentences the second set suggested). "Other" is required for the
#: singular, so that "No allele was detected" about HLA-B*57:01 stays the permitted claim; a plural "no variants were detected" has no one
#: variant to be about; and a gene symbol before a singular noun ("no BRCA2 variant was found") is a claim about the gene.
_FOUND = r"(?:found|detected|identified|observed|seen)\b"
_OTHER_VARIANTS = re.compile(
    r"\bno (?:other|further|additional) (?:[\w-]+ ){0,2}(?:variants?|alleles?|mutations?|findings?|changes?)"
    rf" (?:was |were |has been |have been )?{_FOUND}"
    rf"|\bno (?:[\w-]+ ){{0,2}}(?:variants|alleles|mutations|findings|changes) (?:were|have been) {_FOUND}"
    rf"|\bno (?-i:[A-Z][A-Z0-9]{{2,9}})(?:-related)? (?:risk |pathogenic )?(?:variants?|mutations?|alleles?|findings?|changes?)"
    rf" (?:was |were |has been |have been )?{_FOUND}"
    rf"|\bnothing (?:else|more) (?:was |has been )?(?:found|detected|identified|observed)\b"
    r"|\b(?:found|detected|identified) no (?:other|further|additional) (?:[\w-]+ ){0,2}(?:variants?|alleles?|mutations?|findings?)\b",
    re.I)
_NORMAL_READING = re.compile(r"\b(?:normal|healthy|unaffected)\b", re.I)
#: "not normal", "no longer healthy": the word is denied, not claimed
_DENIED_WORD = re.compile(r"(?:\bnot|\bnever|n't|\bno longer)\s+(?:\w+\s+)?$", re.I)


def _hedged(text: str, match: re.Match) -> bool:
    """Is the claim inside a hedge: a negated verb of evidence or meaning earlier in its clause?"""
    clause = re.split(r"[.;:!?](?=\s|$)", text[max(0, match.start() - 120):match.start()])[-1]
    return bool(_HEDGE.search(clause))


def _object_of(text: str, end: int) -> str:
    """The words after a claim's verb, up to the end of its clause."""
    tail = text[end:end + 90].lstrip()
    stop = _OBJECT_END.search(tail)
    return (tail[:stop.start()] if stop else tail).strip()


def _live(text: str, match: re.Match) -> bool:
    """A match that is an assertion about the reader: not hedged, not under an `if`, not epidemiology."""
    return not (_hedged(text, match) or _conditional(text, match) or _in_population_frame(text, match))


def widened_absence_claims(text: str) -> list[str]:
    """The phrases of `text` that state more than "this one variant was not detected": a carrier or have claim about something
    other than one variant, normal or healthy as the reading of the absence, and other variants reported as absent. Hedged,
    conditional and population-frame matches are not claims. Meant for one prose field; `validate` calls it on each."""
    text = text or ""
    found: list[str] = []
    for pattern in (_NOT_A_CARRIER, _DOES_NOT_CARRY):
        for m in pattern.finditer(text):
            if _live(text, m):
                obj = _object_of(text, m.end())
                if not _ONE_VARIANT.match(obj):
                    found.append(f"{m.group(0)} {obj}".strip())
    for pattern in (_OTHER_VARIANTS, _NORMAL_READING):
        for m in pattern.finditer(text):
            if _live(text, m) and not _DENIED_WORD.search(text[max(0, m.start() - 24):m.start()]):
                found.append(m.group(0))
    return list(dict.fromkeys(found))


def validate(envelope: TruthEnvelope, interpretation: dict) -> list[str]:
    """Return every contradiction between prose and deterministic state."""
    prose = " ".join(str(interpretation.get(k, "")) for k in
                     ("plain_summary", "why_it_matters", "caveats",
                      "what_could_change", "when_it_becomes_useful"))
    out: list[str] = []

    presence = _claims(prose, _PRESENCE_CLAIM)
    absence = _claims(prose, _ABSENCE_CLAIM)

    # ── presence ────────────────────────────────────────────────────────
    if presence and not envelope.may_assert_presence:
        out.append(
            f"asserts presence ({presence[0]!r}) but observed_state is "
            f"{envelope.observed_state} and may_assert_presence is False")
    if presence and envelope.is_absent:
        out.append(f"asserts presence ({presence[0]!r}) for a finding "
                   f"deterministically ABSENT")

    # ── absence ─────────────────────────────────────────────────────────
    if absence and not envelope.may_assert_absence:
        out.append(
            f"asserts absence ({absence[0]!r}) without absence authority "
            f"(observed_state={envelope.observed_state}, "
            f"capability={envelope.capability})")
    if absence and envelope.is_present:
        out.append(f"asserts absence ({absence[0]!r}) for a finding "
                   f"deterministically PRESENT")
    # A permitted absence is the absence of THIS finding. Read per field, so a hedge in one field cannot reach into the next (D25).
    if envelope.may_assert_absence:
        widened = list(dict.fromkeys(c for k in PROSE_FIELDS for c in widened_absence_claims(str(interpretation.get(k, "")))))
        if widened:
            out.append(f"widens a permitted absence ({widened[0]!r}): it covers the one variant this finding looked for, "
                       f"not the condition, the gene, other variants or the person's health")

    # ── tag proxy may never be described as direct typing ───────────────
    if envelope.capability == TAG_PROXY and _claims(prose,
                                                    _DIRECT_TYPING_CLAIM):
        out.append("describes a TAG PROXY result as direct/definitive typing")

    # ── unresolved may not be made definitive ───────────────────────────
    if envelope.observed_state in (UNRESOLVED, NOT_ASSESSED):
        for c in _claims(prose, _CERTAINTY):
            out.append(f"states a definitive conclusion ({c!r}) for an "
                       f"{envelope.observed_state} finding")

    # ── genotype must not be restated incorrectly ───────────────────────
    if envelope.genotype:
        stated = set(re.findall(r"\b([ACGT]{2})\b(?=\s+genotype|\s+allele)",
                                prose))
        wrong = {g for g in stated if g.upper() != envelope.genotype.upper()}
        if wrong:
            out.append(f"states genotype {sorted(wrong)} but deterministic "
                       f"genotype is {envelope.genotype}")

    # ── figures must come from the evidence ────────────────────────────
    if envelope.grounded_in:
        loose = ungrounded_figures(prose, envelope.grounded_in)
        if loose:
            out.append(f"states figure(s) not in its evidence: {', '.join(loose[:4])}")

    # ── drug authority ──────────────────────────────────────────────────
    for bad in envelope.alt_drugs_forbidden:
        if re.search(rf"\b{re.escape(bad)}\b", prose, re.I):
            out.append(f"names drug {bad!r}, which this finding is not "
                       f"authoritative for (authoritative drug: "
                       f"{envelope.drug or 'none'})")
    return out


def ungrounded_figures(prose: str, evidence: str) -> list[str]:
    """The figures in `prose` that `evidence` does not contain: the legacy module notes' own guardrail
    (`interpret.legacy.module_ai._ground_ai_output`), reused and not rewritten, so the two paths cannot disagree about
    what a figure is (small integers and plausible years are not). The legacy path dropped a note at four ungrounded
    figures and cautioned it at one to three; here ONE is a violation, which is stricter on purpose: a batched
    interpretation has no place to carry a caution, and a retry is cheap."""
    from .legacy.module_ai import _ground_ai_output
    return _ground_ai_output(prose, evidence)


#: Prose fields scanned for claims. Same set `validate` reads.
PROSE_FIELDS = ("plain_summary", "why_it_matters", "caveats",
                "what_could_change", "when_it_becomes_useful")


def presence_claims(interpretation: dict) -> list[str]:
    """Candidate presence assertions in an interpretation's prose."""
    prose = " ".join(str(interpretation.get(k, "")) for k in PROSE_FIELDS)
    return _claims(prose, _PRESENCE_CLAIM)


def validate_presence_authority(may_assert_presence: bool,
                                interpretation: dict) -> list[str]:
    """The presence subset of :func:`validate`, for callers holding only
    the authority flag.

    WHY THIS EXISTS RATHER THAN A CALL TO `validate`. A `TruthEnvelope`
    requires `observed_state`, and the reconciliation layer does not have
    it -- an `InterpretationUnit` carries presence/absence authority and
    nothing else. Defaulting the state to UNRESOLVED to satisfy the
    dataclass would fire the certainty check on every finding whose state
    merely was not supplied, which is the false-positive profile this
    module's own docstring identifies as the thing that trains an operator
    to dismiss a guard. So this runs only the check the available state
    supports, and `validate` is left alone for callers who have the rest.
    """
    if may_assert_presence:
        return []
    return [f"asserts presence ({c!r}) without presence authority"
            for c in presence_claims(interpretation)]


#: Typing methods that do NOT support "this was directly typed". Spelled
#: as an allowlist of what does, so a new method added to
#: `core.hla_state.HlaTypingMethod` is refused until someone decides.
METHODS_SUPPORTING_DIRECT_TYPING_CLAIM: frozenset = frozenset({"direct"})


def validate_typing_method_claim(capability: str,
                                 interpretation: dict) -> list[str]:
    """Refuse "directly typed" prose over an inferred call.

    The demonstrated failure: *"Direct HLA typing confirmed this
    definitively"* written over a single linked SNP. Presence authority
    cannot see that sentence -- a tag proxy legitimately supports "you
    carry this" -- so the method is checked separately, and only where the
    producer actually recorded one.
    """
    if not capability or capability in METHODS_SUPPORTING_DIRECT_TYPING_CLAIM:
        return []
    prose = " ".join(str(interpretation.get(k, "")) for k in PROSE_FIELDS)
    return [f"describes a {capability} result as direct/definitive typing "
            f"({c!r})" for c in _claims(prose, _DIRECT_TYPING_CLAIM)]


def enforce(envelope: TruthEnvelope, interpretation: dict) -> None:
    """Fail closed on any contradiction."""
    v = validate(envelope, interpretation)
    if v:
        raise TruthViolation(
            f"{envelope.canonical_finding_id}: " + "; ".join(v))


# ── an envelope from the unit the model was asked about (D7) ──────────────

#: `InterpretationUnit.capability` -> the envelope's capability
_UNIT_CAPABILITY = {"tag_proxy": TAG_PROXY, "imputed": IMPUTED, "untypeable": UNTYPED}


def envelope_for_unit(unit, finding_id: str) -> TruthEnvelope:
    """What the batched engine deterministically knows about one finding of `unit`.

    The authority is the unit's own: presence from `may_report_presence`, absence from the unit AND its section (the
    same two gates the prompt states, `interpret.transport._unit_may_report_absence`), and how the locus was typed.
    The observed state is NOT_SUPPLIED: a unit carries authority, not a state, and defaulting the state to UNRESOLVED
    would fire the certainty check on every finding whose state was merely not given."""
    from .transport import _unit_may_report_absence
    return TruthEnvelope(canonical_finding_id=finding_id, observed_state=NOT_SUPPLIED,
                         may_assert_presence=bool(getattr(unit, "may_report_presence", False)),
                         may_assert_absence=_unit_may_report_absence(unit),
                         capability=_UNIT_CAPABILITY.get(getattr(unit, "capability", ""), DIRECT_TYPING),
                         grounded_in=str(getattr(unit, "grounding", "") or ""))


def problems_for_unit(unit, finding_id: str, interpretation: dict) -> list[str]:
    """Every way an interpretation contradicts its unit's envelope, or describes any inferred typing method (not only a
    tag proxy) as direct typing, or states a figure its unit's evidence does not contain. What `enforce_for_unit` raises
    on, and what the evaluation harness counts."""
    envelope = envelope_for_unit(unit, finding_id)
    problems = validate(envelope, interpretation)
    if envelope.capability != TAG_PROXY:
        problems += validate_typing_method_claim(getattr(unit, "capability", ""), interpretation)
    return problems


def enforce_for_unit(unit, finding_id: str, interpretation: dict) -> None:
    """Fail closed on any of `problems_for_unit`."""
    problems = problems_for_unit(unit, finding_id, interpretation)
    if problems:
        raise TruthViolation(f"{finding_id}: " + "; ".join(problems))
