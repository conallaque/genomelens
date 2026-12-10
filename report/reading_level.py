# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reading level of English text, as an estimate: Flesch-Kincaid grade, Flesch reading ease and plain counts (D12,
2026-11-23).

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

Layer: report tooling. It reads text (or a page's HTML) and returns numbers; it writes nothing and imports nothing from
the engine. It exists so a page written for a reader with no genetics background can state a target and a test can hold
it, instead of a reviewer's impression.

WHAT THE NUMBERS ARE. Flesch-Kincaid grade is the US school grade a reader needs to follow the text:
0.39 x (words per sentence) + 11.8 x (syllables per word) - 15.59. Flesch reading ease is
206.835 - 1.015 x (words per sentence) - 84.6 x (syllables per word); 60 to 70 reads as plain English. Both come from word
and sentence lengths only. They do not know whether a word is a hard one for the reader (a short word can be a stranger),
so they are a floor on difficulty, never a proof of clarity. The syllable count is a rule of thumb: it is right for most
English words and off by one for some (names, "area", "science"), which moves a page's grade by a few tenths at most.
Treat a difference under half a grade as noise.

HOW TEXT IS COUNTED.
  - A sentence ends at . ! or ? followed by a space and a capital letter or digit. A page's headings, list items,
    table cells and buttons are counted as sentences of their own (each block ends one), because that is how a reader
    meets them, and a heading with no period would otherwise run into the next paragraph and inflate the score.
  - A word is a run of letters, with an inner apostrophe kept ("don't"). Numbers are not words and have no syllables;
    they are left out of the word count, so a page of figures is not made to look easy.
  - HTML is reduced to the text a reader sees: script, style and comments are dropped, entities are decoded.

TARGETS for a page meant for a reader with no genetics background (`TARGETS`): grade 8 or lower, reading ease 60 or
higher, an average sentence of 16 words or fewer, no sentence of more than 28 words. They are the ones D12's start-here
page holds in a test.
"""
from __future__ import annotations

import html as _html
import re
from dataclasses import asdict, dataclass

#: what a page for a reader with no genetics background should meet
TARGETS = {"grade_max": 8.0, "ease_min": 60.0, "avg_sentence_words_max": 16.0, "longest_sentence_words_max": 28}

_WORD = re.compile(r"[A-Za-z]+(?:['’][A-Za-z]+)?")
_SENTENCE_END = re.compile(r"(?<=[.!?])\s+(?=[A-Z0-9“\"(\[])")
_BLOCK_CLOSE = re.compile(r"</(?:p|li|h[1-6]|td|th|tr|div|section|header|footer|figcaption|dt|dd|summary|button"
                          r"|blockquote|caption|nav|ul|ol|table|details|article|main)\s*>|<br\s*/?>", re.I)
_DROP = re.compile(r"<(script|style|svg|noscript)\b.*?</\1\s*>|<!--.*?-->", re.I | re.S)
_TAG = re.compile(r"<[^>]+>")
_VOWEL_GROUP = re.compile(r"[aeiouy]+")


def syllables(word: str) -> int:
    """A rule-of-thumb syllable count (at least one): vowel groups, less a silent final e, with -le and -ed handled."""
    w = re.sub(r"[^a-z]", "", word.lower())
    if not w:
        return 0
    if len(w) <= 3:
        return 1
    count = len(_VOWEL_GROUP.findall(w))
    if w.endswith("e") and not w.endswith(("le", "ee", "ie", "ye")) and count > 1:
        count -= 1                                     # a silent final e: "base", "gene"
    elif w.endswith("es") and not w.endswith(("ses", "xes", "zes", "ches", "shes", "ges", "ces")) and count > 1:
        count -= 1                                     # "genes", "makes"
    elif w.endswith("ed") and not w.endswith(("ted", "ded")) and count > 1:
        count -= 1                                     # "tested" keeps both, "called" drops one
    return max(1, count)


@dataclass(frozen=True)
class ReadingLevel:
    """What `measure` returns."""
    words: int
    sentences: int
    syllables: int
    grade: float                       # Flesch-Kincaid grade
    ease: float                        # Flesch reading ease
    avg_sentence_words: float
    longest_sentence_words: int
    long_word_share: float             # share of words with three or more syllables

    def as_dict(self) -> dict:
        return asdict(self)

    def misses(self, targets: dict | None = None) -> list[str]:
        """Each target this text does not meet, in words; empty when it meets them all."""
        t = targets or TARGETS
        out = []
        if self.grade > t["grade_max"]:
            out.append(f"grade {self.grade:.1f} is above {t['grade_max']:g}")
        if self.ease < t["ease_min"]:
            out.append(f"reading ease {self.ease:.0f} is below {t['ease_min']:g}")
        if self.avg_sentence_words > t["avg_sentence_words_max"]:
            out.append(f"the average sentence is {self.avg_sentence_words:.1f} words, over {t['avg_sentence_words_max']:g}")
        if self.longest_sentence_words > t["longest_sentence_words_max"]:
            out.append(f"the longest sentence is {self.longest_sentence_words} words, over "
                       f"{t['longest_sentence_words_max']}")
        return out


def visible_text(html: str) -> str:
    """The text a reader sees in `html`, one block per line (so a heading or a list item counts as its own sentence)."""
    s = _DROP.sub(" ", html)
    s = _BLOCK_CLOSE.sub("\n", s)
    s = _TAG.sub(" ", s)
    s = _html.unescape(s)
    lines = [re.sub(r"[ \t ]+", " ", ln).strip() for ln in s.split("\n")]
    return "\n".join(ln for ln in lines if ln)


def sentences_of(text: str) -> list[str]:
    """The sentences of `text`; every line is one or more sentences, and a line with no end mark is one sentence."""
    out: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        out += [p.strip() for p in _SENTENCE_END.split(line) if p.strip()]
    return out


def measure(text: str) -> ReadingLevel:
    """The reading level of plain `text` (use `visible_text` first for HTML). Empty text is grade 0 with no words."""
    sents = [s for s in sentences_of(text) if _WORD.search(s)]
    counts = [len(_WORD.findall(s)) for s in sents]
    words = sum(counts)
    if not words:
        return ReadingLevel(0, 0, 0, 0.0, 100.0, 0.0, 0, 0.0)
    syl = [syllables(w) for s in sents for w in _WORD.findall(s)]
    total_syl = sum(syl)
    wps, spw = words / len(sents), total_syl / words
    return ReadingLevel(
        words=words, sentences=len(sents), syllables=total_syl,
        grade=round(0.39 * wps + 11.8 * spw - 15.59, 2),
        ease=round(206.835 - 1.015 * wps - 84.6 * spw, 1),
        avg_sentence_words=round(wps, 2), longest_sentence_words=max(counts),
        long_word_share=round(sum(1 for n in syl if n >= 3) / words, 3))


def measure_html(html: str) -> ReadingLevel:
    """The reading level of what a reader sees in `html`."""
    return measure(visible_text(html))


def long_sentences(text: str, limit: int = 28) -> list[str]:
    """The sentences of `text` longer than `limit` words, to be shortened."""
    return [s for s in sentences_of(text) if len(_WORD.findall(s)) > limit]
