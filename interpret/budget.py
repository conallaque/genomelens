# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Token budgeting for local-model interpretation.

MEASURED, NOT ASSUMED. The usual `len(text) / 4` heuristic is calibrated on
English prose and is badly wrong for the content this engine actually sends.
Against the local model's own tokenizer (Ollama reports `prompt_eval_count`,
the real tokenized prompt length):

    content                chars/token   chars/4 error
    English prose             4.61          +15.3%   (overestimates)
    genomic rows x1           2.25          -44.3%   (UNDERestimates)
    genomic rows x5           2.81          -29.8%
    genomic rows x25          2.96          -26.0%
    genomic rows x100         2.99          -25.3%

Structured genomic rows -- rsIDs, star alleles, allele frequencies, c./p.
notation, `=` and `>` punctuation -- tokenize at roughly 3 characters per
token, not 4. Budgeting a batch with chars/4 therefore understates it by
about a quarter, which is exactly the error that overruns a context window
at the tail of a long run.

So: a conservative divisor per content kind, and the real count recorded
from every response so a run can report its own estimator error instead of
being trusted blindly.
"""
from __future__ import annotations

from dataclasses import dataclass, field

# Conservative on purpose: below the measured 2.99 for structured rows, so
# the estimate runs slightly HIGH and a batch lands under budget rather than
# over it. Overestimating costs a little packing efficiency; underestimating
# costs the whole batch.
CHARS_PER_TOKEN_STRUCTURED = 2.6
CHARS_PER_TOKEN_PROSE = 4.0

def default_context_tokens() -> int:
    """The ONE context size, taken from `analyze.AI_NUM_CTX`.

    Never define a second one. The comment above `AI_NUM_CTX` in `core/ollama.py` documents why, and it is a
    hardware constraint rather than a preference: changing num_ctx between
    calls forces Ollama to reload the model, and reloading a large model on a
    ~25GB-unified Mac intermittently OOMs into HTTP 500. Keeping it constant
    means the model loads once and stays resident (`keep_alive: "15m"`).

    `report/narrative.py` hardcodes 12288 while `ai_interpret_modules` uses
    16384, and a single `--narrative` run calls both in one process -- which
    is precisely the reload thrash that comment forbids. This engine imports
    the constant instead of copying a number.

    Imported lazily: analyze.py is a large module and interpret/ must stay
    importable without pulling the whole analysis stack into a unit test.
    """
    try:
        from core.ollama import AI_NUM_CTX
        return int(AI_NUM_CTX)
    except (ImportError, TypeError, ValueError):
        return 16384  # analyze.AI_NUM_CTX at time of writing


DEFAULT_CONTEXT_TOKENS = 16384
"""Mirror of `analyze.AI_NUM_CTX`; prefer `default_context_tokens()`."""

DEFAULT_BUDGET_FRACTION = 0.55
"""Share of the usable context one interpretation request may occupy,
covering system instructions, evidence, findings AND the expected output.
The brief asks for 50-60%; 0.55 sits in the middle. Configurable because
the right value depends on the model actually loaded."""


def estimate_tokens(text: str, structured: bool = True) -> int:
    """Estimated tokens for `text`.

    `structured=True` for finding rows and evidence tables, False for
    natural-language instructions. Deliberately returns a slightly high
    number for structured content -- see the module docstring.
    """
    if not text:
        return 0
    divisor = (CHARS_PER_TOKEN_STRUCTURED if structured
               else CHARS_PER_TOKEN_PROSE)
    return int(len(text) / divisor) + 1


@dataclass(frozen=True)
class TokenBudget:
    """The token envelope for a single interpretation request.

    Every field is explicit rather than derived at the call site, because
    the failure this replaces came from a budget nobody could inspect.
    """

    context_tokens: int = field(default_factory=default_context_tokens)
    fraction: float = DEFAULT_BUDGET_FRACTION
    reserved_output_tokens: int = 1200
    """Output budget for a ONE-finding batch. Use `output_tokens_for(n)` for
    a real batch: this is a floor, not a cap for every size."""

    output_tokens_per_finding: int = 420
    """Measured, not guessed. A complete interpretation of one finding --
    plain_summary, why_it_matters, when_it_becomes_useful, what_could_change,
    confidence, caveats -- runs about 1,000 characters, roughly 385 tokens at
    the structured ratio. Run 02 applied a FLAT 1,200-token output cap to
    every batch regardless of size, so any batch of three or more was
    truncated mid-object. That produced 21 `not JSON` failures whose parser
    offset was identical at every input size, and it is why bisecting
    eventually "fixed" them: splitting shrank the output until it fit."""
    reserved_instruction_tokens: int = 700


    def output_tokens_for(self, n_findings: int) -> int:
        """Output ceiling for a batch of `n_findings`, never below the floor."""
        return max(self.reserved_output_tokens,
                   int(n_findings) * self.output_tokens_per_finding)

    max_output_tokens: int = 8000
    """The largest response worth asking for in one call. Beyond this a model
    reliably truncates regardless of its advertised limit, and a truncated
    response loses clinical text that must never be reconstructed."""

    def max_findings_per_batch(self) -> int:
        """How many findings can be ANSWERED in one call.

        Batch planning used to consider input tokens only. With small payloads
        that packed ~165 findings into one batch of ~7,000 input tokens --
        whose answer would need ~69,000 output tokens. The batch could not
        possibly be answered, so it always failed and always bisected, which
        is why Run 02 reached split depth 6 and effectively called the model
        once per finding. Output capacity is the binding constraint here, not
        input capacity."""
        return max(1, self.max_output_tokens // self.output_tokens_per_finding)

    def __post_init__(self) -> None:
        if not 0.0 < self.fraction <= 1.0:
            raise ValueError(f"fraction must be in (0, 1]: {self.fraction}")
        if self.context_tokens <= 0:
            raise ValueError("context_tokens must be positive")
        if self.usable_input_tokens <= 0:
            raise ValueError(
                f"no room for input: a {self.context_tokens}-token context at "
                f"fraction {self.fraction} reserves "
                f"{self.reserved_output_tokens + self.reserved_instruction_tokens} "
                f"tokens for instructions and output")

    @property
    def request_tokens(self) -> int:
        """Total tokens one request may occupy."""
        return int(self.context_tokens * self.fraction)

    @property
    def usable_input_tokens(self) -> int:
        """What is left for FINDING DATA once instructions and the expected
        output are reserved. This is the number batching packs against."""
        return (self.request_tokens
                - self.reserved_output_tokens
                - self.reserved_instruction_tokens)

    def fits(self, estimated_input_tokens: int) -> bool:
        return estimated_input_tokens <= self.usable_input_tokens

    def describe(self) -> dict:
        return {
            "context_tokens": self.context_tokens,
            "fraction": self.fraction,
            "request_tokens": self.request_tokens,
            "reserved_output_tokens": self.reserved_output_tokens,
            "output_tokens_per_finding": self.output_tokens_per_finding,
            "reserved_instruction_tokens": self.reserved_instruction_tokens,
            "usable_input_tokens": self.usable_input_tokens,
            "chars_per_token_structured": CHARS_PER_TOKEN_STRUCTURED,
            "chars_per_token_prose": CHARS_PER_TOKEN_PROSE,
        }


@dataclass
class EstimatorCalibration:
    """Estimator error, accumulated from real responses.

    Ollama returns `prompt_eval_count` on every call. Recording it turns the
    estimator from an assumption into a measurement the run manifest can
    report -- and makes a drifting estimator visible instead of silent.
    """

    samples: list[tuple[int, int]] = field(default_factory=list)

    def record(self, estimated: int, actual: int) -> None:
        if actual and actual > 0:
            self.samples.append((estimated, actual))

    @property
    def n(self) -> int:
        return len(self.samples)

    @property
    def mean_ratio(self) -> float | None:
        """estimated / actual. >1 means the estimator runs high (safe)."""
        if not self.samples:
            return None
        return sum(e / a for e, a in self.samples) / len(self.samples)

    @property
    def worst_underestimate(self) -> float | None:
        """The smallest estimated/actual ratio seen. Below 1.0 means at
        least one batch was larger than it was budgeted for."""
        if not self.samples:
            return None
        return min(e / a for e, a in self.samples)

    def describe(self) -> dict:
        return {
            "samples": self.n,
            "mean_estimated_over_actual": (
                None if self.mean_ratio is None else round(self.mean_ratio, 3)),
            "worst_underestimate_ratio": (
                None if self.worst_underestimate is None
                else round(self.worst_underestimate, 3)),
            "note": ("ratios below 1.0 mean the estimator understated a real "
                     "prompt; the divisor should be lowered if this recurs"),
        }
