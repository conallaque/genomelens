# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The model call, reusing the transport that is already hardened.

There must not be a second POST path. One remains: `report/narrative.py::generate_narrative_report` posts on its
own, behind `--narrative` and `enforce_inference_allowed`. `analyze.call_ollama` already carries
everything a long sequential run needs, and every one of these was learned
the hard way (`call_ollama` in `core/ollama.py`):

    streaming with a 90s READ-IDLE guard   -- a stalled model is detected in
                                              90s instead of consuming the
                                              full wall-clock timeout
    keep_alive: "15m"                      -- holds the model resident
                                              across many sequential calls
    5xx retry with backoff                 -- a transient reload/OOM blip
                                              must not blank a section
    one constant num_ctx (AI_NUM_CTX)      -- changing it forces a reload,
                                              which OOMs on this hardware
    think=False                            -- otherwise a reasoning model
                                              spends its whole num_predict
                                              inside <think> and returns
                                              empty

`report/narrative.py` used its own `requests.post` with `stream=False` and
`timeout=900`, so a stalled model cost 15 minutes there versus 90 seconds
through `call_ollama` -- multiplied by every section in a run. This module
exists so the batching engine cannot repeat that.
"""
from __future__ import annotations

from .batching import InterpretationBatch

#: Tokens of output to request per batch. The engine's budget reserves the
#: same figure, so the request and the reservation cannot drift apart.
DEFAULT_NUM_PREDICT = 1200


def reasoning_setting(model: str):
    """think=False, except gpt-oss, which takes a level and ignores False."""
    return "low" if str(model or "").startswith("gpt-oss") else False


def make_model_call(model: str, *, num_predict: int = DEFAULT_NUM_PREDICT,
                    timeout: int = 1800, prompt_builder=None):
    """Build a ModelCall bound to `model`.

    Returns a callable `(batch) -> (raw_text, actual_prompt_tokens|None)`.

    `actual_prompt_tokens` is Ollama's own `prompt_eval_count`, collected
    through `call_ollama`'s optional `meta` sink. That makes the token
    estimator measurable in production rather than merely asserted: the run
    manifest reports estimated/actual per batch, and a ratio below 1.0 means
    a real prompt was larger than it was budgeted for.
    """
    builder = prompt_builder or default_prompt

    def _call(batch: InterpretationBatch) -> tuple[str, int | None]:
        from core.ollama import call_ollama
        meta: dict = {}
        # THE OUTPUT CEILING MUST FOLLOW THE BATCH. `num_predict` was a fixed
        # 1,200 for every call, so a batch's carefully computed
        # `max_output_tokens` never reached the model: a 3-finding answer was
        # cut off mid-object, producing `not JSON`. That is the whole of Run
        # 02's 21 malformed-JSON failures, and it is why bisecting "fixed"
        # them -- splitting shrank the answer until it fit under the constant.
        _predict = max(int(num_predict),
                       int(getattr(batch, "max_output_tokens", 0) or 0))
        text = call_ollama(
            builder(batch),
            model=model,
            num_predict=_predict,
            timeout=timeout,
            # Reasoning off: the visible answer must use the whole budget.
            # gpt-oss ignores think=False and can spend the whole budget
            # reasoning (an empty answer, measured 2026-09-28); its lowest
            # reasoning level returns the answer (closure pass)
            think=reasoning_setting(model),
            meta=meta,
        )
        return text, meta.get("prompt_eval_count")

    return _call


INSTRUCTIONS = """\
You are interpreting a small set of already-verified genomic findings for a \
patient-facing report. The genotypes, genes, zygosity, clinical significance \
and all economics have ALREADY been determined by validated software. Do not \
restate, recompute, correct or contradict them, and do not mention money.

Return ONLY a JSON array, one object per finding_id given below, with keys:
  finding_id              the id exactly as given
  plain_summary           one or two plain sentences a non-specialist reads
  why_it_matters          why this could matter to their health
  when_it_becomes_useful  the situation that would make it actionable
  what_could_change       the decision it could change, if any
  confidence              one of: high, moderate, low, insufficient
  caveats                 what this does NOT establish

ABSENCE IS A CLAIM AND IT IS USUALLY NOT SUPPORTED. Where a finding
carries a COVERAGE LIMIT below, describe only what was positively
observed. Never write, or imply in other words, any of:
  "no other risk alleles were found"      "no variants detected"
  "normal result"                          "negative screen"
  "nothing else was identified"            "clear of"
  "not a carrier"                          "screened negative"
Absence of a called variant is not evidence of its absence. Saying so
where coverage cannot support it is the single worst error you can make
here, because a reader will act on the reassurance.

No prose outside the JSON array. Answer every finding_id exactly once.
"""


def _unit_may_report_absence(u) -> bool:
    """Whether this unit may assert an absence, deriving from BOTH gates.

    A unit's own flag can only ever RESTRICT further. The authority on what
    the pipeline can support is `core.capability_matrix`, reached through
    `section_may_report_absence`, which DERIVES the permission from actual
    detection and normalization capability rather than taking a declaration.

    Reading the unit flag alone was a live false-negative pathway. The unit
    flags default to True, `units_from_pgx` sets neither, and ownership
    hands `benefit:hla:HLA-B*57:01:abacavir` to the PGx section -- so the
    winning unit permitted an absence claim BY NEVER BEING ASKED, over a
    payload reading `phenotype=Negative for HLA-B*57:01 tag`,
    `confidence: high`. The section gate has always said `False` for
    pharmacogenomics; nothing consulted it when building the prompt.

    A THIRD GATE, and the same defect once more (D25b, 2026-11-25, ledger E-250): a unit that MAY REPORT A PRESENCE is about findings
    that were called, and a called finding cannot be stated absent. The unit flag defaults to True and the clinical, carrier and
    interaction builders set only the presence flag, so for the unit of a heterozygous CFTR F508del carrier both gates above said
    "an absence may be stated": "You are not a carrier of cystic fibrosis" passed the truth check, and the prompt never told the model
    not to write it. The evaluation harness builds its present findings with absence False, so its rates described a stricter
    configuration than a run's. A finding that was LOOKED FOR and not found has no presence flag and keeps its permission.

    The gate is here, and not in the builders' flags, because the reconciliation layer reads the unit flag too and matches absence
    wording without reading negation: "This does not establish that you are not a carrier of other variants" is in 7 of the 180 kept
    texts on called findings, and a flag of False would make each of those a CRITICAL issue that blocks coverage instead of the
    reviewable one it is now.
    """
    from .sections import Section, section_may_report_absence
    try:
        section = Section(u.section_id)
    except ValueError:
        return False
    return bool(u.may_report_absence and section_may_report_absence(section) and not u.may_report_presence)


def default_prompt(batch: InterpretationBatch) -> str:
    """Assemble one batch into a prompt.

    Deterministic software has already produced every payload line; this
    only frames them. The finding ids are listed explicitly so the schema
    validator can insist on an answer for each -- a response that drops one
    is the silent-truncation failure the engine exists to remove.
    """
    # OPAQUE IDS. The model is never shown a canonical finding id. Run 02 lost
    # 16 findings because the model echoed a canonical id with its trailing
    # human-readable annotation stripped -- "...rs1051730 (nicotine)" came back
    # as "...rs1051730" -- in 16 of 16 identity failures. Display prose must
    # not be a machine identity. interpret/work_ids.py maps back
    # deterministically, with no fuzzy matching anywhere.
    from .work_ids import WorkIdMap
    _ids = WorkIdMap(batch.finding_ids)
    parts = [INSTRUCTIONS, "", f"SECTION: {batch.section_id}",
             f"FINDINGS TO INTERPRET ({len(batch.finding_ids)}):",
             "`finding_id` MUST be the short token (e.g. F0001) shown before "
             "each dash, and before each evidence block. Never use the "
             "descriptive name that follows the dash -- it is a label, not "
             "an id."]
    for fid in batch.finding_ids:
        parts.append(f"  {_ids.to_work(fid)} - {fid}")
    parts.append("")
    parts.append("EVIDENCE:")
    for u in batch.units:
        if u.grouping_reason:
            parts.append(f"  [interpret together: {u.grouping_reason}]")
        # The token is repeated NEXT TO the evidence, for the same reason the
        # coverage limit is: a model reading a long batch attends to the rows
        # in front of it. Measured -- the one identity failure in the hardened
        # subset run came from a model echoing a canonical-looking string out
        # of the payload rather than scrolling back to the id list.
        _wids = " / ".join(_ids.to_work(f) for f in u.finding_ids)
        parts.append(f"  [{_wids}]")
        parts.append(u.payload)
        # The coverage limit goes NEXT TO the evidence, not only in the
        # preamble: a model reading a long batch attends to the row in
        # front of it, and the limit is per allele rather than per section.
        if u.coverage_note:
            parts.append(f"      {u.coverage_note}")
        elif not _unit_may_report_absence(u):
            parts.append(
                "      COVERAGE LIMIT: absence may not be asserted for this "
                "finding. Describe only what was positively observed.")
    return "\n".join(parts)
