# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Per-entity parity between the structured result and the PRODUCTION HTML.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

STATUS: TEST_ONLY, and correctly so. This module is a CHECKER -- it is not
on the path that builds the report, and `production_reachability.json`
records it as test-reachable. What is production here is the ANCHOR:
`report.renderers` emits `data-benefit-id` and `data-model-id` on every
run. The checker reads them; it does not produce them.

WHY A SECOND CHECKER EXISTS. `validation/real_data_parity.py` does this
already and does it well -- but it checks `report/hormone_html.py`, which
`validation/production_reachability.json` classes VALIDATION_ONLY. No
production entrypoint calls that renderer, so the guarantee it provides has
no production subject, and the freeze manifest recording
`html_json_parity_scoped = YES` was describing output nobody receives.

This module checks `report.renderers.build_html_report` -- the function
`analyze.main` reaches through `pipeline.run_pipeline:2097`, whose output is
written to the `--output` path the user opens.

THE BUG CLASS IT EXISTS TO CATCH, which a document-wide search cannot:
entity A renders the wrong number, and entity B elsewhere on the page
happens to render A's expected number, so searching the whole document for
"is the expected value present?" passes. Parity therefore means: locate the
anchored block for A, then compare only inside it.

SLICED TO THE NEXT ANCHOR, not to a closing tag. An earlier version of the
validation checker matched `</div>` and truncated at the first nested
child, silently shrinking the block it compared. Table rows nest `<td>`,
and the block boundary that is actually reliable is the start of the next
entity.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field


@dataclass
class ParityFailure:
    entity: str
    field_name: str
    expected: str
    found_in_block: bool
    detail: str = ""

    def __str__(self) -> str:
        return (f"{self.entity} :: {self.field_name}: expected "
                f"{self.expected!r} not present in that entity's own block"
                + (f" ({self.detail})" if self.detail else ""))


@dataclass
class ParityReport:
    failures: list[ParityFailure] = field(default_factory=list)
    duplicate_anchors: list[str] = field(default_factory=list)
    missing_entities: list[str] = field(default_factory=list)
    unanchored_entities: list[str] = field(default_factory=list)
    checked: int = 0

    @property
    def ok(self) -> bool:
        return not (self.failures or self.duplicate_anchors
                    or self.missing_entities)

    def describe(self) -> str:
        parts = []
        if self.duplicate_anchors:
            parts.append("duplicate anchors: "
                         + ", ".join(self.duplicate_anchors))
        if self.missing_entities:
            parts.append("structured entities with no rendered block: "
                         + ", ".join(self.missing_entities))
        if self.failures:
            parts.append("field mismatches:\n  "
                         + "\n  ".join(str(f) for f in self.failures))
        if self.unanchored_entities:
            parts.append(f"{len(self.unanchored_entities)} entity(ies) "
                         f"declared no stable id and were not anchored")
        return "\n".join(parts) or "parity ok"


def entity_blocks(html: str, attr: str) -> tuple[dict[str, str], list[str]]:
    """(key -> block, duplicate keys) for one anchor attribute.

    DUPLICATES ARE DETECTED FROM THE DOCUMENT, not assumed away by the key
    generator. `economic_entity_key` is careful, but uniqueness measured on
    one fixture does not generalize: a profile where two rows share both a
    pathway id and a finding string would emit the same anchor twice, and a
    checker that silently kept the last occurrence would compare one row
    against another row's block.
    """
    pattern = re.compile(rf'{re.escape(attr)}="([^"]*)"')
    hits = list(pattern.finditer(html))
    starts = [m.start() for m in hits]
    blocks: dict[str, str] = {}
    seen: list[str] = []
    dupes: list[str] = []
    for i, m in enumerate(hits):
        key = m.group(1)
        # From this anchor to the start of the next one, or end of document.
        end = starts[i + 1] if i + 1 < len(starts) else len(html)
        block = html[m.start():end]
        if key in seen:
            if key not in dupes:
                dupes.append(key)
        else:
            seen.append(key)
            blocks[key] = block
    return blocks, dupes


def _money_forms(value) -> list[str]:
    """How the renderer may have written this number.

    Compares against the RENDERED forms rather than reformatting the
    document: `_money` writes "$1,234" and bare numbers appear unformatted,
    so a checker that only looked for one spelling would report a mismatch
    on a correct row.
    """
    if value is None:
        return []
    try:
        f = float(value)
    except (TypeError, ValueError):
        return [str(value)]
    out = {f"{f:,.0f}", f"${f:,.0f}", f"{int(f)}" if f == int(f) else f"{f}"}
    if f == int(f):
        out.add(f"{int(f):,}")
    return [o for o in out if o]


def check_economics_parity(economics_result: dict, html: str) -> ParityReport:
    """Every priced row's own numbers, inside its own block."""
    from report.renderers import economic_entity_key

    rep = ParityReport()
    rows = (economics_result or {}).get("findings_with_economics") or []
    blocks, dupes = entity_blocks(html, "data-benefit-id")
    rep.duplicate_anchors = list(dupes)

    for f in rows:
        key = economic_entity_key(f)
        if not key:
            rep.unanchored_entities.append(str(f.get("finding") or "?"))
            continue
        block = blocks.get(key)
        if block is None:
            rep.missing_entities.append(key)
            continue
        rep.checked += 1
        # A REFUSED ROW RENDERS NO FIGURE. Its own block must say so and must
        # carry none of the numbers the registry loop coerced to 0.
        from econ.pathways.pathway import economic_refusal
        if economic_refusal(f):
            if "not valued" not in block:
                rep.failures.append(ParityFailure(
                    key, "refusal", "not valued", False,
                    "a refused row must state that it is not valued"))
            continue
        # Only fields the row ACTUALLY renders. Forcing invisible metadata
        # into the HTML to raise coverage would be measuring the checker,
        # not the report.
        for name, value in (("outcome_value", f.get("outcome_value")),
                            ("intervention_cost", f.get("intervention_cost")),
                            # the NPV the row prints: the personal sheet's convention (review Q10)
                            ("npv_personal_horizon", f.get("npv_personal_horizon"))):
            forms = _money_forms(value)
            if not forms:
                continue
            if not any(form in block for form in forms):
                rep.failures.append(ParityFailure(
                    key, name, forms[0], False,
                    "value appears nowhere in this entity's block"))
        roi = f.get("roi")
        if roi is not None and f"{roi}:1" not in block:
            rep.failures.append(ParityFailure(key, "roi", f"{roi}:1", False))
        conf = str(f.get("confidence") or "")
        if conf and f"conf-{conf}" not in block:
            rep.failures.append(ParityFailure(key, "confidence", conf, False))
    return rep


def check_biological_age_parity(bloodwork_result: dict, html: str
                                ) -> ParityReport:
    """The PhenoAge block: value, chronological age, delta, or refusal.

    Single-entity, so the risk is not cross-entity confusion but STALE
    LEAKAGE -- an unavailable state rendered beside a number left over from
    a previous state. That is what the state anchor is for.
    """
    from report.renderers import BIOAGE_MODEL_ID

    rep = ParityReport()
    blocks, dupes = entity_blocks(html, "data-model-id")
    rep.duplicate_anchors = list(dupes)
    block = blocks.get(BIOAGE_MODEL_ID)
    if block is None:
        rep.missing_entities.append(BIOAGE_MODEL_ID)
        return rep
    rep.checked = 1

    adv = (((bloodwork_result or {}).get("clinical") or {})
           .get("advanced") or {})
    bio = adv.get("biological_age") or {}
    pa = bio.get("phenoage")

    state = re.search(r'data-model-state="(\w+)"', block)
    state_val = state.group(1) if state else ""

    if pa is None:
        if state_val != "unavailable":
            rep.failures.append(ParityFailure(
                BIOAGE_MODEL_ID, "state", "unavailable", False,
                f"structured result has no phenoage but the block says "
                f"{state_val!r}"))
        # NO STALE NUMBER. A refused block carrying a plausible age is the
        # failure this check exists for -- the reader cannot tell it is
        # left over.
        if re.search(r'class="bioage-value"', block):
            rep.failures.append(ParityFailure(
                BIOAGE_MODEL_ID, "stale_value", "no value element", False,
                "an unavailable block still renders a biological-age value"))
        for missing in (adv.get("biological_age_unavailable") or {}).get(
                "missing") or []:
            if missing not in block:
                rep.failures.append(ParityFailure(
                    BIOAGE_MODEL_ID, "missing_input", missing, False,
                    "the named missing input is not shown in the block"))
        return rep

    if state_val != "calculated":
        rep.failures.append(ParityFailure(
            BIOAGE_MODEL_ID, "state", "calculated", False,
            f"block says {state_val!r}"))
    if f"{pa:.1f}" not in block:
        rep.failures.append(ParityFailure(
            BIOAGE_MODEL_ID, "phenoage", f"{pa:.1f}", False))
    chrono, accel = bio.get("chronological"), bio.get("accel")
    if chrono is not None and f"{chrono:g}" not in block:
        rep.failures.append(ParityFailure(
            BIOAGE_MODEL_ID, "chronological", f"{chrono:g}", False))
    if accel is not None and f"{accel:+.1f}" not in block:
        rep.failures.append(ParityFailure(
            BIOAGE_MODEL_ID, "accel", f"{accel:+.1f}", False))
    return rep
