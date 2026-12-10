# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The CPIC level A gene-drug pairs, and what the engine does with each (route 05, lane B, B17, 2026-11-24).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

WHY THIS EXISTS. The engine declares ten pharmacogenomic decisions (`pgx_pathways.SECONDARY_DECISIONS`, `DRUG_GENE_PATHWAYS`) and reports a few HLA findings. CPIC lists 96 gene-drug pairs at level A, its
strongest, with a guideline behind each. Which of the 96 the engine covers, which it reports without a decision, and which it does not model at all was nowhere written down, so "the engine does
pharmacogenomics" could not be checked against the guidelines. `data/cpic_cc0/level_a_pairs.json` (CPIC's own database, CC0, built by `scripts/build_cpic_level_a_pairs.py`) lists the pairs; this module reads it beside
the engine's registries and labels each pair.

THE STATES (by what the BOOKING-IDENTITY registry holds, not by what the headline total prices; `headline_decisions` names the modeled-total decisions a gene appears in, as information):
  * `declared_decision`: `pgx_pathways.benefit_id_for(gene, drug)` resolves, so a finding for the pair is booked under a decision with an identity;
  * `findings_row_only`: a curated HLA row (`health_economics.HLA_ECONOMICS`) reports the pair's allele, with no decision identity;
  * `not_declared`: neither. A finding for the pair, if one were reported, would carry no decision id.
CPIC calls the gene HLA-B or HLA-A; the engine keys its rows by allele (HLA-B*57:01, HLA-B*58:01, HLA-B*15:02, HLA-A*31:01), so `_ENGINE_ALLELE` maps the pair.

EVIDENCE LABELS are CPIC's own, carried and not upgraded: the CPIC level, the ClinPGx level of evidence where it differs from what level A suggests (G6PD pairs are level A in CPIC and level 3 or 4 in ClinPGx), whether CPIC marks the
pair provisional, the testing recommendation, and the guideline with its PMIDs (some pairs list none).

NO PAIR HAS PRIMARY CREDIT. `primary_credit_allowed` is true only for a decision with a registered comparator arm that `comparator_admissibility.may_promote` accepts, and no arm is accepted: a guideline
recommendation is not an economic result, so level A earns an identity and a label here and never a dollar.

THE DOCUMENT is `markdown()`; `python -m tools.dev.cpic_level_a_doc` writes it (a product module writes no file: the artifact emission audit counts a raw write here as a bypass).
"""
from __future__ import annotations

import functools
import json
import re
from dataclasses import dataclass
from pathlib import Path

DATA = Path(__file__).resolve().parents[3] / "data" / "cpic_cc0" / "level_a_pairs.json"

#: CPIC names the gene HLA-B or HLA-A; the engine's rows are keyed by the allele the guideline is about.
_ENGINE_ALLELE: dict[tuple[str, str], str] = {
    ("HLA-B", "abacavir"): "HLA-B*57:01", ("HLA-B", "allopurinol"): "HLA-B*58:01", ("HLA-A", "carbamazepine"): "HLA-A*31:01",
    ("HLA-B", "carbamazepine"): "HLA-B*15:02", ("HLA-B", "oxcarbazepine"): "HLA-B*15:02", ("HLA-B", "phenytoin"): "HLA-B*15:02", ("HLA-B", "fosphenytoin"): "HLA-B*15:02",
}
#: ClinPGx's own scale, in its words, for the levels that appear on level A pairs
_CLINPGX_NOTE = {"1A": "", "3": "ClinPGx level 3 (a weaker annotation than CPIC level A suggests)", "4": "ClinPGx level 4 (the weakest annotation)"}

DECLARED, FINDINGS_ROW, NOT_DECLARED = "declared_decision", "findings_row_only", "not_declared"


@dataclass(frozen=True)
class CpicPair:
    gene: str
    drug: str
    cpic_level: str
    clinpgx_level: str | None
    pgx_testing: str | None
    guideline: str | None
    guideline_url: str | None
    pmids: tuple[str, ...]
    provisional: bool

    @property
    def engine_gene(self) -> str:
        return _ENGINE_ALLELE.get((self.gene, self.drug.lower()), self.gene)


@functools.cache
def provenance() -> dict:
    doc = json.loads(DATA.read_text(encoding="utf-8"))
    return {k: doc[k] for k in ("source", "license", "license_url", "attribution", "date_accessed", "raw_sha256", "n_pairs")}


@functools.cache
def pairs() -> tuple[CpicPair, ...]:
    doc = json.loads(DATA.read_text(encoding="utf-8"))
    return tuple(CpicPair(p["gene"], p["drug"], p["cpic_level"], p.get("clinpgx_level"), p.get("pgx_testing"), p.get("guideline"), p.get("guideline_url"),
                          tuple(p.get("pmids") or ()), bool(p.get("provisional"))) for p in doc["pairs"])


def decision_id(pair: CpicPair) -> str:
    """The declared decision a finding for this pair is booked under, or "" (`pgx_pathways.benefit_id_for`)."""
    from econ.pathways.pgx.pgx_pathways import benefit_id_for
    return benefit_id_for(pair.engine_gene, pair.drug)


def engine_state(pair: CpicPair) -> str:
    if decision_id(pair):
        return DECLARED
    from econ.totals.health_economics import HLA_ECONOMICS
    row = HLA_ECONOMICS.get(pair.engine_gene)
    drug = pair.drug.lower()
    # the row's caption names its drugs ("carbamazepine/phenytoin"); fosphenytoin is phenytoin's prodrug and one decision with it, oxcarbazepine is not named
    if row and any(t and (t in drug or drug in t) for t in re.split(r"[/,\s]+", str(row.get("drug") or "").lower())):
        return FINDINGS_ROW
    return NOT_DECLARED


def headline_decisions(pair: CpicPair) -> tuple[str, ...]:
    """The modeled-total decisions the pair's gene appears in (information only: whether this drug is in each is not recorded there)."""
    from econ.totals.modeled_total import GENE_DECISIONS
    return tuple(GENE_DECISIONS.get(pair.engine_gene, ()))


def evidence_label(pair: CpicPair) -> str:
    """CPIC's evidence for the pair, in its own terms, with nothing upgraded."""
    parts = [f"CPIC level {pair.cpic_level}" + (" (provisional)" if pair.provisional else "")]
    if pair.clinpgx_level and pair.clinpgx_level != "1A":
        parts.append(_CLINPGX_NOTE.get(pair.clinpgx_level, f"ClinPGx level {pair.clinpgx_level}"))
    elif pair.clinpgx_level == "1A":
        parts.append("ClinPGx 1A")
    if pair.pgx_testing:
        parts.append(f"testing: {pair.pgx_testing.lower()}")
    parts.append((f"guideline: {pair.guideline}" if pair.guideline else "no guideline listed in CPIC's table") + (f" (PMID {', '.join(pair.pmids)})" if pair.pmids else " (no PMID listed)"))
    return "; ".join(parts)


def primary_credit_allowed(pair: CpicPair) -> bool:
    """True only for a pair whose decision has a registered comparator arm that `may_promote` accepts. No arm is accepted today, so no pair is."""
    did = decision_id(pair)
    if not did:
        return False
    from econ.audit.comparator_admissibility import CHECKS, may_promote
    pathway = did.removeprefix("benefit:pgx:")
    return any(may_promote(arm) for arm, check in CHECKS.items() if check.pathway == pathway)


def label(pair: CpicPair) -> dict:
    state = engine_state(pair)
    return {"gene": pair.gene, "drug": pair.drug, "engine_state": state, "decision": decision_id(pair), "headline_decisions": list(headline_decisions(pair)),
            "evidence": evidence_label(pair), "primary_credit": primary_credit_allowed(pair)}


def coverage() -> dict:
    rows = [label(p) for p in pairs()]
    by_state: dict[str, int] = {}
    for r in rows:
        by_state[r["engine_state"]] = by_state.get(r["engine_state"], 0) + 1
    return {"n_pairs": len(rows), "by_state": by_state, "primary_credit": sum(r["primary_credit"] for r in rows), "rows": rows, "provenance": provenance()}


def markdown() -> str:
    from core import release_notice as _rn
    return _rn.apply("docs/CPIC_LEVEL_A_COVERAGE.md", _markdown_body())


def _markdown_body() -> str:
    """The coverage table as a document (`docs/CPIC_LEVEL_A_COVERAGE.md` is this, written by `python -m econ.pathways.pgx.cpic_level_a`)."""
    c = coverage()
    head = [
        "# CPIC level A gene-drug pairs and what the engine does with each",
        "",
        f"Generated from `data/cpic_cc0/level_a_pairs.json` ({c['n_pairs']} pairs; CPIC database, {c['provenance']['license'].split(' (')[0]}, accessed {c['provenance']['date_accessed']}) and the engine's registries by "
        "`econ/pathways/pgx/cpic_level_a.py`. Do not edit by hand.",
        "",
        "Engine state: **declared_decision** = a finding for the pair is booked under a decision with an identity; **findings_row_only** = an HLA row reports the allele with no decision; "
        "**not_declared** = neither. No pair has primary credit: a guideline recommendation is not an economic result.",
        "",
        "| State | Pairs |", "|---|---|",
        *[f"| {s} | {n} |" for s, n in sorted(c["by_state"].items())],
        "",
        "| Gene | Drug | Engine state | Decision | Evidence (CPIC's terms) |", "|---|---|---|---|---|",
    ]
    body = [f"| {r['gene']} | {r['drug']} | {r['engine_state']} | {('`' + r['decision'] + '`') if r['decision'] else ''} | {r['evidence']} |" for r in c["rows"]]
    return "\n".join(head + body) + "\n"
