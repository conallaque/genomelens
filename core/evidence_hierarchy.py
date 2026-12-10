# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One evidence hierarchy for every recommendation the report prints (external review, 2026-11-24, P0-3).

The report spoke in one confident voice whatever stood behind a line: "Discuss autoimmune disease screening with your doctor" for
PTPN22 R620W, though no guideline ties an action to that allele; "essential" beside a COMT magnesium product that rests on an
association. Five rungs, each with the words the reader sees, each assigned from a tier or a source the program ALREADY records:
never from the wording of the text, and never from a constant typed per item.

    1  Clinical guideline               "Discuss with clinician"       a guideline for this person's phenotype (CPIC/DPWG), a ClinVar
                                                                       pathogenic or likely pathogenic finding in an ACMG secondary-findings
                                                                       gene, or a measured result (a deficiency in the person's own labs)
    2  Established clinical association "Potentially relevant finding" a trial-supported association, or a ClinVar pathogenic or likely
                                                                       pathogenic finding outside the ACMG list
    3  Observational association        "Informational"                an association in groups that does not direct what to do: a supplement rule
                                                                       resting on "association only", a locus the curated table holds as a published
                                                                       association, or a gene the program records as having no guideline-supported action
    4  Preliminary research             "Exploratory"                  case series, case reports, or "no established association"
    5  Insufficient coverage            "Cannot assess"                the input does not cover the finding well enough, or the program records
                                                                       no evidence tier for it (it is never guessed upward)

A grade goes UP only on a recorded source. The default for a locus the curated variant table holds only as a published association is
rung 3, which cannot overstate; the curated significance ("high", "moderate", "low") is a clinical-significance label, not an evidence
tier, and never raises a rung. The curated recommendation text is left as the author wrote it (his curated rows are deliberate): the grade
is shown beside it, with the record it came from.

This module is pure (no I/O). `grade_supplement` and `grade_variant` return a `Grade`; `badge_html` renders it; `RECORDED_TIERS` is the one
table that translates the vocabularies the program already records into rungs, and a test requires every recorded value to be in it."""
from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from html import escape as _esc


@dataclass(frozen=True)
class Rung:
    key: str
    rank: int
    phrase: str
    meaning: str


GUIDELINE = Rung("guideline", 1, "Discuss with clinician",
                 "A clinical guideline, a measured result or a pathogenic finding in a medically actionable gene bears on this. "
                 "Talk with a clinician before acting.")
ESTABLISHED = Rung("established", 2, "Potentially relevant finding",
                   "An association established in clinical studies. No guideline directs action on a genome result alone.")
OBSERVATIONAL = Rung("observational", 3, "Informational",
                     "An association seen in groups. It describes a tendency and does not direct what to do.")
PRELIMINARY = Rung("preliminary", 4, "Exploratory",
                   "Preliminary or research-stage evidence. Not a basis for any decision.")
INSUFFICIENT = Rung("insufficient", 5, "Cannot assess",
                    "The input does not cover this finding well enough to assess it, or no evidence tier is recorded for it.")
RUNGS = (GUIDELINE, ESTABLISHED, OBSERVATIONAL, PRELIMINARY, INSUFFICIENT)
PHRASES = tuple(r.phrase for r in RUNGS)


@dataclass(frozen=True)
class Grade:
    """A rung, and the record it came from (`source`, a short name) and what that record says (`basis`, in a sentence)."""
    rung: Rung
    source: str
    basis: str


#: THE ONE TRANSLATION of the tier vocabularies the program already records into rungs. A recorded value not in this table is graded
#: "Cannot assess" (never guessed), and `tests/unit/test_evidence_hierarchy_e3.py` requires every value the producers can record to be here.
RECORDED_TIERS: dict[str, dict[str, Rung]] = {
    # wellness/supplements.RULE_EVIDENCE and wellness/supplement_safety (a product's, or a safety card's, evidence tier)
    "supplement": {
        "guideline": GUIDELINE,                    # a safety card resting on a guideline (supplement_safety.EV_GUIDELINE)
        "measured_deficiency": GUIDELINE,          # a lab-driven product: a deficiency in the person's own bloodwork, at a cited dose
        "measured_excess": GUIDELINE,              # a level above a cited upper limit: the product is removed and an AVOID card shown
        "measured_borderline": GUIDELINE,          # a level in a cited borderline band: measure first
        "trial_supported": ESTABLISHED,            # a genotype-guided trial with an outcome (supplements.EV_TRIAL)
        "association_only": OBSERVATIONAL,         # supplements.EV_ASSOCIATION
        "expert_review": PRELIMINARY,              # an expert review's statement; the dashboard groups it with the case reports
        "no_established_association": PRELIMINARY,  # supplements.EV_NO_ASSOCIATION
        "case_series": PRELIMINARY,                # supplement_safety.EV_CASE_SERIES
        "case_reports": PRELIMINARY,               # supplement_safety.EV_CASE_REPORTS
    },
}

#: a product whose basis is a measurement in the person's own bloodwork, or whose decision is one a measurement made: a clinical result
MEASURED_BASES = frozenset({"measured_lab"})
MEASURED_DECISIONS = frozenset({"recommended_by_measurement", "clinician_directed", "avoid_by_measurement", "measure_before_product",
                                "blocked_by_gene_result"})


def grade_supplement(card: Mapping) -> Grade:
    """The rung of one supplement product or safety card, from its recorded `basis`, `decision` and `evidence_tier`."""
    basis, decision = str(card.get("basis") or ""), str(card.get("decision") or "")
    if basis in MEASURED_BASES or decision in MEASURED_DECISIONS:
        return Grade(GUIDELINE, "the person's own lab result",
                     "a measurement in your bloodwork, at a cited guideline's dose or limit")
    tier = str(card.get("evidence_tier") or "")
    rung = RECORDED_TIERS["supplement"].get(tier)
    if rung is None:
        return Grade(INSUFFICIENT, "no evidence tier recorded", "the program records no evidence tier for this item")
    return Grade(rung, f"evidence tier: {tier.replace('_', ' ')}", f"its recorded evidence tier is {tier.replace('_', ' ')}")


#: the priority words a rule's tier gives a product (payload key `tier`): the rule ranks its products "essential", "recommended" or "optional"
POSITIVE_PRIORITIES = ("essential", "recommended", "optional")
CANDIDATE = "Candidate"


def display_priority(tier: str, label: str, grade: Grade) -> str:
    """The priority word a product is shown under (external review, 2026-11-24, P0-3).

    A rule ranks its products "Essential", "Recommended" or "Optional". Beside a grade of Informational or below that word says more than the
    evidence does ("Recommended", "Informational": the pairing the review named), so for an association, a preliminary result or an unrecorded
    tier the displayed word is "Candidate". A product graded Discuss with clinician (a measured deficiency, a guideline) or Potentially relevant
    keeps its rule's word. Only the displayed word changes: the payload's `tier` is read by other code and the snapshots, and stays."""
    if str(tier) in POSITIVE_PRIORITIES and grade.rung.rank >= OBSERVATIONAL.rank:
        return CANDIDATE
    return label


def _genes(row: Mapping) -> set[str]:
    return {g.strip().upper() for g in str(row.get("gene") or "").replace(",", "/").split("/") if g.strip()}


def grade_variant(row: Mapping, *, pgx_genes: Mapping[str, str] | None = None, clinvar_genes: Iterable[str] | None = None,
                  acmg_genes: Iterable[str] | None = None, no_guideline_action: bool = False) -> Grade:
    """The rung of one curated tier-1 recommendation (`row`: a `tier1_results` row), from the records the run holds.

    `pgx_genes`: gene -> drug for the person's actionable pharmacogenomic findings (a CPIC or DPWG guideline row for their phenotype).
    `clinvar_genes`: genes with a pathogenic or likely pathogenic ClinVar finding in this run; `acmg_genes`: the ACMG secondary-findings
    genes. `no_guideline_action`: the program records that no guideline supports a genotype-specific action on this result
    (`econ.totals.modeled_total.guideline_no_change`, read by the caller: this module sits below `econ`); it says rung 3 and why."""
    if row.get("unresolved"):
        return Grade(INSUFFICIENT, "the locus could not be read cleanly",
                     str(row.get("unresolved_reason") or "the genotype could not be oriented or counted"))   # whole: HV-12, no 160-character cut
    genes = _genes(row)
    pgx = {str(k).upper(): v for k, v in (pgx_genes or {}).items()}
    hit = sorted(g for g in genes if g in pgx)
    if hit:
        return Grade(GUIDELINE, "a pharmacogenomic guideline for your phenotype",
                     f"the CPIC or DPWG guideline for {pgx[hit[0]] or 'a drug'} at {hit[0]} applies to your phenotype")
    plp = {str(g).upper() for g in (clinvar_genes or ())}
    acmg = {str(g).upper() for g in (acmg_genes or ())}
    if genes & plp:
        if genes & acmg:
            return Grade(GUIDELINE, "ClinVar and the ACMG secondary-findings list",
                         "a pathogenic or likely pathogenic finding in a gene the ACMG recommends reporting")
        return Grade(ESTABLISHED, "ClinVar", "a pathogenic or likely pathogenic ClinVar finding in this gene")
    if no_guideline_action:
        return Grade(OBSERVATIONAL, "the program's evidence record: no guideline-supported action",
                     "no guideline directs a genotype-specific action on this result (see the economics section for the sources)")
    return Grade(OBSERVATIONAL, "the curated variant table",
                 "a published association held in the curated variant table; no guideline or ClinVar classification is recorded for it")


#: The grades whose basis is printed as visible text, not only in the tooltip (HV-12; the project's rule of 2026-11-29: what a grade rests on is
#: visible, readable by touch, by keyboard and in print). The two top grades name a guideline or ClinVar, which the row already shows.
VISIBLE_BASIS = frozenset({OBSERVATIONAL.key, PRELIMINARY.key, INSUFFICIENT.key})


def badge_html(g: Grade, *, show_basis: bool | None = None) -> str:
    """The grade as the reader sees it: the phrase in an outlined pill that inherits its text color (so it reads in light and dark mode),
    the record it came from in the tooltip and, for the grades in `VISIBLE_BASIS` (or when `show_basis` is True), as small text after it.
    `data-evidence` carries the rung for tests."""
    if show_basis is None:
        show_basis = g.rung.key in VISIBLE_BASIS
    pill = (f'<span class="evi evi-{g.rung.key}" data-evidence="{g.rung.key}" title="{_esc(g.rung.meaning + " Basis: " + g.basis + ".")}" '
            'style="display:inline-block;border:1px solid currentColor;border-radius:999px;padding:0 8px;margin:0 4px;font-size:.78em;'
            f'font-weight:600;white-space:nowrap">{_esc(g.rung.phrase)}</span>')
    return pill + (f'<small class="evi-basis">{_esc(g.basis)}.</small>' if show_basis else "")


#: THE EVIDENCE SCALE, one stylesheet for every page that shows `badge_html` grades (F2, Lane F): the five grades are told apart by fill and
#: border style, not by color alone: a solid fill, a tint, an outline, a dashed outline, a dotted outline. It overrides the inline outline
#: `badge_html` keeps for pages that do not load it. The colors are the page's own tokens: the main report's (`--acc`, `--txt`, `--muted`,
#: `--bg`, `report/components/report_css.py`) or, failing those, the standalone pages' (`--accent`, `--ink`, `--soft`, `--card`), so
#: light, dark and print follow the page. Each pairing reaches 4.5:1 in light and dark (`tests/unit/test_contrast_e6.py`).
EVIDENCE_SCALE_CSS = """
.evi{display:inline-block!important;border-radius:999px!important;padding:1px 9px!important;margin:0 6px!important;
  font-size:11.5px!important;font-weight:650!important;line-height:1.5!important;vertical-align:1px;white-space:nowrap}
.evi-guideline{background:var(--acc,var(--accent))!important;border:1.5px solid var(--acc,var(--accent))!important;
  color:var(--bg,var(--card))!important}
.evi-established{background:color-mix(in srgb,var(--acc,var(--accent)) 16%,transparent)!important;
  border:1.5px solid var(--acc,var(--accent))!important;color:var(--txt,var(--ink))!important}
.evi-observational{background:transparent!important;border:1.5px solid var(--muted,var(--soft))!important;color:var(--txt,var(--ink))!important}
.evi-preliminary{background:transparent!important;border:1.5px dashed var(--muted,var(--soft))!important;color:var(--muted,var(--soft))!important}
.evi-insufficient{background:transparent!important;border:1.5px dotted var(--muted,var(--soft))!important;color:var(--muted,var(--soft))!important}
"""


__all__ = [
    "CANDIDATE",
    "ESTABLISHED",
    "EVIDENCE_SCALE_CSS",
    "GUIDELINE",
    "INSUFFICIENT",
    "OBSERVATIONAL",
    "PHRASES",
    "POSITIVE_PRIORITIES",
    "PRELIMINARY",
    "RECORDED_TIERS",
    "RUNGS",
    "VISIBLE_BASIS",
    "Grade",
    "Rung",
    "badge_html",
    "display_priority",
    "grade_supplement",
    "grade_variant",
]
