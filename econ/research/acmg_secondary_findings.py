# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ACMG Secondary Findings v3.3, and the three traps in upgrading to it.

THE ENGINE TARGETED v3.2, WHICH IS SUPERSEDED. v3.3 was published in
2025 and the working group has committed to updating ANNUALLY, so a
pinned version is a recurring staleness liability rather than a
one-time fix.

THE CITATION ITSELF CHANGED. v3.2 is Miller DT et al.; for v3.3 the
first author is Lee K and Miller moved to last. Carrying "Miller DT et
al." forward onto v3.3 would be a mis-citation of the kind this project
has already had to correct twice.

THREE GENES ADDED, NONE REMOVED: 81 to 84. PLN (dilated
cardiomyopathy), ABCD1 (X-linked adrenoleukodystrophy) and CYP27A1
(cerebrotendinous xanthomatosis).

THE TRAP THAT MATTERS MOST IS A RESTRICTION THAT VANISHED. v3.2 carried
a footnote limiting RYR1 reporting to malignant-hyperthermia-associated
variants, because RYR1 also causes a neuromuscular phenotype that is
not the reportable one. In v3.3 that footnote is GONE and the RYR1 row
carries no footnote marker at all -- the constraint was moved out to an
external resource. The policy still holds. Anything that re-parses the
table to upgrade will silently drop it, turning a scoped finding into an
unscoped one. That is a widening of what gets reported, produced by an
edit that looks like a tidy-up.

ABCD1 INVERTS THE X-LINKED RULE THAT APPLIES TO ITS NEIGHBORS. The two
X-linked genes already on the list report heterozygous females. ABCD1
does not: a single heterozygous variant must NOT be reported. A parser
that generalizes "X-linked, so report heterozygotes" from the existing
entries gets this one wrong.

SOURCE THE LIST FROM THE PUBLIC-DOMAIN MIRROR, NOT THE JOURNAL TABLE.
The article carries no affirmative reuse grant -- the deposit says only
that it may be text-mined and used consistent with fair use, which
grants nothing about redistributing the list. An external resource
publishes the identical 84 symbols under a CC0 dedication. Gene symbols
match exactly; disease STRINGS do not, because the two use different
disease vocabularies, so a pipeline keyed on disease labels must
reconcile them while one keyed on gene symbol can swap cleanly.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.acmg_secondary_findings` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.acmg_secondary_findings"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "acmg_secondary_findings", _sys.modules[__name__])

from dataclasses import dataclass

# the list itself, its version and its PMID live in `risk/acmg_sf.py` (2026-11-23, lane B, B7), the one copy
from risk.acmg_sf import GENES_BY_SECTION, VERSION
from risk.acmg_sf import PMID as _LIST_PMID

SUPERSEDED_VERSION = "3.2"
CITATION = ("Lee K, Abul-Husn NS, Amendola LM, et al.; ACMG Secondary "
            "Findings Working Group. ACMG SF v3.3 list for reporting of "
            "secondary findings in clinical exome and genome sequencing. "
            "Genet Med 2025;27(8):101454.")
PMID = _LIST_PMID
SUPERSEDED_CITATION = ("Miller DT, Lee K, Abul-Husn NS, et al. ACMG SF "
                       "v3.2. Genet Med 2023;25(8):100866.")
SUPERSEDED_PMID = "37347242"
UPDATE_CADENCE = "annual"

#: CC0 mirror. Avoids the unresolved reuse question on the journal table.
MACHINE_READABLE_SOURCE = "https://search.clinicalgenome.org/api/genes/acmg"
MACHINE_READABLE_LICENCE = "CC0 1.0 Universal Public Domain Dedication"
MACHINE_READABLE_CAVEAT = (
    "Gene symbols match the published list exactly. Disease strings and "
    "identifiers do NOT: the mirror uses a different disease vocabulary "
    "from the published list, so a pipeline keyed on disease labels must "
    "reconcile them.")

ADDED_IN_V33: dict[str, str] = {
    "PLN": "dilated cardiomyopathy; autosomal dominant; all P and LP",
    "ABCD1": "X-linked adrenoleukodystrophy; hemizygous, homozygous or "
             "two heterozygous P/LP",
    "CYP27A1": "cerebrotendinous xanthomatosis; autosomal recessive; "
               "two P/LP variants",
}
REMOVED_IN_V33: tuple[str, ...] = ()

#: Considered and rejected this cycle. NEVER on the list, so absence
#: here is not a removal and must not be reported as one.
CONSIDERED_AND_REJECTED: dict[str, str] = {
    "ADA2": "decision deferred; penetrance data lacking in genomically "
            "ascertained populations",
    "GCK": "lack of phenotype severity, no recommended treatment",
    "RUNX1": "no demonstrated efficacy for cancer screening or bleeding "
             "prophylaxis",
    "SLC4A1": "not recommended this cycle",
}

GENE_COUNT_V32 = 81
GENE_COUNT_V33 = 84

#: THE LIST ITSELF, `GENES_BY_SECTION`, is imported above from `risk/acmg_sf.py`, where the screen's label can read it;
#: the note on its section tallies moved with it.



def genes() -> tuple[str, ...]:
    """The deduplicated v3.3 list."""
    return tuple(sorted({g for sec in GENES_BY_SECTION.values()
                         for g in sec}))


def genes_v32() -> tuple[str, ...]:
    """The previous list, derived by removing the three additions.

    Derived rather than transcribed: nothing was removed in this
    revision, so the earlier list is exactly this one minus what was
    added, and deriving it keeps the two from drifting apart.
    """
    return tuple(g for g in genes() if g not in ADDED_IN_V33)


@dataclass(frozen=True)
class ReportingConstraint:
    """A rule that narrows what may be reported for a gene."""

    gene: str
    rule: str
    still_in_force: bool
    in_published_table: bool
    why_it_matters: str


#: Constraints that a table re-parse would lose or invert.
CONSTRAINTS: tuple[ReportingConstraint, ...] = (
    ReportingConstraint(
        "RYR1",
        "report only P/LP variants associated with malignant "
        "hyperthermia, not the congenital myopathy phenotype",
        still_in_force=True, in_published_table=False,
        why_it_matters="The footnote carrying this was REMOVED from the "
                       "table in v3.3 and the constraint moved to an "
                       "external resource. A re-parse silently widens "
                       "RYR1 from a scoped finding to an unscoped one."),
    ReportingConstraint(
        "ABCD1",
        "a single heterozygous P/LP variant must NOT be reported",
        still_in_force=True, in_published_table=True,
        why_it_matters="Inverts the rule for the other X-linked genes on "
                       "the list, which DO report heterozygous females. "
                       "Generalizing from them gets this one wrong."),
    ReportingConstraint(
        "GLA",
        "heterozygous females ARE reported",
        still_in_force=True, in_published_table=True,
        why_it_matters="The counter-example that makes the ABCD1 rule "
                       "easy to miss."),
    ReportingConstraint(
        "OTC",
        "heterozygous females ARE reported",
        still_in_force=True, in_published_table=True,
        why_it_matters="As GLA."),
    ReportingConstraint(
        "TTN",
        "report only truncating variants",
        still_in_force=True, in_published_table=True,
        why_it_matters="The wording was rewritten in v3.3 and the "
                       "explicit splicing qualifier present in v3.2 is "
                       "absent from the new text. Flagged as a possible "
                       "operative change, NOT asserted as equivalent."),
)

#: Unchanged across both versions, and the rule most often broken.
VARIANTS_OF_UNCERTAIN_SIGNIFICANCE_ARE_NEVER_REPORTED = True
RECESSIVE_REQUIRES_TWO_VARIANTS = True


#: VERIFIED SYMBOL-FOR-SYMBOL against the public-domain mirror, which
#: returns the same 84 and the same members. That check mattered: a
#: transcription can reconcile on COUNT and still have wrong MEMBERS,
#: and two genes long associated with this list turned out to be absent
#: from the current version rather than missing from the transcription.
LIST_VERIFIED_AGAINST_MIRROR = True


def is_on_current_list(gene: str) -> bool:
    """Membership in the CURRENT version, not a historical one."""
    return gene.upper() in set(genes())


def reconcile_with(reporting_genes) -> dict:
    """Compare a consumer's gene set against the current list.

    Returns both directions, because they are different defects. A gene
    on the list but absent downstream is a finding that will not be
    reported. A gene downstream but off the list is a finding reported
    under an authority that no longer covers it -- and that direction is
    the easier one to miss, because nothing about it looks broken.
    """
    current = set(genes())
    downstream = {g.upper() for g in reporting_genes}
    return {
        "current_list": len(current),
        "downstream": len(downstream),
        "on_list_not_reported": sorted(current - downstream),
        "reported_not_on_list": sorted(downstream - current),
        "aligned": current == downstream,
    }


def is_superseded(version: str) -> bool:
    return version != VERSION


def constraints_lost_by_table_reparse() -> tuple[ReportingConstraint, ...]:
    """Constraints in force that the published table no longer carries."""
    return tuple(c for c in CONSTRAINTS
                 if c.still_in_force and not c.in_published_table)


def audit() -> dict:
    return {
        "current_version": VERSION,
        "gene_count": GENE_COUNT_V33,
        "gene_count_previous": GENE_COUNT_V32,
        "genes_listed": len(genes()),
        "list_reconciles": (len(genes()) == GENE_COUNT_V33
                            and len(genes_v32()) == GENE_COUNT_V32),
        "added": sorted(ADDED_IN_V33),
        "removed": list(REMOVED_IN_V33),
        "rejected_not_removed": sorted(CONSIDERED_AND_REJECTED),
        "constraints_lost_by_table_reparse": [
            c.gene for c in constraints_lost_by_table_reparse()],
        "list_verified_against_mirror": LIST_VERIFIED_AGAINST_MIRROR,
        "machine_readable_licence": MACHINE_READABLE_LICENCE,
        "update_cadence": UPDATE_CADENCE,
    }
