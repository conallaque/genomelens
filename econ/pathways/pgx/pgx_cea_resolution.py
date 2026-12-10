# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which CEA answered, whether its effect may be published, and its QALY.

THREE DEFECTS MET IN ONE PLACE and they are easy to mistake for each
other, so this module keeps them apart.

FIRST, THE MATCHER SILENTLY MISSED ENTRIES IT HAD. `PGX_CEA` holds a
gene-drug pair for abacavir and one for thiopurines, and a finding
labeled with its GENOTYPE reached neither. The key was normalized --
`HLA-B*57:01` had its asterisk stripped -- while the label was not, so
`hla-b57:01` was searched for inside `hla-b*57:01 positive` and not
found. `TPMT-NUDT15` failed differently: it is a compound key and no
single gene token equals it. Only a DRUG-labeled finding matched, so
`abacavir hypersensitivity risk` resolved and `HLA-B*57:01 positive`
did not. A genotype label is the normal form in a pharmacogenomic
report, which means the common case fell through to generic parameters
while the uncommon one worked. The module's own docstring warns that
constant-collapse is "how nine unrelated findings once reported the
same averted cost"; this was that failure, for pathways present in the
table. Aliases are therefore DECLARED here rather than derived from
the key, because deriving them is what broke.

SECOND, THE EFFECT GATE DID NOT REACH THIS CODE PATH AT ALL. The gate
that refuses to publish an unsupported effect governs the conditional
model and the qualified surface. It does not govern value-of-
information, which reads `rrr` straight from `PGX_CEA` -- so a pathway
the gate had refused still published a number here. That is the same
defect as failing open, surviving in a second place because the two
surfaces were fixed independently. Nothing is inferred from a key's
shape: an unmappable key FAILS CLOSED by declaration, because "there
is no gate for this" and "this passed its gate" are opposite states
and a `.get()` returning empty string conflates them.

THIRD, THE TWO REGISTRIES DISAGREE ON EVERY QALY -- AND ON ONE COST.
Where `PGX_ECONOMICS` and `PGX_CEA` describe the same pathway, every
probability agrees exactly, every utility differs -- by 1.6x, 1.67x,
1.75x and 3.0x -- and the thiopurine event cost differs by 1.39x,
while BOTH cite the same source in every case. Identical values prove
a shared origin; divergent ones prove those parameters were not read
off that origin. They cannot have been, because of GENRE: a cost-
effectiveness analysis reports its own cost inputs but CONSUMES a
utility from elsewhere, and a CPIC dosing guideline contains neither
costs nor utilities at all. So the disagreement is not a discrepancy
to reconcile by choosing. Picking one, or averaging, would assert that
an invented number is correct.

AND AGREEMENT IS NOT SOURCING, which is the trap in the cost side. It
would be tempting to withhold the unsourced utility, publish the cost
component alone, and call the result an honest cost offset. But the
argument that convicts the utilities applies verbatim to the costs:
two tables descended from one origin agreeing with each other is not
evidence that either traces to a paper. Checked by genre, the
thiopurine and simvastatin event costs are cited to CPIC dosing
guidelines, which publish no costs -- and the thiopurine figure
additionally disagrees with itself across the two tables. So
cost-only would relocate the defect rather than close it. Both
components are withheld, and the consequence is stated plainly
because it is a real result about the evidence base rather than a
failure of the engine: NO PHARMACOGENOMIC PATHWAY IN THIS TABLE
PRICES ANYTHING.

SINCE 2026-10-14 BOTH REGISTRIES CARRY SOURCED FIGURES. `econ/pgx_pathways.py`
read each pathway's probability, effect, event cost and utility from its
source -- abacavir's from its cost-effectiveness analysis's Table 1,
clopidogrel's from TAILOR-PCI and Limdi 2020, TPMT's from TOPIC and Roberts
2025, DPYD's from Brooks 2022 -- and both `PGX_ECONOMICS` and `PGX_CEA` now
carry them, so the divergences above are gone except SLCO1B1's, and the
provenance flags below say SOURCED where a figure traces to a source.

WHICH MOVES THE REFUSAL, NOT THE RESULT. The thing that now stops a pathway
whose effect passes is the EXPOSURE: this surface multiplies by `p_rx`, a
lifetime chance of being prescribed the drug, and no source states one for
any pair. So `priceable` asks a fourth question, and nothing here prices.
The attribution model reaches exposure differently, through sourced
trigger events (econ/pgx_triggers.py), and resolves it for clopidogrel and
DPYD only. The thiopurine key carries TPMT's figures while a NUDT15 label
also resolves to it, so it must be split before it may ever price.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pgx_cea_resolution` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pgx_cea_resolution"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pgx_cea_resolution", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum

from econ.parameters.currency import usd as _usd


class KeyResolution(str, Enum):
    """Why a `PGX_CEA` key does or does not have a reviewed effect."""

    #: Maps to a reviewed pathway whose effect gate passes.
    EFFECT_SUPPORTED = "EFFECT_SUPPORTED"
    #: Maps to a reviewed pathway whose effect gate refuses.
    EFFECT_REFUSED = "EFFECT_REFUSED"
    #: Maps to a real pathway that the effect registry has not reviewed.
    #: Unreviewed is not supported.
    PATHWAY_UNREVIEWED = "PATHWAY_UNREVIEWED"
    #: Not a pathway at all -- an averaged placeholder. It cannot pass a
    #: gate because there is no specific claim for a gate to assess.
    NO_PATHWAY = "NO_PATHWAY"

    @property
    def permits_a_published_effect(self) -> bool:
        return self is KeyResolution.EFFECT_SUPPORTED


class QalyProvenance(str, Enum):
    UNSOURCED_AND_DISPUTED = "UNSOURCED_AND_DISPUTED"
    UNSOURCED = "UNSOURCED"
    SOURCED = "SOURCED"

    @property
    def permits_monetising_health(self) -> bool:
        return self is QalyProvenance.SOURCED


@dataclass(frozen=True)
class KeyRecord:
    key: str
    #: Every surface form that should resolve to this key. Declared, not
    #: derived. Matched after normalizing BOTH sides identically.
    aliases: tuple[str, ...]
    #: The pathway in `econ.intervention_effect`, or "" where none
    #: exists. An empty pathway is a declared state, not a lookup miss.
    pathway: str
    #: What the other registry holds for the same pathway, and what this
    #: one holds. Recorded so the divergence is visible where it is
    #: consumed rather than only in a comment.
    qaly_here: float | None
    qaly_other_registry: float | None
    qaly_provenance: QalyProvenance
    #: The event cost, and what the other registry holds for it. Added
    #: after the docstring above claimed the costs all agreed: the
    #: thiopurine figure does not, and a divergence tracked nowhere is
    #: a divergence nobody can act on.
    cost_here: float | None = None
    cost_other_registry: float | None = None
    cost_provenance: QalyProvenance = QalyProvenance.UNSOURCED
    note: str = ""
    #: The source of `PGX_CEA`'s `p_rx`, the chance of being prescribed
    #: the drug at least once over ten years (it said lifetime). Empty is UNSOURCED, which refuses the key.
    exposure_source: str = ""

    @property
    def qaly_ratio(self) -> float | None:
        if not self.qaly_here or self.qaly_other_registry is None:
            return None
        return round(self.qaly_other_registry / self.qaly_here, 2)

    @property
    def cost_ratio(self) -> float | None:
        if not self.cost_here or self.cost_other_registry is None:
            return None
        return round(self.cost_other_registry / self.cost_here, 2)


KEYS: dict[str, KeyRecord] = {
    "HLA-B*57:01/abacavir": KeyRecord(
        "HLA-B*57:01/abacavir",
        ("hla-b*57:01", "hlab5701", "hla-b5701", "hla b 57:01", "abacavir"),
        "abacavir", 0.116, 0.116, QalyProvenance.SOURCED,
        cost_here=_usd(2918.89, 2024), cost_other_registry=_usd(2918.89, 2024),
        cost_provenance=QalyProvenance.SOURCED,
        exposure_source="A TEN-YEAR, DERIVED, LABELED default exposure (2026-10-15, docs/research/hema/prx_research.json): 0.0004, from abacavir's 0.16% five-year first exposure (Schildcrout 2012, PMID 22739144) and a lifetime HIV risk of about 1 in 120 at an assumed 0.15 abacavir share. Not a measurement for a general adult.",
        note="The genotype label missed this entry entirely before "
             "aliases were declared. Its effect gate PASSES -- the only "
             "one in the portfolio that does -- which is exactly why "
             "being priced generically mattered."),
    "CYP2C19/clopidogrel": KeyRecord(
        "CYP2C19/clopidogrel", ("cyp2c19", "clopidogrel"),
        "clopidogrel", 1.9957, 1.9957, QalyProvenance.SOURCED,   # lifetime event 2026-10-15 (was 0.12 and 27,840, one year)
        cost_here=_usd(23847.18, 2024), cost_other_registry=_usd(23847.18, 2024),
        cost_provenance=QalyProvenance.SOURCED,
        exposure_source="A TEN-YEAR, DERIVED, LABELED default exposure (2026-10-15, docs/research/hema/prx_research.json): 0.02 = PCI with clopidogrel over ten years (the exposed population p_adr was measured in), from 12.0% five-year first exposure in a clinic population, Schildcrout 2012, PMID 22739144, and 637,650 PCIs in 2017, PMID 32912447. Not a measurement for a general adult.",
        note="Matched correctly and published anyway. Its registered "
             "0.50 relative risk reduction is the figure TAILOR-PCI was "
             "POWERED to detect and did not find."),
    "TPMT-NUDT15/thiopurine": KeyRecord(
        "TPMT-NUDT15/thiopurine",
        ("tpmt", "thiopurine", "azathioprine",
         "mercaptopurine", "6-mp"),
        "thiopurines_azathioprine_6_mercaptopurine",
        0.033, 0.033, QalyProvenance.SOURCED,
        cost_here=_usd(117.53, 2024), cost_other_registry=_usd(117.53, 2024),
        # a labeled default, not a sourced cost: UNSOURCED is still true
        cost_provenance=QalyProvenance.UNSOURCED,
        exposure_source="A TEN-YEAR, DERIVED, LABELED default exposure (2026-10-15, docs/research/hema/prx_research.json): 0.006 over ten years from azathioprine's 1.7% five-year first exposure (Schildcrout 2012, PMID 22739144) and the prevalence of inflammatory bowel disease (1.3%), transplant and leukemia, at assumed treatment shares. Not a measurement for a general adult.",
        note="Split 2026-10-15: the key keeps the compound NAME but answers for TPMT only. The 'nudt15' alias was removed, so a NUDT15 "
             "label no longer resolves to it (NUDT15's effect is not established, and its production row books nothing: review F1); it "
             "carries TPMT's figures and TPMT's measured effect."),
    "SLCO1B1/simvastatin": KeyRecord(
        "SLCO1B1/simvastatin", ("slco1b1", "simvastatin"),
        "simvastatin_myopathy_avoidance",
        0.01, 0.01, QalyProvenance.UNSOURCED,   # synced 2026-10-15 (review F4); was 0.05 here and 0.15 in the production table
        cost_here=_usd(401.47, 2024), cost_other_registry=_usd(401.47, 2024),   # was 6,000 in both (an unsourced rhabdomyolysis-scale figure)
        cost_provenance=QalyProvenance.SOURCED,
        exposure_source="A TEN-YEAR, DERIVED, LABELED default exposure (2026-10-15, docs/research/hema/prx_research.json): 0.04 for simvastatin over ten years (Schildcrout 33.3% five-year first exposure in a clinic population, Samwald 8.2% four-year incident use aged 40-64, both falling about 64% from 2014 to 2024); the muscle-symptom rate p_adr is for high-dose use, so the exposed population is smaller still. Not a measurement for a general adult.",
        note="Event-matched on 2026-10-15 to a muscle symptom (PRIMO 10.5%): "
             "the cost is the outpatient episode blended with the admitted "
             "share, and the utility is a labeled default, because no source "
             "gives one. It was the widest divergence in the portfolio at "
             "threefold on the utility and the cited source is a CPIC "
             "dosing guideline, which contains no utilities at all."),
    "DPYD/fluoropyrimidine": KeyRecord(
        "DPYD/fluoropyrimidine",
        ("dpyd", "fluoropyrimidine", "capecitabine", "fluorouracil",
         "5-fu"),
        "", 0.179, None, QalyProvenance.SOURCED,
        cost_here=_usd(5408.31, 2024), cost_other_registry=None,
        cost_provenance=QalyProvenance.SOURCED,
        exposure_source="A TEN-YEAR, DERIVED, LABELED default exposure (2026-10-15, docs/research/hema/prx_research.json): 0.005 over ten years from cancer incidence at assumed systemic fluoropyrimidine shares (colorectal 3.9% lifetime x the repo's 0.269 treated share, breast, gastric). Not a measurement for a general adult.",
        note="A REAL PATHWAY THE EFFECT REGISTRY HAS NEVER REVIEWED, "
             "and arguably the strongest evidence base in "
             "pharmacogenomics. Unreviewed is not supported, so it "
             "fails closed here -- but it is a research gap rather "
             "than a refusal, and it is the most promising item on "
             "this list."),
    "PGx-generic": KeyRecord(
        "PGx-generic", (), "", 0.08, None, QalyProvenance.UNSOURCED,
        cost_here=9000.0, cost_other_registry=None,
        cost_provenance=QalyProvenance.UNSOURCED,
        note="NOT A PATHWAY BUT AN AVERAGE, and its 0.50 relative risk "
             "reduction is the same round invented figure the effect "
             "audit found matches no published source on any pathway. "
             "It remains the declared destination for findings whose "
             "pair is absent from the table -- naming the gap is right "
             "-- but a labeled placeholder is still not an effect, so "
             "it may not publish one."),
}

#: Keys that legitimately have no gene alias and must never be matched
#: by label. Kept explicit so an empty alias tuple reads as a decision.
UNMATCHABLE = ("PGx-generic",)


def _norm(text: str) -> str:
    """Normalize BOTH sides identically. The asymmetry here was the bug."""
    return (text or "").lower().replace("*", "").replace(" ", "")


def match(label: str) -> str:
    """Resolve a free-text finding label onto a `PGX_CEA` key.

    Falls back to the declared placeholder rather than raising, because
    an unmatched finding must still be REPORTED. What it may not do is
    inherit the placeholder's effect, which `resolve` decides.
    """
    low = _norm(label)
    for key, rec in KEYS.items():
        if key in UNMATCHABLE:
            continue
        for alias in rec.aliases:
            if _norm(alias) in low:
                return key
    return "PGx-generic"


def resolve(key: str) -> KeyResolution:
    """Whether this key's effect may be published. FAILS CLOSED."""
    rec = KEYS.get(key)
    if rec is None:
        return KeyResolution.NO_PATHWAY
    if not rec.pathway:
        return (KeyResolution.NO_PATHWAY if key in UNMATCHABLE
                else KeyResolution.PATHWAY_UNREVIEWED)
    from econ.methods.intervention_effect import EFFECTS, may_publish
    if rec.pathway not in EFFECTS:
        return KeyResolution.PATHWAY_UNREVIEWED
    return (KeyResolution.EFFECT_SUPPORTED if may_publish(rec.pathway)
            else KeyResolution.EFFECT_REFUSED)


def may_publish_effect(key: str) -> bool:
    return resolve(key).permits_a_published_effect


def may_monetise_health(key: str) -> bool:
    """Separate from the effect question, and it has to be.

    An effect gate speaks to the relative risk reduction. It says
    nothing about the utility attached to the averted event, and here
    every utility is unsourced -- so letting the effect gate's pass
    carry the QALY would promote a disputed number on unrelated
    evidence.
    """
    rec = KEYS.get(key)
    return bool(rec and rec.qaly_provenance.permits_monetising_health)


def may_monetise_cost(key: str) -> bool:
    """Whether the event cost may be priced.

    Separate from both the effect and the utility. Withholding an
    unsourced utility and publishing the cost alone would have looked
    like the conservative move; it is not, because the reasoning that
    convicts the utilities convicts these costs too.
    """
    rec = KEYS.get(key)
    return bool(rec and rec.cost_provenance.permits_monetising_health)


def priceable(key: str) -> tuple[bool, str]:
    """THE SINGLE DECISION: may this key be priced, and if not, why.

    Three independent requirements, reported by the FIRST that fails so
    the reason names a cause rather than a symptom. An effect gate pass
    does not carry the utility, and a utility refusal does not by
    itself condemn the cost -- they are asked separately because they
    fail for different reasons and would be closed by different work.
    """
    res = resolve(key)
    if not res.permits_a_published_effect:
        return False, res.value
    if not may_monetise_cost(key) and not may_monetise_health(key):
        return False, "PARAMETERS_UNSOURCED"
    rec = KEYS.get(key)
    if rec is None or not rec.exposure_source:
        return False, "EXPOSURE_UNSOURCED"
    return True, "PRICEABLE"


def divergences() -> dict[str, float]:
    """Pathways where the two registries disagree, and by how much."""
    return {k: r.qaly_ratio for k, r in KEYS.items()
            if r.qaly_ratio is not None and r.qaly_ratio != 1.0}


#: The `PGX_ECONOMICS` gene that prices the same decision as each `PGX_CEA` key. Declared, not derived, like the aliases above.
_PRODUCTION_GENE = {
    "HLA-B*57:01/abacavir": "HLA-B*57:01", "CYP2C19/clopidogrel": "CYP2C19", "TPMT-NUDT15/thiopurine": "TPMT",
    "DPYD/fluoropyrimidine": "DPYD", "SLCO1B1/simvastatin": "SLCO1B1",
}


def p_rx_divergences() -> dict[str, dict]:
    """Where the production table and the value-of-information table carry a different `p_rx` for one decision.

    THE TWO SURFACES DO NOT AGREE ON EXPOSURE, ON PURPOSE (project, 2026-10-15). `PGX_CEA` carries the derived ten-year defaults;
    `PGX_ECONOMICS` keeps its older round numbers because its rows print whole dollars and the sourced values would print most of them as
    $0. Syncing is the project's decision. Read live from both tables, so it cannot go stale; `value_per_carrier_*` are the production row's
    own `round(p_rx x p_adr x rrr x adr_cost)` at each p_rx, and `prints_as_*` is that figure as the row prints it (whole dollars)."""
    from econ.totals.health_economics import PGX_ECONOMICS
    from econ.voi.value_of_information import PGX_CEA
    out: dict[str, dict] = {}
    for key, gene in _PRODUCTION_GENE.items():
        e, voi = PGX_ECONOMICS[gene], PGX_CEA[key]["p_rx"]
        if e["p_rx"] == voi:
            continue
        chain = e["p_adr"] * e["rrr"] * e["adr_cost"]
        out[key] = {
            "production_gene": gene, "production_p_rx": e["p_rx"], "value_of_information_p_rx": voi,
            "ratio": round(e["p_rx"] / voi, 2),
            "value_per_carrier_production": round(e["p_rx"] * chain, 4), "value_per_carrier_if_synced": round(voi * chain, 4),
            "prints_as_production": round(e["p_rx"] * chain), "prints_as_if_synced": round(voi * chain)}
    return out


def audit() -> dict:
    from collections import Counter
    res = Counter(resolve(k).value for k in KEYS)
    return {
        "keys": len(KEYS),
        "resolutions": dict(res),
        "may_publish_effect": sorted(k for k in KEYS
                                     if may_publish_effect(k)),
        "may_monetise_health": sorted(k for k in KEYS
                                      if may_monetise_health(k)),
        "qaly_divergences": divergences(),
        "p_rx_divergences": p_rx_divergences(),
        "cost_divergences": {k: r.cost_ratio for k, r in KEYS.items()
                             if r.cost_ratio not in (None, 1.0)},
        "may_monetise_cost": sorted(k for k in KEYS if may_monetise_cost(k)),
        "exposure_unsourced": sorted(k for k in KEYS
                                     if not KEYS[k].exposure_source),
        "priceable": sorted(k for k in KEYS if priceable(k)[0]),
        "refusal_reasons": {k: priceable(k)[1] for k in sorted(KEYS)
                            if not priceable(k)[0]},
    }
