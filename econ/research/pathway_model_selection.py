# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Choose the strongest available model per pathway, and say which it is.

PART LI. A synthesized decision model is acceptable. It must simply say
that it is one, and it must step aside when a direct published model
exists for the same decision.

THE PREFERENCE ORDER IS NOT ABOUT QUALITY OF ARITHMETIC. Both model
kinds here compute a net monetary benefit and the synthesized one is
arguably tidier. The published model wins because its parameters were
estimated against the decision it prices, its usual-care arm is observed
practice, and its harms were counted by people who had to defend them.
The synthesized model's inputs are round numbers this repository chose.

WHY SELECTION HAS TO BE EXPLICIT rather than "use the best one". The two
models answer the same clinical question with DIFFERENT denominators --
the synthesized model is per identified carrier, the published one per
patient tested -- so silently swapping them would change the meaning of
the number while leaving its label intact. That is the failure this
module exists to make impossible: the selection is returned alongside
the value, and the denominator travels with it.

A SELECTED MODEL CAN STILL DECLINE TO PUBLISH. Where the intervention
effect behind a synthesized model was refuted, selection does not
rescue it -- there is nothing to select.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.pathway_model_selection` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pathway_model_selection"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pathway_model_selection", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum

from econ.parameters.params import value as _param_value


class ModelBasis(str, Enum):
    DIRECT_PUBLISHED_ECONOMIC_MODEL = "DIRECT_PUBLISHED_ECONOMIC_MODEL"
    SYNTHESIZED_DECISION_MODEL = "SYNTHESIZED_DECISION_MODEL"
    NONE_AVAILABLE = "NONE_AVAILABLE"

    @property
    def rank(self) -> int:
        return {"DIRECT_PUBLISHED_ECONOMIC_MODEL": 2,
                "SYNTHESIZED_DECISION_MODEL": 1,
                "NONE_AVAILABLE": 0}[self.value]


@dataclass(frozen=True)
class SelectedModel:
    """Which model priced a pathway, and on whose behalf."""

    pathway: str
    basis: ModelBasis
    denominator: str | None
    nmb: float | None
    comparator: str | None
    why_selected: str
    alternative_considered: str | None = None

    def as_dict(self) -> dict:
        return {
            "pathway": self.pathway, "basis": self.basis.value,
            "denominator": self.denominator, "nmb": self.nmb,
            "comparator": self.comparator,
            "why_selected": self.why_selected,
            "alternative_considered": self.alternative_considered,
        }


#: Pathways with a direct published model, and the builder that returns it.
_DIRECT: dict[str, str] = {"clopidogrel": "vha_antiplatelet"}


def _direct_model(pathway: str, wtp: float):
    if _DIRECT.get(pathway) != "vha_antiplatelet":
        return None
    from econ.research.vha_antiplatelet_model import build
    return build()


def select(pathway: str, gene: str | None = None, *,
           wtp: float = _param_value("wtp_per_qaly")) -> SelectedModel:
    """Pick the model that should price this pathway."""
    direct = _direct_model(pathway, wtp)
    if direct is not None and direct.net_monetary_benefit(wtp) is not None:
        return SelectedModel(
            pathway=pathway,
            basis=ModelBasis.DIRECT_PUBLISHED_ECONOMIC_MODEL,
            denominator=direct.denominator,
            nmb=direct.net_monetary_benefit(wtp),
            comparator=direct.comparator,
            why_selected=(
                "A published evaluation prices this exact decision "
                "against observed usual care and counts the harm the "
                "intervention causes. Its parameters were estimated for "
                "this question rather than chosen here."),
            alternative_considered=(
                "The synthesized two-arm model, which is per identified "
                "carrier rather than per patient tested and whose "
                "inputs are order-of-magnitude defaults."))

    if gene:
        from econ.research.conditional_pgx_model import build as build_synth
        from econ.totals.health_economics import PGX_ECONOMICS
        spec = PGX_ECONOMICS.get(gene)
        if spec is not None:
            m = build_synth(gene=gene, drug=spec.get("drug", ""), spec=spec,
                            wtp=wtp,
                            exposure_probability=spec.get("p_rx"))
            if not m.effect_supported:
                return SelectedModel(
                    pathway=pathway, basis=ModelBasis.NONE_AVAILABLE,
                    denominator=None, nmb=None, comparator=None,
                    why_selected=(
                        "No model is selected. The only candidate rests "
                        "on an intervention effect that randomized "
                        "trials looked for and did not find, and "
                        "selection cannot rescue a refuted effect."))
            return SelectedModel(
                pathway=pathway,
                basis=ModelBasis.SYNTHESIZED_DECISION_MODEL,
                denominator=m.denominator, nmb=m.reportable_nmb,
                comparator=m.comparator,
                why_selected=("No published evaluation prices this "
                              "decision, so a two-arm model is "
                              "synthesized and labeled as such."))

    return SelectedModel(
        pathway=pathway, basis=ModelBasis.NONE_AVAILABLE, denominator=None,
        nmb=None, comparator=None,
        why_selected="No published model and no registered parameters.")


def selection_report(wtp: float = _param_value("wtp_per_qaly")) -> dict:
    """Which basis priced each registered pathway."""
    from econ.methods.exposure_semantics import PRX_SEMANTICS
    from econ.research.conditional_pgx_model import _PATHWAY_FOR_GENE

    gene_for = {p: g for g, p in _PATHWAY_FOR_GENE.items()}
    rows = []
    for pathway in sorted(PRX_SEMANTICS):
        rows.append(select(pathway, gene_for.get(pathway),
                           wtp=wtp).as_dict())
    return {
        "pathways": len(rows),
        "direct_published": sum(
            r["basis"] == ModelBasis.DIRECT_PUBLISHED_ECONOMIC_MODEL.value
            for r in rows),
        "synthesized": sum(
            r["basis"] == ModelBasis.SYNTHESIZED_DECISION_MODEL.value
            for r in rows),
        "none_available": sum(
            r["basis"] == ModelBasis.NONE_AVAILABLE.value for r in rows),
        "rows": rows,
    }
