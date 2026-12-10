# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What an alpha-globin copy number read from the sequencing reads means for a couple's risk (G3 H-22 / D-A-112, the reproductive half, 2026-12-03; the coordinator's ruling of the same day).

Layer: econ. Pure arithmetic over sourced constants; no I/O. `alpha_globin_reproductive(total_cn, ancestry)` takes the copies of the alpha-globin gene unit `core.hba_reads` reads (four is the usual: two genes on each
chromosome) and returns an informational record, every value labeled Estimated, that is shown beside the reproductive table and added to no total. The cases, the frequencies, the cost and what none of it says are in
tests/unit/test_alpha_globin_reproductive_rows_h_22.py's docstring.

THE INHERITANCE. A child receives one of each parent's two chromosomes. -alpha/alpha alpha (one gene missing, silent) and --/alpha alpha (two genes missing on ONE chromosome, "cis": alpha-thalassemia trait) are the two
carrier states. A child with --/-alpha has Hb H disease; with --/-- has Hb Bart's hydrops fetalis. From a -alpha/alpha alpha parent and a --/alpha alpha parent: one chance in four of --/-alpha. From two --/alpha alpha
parents: one in four of --/--. From a -alpha/-alpha parent (trans) and a --/alpha alpha parent: every gamete of the first carries -alpha, so one in two of --/-alpha.

THE LIMIT. Two copies are -- on one chromosome or -alpha on each, and short reads do not phase them: both are shown, weighted by how often each occurs in the cited populations (Hardy-Weinberg from the carrier
frequencies: cis carriers 2q vs trans homozygotes q^2 with q half the single-gene-deletion carrier frequency). A population with no cited frequency here is not priced.
"""
from __future__ import annotations

from core.provenance_labels import ESTIMATED

#: (population, cis --SEA carriers, single-gene-deletion carriers (-alpha3.7 plus -alpha4.2), people screened, citation): the two populations whose carrier counts are cited
_POPULATIONS = (
    ("Vietnam, 5,880 pregnant women", 254, 66 + 45, 5880, "PMID 35993587, Lam et al., Hemoglobin 2022"),
    ("Chongqing, China, 1,057 preschool children", 10, 30 + 5, 1057, "PMID 24857212, Yu et al., Zhonghua Xue Ye Xue Za Zhi 2014 (the study's percentages of 55 carriers: --SEA 18.18%, -alpha3.7 54.55%, -alpha4.2 9.08%)"),
)
#: African single-gene deletion: the -alpha3.7 allele frequency in 1,186 randomly selected people on Bioko Island, Equatorial Guinea (452 heterozygous and 85 homozygous): 52.4% (PMID 25915902, Lin et al., PLoS One 2015)
_AFRICAN_Q = 0.524
#: excess annual cost of non-transfusion-dependent alpha- or beta-thalassemia, US adults, 2013-2021 claims: $29,107 against $9,042 for matched controls (PMID 41632448, Langer et al., J Med Econ 2026)
HB_H_EXCESS_ANNUAL_USD = 29_107 - 9_042
COST_SOURCE = "PMID 41632448, Langer et al., J Med Econ 2026: $29,107 a year against $9,042 for matched controls, adults, MarketScan claims 2013-2021"
SOURCES_TEXT = ("; ".join(f"{p[0]}: {p[4]}" for p in _POPULATIONS) + f"; African single-gene deletion frequency: PMID 25915902, Lin et al., PLoS One 2015 (-alpha3.7 allele 52.4% of 1,186 randomly selected people, Bioko Island); Hb H disease cost: {COST_SOURCE}. "
                "The cost is an annual excess for adults and is not a lifetime figure; Hb Bart's hydrops fetalis has no cost sourced here")


def _asian_cis() -> list[float]:
    return [c / n for _, c, _, n, _ in _POPULATIONS]


def _asian_q() -> list[float]:
    return [s / n / 2.0 for _, _, s, n, _ in _POPULATIONS]


_LO = min(_asian_cis())
_DEFAULT_WORDS = ("a placeholder, not a measured frequency: no population frequency of the partner's two-gene (cis) deletion was found for this group, so the range is {frac} of the lowest cited figure "
                  "({lo:.2%}, Chongqing), which keeps the arithmetic visible; replace it when a population frequency is cited")


def _groups() -> dict[str, dict]:
    """ancestry group -> {"cis": (low, high) partner carrier frequency of a two-gene cis deletion, "q": (low, high) single-gene-deletion allele frequency, "kind": "cited" | "default", "basis": words}.

    East and Southeast Asian: the two cited populations. African: the cis range is a labeled default (cis deletions are rare there and the screen of 1,186 people typed -alpha3.7, a single-gene deletion); the single-gene deletion
    frequency is cited. Every other group's cis range and single-gene frequency are labeled defaults built from the cited Asian figures, because no population frequency was found; they are placeholders and say so."""
    q_asia = (min(_asian_q()), max(_asian_q()))
    return {
        "East Asian": {"cis": (min(_asian_cis()), max(_asian_cis())), "q": q_asia, "kind": "cited", "paired": True,
                       "basis": "the cis (--SEA) carrier frequency in Chongqing (0.95%) and Vietnam (4.32%); the screened populations, not a claim about this person's partner"},
        "African": {"cis": (_LO / 100, _LO / 10), "q": (_AFRICAN_Q, _AFRICAN_Q), "kind": "default", "paired": False,
                    "basis": _DEFAULT_WORDS.format(frac="one hundredth to one tenth", lo=_LO) + "; cis deletions are rare in African populations, and the single-gene deletion frequency (-alpha3.7, 52.4%) is cited (PMID 25915902)"},
        "European": {"cis": (_LO / 100, _LO / 10), "q": q_asia, "kind": "default", "paired": False,
                     "basis": _DEFAULT_WORDS.format(frac="one hundredth to one tenth", lo=_LO) + "; cis deletions are very rare in European populations"},
        "Mediterranean / Middle Eastern": {"cis": (_LO / 10, _LO), "q": q_asia, "kind": "default", "paired": False,
                                           "basis": _DEFAULT_WORDS.format(frac="one tenth to all", lo=_LO) + "; cis deletions (--MED, -(alpha)20.5) occur in these populations (PMID 23215864 found both in Kurdish adults selected for small red cells) but no population frequency was found"},
        "South Asian": {"cis": (_LO / 10, _LO), "q": q_asia, "kind": "default", "paired": False, "basis": _DEFAULT_WORDS.format(frac="one tenth to all", lo=_LO)},
        "Hispanic": {"cis": (_LO / 100, _LO / 10), "q": q_asia, "kind": "default", "paired": False,
                     "basis": _DEFAULT_WORDS.format(frac="one hundredth to one tenth", lo=_LO) + "; the group mixes European, Native American and African ancestry"},
    }


_ALIASES = {"east asian": "East Asian", "southeast asian": "East Asian", "asian": "East Asian", "african": "African", "african american": "African", "european": "European", "south asian": "South Asian",
            "hispanic": "Hispanic", "admixed american": "Hispanic", "middle eastern": "Mediterranean / Middle Eastern", "mediterranean": "Mediterranean / Middle Eastern",
            "mediterranean / middle eastern": "Mediterranean / Middle Eastern"}


def group_for(ancestry) -> str:
    """The frequency group for the program's ancestry name; an unrecognized or absent name uses the European default, as the program's carrier tables do."""
    return _ALIASES.get(str(ancestry or "").strip().lower(), "European")


def _weights(g: dict) -> tuple[float, tuple[float, float]]:
    """P(cis | two copies) for a group, from the carrier frequency c of the two-gene cis deletion against q squared, q the single-gene-deletion allele frequency (Hardy-Weinberg), as a point (the middle of the range) and a range."""
    if g.get("paired"):
        w = [c / (c + q * q) for c, q in zip(_asian_cis(), _asian_q(), strict=True)]
        return sum(w) / len(w), (min(w), max(w))
    lo = g["cis"][0] / (g["cis"][0] + g["q"][1] ** 2)
    hi = g["cis"][1] / (g["cis"][1] + g["q"][0] ** 2)
    return (lo + hi) / 2, (lo, hi)


def _rec(state, statement, scenarios, group, flag=""):
    gs = _groups()
    ctx = [{"group": n, "kind": v["kind"], "partner_cis_frequency_range": v["cis"], "basis": v["basis"]} for n, v in gs.items() if n != group]
    return {"state": state, "label": ESTIMATED, "statement": statement, "scenarios": scenarios, "flag": flag, "sources_text": SOURCES_TEXT, "informational": True,
            "ancestry_used": group, "ancestry_context": ctx}


def alpha_globin_reproductive(total_cn, ancestry) -> dict | None:
    """The informational reproductive record for `total_cn` copies of the alpha-globin gene unit, or None where there is nothing to say (no count, or a triplication, which the existing model prices).

    The person's ancestry group (the program's ancestry call) selects the partner frequencies; every other group is carried as context. A group with no cited frequency uses a labeled default and says so."""
    if not isinstance(total_cn, int):
        return None
    group = group_for(ancestry)
    g = _groups()[group]
    rng = g["cis"]
    kind = g["kind"]
    if total_cn >= 5:
        return None
    if total_cn == 4:
        return _rec("no_deletion_suggested", "Four copies of the alpha-globin gene unit: no alpha-globin gene deletion is suggested by the read depth (alpha alpha / alpha alpha). A screen from short reads: it does not look "
                    "for point variants such as hemoglobin Constant Spring.", [], group)
    if total_cn == 3:
        cost = (rng[0] * 0.25 * HB_H_EXCESS_ANNUAL_USD, rng[1] * 0.25 * HB_H_EXCESS_ANNUAL_USD)
        return _rec("single_gene_deletion_carrier",
                    "Three copies of the alpha-globin gene unit: a single-gene deletion carrier (-alpha / alpha alpha), silent in the person. A child has Hb H disease only if the partner carries a two-gene deletion on one "
                    "chromosome (--/alpha alpha): one chance in four with such a partner, so partner testing is the relevant step.",
                    [{"arrangement": "-alpha / alpha alpha", "child_condition": "Hb H disease", "transmission": 0.25, "partner_cis_frequency_range": rng, "frequency_kind": kind, "frequency_basis": g["basis"],
                      "expected_cost_per_pregnancy_range": cost,
                      "note": "expected cost per pregnancy = the partner's cis carrier frequency x 1/4 x the excess annual cost of Hb H disease; an annual figure, not a lifetime one"}], group)
    if total_cn == 2:
        w_cis, w_range = _weights(g)
        t_cost = (rng[0] * 0.5 * HB_H_EXCESS_ANNUAL_USD, rng[1] * 0.5 * HB_H_EXCESS_ANNUAL_USD)
        cis_s = {"arrangement": "cis (--/alpha alpha)", "child_condition": "Hb Bart's hydrops fetalis", "transmission": 0.25, "partner_cis_frequency_range": rng, "frequency_kind": kind,
                 "frequency_basis": g["basis"], "expected_cost_per_pregnancy_range": None, "weight": w_cis, "weight_range": w_range,
                 "note": "alpha-thalassemia trait; a cis partner makes a one in four chance of hydrops fetalis, which has no cost sourced here"}
        trans_s = {"arrangement": "trans (-alpha/-alpha)", "child_condition": "Hb H disease", "transmission": 0.5, "partner_cis_frequency_range": rng, "frequency_kind": kind,
                   "frequency_basis": g["basis"], "expected_cost_per_pregnancy_range": t_cost, "weight": 1.0 - w_cis, "weight_range": (1.0 - w_range[1], 1.0 - w_range[0]),
                   "note": "a cis partner makes a one in two chance of Hb H disease"}
        return _rec("two_genes_missing_phase_unknown",
                    "Two copies of the alpha-globin gene unit: two genes are missing, either on one chromosome (cis, --/alpha alpha, alpha-thalassemia trait) or one on each (trans, -alpha/-alpha). Both are shown with "
                    "their weights for the person's ancestry group.", [cis_s, trans_s], group,
                    flag="Short reads cannot tell cis from trans: the arrangement decides the child's risk, so a clinical alpha-globin gene test (gap-PCR or MLPA) is what settles it.")
    return _rec("three_or_more_genes_missing", f"{total_cn} copies of the alpha-globin gene unit: three or more genes missing, the range of Hb H disease in the person. A screen from short reads; confirm with a clinical alpha-globin "
                "gene test.", [], group, flag="A clinical alpha-globin gene test settles the arrangement.")


def attach_to_carrier_result(carrier_result, read_findings_result, ancestry) -> bool:
    """Put the record on the carrier result as `alpha_globin_reproductive` when the read scan CALLED the alpha-globin copy number; True when it did. A no-call, a reader that did not run or a result with no
    count adds nothing (the reproductive table keeps listing HBA2 as not measurable)."""
    if not isinstance(carrier_result, dict) or not isinstance(read_findings_result, dict):
        return False
    for g in ((read_findings_result.get("hard_genes") or {}).get("genes") or ()):
        if g.get("key") == "HBA" and g.get("status") == "called":
            rec = alpha_globin_reproductive(g.get("total_cn"), ancestry)
            if rec is not None:
                carrier_result["alpha_globin_reproductive"] = rec
                return True
    return False
