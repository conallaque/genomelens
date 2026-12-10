# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two PGx values the program used to withhold, now calculated from published frequencies (the project's rule of 2026-11-29: show a calculated
value with its label, never a bare refusal).

1. `untested_chance(gene)`: beside a normal call on a panel that cannot test every significant allele, the chance that the person carries one of
   the alleles the panel never looked at. Hardy-Weinberg on the CPIC allele frequency table: with q the summed frequency of the untested
   significant alleles in a biogeographic group, the chance of at least one copy is 1 - (1 - q)^2. No ancestry is assumed: the line gives the
   range across CPIC's groups and names the group at each end. Label: Calculated from published data.
2. `expected_activity(gene_def, seen_as, missing)`: for a gene withheld as Indeterminate because a defining site was not typed, the activity
   score expected once those sites are weighted by how common their alleles are: the typed-site score plus, for each untyped site, two copies'
   worth of its function impact weighted by the allele's frequency. Label: Estimated.

Both read `data/cpic_cc0/allele_frequencies.json` (CPIC, CC0; `tools/builders/build_cpic_allele_frequencies.py`). A missing or unreadable file
leaves both functions returning {}, so a run without the table keeps the old wording rather than inventing one.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

from core.provenance_labels import CALCULATED_FROM_PUBLISHED, ESTIMATED

_PATH = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0" / "allele_frequencies.json"

#: The CPIC allele names behind each capability's `untested_significant_alleles`. The declaration states them for a reader ("*5 (whole-gene
#: deletion)"); the frequency table is keyed by CPIC's own names, so the correspondence is written out once, here, rather than parsed.
UNTESTED_CPIC_NAMES: dict[str, tuple[str, ...]] = {
    "CYP2D6": ("*5", "*1x2", "*2x2", "*13", "*36", "*68", "*3", "*6", "*9", "*17", "*29"),
    "CYP2C19": ("*3", "*4", "*6", "*8", "*35"),
    "CYP2C9": ("*6", "*8", "*11"),
    "CYP3A5": ("*6", "*7"),
    "TPMT": ("*2", "*4"),
    "NUDT15": ("*2", "*4", "*5", "*6"),
    "UGT1A1": ("*6", "*36", "*37"),
    # SLCO1B1's untested item is a phase question, not an allele, and DPYD states its own coverage sentence: neither gets a chance.
}


@lru_cache(maxsize=1)
def _table() -> dict:
    try:
        return json.loads(_PATH.read_text())
    except (OSError, ValueError):
        return {}


def _alleles(gene: str) -> dict:
    return (_table().get("genes") or {}).get(gene) or {}


def _source() -> str:
    p = _table().get("provenance") or {}
    return f"CPIC allele frequency tables, retrieved {p.get('retrieved', '')}".strip()


def _pct(x: float) -> str:
    return f"{x * 100:.1f}%" if x >= 0.001 else f"{x * 100:.2f}%"


def untested_chance(gene: str, only: tuple[str, ...] | None = None) -> dict:
    """The chance that an untested significant allele is present, per CPIC biogeographic group, with the line and label a page prints.

    {} when the gene has no untested set, or no group has a frequency for any of its alleles."""
    names = only if only is not None else UNTESTED_CPIC_NAMES.get(gene)       # `only`: the alleles THIS input did not read (pgx/definition_calls.py)
    alleles = _alleles(gene)
    if not names or not alleles:
        return {}
    per_group: dict[str, float] = {}
    for name in names:
        for group, f in ((alleles.get(name) or {}).get("frequency") or {}).items():
            per_group[group] = per_group.get(group, 0.0) + float(f)
    if not per_group:
        return {}
    chance = {g: 1.0 - (1.0 - min(q, 1.0)) ** 2 for g, q in per_group.items()}
    lo_g, hi_g = min(chance, key=chance.get), max(chance, key=chance.get)
    return {"untested_chance": {g: round(p, 6) for g, p in sorted(chance.items())},
            "untested_chance_line": (f"Chance an allele this panel cannot test is present: about {_pct(chance[lo_g])} in "
                                     f"{lo_g} ancestry to {_pct(chance[hi_g])} in {hi_g} ancestry."),
            "untested_chance_label": CALCULATED_FROM_PUBLISHED,
            "untested_chance_basis": ("CPIC allele frequencies of the untested alleles, summed and read under Hardy-Weinberg as the chance of "
                                      "one or two copies; no ancestry is assumed for this person, so the range covers CPIC's groups"),
            "untested_chance_source": _source()}


def expected_activity(gene: str, gene_def: dict, seen_as: float | None, missing: list[str]) -> dict:
    """The activity score expected once the untyped defining sites are weighted by the frequency of their alleles, per group, with its line.

    {} when the typed sites gave no score, when no untyped site maps to an allele the table lists, or when the gene has no activity scale."""
    alleles = _alleles(gene)
    if seen_as is None or not missing or not alleles:
        return {}
    weights: list[tuple[str, str, float, dict]] = []
    for v in gene_def.get("variants") or []:
        if v["rsid"] in missing and v.get("star_allele") in alleles and v.get("function_impact"):
            freq = (alleles[v["star_allele"]].get("frequency") or {})
            if freq:
                weights.append((v["rsid"], v["star_allele"], float(v["function_impact"]), freq))
    if not weights:
        return {}
    groups = sorted(set().union(*(set(f) for *_, f in weights)))
    expected = {g: max(0.0, seen_as + sum(2.0 * float(f.get(g, 0.0)) * impact for _, _, impact, f in weights)) for g in groups}
    lo_g, hi_g = min(expected, key=expected.get), max(expected, key=expected.get)
    named = ", ".join(f"{star} at {rs}" for rs, star, _, _ in weights)
    return {"expected_activity": {g: round(v, 4) for g, v in expected.items()},
            "expected_activity_line": (f"Expected activity score once the untyped sites are weighted by how common their alleles are: "
                                       f"{expected[hi_g]:.2f} in {hi_g} ancestry down to {expected[lo_g]:.2f} in {lo_g} ancestry."),
            "expected_activity_label": ESTIMATED,
            "expected_activity_basis": (f"the typed sites' score of {seen_as:g} plus two copies' worth of each untyped allele's function "
                                        f"impact, weighted by its CPIC frequency ({named}); an expectation over the population, not this "
                                        "person's call"),
            "expected_activity_source": _source()}


#: Published linkage between a tag SNP and the allele it stands in for, where the program types the tag and not the allele.
#: UGT1A1 rs887829 (*80) tags the *28/*37 promoter TA repeat. r-squared by 1000 Genomes super-population from Table 2 of
#: Garcia-Gonzalez et al., Pharmaceutics 2022;14(10):2082 (PMID 36297516, doi:10.3390/pharmaceutics14102082), which also measured
#: 701 cancer patients genotyped both ways and found one disagreement. D' is 0.98 to 1.00 in every population in that table, so a
#: *28 chromosome carries the tag; what r-squared is short of 1 is tag chromosomes that carry no repeat allele.
TAG_LINKAGE: dict[tuple[str, str], dict] = {
    ("UGT1A1", "rs887829"): {
        "tags": "*28/*37",
        "r2": {"European": 0.9437, "East Asian": 0.9565, "Latino": 0.9166,
               "Central/South Asian": 0.8404, "African American/Afro-Caribbean": 0.7646},
        "cohort": "one disagreement in 701 patients genotyped both ways (Spain)",
        "source": ("Garcia-Gonzalez et al., Pharmaceutics 2022;14(10):2082 (PMID 36297516), Table 2; "
                   "1000 Genomes super-populations"),
    },
}


def tag_allele_chance(gene: str, rsid: str) -> dict:
    """The chance that one copy of a tag SNP really carries the allele it stands in for, by biogeographic group.

    With D' at 1, every chromosome carrying the tagged allele carries the tag, so p = f(tagged)/f(tag), and the published
    r-squared gives p = r2 / (1 - f(tag)(1 - r2)). f(tag) is CPIC's own frequency for the tag allele, so the groups covered are
    the ones CPIC publishes it for; a group without a published tag frequency gets no number rather than an assumed one.
    {} when the pair has no published linkage, or when no group has both figures."""
    link = TAG_LINKAGE.get((gene, rsid))
    alleles = _alleles(gene)
    if not link or not alleles:
        return {}
    star = link["tags"].split("/")[0]                       # the tag's own CPIC allele name carries its frequency
    tag_freq = ((alleles.get("*80") or alleles.get(star) or {}).get("frequency") or {})
    chance = {}
    for group, r2 in link["r2"].items():
        f = tag_freq.get(group)
        if f is None:
            continue
        chance[group] = r2 / (1.0 - float(f) * (1.0 - r2))
    if not chance:
        return {}
    lo_g, hi_g = min(chance, key=chance.get), max(chance, key=chance.get)
    return {"tag_allele_chance": {g: round(p, 6) for g, p in sorted(chance.items())},
            "tag_allele_chance_line": (f"Chance one copy of this tag really carries {link['tags']}: about {_pct(chance[hi_g])} in "
                                       f"{hi_g} ancestry down to {_pct(chance[lo_g])} in {lo_g} ancestry."),
            "tag_allele_chance_label": CALCULATED_FROM_PUBLISHED,
            "tag_allele_chance_basis": ("the published linkage between the tag and the allele, read with CPIC's frequency for the tag "
                                        "as the chance that a tag chromosome carries the allele; groups are those with both published "
                                        f"figures, and the study found {link['cohort']}"),
            "tag_allele_chance_source": f"{link['source']}; tag frequency: {_source()}"}
#: Where a pair of heterozygous calls has two readings the panel cannot separate, the two diplotypes by CPIC allele name.
#: TPMT A154T + Y240C is the live case: both on one chromosome is *1/*3A, an intermediate metabolizer; one on each is
#: *3B/*3C, a POOR metabolizer, and the thiopurine dose differs about tenfold between them (E-273).
PHASE_READINGS: dict[tuple[str, str], dict] = {
    ("TPMT", "rs1800460"): {"cis": ("*1", "*3A"), "trans": ("*3B", "*3C"),
                            "cis_name": "*1/*3A", "trans_name": "*3B/*3C"},
}


def phase_chance(gene: str, rsid: str) -> dict:
    """How often each reading of an unphased pair occurs, by biogeographic group, with the line a page prints.

    Hardy-Weinberg on CPIC's own allele frequencies: the two readings are 2.f(a).f(b) and 2.f(c).f(d), so the chance of
    the cis reading is f(a).f(b) / (f(a).f(b) + f(c).f(d)). A group where CPIC records a zero frequency for one of the
    trans alleles is reported as NOT OBSERVED rather than as certainty, because a zero in that table means the allele
    was not seen in the samples behind it, not that it cannot occur. {} when the pair has no published readings."""
    reading = PHASE_READINGS.get((gene, rsid))
    alleles = _alleles(gene)
    if not reading or not alleles:
        return {}
    def _f(name: str, group: str) -> float | None:
        return ((alleles.get(name) or {}).get("frequency") or {}).get(group)
    groups = sorted((alleles.get(reading["cis"][0]) or {}).get("frequency") or {})
    rare: dict[str, int] = {}
    unobserved: list[str] = []
    for g in groups:
        fs = [_f(n, g) for n in (*reading["cis"], *reading["trans"])]
        if any(f is None for f in fs):
            continue
        cis, trans = fs[0] * fs[1], fs[2] * fs[3]
        if not trans:
            unobserved.append(g)
        elif cis + trans:
            rare[g] = round((cis + trans) / trans)        # "about 1 in N", which keeps the rare reading legible
    if not rare and not unobserved:
        return {}
    hi, lo = (min(rare, key=rare.get), max(rare, key=rare.get)) if rare else ("", "")
    line = (f"How often the {reading['trans_name']} reading occurs where both sites are heterozygous: about 1 in "
            f"{rare[hi]:,} in {hi} ancestry to 1 in {rare[lo]:,} in {lo} ancestry." if rare else "")
    if unobserved:
        line += (f" CPIC records no {reading['trans'][0]} in " + ", ".join(unobserved)
                 + ", where that reading is unobserved rather than impossible.")
    return {"phase_chance": dict(sorted(rare.items())),
            "phase_chance_unobserved": unobserved,
            "phase_chance_line": line.strip(),
            "phase_chance_label": CALCULATED_FROM_PUBLISHED,
            "phase_chance_basis": (f"CPIC allele frequencies read under Hardy-Weinberg: {reading['cis_name']} against "
                                   f"{reading['trans_name']}; a population figure, not this person's phase, which only "
                                   "a phased read can settle"),
            "phase_chance_source": _source()}

