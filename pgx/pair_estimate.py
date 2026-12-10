# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The most likely allele pair, named when the genome's own evidence leaves several (project, 2026-12-05: "okay add guessing rule"; ledger E-900).

`pgx/definition_calls.py` reads every defining position and lists the allele pairs that fit. When the sample's own evidence (the defining sites, a phase set, read-backed phasing) leaves more than one, the call used to stay
open. This names the pair that published allele frequencies make most likely, and says so: the label is "Estimated", every candidate stays listed with its share, and the evidence ALWAYS comes first: this module is only
asked when the evidence left more than one pair, and a defining site or phasing that separates the pairs never reaches it.

MODEL. Candidate pairs are weighted by Hardy-Weinberg on CPIC's allele frequency table (`data/cpic_cc0/allele_frequencies.json`, CPIC, CC0, retrieved date printed with the result):
* a star-allele gene (CYP2C19, CYP2C9, CYP3A5, TPMT, NUDT15, UGT1A1, SLCO1B1): weight(a, b) = f(a) f(b), doubled when the alleles differ;
* a gene whose CPIC alleles are single variants that one chromosome can carry together (DPYD, `COMBINE_ALLELES`): the chromosome carrying exactly the variant set S has probability the product over the variants present of f(v) for a variant in S
  and 1 - f(v) for one not in S (variants assumed independent: no linkage information is held), and a pair's weight is the product of its two chromosomes' probabilities, doubled when they differ.
The shares are the weights over the candidate pairs, normalized. A tie names nothing.

ANCESTRY. The frequencies are those of the CPIC biogeographic group that matches the program's ancestry call (1000 Genomes superpopulation: EUR to European, AFR to the mean of the two African groups, EAS to East Asian, SAS to Central/South Asian, AMR to Latino),
and an allele with no published frequency in that group falls back to the average over CPIC's groups for that allele, said so. With no ancestry call the average over all groups is used, and the statement says "no ancestry call".

CONFIDENCE (fixed before any genome was measured). Moderate when the named pair holds at least 80 percent of the weight, otherwise Low. Never High: it is a frequency estimate, not a read of this genome.

PHENOTYPE. The named pair's CPIC phenotype, labeled Estimated. If the candidates do not all give the same CPIC phenotype the statement says "phenotype could be X or Y; confirm with a targeted test", and if they all do, "same phenotype either way".
Nothing here changes a recommendation or dosing string; only which call selects the row.
"""
from __future__ import annotations

import json
from functools import cache
from pathlib import Path

from core.provenance_labels import ESTIMATED

_FREQ = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0" / "allele_frequencies.json"
_HAPS = Path(__file__).resolve().parents[1] / "data" / "pgx_haplotypes"

#: 1000 Genomes superpopulation (the program's ancestry call) -> CPIC groups whose frequencies are averaged
SUPERPOP_GROUPS: dict[str, tuple[str, ...]] = {
    "EUR": ("European",),
    "AFR": ("African American/Afro-Caribbean", "Sub-Saharan African"),
    "EAS": ("East Asian",),
    "SAS": ("Central/South Asian",),
    "AMR": ("Latino",),
}
MODERATE_SHARE = 0.80
#: A pair is NAMED only when it holds at least this share of the weight (the Moderate bar). Below it no pair is clearly more likely, so the pairs stay a list with their shares (coordinator, 2026-12-05: a wrong named pair is worse than an honest list).
NAME_MIN_SHARE = MODERATE_SHARE
#: Where every candidate pair gives the same CPIC phenotype, the top-ranked pair is named from more than this share (the phenotype, and so the drug row, is the same whichever pair is true).
SAME_PHENOTYPE_MIN_SHARE = 0.50


@cache
def _table() -> dict:
    try:
        return json.loads(_FREQ.read_text())
    except (OSError, ValueError):
        return {}


@cache
def _haplotypes(gene: str) -> dict:
    """Phased-panel haplotype counts for a gene (`tools/builders/build_dpyd_haplotypes.py`), or {}."""
    try:
        return json.loads((_HAPS / f"{gene.lower()}_haplotypes.json").read_text())
    except (OSError, ValueError):
        return {}


@cache
def _site_haplotypes(gene: str) -> dict:
    """Phased-panel haplotype counts keyed by defining SITE ("position:alternate base") for a star-allele gene (`tools/builders/build_site_haplotypes.py`), or {}."""
    try:
        return json.loads((_HAPS / f"{gene.lower()}_site_haplotypes.json").read_text())
    except (OSError, ValueError):
        return {}


def _pattern_probs(table: dict, group: str, wanted: list[str]) -> tuple[dict[frozenset, float], int] | None:
    """Probability of each way one chromosome can carry the `wanted` variants (a subset of them, as a set of names), from the phased panel's chromosomes of `group`, with half a chromosome added to every pattern
    so one never seen is not impossible. None when a wanted variant is not one the table tracks or there are too many to enumerate."""
    names = table.get("variants") or []
    if any(w not in names for w in wanted) or len(wanted) > 8:
        return None
    pos = {names.index(w): w for w in wanted}
    g = (table.get("groups") or {}).get(group) or {}
    n = int(g.get("n_chromosomes") or 0)
    if not n:
        return None
    counts: dict[frozenset, int] = {}
    for combo, c in g["combos"]:
        pat = frozenset(pos[i] for i in combo if i in pos)
        counts[pat] = counts.get(pat, 0) + c
    n_pat = 2 ** len(wanted)
    from itertools import combinations
    out = {}
    for k in range(len(wanted) + 1):
        for sub in combinations(wanted, k):
            out[frozenset(sub)] = (counts.get(frozenset(sub), 0) + 0.5) / (n + 0.5 * n_pat)
    return out, n


def _freqs(gene: str) -> dict:
    return (_table().get("genes") or {}).get(gene) or {}


def _allele_freq(gene: str, allele: str, groups: tuple[str, ...] | None) -> tuple[float | None, bool]:
    """(frequency, fell back to the average over all groups). None when CPIC publishes none for the allele."""
    fr = ((_freqs(gene).get(allele) or {}).get("frequency")) or {}
    if groups:
        vals = [fr[g] for g in groups if fr.get(g) is not None]
        if vals:
            return sum(vals) / len(vals), False
    vals = [v for v in fr.values() if v is not None]
    return (sum(vals) / len(vals), bool(groups)) if vals else (None, bool(groups))


def _site_model(gene: str, superpopulation: str | None, haps: dict, allele_sites: dict[str, frozenset[str]] | None):
    """(probabilities of each site set, chromosomes counted, group) for a star-allele gene from its site table, or None when there is no table, no site map, or a site the table does not track."""
    table = _site_haplotypes(gene)
    if not table or not allele_sites:
        return None
    names = {c for h in haps.values() for c in h}
    if any(n not in allele_sites for n in names):
        return None
    wanted = sorted({k for n in names for k in allele_sites[n]})
    group_key = superpopulation if superpopulation in (table.get("groups") or {}) else "ALL"
    got = _pattern_probs(table, group_key, wanted)
    return None if got is None else (got[0], got[1], group_key)


def estimate(gene: str, pairs: list[str], pair_results: dict[str, str], *, superpopulation: str | None, combine: bool, reference_names: tuple[str, ...] = ("Reference", "*1"),
             allele_sites: dict[str, frozenset[str]] | None = None) -> dict | None:
    """The most likely pair among `pairs` (names "A/B", a chromosome of several single variants written "A + B"). A dict with `pair` None when the candidates are equally likely, None when a frequency is missing. Never invents a frequency."""
    if len(pairs) < 2 or not _freqs(gene):
        return None
    groups = SUPERPOP_GROUPS.get(superpopulation or "")
    haps = {p: tuple(x.strip() for x in p.split("/", 1)) for p in pairs}
    if any(len(h) != 2 for h in haps.values()):
        return None
    fell_back: set[str] = set()

    def f(allele: str) -> float | None:
        if allele in reference_names:
            return None
        v, fb = _allele_freq(gene, allele, groups)
        if fb:
            fell_back.add(allele)
        return v

    phased = None
    group_key, n_chrom = "ALL", 0
    if combine:
        variants = sorted({a for h in haps.values() for c in h for a in c.split(" + ") if a not in reference_names})
        table = _haplotypes(gene)
        group_key = next((k for k in (superpopulation,) if k in (table.get("groups") or {})), "ALL")
        phased = _pattern_probs(table, group_key, variants) if table else None
        if phased is not None:
            probs, n_chrom = phased

            def hap_p(c: str) -> float:
                return probs[frozenset(set(c.split(" + ")) - set(reference_names))]
        else:
            fv = {a: f(a) for a in variants}
            if any(v is None for v in fv.values()):
                return None

            def hap_p(c: str) -> float:
                part = set(c.split(" + ")) - set(reference_names)
                out = 1.0
                for a in variants:
                    out *= fv[a] if a in part else (1.0 - fv[a])
                return out
    elif (phased := _site_model(gene, superpopulation, haps, allele_sites)) is not None:
        probs, n_chrom, group_key = phased                   # a star allele is a set of sites: how often a chromosome carries each set of them together, from the phased panel

        def hap_p(c: str) -> float:
            return probs[allele_sites[c]]
    else:
        names = sorted({c for h in haps.values() for c in h})
        ref = next((n for n in names if n in reference_names), None)
        fv = {n: f(n) for n in names if n not in reference_names}
        if any(v is None for v in fv.values()):
            return None
        if ref is not None:                     # the reference allele: what CPIC publishes for it, else what the other alleles leave
            v, fb = _allele_freq(gene, ref, groups) if ref in _freqs(gene) else (max(0.0, 1.0 - sum(fv.values())), False)
            if fb:
                fell_back.add(ref)
            fv[ref] = v
            if v is None:
                return None

        def hap_p(c: str) -> float:
            return fv[c]
    w = {p: hap_p(a) * hap_p(b) * (1 if a == b else 2) for p, (a, b) in haps.items()}
    total = sum(w.values())
    if total <= 0:
        return None
    share = {p: v / total for p, v in w.items()}
    ranked = sorted(pairs, key=lambda p: (-share[p], p))
    if len(ranked) > 1 and abs(share[ranked[0]] - share[ranked[1]]) < 1e-12:
        # equally likely on the published frequencies (for single variants that one chromosome can carry, a variant carried on two copies or together on one is equally likely when no linkage is known): nothing is named, and the card says why
        return {"pair": None, "tie": True, "label": ESTIMATED, "confidence": None, "n_candidates": len(ranked), "ancestry": superpopulation,
                "statement": "No most likely pair can be named: the candidate pairs are equally likely from published allele frequencies (no linkage information is held), so all are listed."}
    top = ranked[0]
    # THE SAME-PHENOTYPE EXCEPTION (coordinator, 2026-12-05, decided on the development set): where EVERY candidate pair gives the same CPIC phenotype, the drug result cannot be wrong whichever pair is true, so the top-ranked pair is named
    # from more than SAME_PHENOTYPE_MIN_SHARE with its real share and "same phenotype either way". Where the candidates differ in phenotype a confident wrong phenotype is the costly error, and NAME_MIN_SHARE stands.
    phenos_all = {pair_results.get(p, "") for p in pairs}
    same_phenotype = len(phenos_all) == 1 and "" not in phenos_all
    if share[top] < NAME_MIN_SHARE and not (same_phenotype and share[top] > SAME_PHENOTYPE_MIN_SHARE):
        shown = " vs ".join(f"{p}, {share[p] * 100:.0f}%" for p in ranked[:3])
        return {"pair": None, "unclear": True, "label": ESTIMATED, "confidence": "Low", "n_candidates": len(ranked), "ancestry": superpopulation,
                "ranked": [{"pair": p, "percent": round(share[p] * 100, 1), "phenotype": pair_results.get(p, "")} for p in ranked[:5]],
                "statement": (f"No pair is clearly more likely (estimated from {'phased population haplotypes' if phased is not None else 'allele frequencies'}): {shown}; all candidate pairs are listed and none is named, "
                              f"because the most likely holds under {NAME_MIN_SHARE * 100:.0f} percent of the weight.")}
    return _named(gene, pairs, pair_results, ranked, share, phased, group_key, n_chrom, groups, superpopulation, fell_back, combine)


def _named(gene, pairs, pair_results, ranked, share, phased, group_key, n_chrom, groups, superpopulation, fell_back, combine) -> dict:
    """The estimate for a pair that holds enough of the weight to be named: its statement (label, shares, phenotype flag, source) and fields."""
    top = ranked[0]
    phenos = sorted({r for r in (pair_results.get(p, "") for p in pairs) if r})
    differ = len(phenos) > 1
    conf = "Moderate" if share[top] >= MODERATE_SHARE else "Low"
    prov = (_table().get("provenance") or {})
    if groups:
        basis_group = " and ".join(groups) + f" ancestry (the program's ancestry call, {superpopulation})"
        if fell_back:
            basis_group += f"; no published frequency in that group for {', '.join(sorted(fell_back))}, so the average over CPIC's groups was used for it"
    else:
        basis_group = "no ancestry call, so the average over CPIC's groups"
    shown = [f"{p}, {share[p] * 100:.0f}%" if share[p] >= 0.005 else f"{p}, under 1%" for p in ranked[:3]]
    lead = "Most likely phase (estimated from phased population haplotypes): " if phased is not None else "Most likely pair (estimated from allele frequencies): "
    stmt = lead + " vs ".join(shown) + (f" and {len(ranked) - 3} more" if len(ranked) > 3 else "") + f". Confidence: {conf}."
    if differ:
        stmt += f" Phenotype could be {' or '.join(phenos)}; confirm with a targeted test."
    elif phenos:
        stmt += f" Same phenotype either way ({phenos[0]})."
        if share[top] < NAME_MIN_SHARE:
            stmt = f"Estimated, {share[top] * 100:.0f}% likely; same phenotype either way. " + stmt
    if phased is not None:
        hp = (_haplotypes(gene) if combine else _site_haplotypes(gene)).get("provenance") or {}
        gname = group_key if group_key != "ALL" else "all five superpopulations"
        stmt += (f" Haplotypes: the 1000 Genomes high-coverage phased panel ({hp.get('kept_samples')} of {hp.get('panel_samples')} samples; the program's own test genomes and their first-degree relatives left out), "
                 f"{gname}, {n_chrom:,} chromosomes" + (f" ({superpopulation}, the program's ancestry call)" if group_key != "ALL" else "; no ancestry call") + ". Read-backed phasing, where reads span, overrides this.")
    else:
        stmt += f" Frequencies: CPIC allele frequency tables (retrieved {prov.get('retrieved', 'date not recorded')}), {basis_group}."
    return {"pair": top, "share": round(share[top], 4), "confidence": conf, "label": ESTIMATED, "statement": stmt, "phenotype": pair_results.get(top, ""), "phenotypes": phenos,
            "phenotypes_differ": differ, "ranked": [{"pair": p, "percent": round(share[p] * 100, 1), "phenotype": pair_results.get(p, "")} for p in ranked[:5]], "n_candidates": len(ranked),
            "ancestry": superpopulation, "groups": list(groups) if groups else "all", "source": "CPIC allele frequency tables", "retrieved": prov.get("retrieved", ""),
            "model": ("haplotype frequencies from a phased panel" if phased is not None else "Hardy-Weinberg over independent variants") if combine else "Hardy-Weinberg over star alleles"}

