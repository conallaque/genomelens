# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a genotyping array's POSITIVE result is worth for a rare variant, as one study measured it (route 05, lane B, B18, 2026-11-24).

WHY THIS EXISTS. A genotyping array (a "chip": 23andMe, AncestryDNA) reads a variant by clustering many people's signals, which works when the variant is common and fails when it is rare: with a handful of carriers the cluster is
indistinguishable from noise. Weedon et al. (BMJ 2021, PMID 33589468) compared the UK Biobank's chips with exome sequencing in 49,908 people. For common variants the chip agreed with sequencing about 99% of the time; for variants rarer than
1 in 100,000 only about 16% of the chip's heterozygous calls were confirmed; for pathogenic BRCA1 and BRCA2 variants 4.2%. The engine's carrier panel is a list of rare pathogenic variants, so on a chip input a positive there is exactly the case the study
found to be mostly wrong, and the report said nothing about it (its chip notes cover the false NEGATIVE, "a negative here cannot rule the condition out", not the false positive).

WHAT IT DOES. For a carrier-panel record that is a POSITIVE (one or two copies) on an ARRAY input, `research_value` returns a labeled research value: which of the study's classes the variant belongs to, the figure the study reports for that class with its
chip-by-chip breakdown, and a sentence that says so in plain words. `annotate_positives` attaches it to the carrier result in place (`risk/carrier.py`), and the carrier page prints it beside the implication. The classes:
  * `brca_pathogenic`: a BRCA1 or BRCA2 variant (the study's own class; no frequency is needed);
  * `very_rare`: the variant's population frequency is below 0.001% (the study's class);
  * `between_the_studys_classes`: more common than that and no more common than 1%. The study draws the trend (positive predictive value falls with frequency) and tabulates no figure for it, so NONE IS GIVEN: no value is interpolated;
  * a variant more common than 1% gets no annotation (the study found the chip agrees with sequencing there), and a variant whose frequency could not be established gets none either, and is counted in the summary as unclassed.
The frequency comes from `data/array_ppv/panel_frequency_classes.json`, built from the gnomAD allele-frequency file by `scripts/build_array_ppv_classes.py`, not looked up at run time (most installs have no gnomAD file). It is gnomAD's frequency standing in
for the study's UK Biobank frequency, which the data file says.

WHAT IT DOES NOT DO. It is a RESEARCH value: `tier` is "research" and `headline` is False on every one, and no total, ranking, dollar figure or finding state reads it (a test holds the list of modules that may mention it). It is the figure for a CLASS of
variants in one population on two chip designs, not the probability that this person's call is real: the text says so. The study measured heterozygous calls only, so a homozygous call carries the class and no figure. An imputed genotype is not a chip
call, and the carrier panel reads only what the frame holds, so nothing here applies to an input that is not an array.
"""
from __future__ import annotations

import functools
import json
from pathlib import Path
from typing import Any

from core.paths import SCRIPT_DIR

DATA_DIR = Path(SCRIPT_DIR) / "data" / "array_ppv"
SOURCE_FILE = DATA_DIR / "weedon_2021_bmj.json"
CLASSES_FILE = DATA_DIR / "panel_frequency_classes.json"

TIER = "research"

BRCA, VERY_RARE, BETWEEN, COMMON, UNCLASSED = "brca_pathogenic", "very_rare", "between_the_studys_classes", "common", "unclassed"
BRCA_GENES = frozenset({"BRCA1", "BRCA2"})
#: the frequency states `risk.novel_variants.frequency_for` returns that carry a frequency (a test holds that these are its constants); every other state, "absent" included, is UNCLASSED:
#: the installed gnomAD file is a 2017 lift-over that omits sites gnomAD lists (Factor V Leiden is not in it), so absence from it is not evidence of rarity
EVIDENCED_STATES = frozenset({"CONFIRMED_RARE", "CONFIRMED_COMMON"})
#: the study's "common" is a minor allele frequency above 1%
COMMON_ABOVE = 0.01


@functools.cache
def source() -> dict | None:
    """The study's figures, or None when the data file is not part of this build."""
    try:
        return json.loads(SOURCE_FILE.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


@functools.cache
def panel_classes() -> dict[str, dict]:
    """rsID -> the frequency class record of each carrier-panel variant, or {} when the data file is not part of this build."""
    try:
        doc = json.loads(CLASSES_FILE.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return {str(k): v for k, v in (doc.get("variants") or {}).items()}


def available() -> bool:
    return source() is not None


def frequency_class(state: str, af: float | None) -> str:
    """The study's frequency class of one allele, from the typed frequency evidence (`risk.novel_variants.FrequencyEvidence`): `very_rare`, `between_the_studys_classes`, `common`, or `unclassed`.

    The minor allele frequency is used, as the study does: a pathogenic allele that is the common one (a frequency above one half) is a common variant."""
    if state not in EVIDENCED_STATES or af is None:
        return UNCLASSED
    maf = min(float(af), 1.0 - float(af))
    src = source()
    below = float(((src or {}).get("classes") or {}).get("very_rare", {}).get("frequency_below", 1e-05))
    if maf < below:
        return VERY_RARE
    if maf > COMMON_ABOVE:
        return COMMON
    return BETWEEN


def _pct(x: float) -> str:
    return f"{x:g}%"


def _one_in(af: float) -> str:
    maf = min(float(af), 1.0 - float(af))
    return f"about 1 in {int(float(f'{1.0 / maf:.2g}')):,}"


HOM_NOTE = "The study measured heterozygous calls only, so it has no figure for a homozygous call."


def _brca_text(c: dict, het: bool) -> str:
    both, ax, bi = c["both_chips"], c["axiom"], c["bileve"]
    figure = (f"a chip positive for a pathogenic BRCA1 or BRCA2 variant was confirmed by sequencing {_pct(both['ppv_percent'])} of the time "
              f"({both['confirmed_participants']} of {both['positive_participants']:,} positives; {_pct(ax['ppv_percent'])} on one chip design, {_pct(bi['ppv_percent'])} on the other)")
    return ("In the study, " + figure) if het else (HOM_NOTE + " For a heterozygous call, " + figure)


def _very_rare_text(c: dict, het: bool, af_phrase: str) -> str:
    ax, bi = c["axiom"], c["bileve"]
    figure = (f"{_pct(ax['ppv_percent'])} of one chip design's heterozygous calls for variants rarer than 1 in 100,000 were confirmed by sequencing, "
              f"and {_pct(bi['ppv_percent'])} on the other")
    where = f"This variant's population frequency is {af_phrase}. " if af_phrase else ""
    return where + (("In the study, " + figure) if het else (HOM_NOTE + " For heterozygous calls, " + figure))


def _between_text(src: dict, af_phrase: str) -> str:
    cl = src["classes"]
    return (f"This variant's population frequency is {af_phrase}, between the two classes the study tabulated: for variants rarer than 1 in 100,000 "
            f"{_pct(cl['very_rare']['axiom']['ppv_percent'])} of one chip design's heterozygous calls were confirmed by sequencing, and for variants more common than 1 in 100, "
            f"{_pct(cl['common']['axiom']['ppv_percent'])}. The study gives no figure in between, so none is given here; the rarer the variant, the less a chip positive can be trusted")


def research_value(record: dict, *, assay: str) -> dict | None:
    """The research value for one carrier-panel record, or None when none applies (not an array input, not a positive, a common or unclassed variant, or the data is not part of this build)."""
    from core.assay import ARRAY
    if assay != ARRAY or record.get("carrier_state") not in ("positive_heterozygous", "positive_homozygous"):
        return None
    src = source()
    if src is None:
        return None
    het = record.get("carrier_state") == "positive_heterozygous"
    gene = str(record.get("gene") or "").upper()
    entry = panel_classes().get(str(record.get("rsid") or ""))
    af = (entry or {}).get("af")
    af_phrase = _one_in(af) if af else ""
    cl = src["classes"]
    if gene in BRCA_GENES:
        cls, text, ppv = BRCA, _brca_text(cl["brca_pathogenic"], het), cl["brca_pathogenic"]["both_chips"]["ppv_percent"]
        by_chip = {k: cl["brca_pathogenic"][k]["ppv_percent"] for k in ("axiom", "bileve")}
    else:
        cls = (entry or {}).get("class", UNCLASSED)
        if cls == VERY_RARE:
            text, ppv, by_chip = _very_rare_text(cl["very_rare"], het, af_phrase), None, {k: cl["very_rare"][k]["ppv_percent"] for k in ("axiom", "bileve")}
        elif cls == BETWEEN:
            text, ppv, by_chip = _between_text(src, af_phrase), None, {}
        else:
            return None                         # common: the chip agrees with sequencing; unclassed: nothing to ground a statement on
    s = src["source"]
    return {
        "tier": TIER, "headline": False,
        "class": cls,
        "figure_for": "a class of variants in one population on two chip designs, not the probability that this call is real",
        "heterozygous_only": True, "applies_to_this_call": het,
        "ppv_percent": ppv,                                   # the one figure the study gives for the whole class (BRCA only); None where the study gives per-chip figures or none
        "ppv_percent_by_chip": by_chip,
        "text": "Research value, not a probability for this result. " + text + ". Confirm by clinical sequencing before acting.",
        "frequency": ({"af": af, "state": entry.get("state"), "resource": "gnomAD allele frequency standing in for the study's UK Biobank frequency"} if entry and af is not None else None),
        "source": {"citation": s["citation"], "doi": s["doi"], "pmid": s["pmid"]},
    }


def negative_value(record: dict, *, assay: str) -> dict | None:
    """The research note for a chip's NEGATIVE on a rare variant, for the one place a chip's negative is read: an indel's I/D call (`call_basis` "array_indel_call").

    A chip reads rare variants poorly: the study's chips detected 29.5 percent of the heterozygous variants rarer than 1 in 100,000 on one design and 4.4 percent on the
    other, and 34.6 percent of the pathogenic BRCA1 and BRCA2 variants they assayed, so "no copy read" is not a clean negative. The figures are the study's sensitivities, read
    from the data file. None when the record is not such a negative, the input is not a chip, or the data is not part of this build."""
    from core.assay import ARRAY
    if assay != ARRAY or record.get("call_basis") != "array_indel_call" or record.get("carrier_state") != "negative":
        return None
    src = source()
    if src is None:
        return None
    cl = src["classes"]
    vr, brca = cl["very_rare"], cl["brca_pathogenic"]["both_chips"]
    s = src["source"]
    return {
        "tier": TIER, "headline": False, "class": "negative_of_a_rare_variant",
        "figure_for": "a class of variants in one population on two chip designs, not the probability that this negative is right",
        "sensitivity_percent": {"very_rare_axiom": vr["axiom"]["sensitivity_percent"], "very_rare_bileve": vr["bileve"]["sensitivity_percent"],
                                "brca_pathogenic_both_chips": brca["sensitivity_percent"]},
        "text": ("Research value, not a probability for this result. A chip reads rare variants poorly: in the study it detected "
                 f"{_pct(vr['axiom']['sensitivity_percent'])} of the heterozygous variants rarer than 1 in 100,000 on one chip design and {_pct(vr['bileve']['sensitivity_percent'])} on the other, "
                 f"and {_pct(brca['sensitivity_percent'])} of the pathogenic BRCA1 and BRCA2 variants it assayed, so no copy read here is not a clean negative. "
                 "Clinical sequencing is the way to rule the variant out."),
        "source": {"citation": s["citation"], "doi": s["doi"], "pmid": s["pmid"]},
    }


def annotate_positives(result: dict[str, Any]) -> dict[str, Any]:
    """Attach `array_ppv` to every positive record of a carrier result built from an array input, and a `array_ppv_summary`. In place; returns the result.

    Nothing is changed for any other input type, and no bucket, state or count is touched."""
    from core.assay import ARRAY
    assay = result.get("assay")
    if assay != ARRAY:
        return result
    classes = panel_classes()
    n_by: dict[str, int] = {}
    for rec in list(result.get("affected") or []) + list(result.get("carriers") or []):
        ann = research_value(rec, assay=assay)
        if ann is not None:
            rec["array_ppv"] = ann
            n_by[ann["class"]] = n_by.get(ann["class"], 0) + 1
    n_negative = 0
    for rec in list(result.get("not_carriers") or []):
        neg = negative_value(rec, assay=assay)
        if neg is not None:
            rec["array_negative"] = neg
            n_negative += 1
    result["array_ppv_summary"] = {
        "tier": TIER, "headline": False, "available": available(),
        "annotated": sum(n_by.values()), "by_class": n_by, "negatives_annotated": n_negative,
        # the panel entries the study's classes cannot be applied to (frequency not established), so a positive there is not annotated and the gap is visible
        "unclassed_panel_entries": sorted(k for k, v in classes.items() if v.get("class") == UNCLASSED and v.get("panel_status", "active") == "active"
                                         and str(v.get("gene") or "").upper() not in BRCA_GENES),
        "source": (source() or {}).get("source", {}).get("pmid"),
    }
    return result
