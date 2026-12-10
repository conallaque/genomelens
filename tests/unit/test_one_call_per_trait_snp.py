# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D-A-508: one SNP, one class, in every section that reads it; the text each section prints stays as written.

Trait genetics (risk/polygenic_traits.py), Trait predictions (risk/traits.py) and the wellness panel (wellness/core.py) each read these
SNPs with their own rule, and for one genotype they gave opposite calls. The CLASS now comes from risk/single_variant_calls.py, set by
the cited study's own genotype table:
  * rs10427255 photic sneeze: C raises it (Eriksson 2010, PMID 20585627, Table 10: sneeze CC 40.1%, TC 32.1%, TT 27.6%);
  * rs4481887 asparagus: G raises anosmia (same paper: anosmic GG 43.3%, GA 29.1%, AA 26.0%);
  * rs72921001 cilantro: OR 0.81 per A allele for soapy-taste detection (Eriksson 2012, arXiv 1209.2096), so C raises it;
  * rs1801260 CLOCK 3111C (plus-strand G): 0, 1, 2 copies are morning-leaning, intermediate, evening-leaning;
  * rs762551 CYP1A2 -163C>A: AA fast, AC intermediate, CC slow.
THE TEXT IS THE PROJECT'S (hard rule, coordinator 2026-12-03): a genotype-keyed result, detail or advice string is byte-identical to main
7ae2d950, pinned below, except the letters and labels the owner corrected on 2026-12-03 (OWNER_12_03). A two-class section gives its higher-risk text to the homozygote of the risk allele and its other text to the
rest. Where an existing sentence contradicts the corrected class it is left as written and listed for the author.
"""
from __future__ import annotations

import pandas as pd
import pytest

from risk import polygenic_traits as PT
from risk import single_variant_calls as S
from risk import traits as T
from wellness import core as WC

GENOTYPES = {"rs10427255": ("CC", "CT", "TT"), "rs4481887": ("AA", "AG", "GG"), "rs72921001": ("CC", "AC", "AA"),
             "rs1801260": ("AA", "AG", "GG"), "rs762551": ("AA", "AC", "CC")}

#: Every genotype-keyed string these functions may print, exactly as on main 7ae2d950 (fields result/call/detail/action).
MAIN_TEXT = {
    "_trait_photic_sneeze": {"Likely photic sneezer", "Unlikely to be a photic sneezer",
                             "Sneezing when stepping into bright sunlight is harmless; sunglasses mitigate."},
    "_trait_cilantro_aversion": {"Likely to perceive cilantro as soapy", "Likely to enjoy cilantro",
                                 "Substitute parsley, basil, or mint where cilantro is called for."},
    "_trait_asparagus_smell": {"Likely to detect the characteristic asparagus urine smell", "Likely anosmic to asparagus urine metabolites",
                               "Phenotypic curiosity — only some people smell asparagus metabolites in urine."},
    "_trait_chronotype": {"Tendency toward evening chronotype (night owl)", "Likely morning or neutral chronotype",
                          "Functions better with later sleep/wake times. Forced early schedules cause social jet lag, mood and metabolic issues. "
                          "Advocate for later work start when possible. Bright morning light + evening dimming helps any chronotype."},
    "_trait_caffeine_speed": {"Slow caffeine metabolizer (CYP1A2 rs762551 CC)", "Intermediate caffeine metabolizer",
                              "Fast caffeine metabolizer (CYP1A2 *1F/*1A or *1A/*1A)",
                              "Caffeine half-life is ~50% longer. Coffee in the afternoon will disrupt sleep. Some studies link slow metabolism + high "
                              "coffee intake to elevated MI risk. Recommend <200 mg/day, none after noon.",
                              "Caffeine cleared quickly. Higher intake tolerated (still cap ≤400 mg/day)."},
    "_w_chronotype": {"Evening preference tendency (night owl)", "Likely morning or neutral chronotype",
                      "Morning bright light, dim evening lighting. Stable sleep schedule. Allow later bedtime where possible.",
                      "Maintain consistent schedule."},
    "_w_caffeine": {"Slower metabolizer (CYP1A2 rs762551 CC)", "Cap caffeine ≤200 mg/day; avoid after noon; consider decaf or tea.",
                    "Faster caffeine metabolism", "Caffeine tolerated; still cap ≤400 mg/day and avoid late-day intake."},
    "_photic_sneeze": {"Photic sneeze reflex likely (ACHOO)", "Photic sneeze reflex less likely",
                       "C-allele carriers are more likely to sneeze on sudden bright-light exposure (the 'ACHOO' photic sneeze reflex).",
                       "You are less likely to have the bright-light sneeze reflex."},
    "_asparagus_anosmia": {"Reduced ability to smell asparagus metabolites", "Can likely smell asparagus metabolites",
                           "Near OR2M7; A-allele carriers are less able to detect the sulfurous asparagus-urine metabolites — you may be an 'asparagus anosmic'.",
                           "You likely detect the characteristic asparagus-urine odor."},
    "_or6a2_cilantro": {"Cilantro may taste soapy", "Cilantro likely tastes normal",
                        "Near the OR6A2 olfactory-receptor gene; A-allele carriers are more likely to perceive cilantro/coriander as soapy (it detects the aldehydes responsible).",
                        "You likely do not have the OR6A2 soapy-cilantro perception."},
    "_clock_chronotype": {"Morning-leaning tendency (T/T)", "Intermediate chronotype (T/C)", "Evening-leaning tendency (C/C)",
                          "The CLOCK 3111 T/T genotype is associated on average with a slightly earlier chronotype and morning preference. Effect is "
                          "small — sleep timing is mostly behavioral and light-driven.",
                          "One CLOCK 3111-C allele; intermediate morning/evening tendency.",
                          "The CLOCK 3111 C/C genotype is associated on average with a later chronotype / evening preference and slightly higher "
                          "eveningness in questionnaire studies."},
}
#: The project's 2026-12-03 "fix letters/labels": exactly these strings change from main (old -> new); every other word stays as written.
OWNER_12_03 = {
    "_or6a2_cilantro": {"Near the OR6A2 olfactory-receptor gene; A-allele carriers are more likely to perceive cilantro/coriander as soapy (it detects the aldehydes responsible).":
                        "Near the OR6A2 olfactory-receptor gene; C-allele carriers are more likely to perceive cilantro/coriander as soapy (it detects the aldehydes responsible)."},
    "_asparagus_anosmia": {"Near OR2M7; A-allele carriers are less able to detect the sulfurous asparagus-urine metabolites — you may be an 'asparagus anosmic'.":
                           "Near OR2M7; G-allele carriers are less able to detect the sulfurous asparagus-urine metabolites — you may be an 'asparagus anosmic'."},
    "_clock_chronotype": {"Morning-leaning tendency (T/T)": "Morning-leaning tendency (A/A)", "Intermediate chronotype (T/C)": "Intermediate chronotype (A/G)",
                          "Evening-leaning tendency (C/C)": "Evening-leaning tendency (G/G)"},
    "_trait_caffeine_speed": {"Fast caffeine metabolizer (CYP1A2 *1F/*1A or *1A/*1A)": "Fast caffeine metabolizer (CYP1A2 *1F/*1F)"},
}
#: A string the author added (not a replacement): the AC wellness result; "Faster caffeine metabolism" stays for AA.
OWNER_12_03_ADDED = {"_w_caffeine": {"Intermediate caffeine metabolism"}}


def _allowed(name: str) -> set[str]:
    edits = OWNER_12_03.get(name, {})
    return (MAIN_TEXT[name] - set(edits)) | set(edits.values()) | OWNER_12_03_ADDED.get(name, set())


FUNCS = {"rs10427255": (T._trait_photic_sneeze, PT._photic_sneeze), "rs4481887": (T._trait_asparagus_smell, PT._asparagus_anosmia),
         "rs72921001": (T._trait_cilantro_aversion, PT._or6a2_cilantro), "rs1801260": (T._trait_chronotype, PT._clock_chronotype, WC._w_chronotype),
         "rs762551": (T._trait_caffeine_speed, WC._w_caffeine)}
# The section's own higher-risk text, given to the homozygote of the risk allele only (asparagus: anosmia; the others: the trait itself).
RISK_TEXT = {"_trait_photic_sneeze": "Likely photic sneezer", "_photic_sneeze": "Photic sneeze reflex likely (ACHOO)",
             "_trait_asparagus_smell": "Likely anosmic to asparagus urine metabolites", "_asparagus_anosmia": "Reduced ability to smell asparagus metabolites",
             "_trait_cilantro_aversion": "Likely to perceive cilantro as soapy", "_or6a2_cilantro": "Cilantro may taste soapy",
             "_trait_chronotype": "Tendency toward evening chronotype (night owl)", "_w_chronotype": "Evening preference tendency (night owl)"}


def df(rs: str, gt: str) -> pd.DataFrame:
    return pd.DataFrame({"genotype": {rs: gt}})


def _out(fn, rs, gt) -> dict:
    return fn(df(rs, gt)) or {}


def test_the_classes_follow_the_cited_tables():
    assert [S.call("rs10427255", g)["class"] for g in ("CC", "CT", "TT")] == ["more_likely", "intermediate", "less_likely"]
    assert [S.call("rs4481887", g)["class"] for g in ("GG", "AG", "AA")] == ["more_likely", "intermediate", "less_likely"]
    assert [S.call("rs72921001", g)["class"] for g in ("CC", "AC", "AA")] == ["more_likely", "intermediate", "less_likely"]
    assert [S.call("rs1801260", g)["class"] for g in ("AA", "AG", "GG")] == ["morning", "intermediate", "evening"]
    assert [S.call("rs762551", g)["class"] for g in ("AA", "AC", "CC")] == ["fast", "intermediate", "slow"]
    assert S.call("rs762551", "CA")["class"] == "intermediate" and S.call("rs762551", "GG") is None


@pytest.mark.parametrize("rs", sorted(FUNCS))
def test_every_printed_string_is_mains_byte_for_byte(rs):
    for fn in FUNCS[rs]:
        for gt in GENOTYPES[rs]:
            o = _out(fn, rs, gt)
            for field in ("result", "call", "detail", "action"):
                if o.get(field):
                    assert o[field] in _allowed(fn.__name__), (fn.__name__, gt, field, o[field])


@pytest.mark.parametrize("rs", ["rs10427255", "rs4481887", "rs72921001", "rs1801260"])
def test_only_the_risk_homozygote_gets_a_sections_higher_risk_text(rs):
    risk_hom = {"rs10427255": "CC", "rs4481887": "GG", "rs72921001": "CC", "rs1801260": "GG"}[rs]
    for fn in FUNCS[rs]:
        if fn.__name__ not in RISK_TEXT:
            continue
        for gt in GENOTYPES[rs]:
            o = _out(fn, rs, gt)
            got = o.get("result") or o.get("call")
            assert (got == RISK_TEXT[fn.__name__]) == (gt == risk_hom), (fn.__name__, gt, got)
            assert o.get("call_class") == S.call(rs, gt)["class"], (fn.__name__, gt)
