# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Published neurochemistry and behavior inferences with a cited effect size and a stated replication status (RC7c2, 2026-12-03).

Layer: wellness. The project's 12-02 ruling was to keep the neurochemistry inferences and expand them. Only OXTR and FKBP5 are here: the project's 12-04 rule is to leave the cognitive panel (COMT, DRD2, BDNF, DRD4, 5-HTTLPR, TPH2) as it was. Each entry here is one locus read through the same block-aware accessor as
`wellness.neurochemistry`, stated as a labeled research inference: the person's genotype group, the pooled effect size of the cited meta-analysis, and what is known about whether it
replicated (including where it did not). Every entry carries `ESTIMATED` (research), is kept out of every total, and gives no dose, drug or occupation. The existing findings and the
composite lines in `wellness/neurochemistry.py` are not edited; this list sits beside them as `composite["research_inferences"]`.

SOURCES (each retrieved from PubMed and read, 2026-12-03):
  OXTR rs53576    Li 2015, PLoS One, PMID 26121678: GG higher general sociality, d = 0.11 (p = 0.02; 24 samples, n = 4,955), close relationships d = 0.01 (p = 0.64); AGAINST Bakermans-Kranenburg 2014, Psychiatr Genet, PMID 23921259:
                  48 rs53576 effect sizes (N = 17,559) did not differ from zero in any domain.
  FKBP5 rs1360780 Wang 2018, J Affect Disord, PMID 28850857 (14 studies, 15,109 people): T-allele carriers exposed to early-life trauma had higher risk of depression or PTSD; main effect without trauma: Fan 2021, Asia Pac Psychiatry,
                  PMID 33742763 (16 studies) CT versus CC OR 1.10 (95% CI 1.00 to 1.20), and Rao 2016, Sci Rep, PMID 27601205 (7 studies, 26,582 people) an association that did not reach significance.
NOT ADDED, no chronotype meta-analysis: CLOCK rs1801260 (its published meta-analyses are of mood disorders and are null: PMID 20560707, 22080789) and the PER3 repeat; chronotype stays in the traits section.
"""
from __future__ import annotations

from typing import Any

from core.provenance_labels import ESTIMATED

LABEL = f"{ESTIMATED} (research, low evidence grade; in no total)"
NO_ADVICE = "This is a group-level research finding, not a prediction for you, and it carries no recommendation."


def _entry(gene: str, rsid: str, genotype: str, text: str, citation: str) -> dict[str, Any]:
    return {"gene": gene, "rsid": rsid, "genotype": genotype, "label": LABEL, "text": f"{LABEL}. {text} {NO_ADVICE}", "citation": citation, "in_totals": False}


def _oxtr(gt: str) -> dict[str, Any]:
    if len(gt) != 2 or set(gt) - {"A", "G"}:
        return {}
    grp = "GG" if gt == "GG" else "an A-allele carrier"
    return _entry("OXTR", "rs53576", gt,
                  f"OXTR rs53576 and sociality: you are {grp}. One meta-analysis found GG people had slightly higher general sociality, d = 0.11 (p = 0.02; 24 samples, 4,955 people) and no difference in close relationships, d = 0.01 (p = 0.64). "
                  "Replication: a larger meta-analysis of 48 effect sizes (17,559 people) found the combined effect did not differ from zero in any domain (personality, social behavior, psychopathology, autism, biology), and concluded this SNP does not explain a significant part of human social behavior. "
                  "Treat the first result as unconfirmed.",
                  "Li 2015, PLoS One, PMID 26121678; Bakermans-Kranenburg 2014, Psychiatr Genet, PMID 23921259")


def _fkbp5(gt: str) -> dict[str, Any]:
    if len(gt) != 2 or set(gt) - {"T", "C"}:
        return {}
    n_t = gt.count("T")
    grp = "a T-allele carrier" if n_t else "C/C"
    return _entry("FKBP5", "rs1360780", gt,
                  f"FKBP5 rs1360780 and stress-related illness: you are {grp}. Pooled gene-by-environment result: T-allele carriers who were exposed to early-life trauma had a higher risk of depression or PTSD (14 studies, 15,109 people); the meta-analysis reports the direction, not a single odds ratio. "
                  "Main effect without trauma: CT versus CC odds ratio 1.10 for depression (95% CI 1.00 to 1.20; 16 studies), borderline, and another meta-analysis of 7 studies (26,582 people) found an association that did not reach significance. "
                  "Replication: the trauma interaction is repeatedly reported but gene-by-environment results carry a high false-discovery rate, and the effect without trauma is at best small.",
                  "Wang 2018, J Affect Disord, PMID 28850857; Fan 2021, Asia Pac Psychiatry, PMID 33742763; Rao 2016, Sci Rep, PMID 27601205")


_READERS = (("rs53576", _oxtr), ("rs1360780", _fkbp5))


def research_inferences(df, gt_reader) -> list[dict[str, Any]]:
    """One entry per locus the input types, in a fixed order; a locus that is not typed (or has an unexpected allele) gives none."""
    out = []
    for rsid, build in _READERS:
        gt = gt_reader(df, rsid)
        if not gt:
            continue
        e = build(gt)
        if e:
            out.append(e)
    return out
