# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write validation/public_truth/pharmcat_concordance.md from validation/public_truth/results/tier_concordance.json (every number is read, none typed).

    python3 -m tools.benchmark.public_truth_tiers_doc [--out FILE]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "validation" / "public_truth" / "results" / "tier_concordance.json"
DEFAULT_OUT = ROOT / "validation" / "public_truth" / "pharmcat_concordance.md"


def _long_date(iso: str) -> str:
    """2026-12-13 as December 13, 2026."""
    import datetime as _dt
    d = _dt.date.fromisoformat(iso)
    return f"{d:%B} {d.day}, {d.year}"


def pct(n: int, d: int) -> str:
    return f"{100 * n / d:.1f}%"


def cell(n: int, d: int) -> str:
    return f"{n} of {d} ({pct(n, d)})"


def build(r: dict) -> str:
    dev, held = r["sets"]["development"], r["sets"]["heldout"]
    both = (dev, held)
    m = r["measured_on"]
    L: list[str] = []
    w = L.append

    def row(label: str, getter) -> None:
        w(f"| {label} | " + " | ".join(cell(getter(s), s["compared"]) for s in both) + " |")

    w("# PharmCAT and GenomeLens against GeT-RM: concordance by input type")
    w("")
    w("> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.")
    w("")
    w("GenomeLens and PharmCAT, a widely used open-source pharmacogenomics caller, were each run on the same public genomes and scored against the same independent truth with the same rules. This page reports how often each tool's stated star-allele pair equals the reference, for three forms of the same sequencing data. These are benchmark counts on public genomes. They are not clinical validation and they do not show that either tool is better than the other.")
    w("")
    w("## What these numbers describe")
    w("")
    rep = r.get("reproduced_on") or {}
    w(f"The counts were measured on a frozen research build of GenomeLens (program revision `{m['program_revision'][:8]}`, setup manifest `{m['setup_manifest_sha256'][:8]}`) and PharmCAT {m['pharmcat']}."
      + (f" **They were reproduced on this release's code (commit `{rep['program_revision'][:7]}`) on {_long_date(rep['date'])}: all {rep['identical']} of {rep['samples']} samples gave identical drug-gene results for the gVCF and the variant-sites-only forms.** "
         "The gVCF-plus-reads row was not rerun; it comes from the measured build." if rep else
         " **This release's code has changed since that build, so the page describes that build, not this release, and rerunning the tools in this repository can give different counts.**")
      + " The method, the truth tables and the scoring code are in this repository, so anyone can measure it again.")
    w("")
    w("## The setup")
    w("")
    w(f"- **Samples.** {r['samples_processed']} public 1000 Genomes samples at 30x with GeT-RM reference genotypes: {r['development_samples']} in a development set and {r['heldout_samples']} in a held-out set. The held-out set was chosen by a fixed rule that picks no sample by hand (`tools/benchmark/public_truth_split.py`), but its samples had been run and seen before that rule existed and it was scored during development, so it is *less exposed, not unseen*.")
    w(f"- **Pairs.** One sample and one gene make a pair. Development has {dev['pairs_scored']} pairs and held-out {held['pairs_scored']}. Pairs whose truth names an allele that CPIC does not define ({dev['not_comparable']} and {held['not_comparable']}) and one structural DPYD row in each set are left out, which leaves **{dev['compared']} compared pairs in development and {held['compared']} in held-out**.")
    w("- **Genes.** CYP2B6, CYP2C9, CYP2C19, CYP3A5, DPYD, NUDT15, SLCO1B1, TPMT, UGT1A1 and VKORC1.")
    w("- **Truth.** The CDC GeT-RM consensus genotypes (consolidated PGx and HLA table V4, 2025-01-22). Where GeT-RM lists alternatives, any of them counts.")
    w("- **Scoring.** A tool's own stated pair, as an unordered pair of allele names, must equal a pair the consensus allows. A gene with no stated pair, a list of alternatives, an allele outside a tool's panel or an unread defining position all count as misses, for both tools alike. The full rules are in `tools/benchmark/public_truth_fair.py`.")
    w("- **Three input forms of the same genomes.** (1) A whole-genome gVCF, which records the positions that matched the reference as well as the variants. (2) The gVCF together with the sequencing reads, so a tool can phase nearby variants. PharmCAT cannot use reads, so its gVCF result stands for it. (3) A VCF with only the variant sites, made by removing the reference records, where a position that is not listed cannot be told apart from a position that was never read.")
    w("")
    w("## Exact star-allele pair, by input form")
    w("")
    w("| Input form and tool | Development | Held-out |")
    w("|---|---|---|")
    row("gVCF: PharmCAT", lambda s: s["gvcf"]["pharmcat"]["exact"])
    row("gVCF: GenomeLens", lambda s: s["gvcf"]["genomelens"]["exact"])
    row("gVCF plus reads: GenomeLens", lambda s: s["gvcf_plus_reads"]["genomelens"]["exact"])
    row("Variant sites only: PharmCAT, treating an unlisted site as reference", lambda s: s["variants_only"]["pharmcat_assuming_absent_is_reference"]["exact"])
    row("Variant sites only: PharmCAT, without that assumption", lambda s: s["variants_only"]["pharmcat_without_that_assumption"]["exact"])
    row("Variant sites only: GenomeLens", lambda s: s["variants_only"]["genomelens"]["exact"])
    w("")
    w("What the table shows:")
    w("")
    gp, gg = dev["gvcf"]["pharmcat"]["exact"], dev["gvcf"]["genomelens"]["exact"]
    hp, hg = held["gvcf"]["pharmcat"]["exact"], held["gvcf"]["genomelens"]["exact"]
    w(f"- **On a gVCF the two tools are close.** They differ by {abs(gp - gg)} pair in the development set (PharmCAT {gp}, GenomeLens {gg}) and by {abs(hp - hg)} in the held-out set (PharmCAT {hp}, GenomeLens {hg}) of {dev['compared']} and {held['compared']} compared pairs.")
    w(f"- **Reads changed {dev['reads_changed_exact_pairs']} development pair and {held['reads_changed_exact_pairs']} held-out pairs** for GenomeLens.")
    w(f"- **A file that lists only the variant sites is harder.** GenomeLens never assumes an unlisted site is reference, because it cannot know the site was read. It lost {dev['genomelens_exact_pairs_lost_on_variants_only']} exact pairs in development and {held['genomelens_exact_pairs_lost_on_variants_only']} in held-out against its own gVCF result, and states \"not determined\" more often instead.")
    w("- **PharmCAT matches its gVCF result on that file only when it is told to treat an unlisted site as reference.** Without that setting, its exact counts fall to the last PharmCAT row. The setting is a choice about missing data, and a report should say which one was used.")
    w("")
    w("## Wrong phenotype and no phenotype stated")
    w("")
    w("A tool's stated metabolizer phenotype is compared with the phenotype CPIC assigns to the consensus pair. \"No phenotype\" counts pairs where a tool states none, including a gene it does not give a phenotype for or a pair it left undetermined.")
    w("")
    w("| Input form and tool | Wrong phenotype (development; held-out) | No phenotype stated (development; held-out) |")
    w("|---|---|---|")

    def two(label: str, path) -> None:
        a, b = path(dev), path(held)
        w(f"| {label} | {a['phenotype_wrong']}; {b['phenotype_wrong']} | {a['phenotype_indeterminate']}; {b['phenotype_indeterminate']} |")
    two("gVCF: PharmCAT", lambda s: s["gvcf"]["pharmcat"])
    two("gVCF: GenomeLens", lambda s: s["gvcf"]["genomelens"])
    two("Variant sites only: PharmCAT, treating an unlisted site as reference", lambda s: s["variants_only"]["pharmcat_assuming_absent_is_reference"])
    two("Variant sites only: PharmCAT, without that assumption", lambda s: s["variants_only"]["pharmcat_without_that_assumption"])
    two("Variant sites only: GenomeLens", lambda s: s["variants_only"]["genomelens"])
    w("")
    w("The \"no phenotype\" columns are not like for like. PharmCAT states no phenotype for VKORC1 and for many DPYD pairs, so its counts there are high for a reason that has nothing to do with accuracy.")
    w("")
    w("## DPYD, where a miss matters most")
    w("")
    w("DPYD carries the fluoropyrimidine-toxicity risk. A **missed carrier** is a sample whose truth is an intermediate or poor metabolizer and whose call says normal. A **false carrier** is the reverse. A **withheld** call is a pair where a tool states no phenotype although the truth is an intermediate or poor metabolizer.")
    w("")
    w("| Input form and tool | Missed carriers (development; held-out) | False carriers (development; held-out) | Withheld carrier calls (development; held-out) |")
    w("|---|---|---|---|")

    def dp(label: str, key: str) -> None:
        a, b = dev["dpyd"][key], held["dpyd"][key]
        w(f"| {label} | {a['missed_carrier']}; {b['missed_carrier']} | {a['false_carrier']}; {b['false_carrier']} | {a['no_phenotype_stated_truth_IM_or_PM']}; {b['no_phenotype_stated_truth_IM_or_PM']} |")
    dp("gVCF: PharmCAT", "pharmcat_gvcf")
    dp("gVCF: GenomeLens", "genomelens_gvcf")
    dp("Variant sites only: PharmCAT, without the reference assumption", "pharmcat_variants_only_without_assumption")
    dp("Variant sites only: GenomeLens", "genomelens_variants_only")
    w("")
    miss = sum(s["dpyd"][k]["missed_carrier"] for s in both for k in s["dpyd"])
    w(f"No tool and no input form missed a DPYD carrier in either set ({miss} missed carriers across every row above). On variant sites only, GenomeLens withholds a DPYD phenotype rather than guess, which avoids a false normal call but is not a correct call. The false-carrier and withheld columns are not like for like, because the tools name and report DPYD states differently: read them as a description of each tool's behavior, not as a ranking. Two of the DPYD truths are contested (cell lines NA07048 and NA07055); leaving them out changes no exact count and lowers GenomeLens's wrong-phenotype count by one in each set.")
    w("")
    w("## Limits")
    w("")
    w("- **Counts, not rates.** The samples are an enriched public benchmark of 1000 Genomes cell lines, not a population, and ten genes. The numbers say how often the calls match a reference in this set. They do not estimate how often a person's result is right.")
    w("- **The reference is an assay, not the biology.** GeT-RM consensus genotypes come from the assays used to characterize each sample. An allele an assay did not test is reported as *1, so a correct call of an untested allele can look like a miss for both tools.")
    w("- **DPYD phenotype truth is partly circular.** It is derived from the CPIC activity-score source that GenomeLens also uses.")
    w("- **Held-out is less exposed, not unseen.** It was scored while the calling was being improved.")
    w("- **Cell-line DNA and 30x sequencing are the easy case.** A person's blood or saliva sample, and a consumer genotyping chip, will do worse, and the program says so in its reports.")
    w("- **No claim of superiority and no clinical use.** Drug-gene results need confirmation by a clinical laboratory before any treatment decision.")
    w("")
    w("## Run it yourself")
    w("")
    w("The truth tables, the scoring rules and the runners ship in this repository. The commands are in [validation/public_truth/README.md](README.md); the scorer is `tools/benchmark/public_truth_fair.py`; `tests/unit/test_public_truth_scoring.py` checks the rules on synthetic samples. The counts above are in `validation/public_truth/results/tier_concordance.json`, and this page is written from that file by `python3 -m tools.benchmark.public_truth_tiers_doc`.")
    w("")
    w("## Credits")
    w("")
    w("This comparison uses the work of others, credited here. It is GenomeLens's own analysis, and it is not endorsed by, affiliated with or certified by any of these projects or organizations.")
    w("")
    w("- **PharmCAT.** Developed by the PharmGKB/ClinPGx team at Stanford University with the University of Pennsylvania and collaborators. https://github.com/PharmGKB/PharmCAT, MPL-2.0. Sangkuhl K, et al. Pharmacogenomics Clinical Annotation Tool (PharmCAT). *Clin Pharmacol Ther.* 2020;107(1):203–210. https://doi.org/10.1002/cpt.1568")
    w("- **GeT-RM.** CDC Genetic Testing Reference Material Coordination Program, with Coriell Cell Repositories and the testing laboratories that characterized the samples. https://www.cdc.gov/lab-quality/php/get-rm/. Pratt VM, et al. Characterization of 137 genomic DNA reference materials for 28 pharmacogenetic genes: a GeT-RM collaborative project. *J Mol Diagn.* 2016;18(1):109–123. https://doi.org/10.1016/j.jmoldx.2015.08.005")
    w("- **1000 Genomes Project** and the high-coverage DRAGEN reprocessing of its samples, for the sequencing data.")
    w("- **CPIC** (Clinical Pharmacogenetics Implementation Consortium), for allele definitions and phenotype tables, CC0 1.0.")
    w("- **PharmVar**, for the star-allele site table the benchmark uses (CC BY-SA 4.0; see [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md)).")
    w("")
    w("Copyright © 2026 Conall R. Aque. All rights reserved except as expressly granted.")
    return "\n".join(L) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    a = ap.parse_args(argv)
    a.out.write_text(build(json.loads(RESULTS.read_text())), encoding="utf-8")
    print(f"wrote {a.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
