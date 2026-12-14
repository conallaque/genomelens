# GenomeLens

> **For Research Use Only — Not for Clinical Decision-Making.** Research-grade software, not clinically validated, and not medical advice. Take any result to a practicing physician or a certified genetic counselor before acting on it. Provided as is, at your own risk ([DISCLAIMER.md](DISCLAIMER.md)).

**What is it worth to know your own biology?** GenomeLens reads your DNA file and, for each finding, weighs acting on it against doing nothing: the years of healthy life (QALYs) you might gain or lose, the money you might save or spend, and how sure we can be about both. It brings health economics and outcomes research (HEOR), the methods used to judge whether a treatment is worth its cost, to your own genetic data, and it all runs on your computer.

[![tests](https://github.com/conallaque/genomelens/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/conallaque/genomelens/actions/workflows/ci.yml)
![python](https://img.shields.io/badge/python-3.12%2B-blue)
![offline](https://img.shields.io/badge/offline-100%25%20capable-purple)
![genomic processing](https://img.shields.io/badge/genomic%20processing-local-purple)
![license](https://img.shields.io/badge/license-GL--NCREL%201.0%20%28source--available%29-lightgrey)

> **Release:** GenomeLens v2.0, the first public release.

<p align="center"><img src="results/images/Report%20with%20sidebar.png" alt="A GenomeLens report built from a synthetic genome, with its navigation sidebar" width="760"></p>

## What it does

**The question, answered finding by finding**
- **Acting versus not acting.** For each finding: the QALYs gained and the dollars saved or spent by acting on it, discounted 3% a year and dialed back when the finding is only a prediction. The bottom line is a net monetary benefit per finding ([the equations](docs/METHODS.md)).
- **Drug-gene findings.** The harm and the cost avoided by not getting the wrong prescription.
- **What knowing costs.** The test itself is priced, and the separate tests and reports that cover the same ground add up to about **$8,800** in typical 2026 U.S. self-pay prices for the sample run (25 of them, summed from the report's own table; a few figures are estimates). A price comparison, not a quote and not a substitute for clinical testing.

**The health economics behind it**
- **Cost-utility analysis.** Cost, QALYs, ICER and incremental net monetary benefit reported separately; the ICER is withheld when a strategy dominates, never shown as a negative number.
- **Findings pooled, not summed,** so overlapping findings cannot double-count benefit; trial efficacy is discounted to real-world adherence.
- **Uncertainty and value of information.** Probabilistic sensitivity analysis, acceptability curve, tornado, EVPI, EVPPI and breakeven, with probability shown as a count ("cost-effective in N of M simulations").

**The outcomes evidence**
- Every finding carries its source, an evidence tier and its limits. Nothing is validated against observed outcomes, and the report says so ([status](#status)).

**The genomics underneath**
- Reads a consumer DNA export or a whole-genome file and reports conditions, drug-gene results and ancestry. Drug-gene calls are checked against PharmCAT on public reference genomes ([results](validation/public_truth/pharmcat_concordance.md)).

Sample economics report: [Economics report sample.pdf](docs/samples/Economics%20report%20sample.pdf).

## Try it in two minutes

```bash
pip install -r requirements.txt
python analyze.py data/test_genome.txt --no-ai --output /tmp/genomelens/report.html
python genomelens.py web        # or the local drag-and-drop page
```

The test genome is synthetic, so nothing needs downloading. Every option is in [docs/USAGE.md](docs/USAGE.md).

## Status

Prices use a 2026 index that is still preliminary: the mean of January to September 2026, to be re-recorded after January 31, 2027. Verified, not validated: there is no cross-validation against an independently developed model and there is no external validation against observed outcomes. An illustrative decision-analytic model, not a formal economic evaluation. See [limitations](docs/LIMITATIONS.md) and the [glossary](GLOSSARY.md).

## Go deeper

[Full overview](docs/OVERVIEW.md) (what a run reports, health economics, newborn screening, verification, privacy) · [Optional add-ons](docs/OVERVIEW.md#optional-scientific-integrations) · [Benchmark](validation/public_truth/pharmcat_concordance.md) · [Usage](docs/USAGE.md) · [Intended use](docs/INTENDED_USE.md) · [Data handling](docs/DATA_HANDLING.md) · [Glossary](GLOSSARY.md)

## About

I built GenomeLens to answer a question I kept running into in health economics: what is knowing your biology worth, and what does acting on it, or not, mean in years of healthy life and in dollars? I come from health economics and outcomes research, so every finding carries its uncertainty and its cost. The code was written with substantial AI-assisted engineering under my direction, selection, arrangement, review and modification ([PROVENANCE.md](PROVENANCE.md)).

## License

Source-available under the **GenomeLens Noncommercial Research and Education License 1.0** (GL-NCREL 1.0). It is not an OSI-approved open-source license. Third-party material keeps its own terms: see [LICENSE](LICENSE), [LICENSE-SUMMARY.md](LICENSE-SUMMARY.md), [docs/USE-RIGHTS.md](docs/USE-RIGHTS.md) and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). GenomeLens is an independently developed project; no organization is represented as an owner, sponsor, partner or endorser.

Copyright © 2026 Conall R. Aque. All rights reserved except as expressly granted.
