# `data/ancient_dna/`: ancient-DNA reference data

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

The curated tables behind the ancient-DNA novelty page (`ancient_dna.html`; `ancestry/ancient_dna.py`,
`ancestry/ancient_dna_data.py`, `ancestry/ancient_dna_reads.py`, `report/pages/ancient_dna.py`, pipeline stage 26).
All but `y_names.tsv` are built, not edited:

```bash
python -m tools.builders.build_ancient_dna_reference --aadr AADR_DIR --fetch-genotypes
python -m tools.builders.build_ancient_dna_reference --aadr AADR_DIR --ensembl ENSEMBL_DIR
```

The builder's docstring gives the inputs and how to fetch them. The research behind the page, with every source and
license, is `docs/research/ancient_dna/README.md`.

| File | Rows | What it holds | Source | License |
|---|---:|---|---|---|
| `viking_people.tsv` | 259 | One row per Viking-age person: group (Viking Age), country, AADR group, locality, date, publication and DOI, data repository, molecular sex, the Y call used and its basis, AADR's terminal-marker Y call, the mtDNA call, and the allele read at each of the 13 panel markers on the capture panel | Allen Ancient DNA Resource (AADR) v66.p1, 1240K panel, Harvard Dataverse doi:10.7910/DVN/FFIDCW (version 14.0, released 2026-06-08): the `.anno`, `.ind` and `.snp` files and, for each person, the bytes of the `.geno` file that hold the panel markers | CC0 1.0 |
| `celtic_people.tsv` | 508 | The same columns for Iron Age people from places and cultures linked to Celtic speech; `subgroup` is Iron Age Britain (341), La Tene (92), Hallstatt (37), Gaul (33), Celtiberians (3) or Picts (2) | AADR v66.p1 as above | CC0 1.0 |
| `scandinavia_periods.tsv` | 381 | The Scandinavians of the other five periods (Mesolithic 55, Neolithic 190, Bronze Age 42, Iron Age 15, Medieval 79): genetic ID, period, country, group, date, publication | AADR v66.p1 as above | CC0 1.0 |
| `britain_periods.tsv` | 915 | The people of Britain, Ireland and the Isle of Man outside the Iron Age set, by period (Mesolithic 5, Neolithic 233, Beaker and Early Bronze Age 118, Middle and Late Bronze Age 84, Iron Age 27, Roman 13, Early medieval 239, Medieval 196) | AADR v66.p1 as above | CC0 1.0 |
| `timeline.tsv` | 182 | For each of the 13 capture-panel markers, each region (Scandinavia; Britain and Ireland) and each period: the dates spanned, the people's mean date, the number of people, the reads carrying the effect allele and the reads in total | AADR v66.p1 as above | CC0 1.0 |
| `markers.tsv` | 14 | The panel: rsID, gene, trait, category (`trait`: read from the reader's genome; `medical`: MC1R red-hair alleles and HFE C282Y, shown as population history only; `history`: near a diet or immune gene, population history only), GRCh38 position, reference base, Ensembl's allele string, effect and other allele (plus strand), whether the marker is on the 1240K capture panel, present-day effect-allele frequencies in five groups, the published evidence in one line, and its sources | Ensembl REST API, release 116 (dbSNP 156): 1000 Genomes phase 3 CEU, GBR, FIN, IBS; gnomAD genomes NFE. Evidence: the papers listed in the dossier | Ensembl imposes no restrictions on access to or use of its data; the sources' own terms apply. 1000 Genomes: available without embargo, cite the project (IGSR, under the EMBL-EBI terms of use). gnomAD summary data: described as released "without restriction on use" in registry listings (gnomAD's own terms page is script-rendered and was not read); labeled CC0 1.0 by Bioregistry and "MIT; terms of use" by the AWS Open Data registry. The evidence lines are paraphrases |
| `y_names.tsv` | 10 | Curated, not built: familiar Y-marker names (L21, DF13, L1335, M222, U152, DF27, L2, L51, L151, Z290) and the branch of the engine's tree (`data/y_phylogeny.tsv`) each names, with the tree marker that proves it (for example, L21 is the branch the tree lists as M529) | Synonyms checked on YBrowse (same position and mutation), 2026-10-27; see the dossier | Facts, no license needed |

## Set rules

Applied in this order to the AADR annotation file (the builder prints each count):

| Viking-age set | Rows left |
|---|---:|
| Political Entity Denmark, Norway or Sweden, and a Group ID containing "Viking" (not "PreViking") | 319 |
| Mean date 850-1300 BP, that is 650-1100 CE (drops 7 rows dated 242-600 CE or after 1100) | 312 |
| AADR assessment "Pass" (drops 8 Questionable, 1 CRITICAL and 40 PROVISIONAL_PASS rows, all from an unreviewed 2025 preprint) | 263 |
| One row per Individual ID | 263 |
| Of each first- or second-degree pair in "Family relations", the member with fewer SNPs hit is dropped | 259 |

| Celtic-speaking Iron Age set | Rows left |
|---|---:|
| One of six groups (`CELTIC_GROUPS` in the builder): Group IDs from England, Scotland or Wales with an Iron Age label (EIA, MIA, LIA, IA) dated 850 BC-AD 400; early medieval Pictish, AD 250-650; French Iron Age (Gaul) and Celtiberian, 850 BC-AD 50; Hallstatt (Austria, Czechia, Germany, Hungary, Switzerland), 1000-400 BC; La Tene (Austria, Czechia, Germany, Hungary, Slovakia, Switzerland), 550 BC-AD 50 | 715 |
| AADR assessment "Pass" | 559 |
| One row per Individual ID (10 duplicates) | 549 |
| Of each first- or second-degree pair, the member with fewer SNPs hit is dropped (41) | 508 |

The Viking-age people come from three peer-reviewed studies: Margaryan et al. 2020 (223), Krzewińska et al. 2018 (21)
and Rodríguez-Varela et al. 2023 (15). The Iron Age people come mostly from Patterson et al. 2022 (379, keyed
`PattersonReichNature2021` in the AADR), Cassidy et al. 2025 (39), Fischer et al. 2022 (32, keyed
`FisherPruvostiScience2022`) and Gretzinger et al. 2024 (25). No Iron Age genome from Ireland is in the resource.

The other periods take every AADR row from the region with assessment "Pass", a positive mean date, not Human Origins
or reference data and not in either set, binned by mean date in BP. Scandinavia: Mesolithic 6000-20000, Neolithic
4000-6000, Bronze Age 2500-4000, Iron Age 1300-2500, Medieval 400-850. Britain and Ireland: Mesolithic 6000-20000,
Neolithic 4450-6000, Beaker and Early Bronze Age 3450-4450, Middle and Late Bronze Age 2750-3450, Iron Age 1900-2750,
Roman 1550-1900, Early medieval 1000-1550, Medieval 400-1000. Britain's Iron Age point in `timeline.tsv` is the Iron Age
Britain group plus the 27 other British rows of that date.

## Reading the tables

- `y_call` is empty for women, for men with no call, and for men whose two automatic AADR calls disagree on the major
  haplogroup letter (`y_call_basis` says which). Otherwise it is AADR's manual call when it gives one; else its
  automatic terminal-marker call (`y_terminal`, such as R-DF13) placed on the engine's Y tree when the marker or its
  `y_names.tsv` synonym is on the tree at or below the automatic ISOGG call (basis "automatic terminal marker"); else
  the automatic ISOGG call. AADR's ISOGG column often stops above the terminal marker: R-DF13 men carry the L21 code
  there, R-U106 men the L151 code.
- `mt_call` is AADR's mtDNA haplogroup, rolled up to the engine's resolution by `ancestry.ancient_dna.mt_lineage`.
- Marker columns hold the allele read for that person: one letter for the pseudo-haploid low-coverage genomes (a
  random read at the site), two letters for a diploid heterozygote, empty when no read covered the site. The genotype
  file stores the number of copies of the first allele the AADR `.snp` file lists; the builder translates that into
  the allele itself. MC1R R151C (rs1805007) is not on the 1240K capture panel, so it has no column.
- Frequencies are shares of reads. Early periods are small (Scandinavia's Iron Age has 8 to 12 reads per marker,
  Britain's Mesolithic 2 or 3), most markers are transitions, which ancient-DNA damage can mimic, and low-coverage reads
  favor the reference allele slightly; the page shows 95% intervals and the read counts.
