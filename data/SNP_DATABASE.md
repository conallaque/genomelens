# `data/snp_database.json`: the curated variant catalog

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Hand-curated: no builder writes it. Each key is a current dbSNP rsID; each value is one variant's interpretation.
`core.tier1.tier1_lookup` reads it on every run (the "Tier 1" lookup) and counts the risk allele in the person's
genotype. `CONTRIBUTING.md` section 5 ("Add a curated variant") lists the files that change with a new row.

## Fields

| Field | Rows | Meaning |
|---|---:|---|
| `gene` | all | The gene symbol, as HGNC writes it. |
| `name` | all | The variant or condition name a reader sees, for example "Hereditary spherocytosis". |
| `category` | all | The report section the row is shown in (33 categories; `core/categories.py` orders them). |
| `risk_allele` | all | The allele whose copies are counted, as a plus-strand GRCh38 letter. A letter no plus-strand genotype can contain (the complement of the registered ALT, a letter dbSNP does not list, a single letter at an indel) is refused at run time (`core.tier1.curated_letter_countable`). |
| `normal_allele` | all | The other allele, on the same strand. |
| `significance` | all | `high`, `moderate` or `low`: how the finding is ranked and whether it is a high-significance finding. |
| `summary` | all | What the variant does, in plain language. |
| `recommendation` | all | What a person who carries it might do. |
| `chip_coverage_note` | some | Why a negative chip result cannot rule the condition out (rare variants consumer chips often lack). |
| `cross_references` | some | A list of `{category, implication}`: how the same variant reads in another section. |
| `provenance_note` | some | Why the letters are what they are, with the dbSNP evidence, where they were corrected or are easy to get wrong. |

## Files derived from it

- `data/rsid_grch38_coordinates.tsv`: each rsID's dbSNP placement on GRCh38, and on GRCh37 where dbSNP gives one,
  so a whole-genome file without rsIDs can be matched by position (`tools/builders/build_rsid_coordinates.py`).
- `data/dbsnp_alleles.tsv`: dbSNP's alleles for each rsID (`tools/builders/refresh_dbsnp_alleles.py`).
- `data/allele_reconciliation.tsv`, `data/multiallelic_intent.tsv`, `data/ref_alt_swap_classification.tsv` and
  `data/coordinate_quality.tsv`: the allele and coordinate checks (`tools/builders/build_allele_reconciliation.py`,
  `tools/builders/resolve_multiallelic_intent.py`, `tools/audit/classify_ref_alt_swaps.py`,
  `tools/audit/audit_coordinate_quality.py`).

## Checks

- `tests/unit/test_curated_registry_positions.py`: every row is placed on GRCh38 or listed as unplaceable, and the
  letter gate refuses exactly the rows the allele audit flags.
- `core.curated_identity.ADJUDICATED`: rows that look pathogenic but are common associations, so the
  pathogenic-call checks do not flag them.
