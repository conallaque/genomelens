# GenomeLens master production-readiness specification (79 phases)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-13. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Recovered verbatim from the authorizing instruction. This file is the
AUTHORITATIVE specification referenced by LEDGER.json. Do not edit it to
match what was built; edit the ledger to record what was.

```text
yes resume phase 1 then do the following: hire very very skilled agents where needed:Continue from the current GenomeLens branch and current production-readiness work.
Preserve the already-completed provenance/default work and the ROH correction. Do not regress those changes.
This is now a single production-readiness milestone covering three tightly related objectives:

1. WGS feature parity or better with the legacy consumer-chip report.
2. Exhaustive scientific/evidence research with no arbitrary research cap, while maintaining provenance, reproducibility, licensing/IP hygiene, and production-quality evidence standards.
3. Complete and semantically correct per-finding health economics, including cohort scaling, so missing economic models are not represented as `$0` or generic `UNRESOLVED`.

This is not a feature-count exercise.
The objective is to make GenomeLens:

* scientifically defensible;
* production-grade;
* auditable;
* reproducible;
* provenance-aware;
* fail-closed;
* commercially maintainable;
* honest about uncertainty;
* substantially better on WGS than on consumer-chip data where WGS genuinely contains superior evidence.

Do not optimize for:

* maximum number of findings;
* maximum dollar value;
* maximum NMB;
* maximum apparent actionability;
* impressive-looking report density.

Optimize for:
truthfulness, evidence quality, methodological validity, traceability, reproducibility, correct uncertainty, and appropriate use of WGS evidence.
MASTER ARCHITECTURAL PRINCIPLE
GenomeLens should not ultimately have:

```text
chip product
vs.
WGS product

```

with two diverging scientific implementations.
The intended architecture is conceptually:

```text
23andMe / Ancestry / chip
             \
VCF / gVCF ----\
                 \
BAM / CRAM ------> input adapters
                  ↓
specialized callers
(HLA/CNV/PGx/etc.)
                  ↓
       canonical typed genomic evidence
                  ↓
        scientific analysis modules
                  ↓
         shared result schemas
                  ↓
        health-economic models
                  ↓
              reports

```

Input-specific code should normalize evidence.
Scientific modules should consume canonical evidence wherever possible.
A valid genotype should not become unusable merely because it originated from WGS rather than a SNP array.
The source of evidence must still travel with it as provenance.
NON-NEGOTIABLE PRODUCTION INVARIANTS
Throughout this work preserve these invariants.
Evidence
A genomic finding must distinguish:

```text
positive
confident_reference
unobserved
uncallable
low_quality
insufficient_evidence
unsupported_representation
specialized_caller_required

```

Absence from a sparse variant-only VCF is not automatically homozygous reference.
Person-level provenance
Never confuse:

```text
OBSERVED
DERIVED
INFERRED
MODEL_DEFAULT
UNKNOWN

```

A model default must never become an observation downstream.
Economics
Unknown economic value is not `$0`.
No-action is not failed modeling.
Conditional value is not unconditional value.
Reproductive value is not personal-health value.
WGS
WGS should retain every scientifically defensible genetics-derived capability from the chip report and improve it where richer sequence evidence genuinely allows.
External data
Public availability does not automatically imply unrestricted redistribution or commercial reuse.
Research
Research broadly.
Implement narrowly and defensibly.
PHASE 0 — BASELINE AND CHANGE CONTROL
Before editing production code:

1. identify the current commit;
2. run the current focused tests;
3. run the full suite;
4. record exact pass/fail counts;
5. record the exact existing known-red tests;
6. generate the current real/synthetic reference reports used by the project;
7. preserve before-state payloads for regression comparison.

Do not later classify a newly introduced failure as pre-existing without evidence.
Record the baseline in the final engineering report.
Keep commits semantically separated where practical.
Before pushing review:

```text
git diff
git status
focused tests
full suite
real-data/reference run
generated report
economic regression

```

Do not commit:

* genomes;
* personal bloodwork;
* BAM/CRAM;
* generated reports containing personal information;
* credentials;
* caches;
* temporary research downloads without a deliberate reason;
* unrelated formatting churn.

PHASE 1 — COMPLETE CHIP → WGS FEATURE-PARITY MATRIX
Audit the entire legacy chip report against the current WGS report.
Do not start by assuming which modules are missing.
Discover them.
Build a complete internal/machine-readable matrix containing at least:

```text
SECTION
FEATURE
LEGACY CHIP PRODUCER
CURRENT WGS PRODUCER
CHIP EVIDENCE REPRESENTATION
WGS EVIDENCE REPRESENTATION
CHIP STATUS
WGS STATUS
WGS CURRENTLY EXECUTES?
WGS CURRENTLY RENDERS?
SCIENTIFICALLY POSSIBLE FROM WGS?
REQUIRED SPECIALIZED CALLER?
CURRENT BLOCKER
PARITY STATUS
PRIORITY

```

Classify parity as:

```text
BETTER_ON_WGS
EQUIVALENT
DEGRADED
MISSING
NOT_APPLICABLE_TO_WGS
SPECIALIZED_CALLER_REQUIRED
NON_GENOMIC_INPUT_REQUIRED

```

Search the entire legacy report/codebase.
Do not rely only on the modules I name below.
PHASE 2 — CORE WGS VARIANT EVIDENCE
WGS should support at least all chip-curated variant findings plus legitimate sequencing-discovered variants.
Audit:

* SNVs;
* indels;
* multiallelic sites;
* zygosity;
* dosage;
* allele count;
* genotype quality;
* depth;
* allele balance where appropriate;
* coordinate normalization;
* REF/ALT normalization;
* rsID resolution;
* genome build;
* transcript identity;
* phased/unphased evidence;
* callability.

Coordinate + REF/ALT + build-aware identity should be canonical.
Do not collapse WGS back into an rsID-only chip abstraction.
A valid variant lacking an rsID must still be analyzable.
PHASE 3 — APOE
WGS must retain APOE determination where rs429358 and rs7412 are callable.
Audit:

* direct calls;
* haplotype logic;
* missing locus behavior;
* build/strand correctness;
* confidence;
* payload;
* renderer.

Do not substitute a reference allele when either locus is uncallable.
PHASE 4 — Y-DNA HAPLOGROUP
WGS should generally have substantially better Y-marker coverage than a chip.
Audit the current Y pipeline.
Determine whether it:

* consumes all usable chrY calls;
* correctly understands GRCh38;
* resolves marker aliases;
* distinguishes reference evidence from absence;
* handles missing coverage;
* traverses the tree correctly;
* marks inferred gaps honestly;
* stops at the deepest supported clade.

Do not over-call a subclade merely because sequence data exist.
If the tree itself is too small/outdated for WGS, treat that as a knowledge-base limitation.
Do not pretend the current tree is complete.
PHASE 5 — mtDNA HAPLOGROUP
Where mitochondrial reads/calls are available, WGS should support mtDNA haplogroup inference.
Audit:

* mitochondrial extraction;
* reference genome;
* coverage;
* heteroplasmy;
* homoplasmy;
* low-frequency noise;
* haplogroup-defining variants;
* confidence;
* missing positions.

Do not reduce full WGS mtDNA to a few old chip markers when better sequence evidence is available.
PHASE 6 — CARRIER STATUS AND MENDELIAN FINDINGS
This should be one of WGS's largest improvements over chip analysis.
WGS should support:

* all old curated carrier loci;
* rare sequence variants already supported by the GenomeLens interpretation stack;
* zygosity;
* inheritance;
* pathogenicity;
* callability;
* variant evidence;
* phase where relevant.

Do not claim:

```text
not a carrier

```

merely because a curated chip mutation is absent.
A negative sequencing claim requires appropriate analyzed scope and callability.
Differentiate:

```text
PATHOGENIC_VARIANT_DETECTED
NO_CURATED_VARIANT_DETECTED
REGION_CONFIDENTLY_ANALYZED_NO_PATHOGENIC_FINDING
REGION_NOT_FULLY_ANALYZED
SPECIALIZED_TEST_REQUIRED

```

as appropriate.
PHASE 7 — COMPOUND HETEROZYGOSITY AND MULTI-VARIANT LOGIC
Retain existing multi-variant rules.
WGS should improve evidence where phase or additional sequence variation is available.
Differentiate:

```text
confirmed_in_trans
possible_compound_heterozygous
confirmed_in_cis
phase_unknown

```

Do not report two heterozygous variants as confirmed compound heterozygosity without phase support.
Audit existing interaction logic including:

* recessive-gene pairs;
* MTHFR combinations;
* HFE combinations;
* thrombophilia combinations;
* multi-locus disease patterns;
* ALDH/ADH interactions;
* any other legacy rule.

PHASE 8 — PHARMACOGENOMICS
Every chip-supported PGx feature should remain available on WGS.
Audit all existing genes and drugs.
Pay particular attention to:

* CYP2D6;
* CYP2C19;
* CYP2C9;
* VKORC1;
* SLCO1B1;
* TPMT;
* DPYD;
* UGT1A1;
* HLA-linked drug response;
* all other CPIC-relevant modules already in the repository.

WGS may improve:

* rare star-allele variants;
* indels;
* haplotypes;
* structural variants;
* CNVs.

But do not pretend generic short-variant calling solves complex PGx loci.
Distinguish:

```text
information likely exists in the sequence

```

from:

```text
GenomeLens has a validated caller/result sufficient to interpret it

```

PHASE 9 — CYP2D6 / COMPLEX PGx
The old chip report explicitly acknowledged limitations around CYP2D6 copy number.
WGS should not automatically inherit that limitation.
Research the appropriate WGS/star-allele caller approach.
If direct integration is not appropriate yet, create a clean canonical adapter for specialized caller output.
Support explicit states for:

* normal copy number;
* deletion;
* duplication;
* multiplication;
* hybrid allele;
* unresolved complex locus.

Fail closed when ambiguous.
No genotype guessing.
PHASE 10 — HLA
Chip-style tag-SNP HLA wording is not sufficient for WGS.
WGS reports must not say:

```text
tag SNP not on chip

```

unless explicitly describing historical chip behavior.
Research appropriate WGS HLA approaches.
If no specialized caller is integrated yet:

* preserve tag-based output only as a lower-grade inference if scientifically justified;
* label it clearly;
* expose `SPECIALIZED_CALLER_REQUIRED`;
* design an adapter for a real WGS HLA call.

Do not equate generic short-read calls in the HLA region with clinical HLA typing.
Direct/specialized evidence should outrank tag proxies.
PHASE 11 — POLYGENIC RISK
Every legacy PRS or mini-score should be runnable from WGS if required variants are callable.
Audit:

* variant identity;
* build;
* effect allele;
* strand;
* weight;
* allele frequency;
* population reference;
* ancestry portability;
* missingness;
* coverage.

Do not require variants to have appeared on a commercial SNP array.
Do not silently impute absent variants without validated methodology.
PHASE 12 — GENETIC LONGEVITY
The legacy report contains genetics-derived:

* longevity percentile;
* estimated tendency relative to population mean;
* genetic telomere-length proxy;
* skin-aging propensity.

These are germline genetic outputs and should be available from WGS.
Audit why each does or does not currently appear.
Retain the distinction:
genetic longevity propensity is not biological age.
Do not convert it into an epigenetic clock.
PHASE 13 — PREDICTED BIOMARKER / TRAIT PROFILE
The old report includes genetically predicted or genetically influenced:

* BMI;
* height;
* waist/hip ratio;
* BP;
* heart rate;
* glucose;
* HbA1c;
* insulin resistance;
* hemoglobin;
* MCV;
* platelets;
* WBC;
* testosterone;
* SHBG;
* IGF-1;
* cortisol;
* CRP;
* LDL;
* HDL;
* triglycerides;
* Lp(a);
* ALT;
* parental lifespan;
* telomere length;
* urate;
* creatinine/eGFR proxy;
* TSH;
* vitamin D;
* B12;
* folate;
* iron/ferritin;
* neurological traits;
* behavioral traits;
* sensory traits;
* and every other legacy trait.

All genuinely genotype-derived portions should be WGS-compatible.
However, perform a major methodology audit here.
A genetically predicted biomarker must not look like a laboratory measurement when the underlying model cannot support that precision.
For every trait determine:

```text
MODEL SOURCE
VARIANT COUNT
EXPECTED COVERAGE
WGS COVERAGE
EXPLAINED VARIANCE
CALIBRATION
POPULATION
EXTERNAL VALIDATION
ABSOLUTE-UNIT PREDICTION JUSTIFIED?

```

If a score explains trivial variance, seriously consider reporting:

```text
genetic propensity percentile

```

rather than something visually resembling:

```text
glucose = 89.94 mg/dL
testosterone = 549.87 ng/dL

```

when that precision is not scientifically supportable.
Develop defensible criteria for showing absolute clinical units.
Otherwise display:

```text
genetic propensity
percentile
direction
variance explained
uncertainty

```

Do not merely add a disclaimer to pseudo-precision.
Fix the underlying semantics.
PHASE 14 — MENDELIAN RANDOMIZATION
The old report contains genotype-driven exposure → outcome projections.
If the exposure instrument comes from germline variants, it should run on WGS.
Audit:

* instrument identity;
* effect allele;
* source study;
* population;
* weight;
* exposure scaling;
* causal coefficient;
* coverage;
* assumptions;
* result interpretation.

Do not use additional WGS variants unless they belong to the validated instrument/model.
More sequence does not automatically strengthen MR evidence.
PHASE 15 — REPRODUCTIVE GENETICS
Retain/improve the reproductive simulator.
Audit:

* carrier inputs;
* pathogenicity;
* inheritance;
* penetrance;
* partner carrier frequency;
* ancestry assumptions;
* phase;
* affected-child probability;
* severity;
* variable/mild alleles.

WGS carrier discovery may improve the inputs.
Do not let broader discovery outrun validity of the reproductive model.
PHASE 16 — RUNS OF HOMOZYGOSITY
ROH must be WGS-capable.
WGS has much denser information than SNP arrays.
Do not blindly reuse chip SNP-count thresholds on WGS.
Research appropriate WGS/sequence-specific methodology.
Audit:

* variant filtering;
* genotype quality;
* density;
* linkage;
* low-complexity regions;
* missingness;
* sex chromosomes;
* length thresholds;
* heterozygote tolerance;
* callable regions.

Preserve the recently corrected zero-run semantics.
Never state that short/medium ROH exist when counts are zero.
Use careful language around recent parental relatedness.
PHASE 17 — GLOBAL ANCESTRY
Ancestry inference should run from actual genomic evidence when sufficiently supported.
Do not use a model-default ancestry simply because the WGS input adapter failed to feed the ancestry module.
Separate:

```text
inferred_person_ancestry
model_reference_population
MODEL_DEFAULT
UNKNOWN

```

These are different concepts.
PHASE 18 — LOCAL ANCESTRY / CHROMOSOME PAINTING
The old report uses a very small ancestry-informative marker panel.
Do not pretend that using the same tiny heuristic on WGS constitutes production WGS chromosome painting.
Research appropriate methods, potentially requiring:

* phasing;
* reference panels;
* RFMix or equivalent methodology.

If production-quality local ancestry is not yet integrated, report the capability gap explicitly.
Do not return a high-resolution-looking plot from weak evidence.
PHASE 19 — GENETIC TRAITS
Retain legitimately genotype-derived traits including all current legacy modules such as:

* lactose persistence;
* alcohol metabolism;
* caffeine metabolism;
* bitter taste;
* earwax;
* pigmentation;
* chronotype;
* sleep-related alleles;
* muscle traits;
* vitamin-related propensities;
* nicotine susceptibility;
* other deterministic or association-based traits.

WGS should use canonical calls.
PHASE 20 — CANCER / DISEASE RISK
Retain the full legacy common-variant risk catalog.
WGS may additionally identify rare variants.
Keep separate reporting categories for:

```text
high-penetrance pathogenic variant
moderate-risk variant
low-effect GWAS locus
proxy/tag variant
PRS

```

Do not make them visually or semantically interchangeable.
Direct sequence evidence should supersede a proxy when scientifically appropriate.
PHASE 21 — CNV / SV
Identify every feature in which the true biological event is:

* deletion;
* duplication;
* amplification;
* inversion;
* structural rearrangement;
* copy-number state.

Examples may include:

* CYP2D6;
* GSTM1/GSTT1;
* SMN1;
* alpha globin;
* C4;
* other loci.

Chip-era proxy SNPs should not remain the best evidence once validated WGS CNV/SV caller output exists.
But do not infer structural variants from ordinary SNP genotypes.
Design typed adapters.
PHASE 22 — REPEAT EXPANSIONS
Find every legacy locus where the true disease mechanism is a repeat but the chip report uses a nearby SNP proxy.
Examples may include:

* HTT;
* AR CAG;
* other repeat loci.

Research specialized WGS repeat callers.
Represent:

```text
DIRECT_SPECIALIZED_CALL
PROXY_ONLY
UNRESOLVED
SPECIALIZED_CALLER_REQUIRED

```

A benign nearby SNP must never become proof that the repeat expansion is absent.
PHASE 23 — DIRECT EVIDENCE MUST OUTRANK PROXY EVIDENCE
Research and formalize an evidence hierarchy.
Conceptually something like:

```text
validated direct molecular/specialized call
>
high-quality direct WGS call
>
validated imputation
>
validated tag SNP
>
weak proxy
>
population assumption

```

Do not blindly use this exact ordering where locus-specific science differs.
The principle is:
superior evidence must supersede weaker chip-era proxy evidence.
Avoid duplicate findings where the direct call and proxy describe the same biological event.
PHASE 24 — NON-GENOMIC FEATURES MUST REMAIN NON-GENOMIC
Do not fabricate these from WGS.
Levine PhenoAge
Requires blood chemistry plus chronological age.
WGS cannot supply measured Levine PhenoAge.
Horvath / GrimAge / DNAm PhenoAge / DunedinPACE
Require methylation/epigenetic data.
Actual biomarkers
Genetic prediction does not equal measured:

* glucose;
* CRP;
* testosterone;
* cholesterol;
* ferritin;
* vitamin D;
* BP;
* etc.

Chronological age
Do not infer actual age from germline WGS.
Lifestyle
Do not fabricate:

* smoking;
* alcohol consumption;
* diet;
* exercise;
* medication adherence;
* symptoms;
* environmental exposure;
* actual body weight;
* family history.

Those are external data.
PHASE 25 — CANONICAL EVIDENCE ADAPTER
Move toward a shared typed genomic observation layer.
A scientific module should ideally be able to ask questions like:

```text
Is this allele confidently present?
How many copies?
Was the site callable?
What is REF/ALT?
What build?
What quality?
What is the evidence source?
Is it phased?
Is this direct or proxy evidence?

```

without knowing whether the original source was:

* 23andMe;
* Ancestry;
* VCF;
* gVCF;
* BAM;
* CRAM;
* HLA caller;
* CNV caller;
* star-allele caller;
* repeat caller.

Do not perform a giant rewrite merely for elegance.
Make the smallest production-safe architectural changes necessary.
PHASE 26 — PARITY TESTING
Create deterministic fixtures where chip and WGS inputs encode the same known genotype.
For analyses legitimately supported by both, biological conclusions should match.
Test examples including:

* APOE;
* common PGx;
* common pathogenic variant;
* PRS;
* longevity;
* trait score;
* MR instrument;
* carrier result;
* ancestry marker.

Then add WGS-exclusive improvements such as:

* sequence variant absent from chip;
* indel;
* rare carrier finding;
* specialized CNV/SV result if a validated fixture is available.

Do not require identical wording.
Require correct biology and provenance.
PHASE 27 — WGS REPORT PARITY TEST
Generate:

```text
legacy chip report
current WGS report

```

Compare sections programmatically and manually.
For every chip-derived genomic section absent from WGS answer:

```text
SECTION:
LEGACY STATUS:
WGS STATUS:
WGS DATA SUFFICIENT?:
ROOT CAUSE:
FIX:
TEST:

```

Valid reasons for absence:

```text
NON_GENOMIC_INPUT_REQUIRED
SPECIALIZED_CALLER_REQUIRED
SCIENTIFICALLY_NOT_SUPPORTED
SUPERSEDED_BY_BETTER_WGS_METHOD

```

Not valid as a permanent explanation:

```text
the old function expects a chip genotype object

```

That is an implementation defect.
PHASE 28 — EXHAUSTIVE RESEARCH AUTHORIZATION
For this production milestone you have permission to conduct as much external scientific research as necessary.
There is no arbitrary limit on:

* search queries;
* papers;
* databases;
* primary sources;
* guideline documents;
* sub-agents;
* cross-checks.

Do not maximize source count.
Research until evidence saturation.
Stop when:

1. authoritative evidence resolves the question;
2. high-quality independent evidence converges;
3. additional research produces no material change;
4. the literature is genuinely unresolved;
5. legitimate access/licensing limits further use.

High-impact medical/economic rules require deeper research than entertainment traits.
PHASE 29 — SOURCE PRIORITY
Prefer authoritative sources appropriate to the domain.
Variant interpretation
Prefer:

* ClinGen;
* ClinVar;
* ACMG/AMP expert specifications;
* NCBI/dbSNP;
* RefSeq;
* Ensembl;
* expert panels;
* primary clinical/functional literature.

Population frequency
Prefer:

* gnomAD;
* relevant population cohorts;
* 1000 Genomes where appropriate.

PGx
Prefer:

* CPIC;
* PharmVar;
* ClinPGx / PharmGKB;
* DPWG where relevant;
* FDA labeling;
* primary validation studies.

PRS/GWAS
Prefer:

* PGS Catalog;
* GWAS Catalog;
* original GWAS;
* meta-analyses;
* biobank validation;
* ancestry-specific validation.

Health economics
Prefer:

* peer-reviewed CEAs;
* HTA reports;
* CMS/public payer schedules where applicable;
* government data;
* guideline-linked resource utilization;
* large payer/claims studies;
* systematic reviews;
* original model publications.

Do not use low-quality summaries when better primary evidence exists.
PHASE 30 — EVIDENCE REGISTRY
Every production scientific/economic rule should be traceable.
Where applicable retain:

```text
claim_id
feature
gene
variant
build
effect_allele
effect_direction
effect_size
effect_measure
population
sample_size
evidence_type
source
source_identifier
publication
publication_date
source_version
access_date
confidence
limitations
license_or_usage_basis

```

For economics additionally retain:

```text
economic_parameter
currency_year
perspective
country
cost_source
utility_source
time_horizon
discount_rate
comparator
intervention
effect_source

```

GenomeLens should be able to answer:
Where did this scientifically meaningful number come from?
PHASE 31 — FEIST / FACTUAL DATA / IP HYGIENE
Consider the U.S. principle from:
Feist Publications, Inc. v. Rural Telephone Service Co., 499 U.S. 340 (1991)
when designing factual-data architecture.
The useful principle is broadly that facts are not made copyrightable merely because another party compiled them.
However:
DO NOT interpret Feist as permission to copy databases wholesale.
Separate issues may include:

* expressive prose;
* original selection;
* arrangement;
* annotations;
* software;
* database structure;
* licenses;
* API terms;
* contracts;
* attribution;
* share-alike;
* commercial restrictions;
* non-U.S. database rights.

The production engineering rule should be:
Independently collect and use factual scientific information where legally permissible, avoid copying protected expression/creative arrangement, and independently honor source-specific licenses, contracts, attribution requirements, and applicable database rights.
This is an engineering/IP hygiene principle, not a legal conclusion about a specific dataset.
PHASE 32 — DO NOT COPY EXTERNAL PROSE
Use external sources for:

* facts;
* classifications;
* coefficients;
* study results;
* thresholds;
* recommendations;
* methodological details;
* identifiers.

Do not construct GenomeLens from copied descriptions.
Prefer:

```text
structured factual record
+
citation
+
GenomeLens-original explanation

```

over copied source prose.
PHASE 33 — SOURCE LICENSE REGISTRY
For every external data source that becomes a production dependency, record:

```text
SOURCE
OWNER
DATA USED
ACCESS METHOD
LICENSE
ATTRIBUTION REQUIRED?
REDISTRIBUTION ALLOWED?
COMMERCIAL USE?
SHARE-ALIKE?
API TERMS?
RATE LIMITS?
VERSION
RETRIEVAL DATE
NOTES

```

If unclear:

```text
LICENSE_STATUS = REVIEW_REQUIRED

```

Do not silently ingest the entire dataset.
Prefer official APIs/downloads over scraping presentation pages.
Public accessibility is not equivalent to permission.
PHASE 34 — ORIGINAL GENOMELENS KNOWLEDGE LAYER
GenomeLens should maintain an original structured synthesis.
Conceptually:

```text
ClinVar / ClinGen
+
population evidence
+
primary literature
+
PGx guideline
+
economic evidence
+
GenomeLens decision logic
↓
GenomeLens structured record

```

Preserve source citations.
Do not reproduce another source's presentation or prose.
PHASE 35 — RESEARCH LEGACY RULES, DON'T ASSUME THEY ARE CORRECT
The old chip report is not ground truth.
Audit weak/suspicious rules including:

* proxy SNPs;
* old GWAS estimates;
* tiny PRS panels;
* ancestry-specific effects;
* penetrance;
* clinical recommendations;
* clearance multipliers;
* dose multipliers;
* adverse-event multipliers;
* biomarker prediction formulas;
* longevity coefficients;
* telomere scoring;
* MR coefficients;
* reproductive frequencies;
* relative-risk estimates;
* HLA tags;
* PGx logic.

Classify:

```text
KEEP
UPDATE
REPLACE
DEPRECATE
RESEARCH_GRADE_ONLY
UNSUPPORTED

```

Do not preserve poor science for compatibility.
PHASE 36 — PRS / PGS MODERNIZATION
Many old modules may use only 1–9 SNPs.
For every such score determine whether it is:

```text
EDUCATIONAL_MINI_SCORE
GENETIC_PROPENSITY_SCORE
VALIDATED_PRS
CLINICALLY_VALIDATED_PGS

```

Research whether a stronger WGS-compatible model exists.
Assess:

* model availability;
* model weights;
* source;
* validation;
* ancestry;
* effect scale;
* build;
* allele harmonization;
* licensing;
* external performance.

Do not upgrade solely because a larger score exists.
But do not keep a 2-SNP score as the best WGS implementation if a much stronger validated and usable score is legitimately available.
For each scoring model store:

```text
model_id
source
version
build
expected_variants
matched_variants
callable_variants
used_variants
effect_allele
weight
weight_scale
population
validation_population
performance
license
checksum/version

```

No hidden spreadsheets.
PHASE 37 — EVIDENCE CONFLICTS
When sources disagree, do not choose the result that makes GenomeLens more interesting or valuable.
Evaluate:

* expert-panel status;
* recency;
* replication;
* sample size;
* ancestry;
* prospective validation;
* meta-analysis;
* functional evidence;
* guideline adoption;
* clinical actionability.

Allow:

```text
EVIDENCE_STATUS = CONFLICTING

```

where appropriate.
PHASE 38 — REPRODUCIBLE EXTERNAL KNOWLEDGE
Research may use the live internet.
Production runtime should not depend on arbitrary live-web results.
Curated production evidence should be:

* versioned;
* validated;
* cited;
* checksummed where useful;
* deterministic;
* tested.

A report should be capable of exposing versions such as:

```text
GenomeLens version
reference genome
ClinVar snapshot
PGx knowledge version
PRS model version
economic evidence version

```

Historical results must remain reproducible.
PHASE 39 — RESEARCH DECISION LOG
For every substantial scientific/economic change retain:

```text
QUESTION
OLD IMPLEMENTATION
SOURCES CONSIDERED
EVIDENCE
CONFLICTS
DECISION
WHY
ALTERNATIVES REJECTED
LICENSE STATUS
TESTS ADDED

```

This is especially important where a legacy model is replaced.
PHASE 40 — PER-FINDING HEALTH-ECONOMICS AUDIT
The `Health Economics per finding` table currently contains many rows such as:

```text
Hereditary Hemochromatosis (mild variant) carrier -- modifier_allele
$0
one-time
$0
0
—
—
—
UNRESOLVED
ROI confidence: n/a

```

and:

```text
Familial Mediterranean Fever carrier -- recessive_carrier
$0
one-time
$0
0
—
—
—
UNRESOLVED
ROI confidence: n/a

```

This is not production-grade semantics.
The objective is not to assign every variant a dollar amount.
The objective is:
Every emitted finding receives an explicit, defensible economic disposition, and every finding with a legitimate intervention/outcome/evidence pathway receives a defensible model.
Missing economic evidence must not masquerade as `$0`.
PHASE 41 — TRACE EVERY FINDING INTO ECONOMICS
For every current WGS finding trace:

```text
genomic evidence
↓
finding
↓
clinical interpretation
↓
actionability
↓
candidate intervention
↓
comparator
↓
clinical outcome
↓
effect size
↓
costs
↓
QALYs/life-years where appropriate
↓
health value
↓
cash consequences
↓
NPV/payback
↓
cohort scaling
↓
renderer

```

Create a complete matrix:

```text
FINDING
FINDING_TYPE
EVIDENCE_CONFIDENCE
CLINICAL_ACTIONABILITY
INTERVENTION_EXISTS?
INTERVENTION
COMPARATOR
OUTCOME
ECONOMIC_EVIDENCE_EXISTS?
MODEL_EXISTS?
CURRENT_STATUS
ROOT_CAUSE_IF_MISSING
APPROPRIATE_ECONOMIC_DISPOSITION

```

No finding should fall through silently.
PHASE 42 — REPLACE `UNRESOLVED` CATCH-ALL
Introduce a typed economic disposition model.
Research terminology, but conceptually distinguish:

```text
VALUED

```

A sufficiently defensible intervention, comparator, effect and economic model exist.

```text
NO_ACTION_INDICATED

```

The finding does not currently warrant intervention.

```text
CONDITIONAL

```

Economics apply only if another condition becomes true.
Examples:

* specific medication exposure;
* symptoms;
* diagnosis;
* phenotype;
* lab abnormality;
* age eligibility;
* family history;
* clinical decision point.


```text
REPRODUCTIVE_ONLY

```

The primary value is in reproductive/family-planning decisions.

```text
EVIDENCE_GAP

```

A plausible pathway exists but sufficient evidence has not been found.

```text
MODEL_GAP

```

Evidence exists but GenomeLens lacks an implemented model.

```text
NOT_ECONOMICALLY_APPLICABLE

```

The information is legitimate but there is no sensible monetizable intervention pathway.

```text
INSUFFICIENT_GENOMIC_CONFIDENCE

```

The genomic evidence is too weak/proxy-based to monetize.

```text
DUPLICATE_PATHWAY

```

Another finding already captures the same intervention/outcome and this finding must not generate double-counted value.

```text
SUPERSEDED

```

Superior direct evidence replaces the proxy finding.

```text
UNRESOLVED_ERROR

```

Reserve for genuine technical/model failure.
Do not use `UNRESOLVED` as the default bucket.
PHASE 43 — `$0` MUST MEAN TRUE ZERO
Production invariant:
`$0` means the model actually established a zero monetary amount.
Do not represent:

* unknown;
* not modeled;
* unavailable;
* not applicable;
* conditional;
* evidence missing;

as zero.
BAD:

```text
intervention_cost = 0
health_value = 0
status = UNRESOLVED

```

when no model ran.
GOOD:

```text
intervention_cost = null
health_value = null
status = NO_ACTION_INDICATED

```

or:

```text
status = EVIDENCE_GAP

```

or another typed disposition.
Render missing quantities as:

```text
—

```

not `$0`.
PHASE 44 — EXHAUSTIVE RESEARCH OF ECONOMIC GAPS
For every finding lacking a pathway, research without arbitrary source limits.
Search for:

* clinical guideline action;
* confirmatory testing;
* surveillance;
* screening;
* treatment;
* prevention;
* medication choice;
* avoidance strategy;
* cascade testing;
* reproductive testing;
* partner testing;
* clinical outcomes;
* baseline event rates;
* intervention effect;
* adherence;
* penetrance;
* age-specific risk;
* healthcare utilization;
* treatment costs;
* avoided costs;
* utility/QALY effects;
* mortality;
* cost-effectiveness studies;
* payer perspective;
* societal perspective;
* diagnostic costs;
* downstream resource utilization.

Research until evidence saturation.
Do not invent an economic pathway because a genetic finding exists.
PHASE 45 — MILD / MODIFIER / CARRIER VARIANTS
Handle cases like:

```text
HFE mild modifier/carrier
MEFV recessive carrier

```

correctly.
A heterozygous recessive carrier may have:

* no individual intervention;
* reproductive implications;
* partner-testing value;
* cascade-testing value;
* conditional phenotype-specific value;
* no defensible monetization.

Determine which applies.
Do not automatically value:

```text
one pathogenic allele
=
prevented disease case

```

when the disease requires two pathogenic alleles.
Likewise a modifier allele is not itself an actionable disease case.
PHASE 46 — REPRODUCTIVE VALUE MUST STAY SEPARATE
Do not blend:

```text
personal-health economics

```

with:

```text
reproductive/family-planning economics

```

The project already separates some economic arms.
Preserve that architecture.
For a recessive carrier:

```text
PERSONAL HEALTH VALUE

```

may legitimately be:

```text
NOT_ECONOMICALLY_APPLICABLE

```

while:

```text
REPRODUCTIVE VALUE

```

may be:

```text
CONDITIONAL_ON_FAMILY_PLANNING

```

Do not collapse them into one dollar figure.
PHASE 47 — PGx ECONOMICS
For PGx findings, economics should generally depend on an actual medication decision.
Do not monetize CYP2C19, CYP2D6, SLCO1B1, etc. as though every person is taking every affected drug.
Model conditional pathways such as:

```text
IF exposed to clopidogrel
IF prescribed statin
IF prescribed SSRI

```

and clearly distinguish:

```text
current realized value
potential conditional future value

```

Avoid double counting across overlapping medications.
PHASE 48 — CONFIRMATORY TESTING
When a WGS/chip result is not sufficient for clinical action, determine whether the appropriate economic pathway begins with confirmatory testing.
For example:

```text
screening genomic finding
↓
confirmatory test
↓
clinical decision
↓
intervention
↓
outcome

```

Include confirmatory-testing cost where appropriate.
Do not grant the full intervention benefit to an unconfirmed weak/proxy finding.
PHASE 49 — CASCADE TESTING
Where a clinically meaningful heritable finding legitimately enables family cascade testing, model this separately and carefully.
Require:

* validated pathogenic finding;
* inheritance pattern;
* appropriate first-degree-relative probability;
* evidence-supported utility/action;
* explicit relative count assumptions.

Do not produce family value for common weak GWAS variants.
Avoid multiplying the same downstream benefit across several related rows.
PHASE 50 — ECONOMIC MODEL COMPONENTS
For every valued pathway explicitly identify:

```text
TARGET POPULATION
INTERVENTION
COMPARATOR
PERSPECTIVE
TIME HORIZON
BASELINE RISK
INTERVENTION EFFECT
UPTAKE
ADHERENCE
COST
AVOIDED COST
UTILITY/QALY EFFECT
MORTALITY EFFECT
DISCOUNT RATE
UNCERTAINTY

```

No unexplained magic constants.
If a parameter is an assumption, label it as an assumption.
If it is literature-derived, preserve the source.
If it is model-default, preserve that provenance.
PHASE 51 — HEALTH VALUE VS CASH
Preserve the current design principle:
health value and cash consequences are reported separately.
Do not collapse everything into a generic ROI.
Maintain distinctions among:

```text
health value / NMB
direct intervention cost
medical costs averted
cash-flow consequence
NPV
payback

```

Do not make a QALY monetization look like literal cash savings.
PHASE 52 — OUTCOME VALUE CREDITED ONCE
Preserve and test the correction that prevented event-prevention value from being accrued every year.
If an intervention prevents a single adverse outcome:
the value of preventing that event should be credited once according to the model's timing convention.
The current design says outcome value is credited at the horizon midpoint.
Audit the implementation.
Add tests proving the prior triple-counting bug cannot recur.
Separate:

```text
one-time avoided event value

```

from:

```text
genuinely recurring annual costs/benefits

```

Do not flatten both into the same timing rule.
PHASE 53 — 3-YEAR NPV
Audit the stated:

```text
3-year NPV
3% discount rate

```

Verify:

* cash-flow timing;
* discount convention;
* intervention timing;
* avoided-cost timing;
* midpoint outcome-value handling;
* one-time vs recurring amounts;
* annualization.

Make NPV assumptions inspectable.
Do not discount something twice.
PHASE 54 — PAYBACK PERIOD
Only calculate payback when the modeled cash flows actually support the concept.
If there is no initial investment or no future cash benefit, payback may be:

```text
NOT_APPLICABLE

```

rather than `0` or `—` without explanation.
Define mathematically how payback is calculated.
Test:

* immediate payback;
* sub-year payback;
* multi-year payback;
* no payback;
* negative cash benefit;
* no investment.

PHASE 55 — COHORT SCALING
The same per-finding figures may be shown scaled to a cohort.
Do not simply multiply every person's full-event value by cohort size unless the model's expected-value logic supports it.
Cohort value should appropriately reflect:

* prevalence;
* genotype frequency where relevant;
* penetrance;
* eligibility;
* uptake;
* intervention effect;
* event probability;
* time horizon.

Clarify whether cohort scaling means:

```text
N copies of this exact indexed person

```

or:

```text
population cohort with genotype prevalence

```

Those are different analyses.
Name them differently.
If the current implementation is merely:

```text
individual expected value × cohort size

```

say so explicitly.
PHASE 56 — PREVENT DOUBLE COUNTING
This is critical.
Build a pathway-level deduplication audit.
Multiple genomic findings may point to the same:

* disease;
* intervention;
* screening test;
* medication decision;
* avoided event;
* QALY gain;
* family-planning decision.

Do not independently monetize each row and then sum them if they describe the same economic opportunity.
Create stable identifiers such as:

```text
clinical_pathway_id
intervention_id
outcome_id
economic_pathway_id

```

where appropriate.
The same prevented MI cannot be valued three times because three SNPs contributed to one CAD interpretation.
PHASE 57 — NEGATIVE AND PROTECTIVE FINDINGS
Do not automatically assign positive economic value to:

* absence of risk allele;
* protective allele;
* low PRS;
* negative carrier finding.

A negative result may have:

* reassurance value;
* avoided confirmatory testing;
* changed screening;
* no actionable economic value.

Research and model only when a real decision pathway exists.
Avoid monetizing "good genetics" merely to increase report value.
PHASE 58 — FINDING VS PATHWAY ECONOMICS
The current table says "Health Economics per finding."
Audit whether that is actually the correct ontology.
Often economics belong to:

```text
clinical pathway

```

rather than:

```text
variant

```

Multiple variants may produce one actionable phenotype/pathway.
Consider retaining per-finding display while modeling economics at the pathway level.
For example:

```text
variant(s)
↓
finding/phenotype
↓
clinical pathway
↓
economic model

```

Then individual findings can reference the same pathway without double counting.
Implement only if it improves correctness without unnecessary architectural churn.
PHASE 59 — ECONOMIC CONFIDENCE
Replace generic:

```text
ROI confidence: n/a

```

with meaningful confidence when possible.
Consider dimensions such as:

```text
GENOMIC_CONFIDENCE
CLINICAL_EVIDENCE_CONFIDENCE
ECONOMIC_EVIDENCE_CONFIDENCE
MODEL_CONFIDENCE

```

Do not compress wildly different uncertainties into one arbitrary score unless the methodology is defensible.
If displaying one combined confidence, document exactly how it is constructed.
PHASE 60 — ECONOMIC RESEARCH HIERARCHY
For health-economic evidence prefer:

1. directly relevant cost-effectiveness analysis;
2. high-quality HTA;
3. systematic review/meta-analysis;
4. guideline-linked resource use;
5. claims/utilization studies;
6. payer/public fee schedules;
7. defensible component model constructed from sourced parameters.

Do not create a pseudo-CEA from loose internet prices if stronger evidence exists.
Where no complete CEA exists, component modeling is acceptable if every parameter is transparent and uncertainty is propagated.
PHASE 61 — CURRENCY AND COST YEAR
Every cost should have:

```text
country
currency
price year
source

```

Where costs from different years are combined, normalize them intentionally using an appropriate inflation index.
Do not silently mix:

```text
2009 USD
2018 USD
2026 USD

```

as nominally equivalent dollars.
Document the normalization method.
PHASE 62 — PERSPECTIVE
Do not mix:

```text
healthcare payer
patient
employer
societal

```

costs without labeling them.
A productivity benefit is not a payer saving.
An employer absenteeism benefit is not a CMS avoided claim.
Keep perspectives distinct.
PHASE 63 — QALY / NMB
For models using QALYs or net monetary benefit, explicitly identify:

```text
ΔQALY
WTP
ΔCOST
NMB

```

Do not label NMB as cash.
Preserve the existing separation of:

```text
health value
vs
cash

```

If WTP is configurable, preserve it as configuration rather than person-level data.
PHASE 64 — UNCERTAINTY / PSA
Where uncertainty materially affects conclusions, preserve or improve PSA.
Audit:

* parameter distributions;
* bounds;
* correlations;
* simulation seed;
* number of simulations;
* probability cost-effective;
* probability dominant;
* deterministic reproducibility with fixed seed.

Do not put probability distributions on parameters with no evidentiary justification merely to make PSA run.
PHASE 65 — SPECIAL HANDLING BY FINDING TYPE
Create explicit economic policies for at least:

```text
monogenic actionable pathogenic
recessive carrier
dominant predisposition
modifier allele
common GWAS locus
PRS
PGx phenotype
HLA finding
protective finding
reproductive finding
trait prediction
ancestry
haplogroup
ROH
longevity score

```

Not every finding type belongs in health economics.
For example:

* Y haplogroup probably has no health-economic pathway.
* mtDNA ancestry haplogroup generally has no health-economic pathway.
* eye color has no healthcare-economic pathway.
* a clinically actionable hereditary cancer variant may.
* PGx may be conditional on drug exposure.
* recessive carrier value may live in the reproductive arm.

Encode this deliberately.
PHASE 66 — RENDERER FIX FOR ECONOMICS
The report should no longer show misleading rows like:

```text
$0 | one-time | $0 | 0 | — | — | UNRESOLVED

```

when economics were never applicable or modeled.
Prefer output conceptually like:

```text
Hereditary Hemochromatosis — HFE mild modifier/carrier
Economic disposition: No personal-health intervention indicated
Personal health economics: —
Reproductive implications: see reproductive section

```

or:

```text
Familial Mediterranean Fever carrier
Economic disposition: Reproductive / conditional
Personal health value: —
Partner-testing pathway: available if family planning

```

or:

```text
PGx finding
Economic disposition: Conditional
Trigger: future exposure to [drug]
Current realized value: —
Conditional modeled value: $X

```

Do not overload the consumer report.
Technical detail can live in expandable/advanced output.
PHASE 67 — ECONOMICS COVERAGE METRICS
Do not brag merely that:

```text
90% of findings have dollar values

```

That would incentivize bad modeling.
Instead produce a disposition summary such as:

```text
VALUED: X
NO_ACTION_INDICATED: X
CONDITIONAL: X
REPRODUCTIVE_ONLY: X
EVIDENCE_GAP: X
MODEL_GAP: X
NOT_ECONOMICALLY_APPLICABLE: X
INSUFFICIENT_GENOMIC_CONFIDENCE: X
UNRESOLVED_ERROR: X

```

The target is:
100% semantically classified
not:
100% monetized.
PHASE 68 — RISK-MODEL CONTAMINATION
Continue the previously specified provenance audit.
Search all absolute-risk and clinical models for defaults masquerading as personal predictors.
Audit predictors such as:

* age;
* sex;
* ancestry;
* smoking;
* BP;
* cholesterol;
* BMI;
* family history;
* medication;
* disease status;
* adherence;
* labs.

Population-default inputs must not silently produce individualized risk unless explicitly defined as scenario/reference risk.
PHASE 69 — MODEL-DEFAULT ECONOMIC CONTAMINATION
Trace every assumption that enters:

* intervention uptake;
* adherence;
* event probability;
* utility;
* mortality;
* life expectancy;
* wage/wealth/value-of-time;
* cost;
* treatment response.

Distinguish:

```text
PERSON INPUT
MODEL CONFIGURATION
LITERATURE PARAMETER
REFERENCE POPULATION
MODEL DEFAULT
SCENARIO ASSUMPTION

```

Do not turn model assumptions into person facts.
PHASE 70 — FAIL CLOSED
Unknown, malformed, conflicting, unsupported or insufficient evidence should not generate confident scientific or economic results.
Audit:

* malformed genotype;
* invalid dosage;
* REF/ALT mismatch;
* impossible ploidy;
* low quality;
* ambiguous phase;
* NaN;
* infinity;
* negative impossible values;
* missing model parameter;
* unknown cost year;
* missing effect size;
* unsupported enum;
* schema mismatch.

No:

```python
except Exception:
    return 0

```

or:

```python
except Exception:
    return default

```

on correctness-critical paths.
PHASE 71 — ADVERSARIAL / BOUNDARY TESTING
Add boundary tests for the scientific and economic code touched.
Examples:

* zero;
* one;
* negative impossible values;
* None;
* NaN;
* infinity;
* empty genotype;
* contradictory observations;
* missing units;
* unsupported build;
* incomplete pathway;
* intervention cost zero;
* negative NPV;
* no payback;
* zero event probability;
* zero effect;
* cohort size 0/1/large;
* recurrent vs one-time benefit.

Mutation-test major guards.
A passing test that cannot catch reintroduction of the actual defect is vacuous.
PHASE 72 — SCHEMA INTEGRITY
Do not allow unstable shapes such as:

```json
"economic_value": 0

```

sometimes meaning actual zero and sometimes missing.
Use typed fields/status.
Do not silently break downstream consumers.
If schema changes are required:

* add compatibility where reasonable;
* version intentionally where necessary;
* test serialization;
* test old payloads;
* document migration.

PHASE 73 — DATA LINEAGE
For major scientific/economic results make lineage inspectable:

```text
raw evidence
↓
normalized evidence
↓
finding
↓
provenance
↓
clinical pathway
↓
evidence source
↓
economic model
↓
parameter sources
↓
output
↓
renderer

```

A reviewer should be able to answer:
Why does GenomeLens believe this?
and:
Why is this worth $X?
PHASE 74 — PRIVACY
Do not leak sensitive data into:

* logs;
* exception messages;
* fixture snapshots;
* filenames;
* temporary files;
* research prompts;
* generated artifacts committed to git.

Use synthetic/public data for tests whenever practical.
External web research should be about scientific rules, not personal genome content.
PHASE 75 — REAL WGS VERIFICATION
After focused tests and before release, run the established real/reference WGS pipeline allowed by project rules.
Compare before vs after.
Report:

```text
SECTIONS BEFORE
SECTIONS AFTER
NEWLY RESTORED WGS SECTIONS
IMPROVED WGS SECTIONS
SPECIALIZED CALLER GAPS
ECONOMIC DISPOSITION COUNTS
VALUED PATHWAYS
EVIDENCE GAPS
MODEL GAPS

```

Do not force a finding to resolve merely to make the demo impressive.
Unknown is valid.
PHASE 76 — ECONOMIC REGRESSION
Compare pre-change and post-change:

* finding count;
* valued finding/pathway count;
* NMB;
* QALYs;
* life-years;
* intervention costs;
* costs averted;
* NPV;
* payback;
* dominant classification;
* reproductive value;
* replacement cost;
* cohort values.

Every material change must be explained.
Expected changes from fixing `$0` semantics may alter table counts without changing total economics.
No unexplained economic drift.
PHASE 77 — REPORT INSPECTION
Generate the actual report.
Inspect:

* summary;
* technical sections;
* WGS-specific language;
* per-finding economics;
* cohort economics;
* provenance;
* nulls;
* confidence;
* tables;
* charts;
* captions.

Check for:

* `$0` used for unavailable;
* stale `UNRESOLVED`;
* chip-specific wording in WGS;
* duplicate economic pathways;
* defaults shown as observations;
* pseudo-precise biomarker claims;
* raw enum leakage;
* contradictory caveats;
* broken tables;
* stale assumptions.

PHASE 78 — DOCUMENTATION
Document:
Scientific evidence concepts

```text
OBSERVED
DERIVED
INFERRED
MODEL_DEFAULT
UNKNOWN
DIRECT_CALL
PROXY
SPECIALIZED_CALL

```

Economic disposition concepts

```text
VALUED
NO_ACTION_INDICATED
CONDITIONAL
REPRODUCTIVE_ONLY
EVIDENCE_GAP
MODEL_GAP
NOT_ECONOMICALLY_APPLICABLE
INSUFFICIENT_GENOMIC_CONFIDENCE
DUPLICATE_PATHWAY
SUPERSEDED
UNRESOLVED_ERROR

```

Key architecture distinctions

```text
genomic evidence vs model assumption
genetic prediction vs measured biomarker
finding vs clinical pathway
health value vs cash
personal value vs reproductive value
direct evidence vs proxy

```

Do not claim clinical validation or regulatory status the product has not earned.
PHASE 79 — NEW WGS CAPABILITY GAP ANALYSIS
After parity is restored, answer the stronger question:
Given a high-quality germline WGS dataset plus validated specialized callers, what scientifically de
```

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
