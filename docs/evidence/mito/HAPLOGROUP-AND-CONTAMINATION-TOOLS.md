# Haplogroup and contamination check for mtDNA calls: HaploGrep 3 and Haplocheck

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Date read: 2026-11-07. Papers were read through the NCBI PMC efetch XML; tool documentation was read from the project pages named below. Quotes are short and verbatim. Statements marked "my note" are mine, not the sources'.

## Why the check belongs in the pipeline

The mtDNA-Server paper states the risk plainly: "This poses the risk of interpreting low-level contamination or sample mix-up as real heteroplasmy" (Weissensteiner H et al., Nucleic Acids Res 2016;44:W64-W69, PMID 27084948, DOI 10.1093/nar/gkw247). Its fix is a phylogeny-based check: "mtDNA-Server performs a contamination check based on the current phylogeny in order to avoid misinterpretations and erroneous conclusions." So any heteroplasmy call that the program prints should be accompanied by the contamination status of the same sample.

## HaploGrep 3

Citations:
- Schönherr S, Weissensteiner H, Kronenberg F, Forer L. Haplogrep 3 - an interactive haplogroup classification and analysis platform. Nucleic Acids Res 2023;51(W1):W263-W268. PMID 37070190, DOI 10.1093/nar/gkad284, PMC10320078 (title verified against the PMID).
- Predecessor: Weissensteiner H et al. HaploGrep 2: mitochondrial haplogroup classification in the era of high-throughput sequencing. Nucleic Acids Res 2016;44:W58-W63. PMID 27084951, DOI 10.1093/nar/gkw233.

What it does, from the docs (https://haplogrep.readthedocs.io, read 2026-11-07):
- Inputs: "Haplogrep supports input data in a text-based (*.hsd), VCF or fasta format." The hsd format is tab-delimited with four columns: "(ID, Range, Haplogroup and Polymorphisms)".
- Command line: `./haplogrep3 classify --tree <tree-id> --input <input-file> --output <output-file>`. Documented optional flags include `--metric` (Kulczynski default; Hamming or Jaccard), `--extend-report` (found and remaining polymorphisms), `--hits` (export the best n hits, otherwise "only the tophit is exported"), and `--hetLevel=<value>`.
- Important for heteroplasmy: `--hetLevel` is described as "Add heteroplasmies with a level > from the VCF file to the profile (default: 0.9)." My note: by default only variants above 90% are used for classification, which is what you want for haplogroup assignment.
- Reference: the docs list an error "The sample seems to be aligned to RSRS. Haplogrep only supports rCRS aligned samples", so feed it rCRS-based calls. My note: the chrM contig in the BAM and the VCF must be rCRS (GRCh38/b37 MT), not the old UCSC hg19 chrM.

Documented output fields. The docs describe the web "Samples" table, not the CLI file header: "Each line displays a sample including the (a) name, (b) haplogroup, (c) quality, (d) number of N positions, (e) covered positions, (f) range and (g) input mutations." The sample detail view adds the top hit with "the reached quality score in percentage", the expected, found and missing mutations for that hit, "The 20 tophits for each sample (denoted by "Other Hits")", and the detected ranges. Exports: "(a) csv file, (b) extended csv file including mutation details, (c) quality control file (csv), (d) an annotated file and (e) a zip file". Exported annotation columns named in the docs: ScorePhastCons100V, ScoreMtoolBox, ScoreAPOGEE, PopFreqGnomeAD, VafGnomADHom, VafGnomADHet, Maplocus, AAC, ScoresMutPred, VafHelixHet, VafHelixHom.

Not found: the exact column header line of the CLI csv is not spelled out on the documentation pages I read. Do not hard-code column names from memory; run the CLI once on a public sample (for example a 1000 Genomes mtDNA VCF) and read the header from that output.

Quality metric: the default distance is the Kulczynski measure ("Haplogrep's default distance metric (so called Kulczynski measure)"). Documented status rules: error "The detected haplogroup quality is low. Sample is marked red. Quality <=80%"; warning "The detected haplogroup quality is moderate. Sample is marked yellow. Quality <= 90% and > 80%". Other documented errors include "The sample misses >2 expected polymorphisms" and "Common rCRS polymorphism not found! The sample seems not properly aligned to rCRS". The paper adds that indels placed incorrectly by the aligner lower quality: "indels are not correctly placed by BWA and result in a lower overall haplogroup quality or even misclassification."

## Haplocheck

Citation: Weissensteiner H, Forer L, Fendt L, Kheirkhah A, Salas A, Kronenberg F, Schönherr S. Contamination detection in sequencing studies using the mitochondrial phylogeny. Genome Res 2021;31:309-316. PMID 33452015, DOI 10.1101/gr.256545.119, PMC7849411 (title verified against the PMID; author list as printed in the project README).

How it works (paper): "In general, haplocheck works by identifying polymorphic sites down to 1% within an input sample." Variant calling for BAM input is done by mutserve: "For this work, we developed a multithreaded version of mtDNA-Server and integrated it into haplocheck". Docs: for VCF input, "homoplasmic genotypes must be coded as "1/1" and heteroplasmic genotypes as "0/1"", and with BAM input "mutserve has been integrated that allows the detection of heteroplasmic and homoplasmic sites down to 1 %."

Method (docs): "Haplocheck works by splitting each input sample into two profiles, the so called major and minor component. Homoplasmies are always added to both profiles, heteroplasmies are split and added to the correct profile." Each profile is classified into a haplogroup with HaploGrep. Heteroplasmies are also grouped "using the Jenks natural breaks classification method" (the Clusters column).

Documented output (docs, https://mitoverse.readthedocs.io/haplocheck/haplocheck/): two tab-delimited files, contamination.txt and contamination.raw.txt.

contamination.txt columns:
| Column | Documented meaning |
|---|---|
| Sample | Sample identifier. |
| Contamination Status | "This column can either be YES, NO or ND (not detectable)." |
| Contamination Level | "The detected contamination level for the sample." |
| Distance | Distance between the major and minor haplogroups "using the graph structure of Phylotree 17" (nodes between the two haplogroups). |
| Sample Coverage | "The columns defines the mean coverage for the sample." |

Additional columns in contamination.raw.txt: Overall Homoplasmies; Overall Heteroplasmies; Major Heteroplasmy Level (average level of each heteroplasmy, major components, counting only heteroplasmies from the common ancestor); Minor Heteroplasmy Level (average level of the minor component of each heteroplasmy); Major Haplogroup; Major Haplogroup Quality; Minor Haplogroup; Minor Haplogroup Quality (quality "provided by Haplogrep", Kulczynski); Major Homoplasmies Count; Minor Homoplasmies Count; Major Heteroplasmies Count; Minor Heteroplasmies Count; Clusters; Contamination Method (scenarios A, B, C). The docs list these headings; the last few counts were read as headings with one-line definitions, and I did not capture every definition sentence.

What a contamination call means. The paper's criteria for estimating a level: "we finally estimate the contamination level for samples fulfilling the following three quality-control criteria: (1) two or more polymorphic variants starting from the LCA, (2) ≥0.5 haplogroup quality for each haplotype (calculated by HaploGrep 2 using the Kulczynski metric), and (3) phylogenetic distance of two or more." In words: YES means the sample's polymorphic sites split into two haplotypes that are phylogenetically distinct enough to be two different people's mitochondria. NO means they did not. ND means the data were not good enough to decide. (Reading of the three outcomes is mine, based on the criteria and the YES/NO/ND definition; the docs do not define ND beyond "not detectable".)

What it can and cannot detect:
- Depth: "Our results show that a coverage of >100× and >600× is required to detect contamination of 10% and 1%, respectively". Context from the same paper: "Of note, The 1000 Genomes Project Consortium low-coverage sample collection (2–4 × nDNA coverage) already includes sufficient coverage over the mitochondrial genome to detect contamination down to 1% (1800 × mtDNA coverage)." Blood WGS at 30x nuclear has about 2,700x mtDNA coverage (Laricchia 2022, gnomAD, PMID 35074858), above both thresholds.
- Same-lineage mixtures: the docs show scenarios where a mixture falls within a single lineage at different depths (for example H1a1 and H1a1a1); then no distinct minor haplotype may be found, and the final minor haplotype is just the parent group.
- NUMTs: the paper notes that nuclear-mitochondrial pseudogenes can cause "false-positive polymorphic calls owing to the alignment of NUMT reads to the mitochondrial genome", and that approaches excluding them "overall reduce coverage and may result in false negatives".
- Copy number and nuclear contamination: the project README says haplocheck "can be used as a proxy tool to estimate the nDNA contamination levels" but that agreement with VerifyBamID2 "can vary in samples showing large differences in the mtDNA copy number (e.g. due to tissue/cell type)". The paper says the same of ancient DNA: "the mtDNA-to-nDNA ratio influences the accuracy of extrapolating nDNA contamination levels from mtDNA estimates". My note: treat the Contamination Level as an mtDNA-based estimate, not a nuclear contamination fraction.

## Suggested use in the program (my proposal)

1. Run mutserve (or Mutect2 in mitochondria mode) on chrM to get a VCF with 0/1 and 1/1 genotypes.
2. Run Haplocheck on that VCF; read Contamination Status, Level, Distance and Sample Coverage from contamination.txt.
3. If status is YES, suppress heteroplasmy-based messages (keep homoplasmic calls with a note), and print the status. If ND, print "contamination could not be assessed".
4. Run HaploGrep 3 on the homoplasmic calls (default `--hetLevel` 0.9). Report haplogroup and quality; treat quality of 80% or below as a failed check, 80 to 90% as a warning (the tool's own color rules).
5. Cross-check the haplogroup against the ancestry the program already reports; a gross mismatch is a sample-identity flag. Not from a source; a design choice.

Papers cited: PMIDs 27084948, 27084951, 37070190, 33452015, 35074858.
