"""License and provenance for every bundled production data asset.

WHY THIS IS CODE AND NOT A SPREADSHEET. A license that lives in a document
is a license nobody checks at runtime. The question "may this build use this
asset?" has to be answerable by the pipeline itself, or a restricted asset
silently ships in a commercial product and the first person to notice is a
lawyer.

THE DISTINCTION THAT MATTERS MOST HERE. Facts are not copyrightable --
Feist Publications v. Rural Telephone Service, 499 U.S. 340 (1991) -- and an
rsID-to-gene-to-drug association is a fact. That reasoning is sound and it
is ALSO not a defense against a license. Feist governs copyright; it does
not reach contract terms, database access agreements, the EU sui generis
database right, or attribution obligations voluntarily accepted on download.
An asset obtained under terms that forbid commercial sale is restricted by
those terms whether or not its contents are copyrightable, and this module
does not use Feist as a way around any of them.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class CommercialUse(Enum):
    PERMITTED = "permitted"
    PERMITTED_WITH_ATTRIBUTION = "permitted_with_attribution"
    FORBIDDEN = "forbidden"
    UNREVIEWED = "unreviewed"
    """Nobody has read the terms. Treated as forbidden by `usable_in`."""


@dataclass(frozen=True)
class DataAsset:
    """One bundled or fetched external dataset."""

    name: str
    path: str
    owner: str
    licence: str
    commercial_use: CommercialUse
    redistribution: str
    attribution: str
    share_alike: bool
    version: str
    retrieval_date: str
    disposition: str
    runtime_loaded: bool
    notes: str = ""
    bundle_paths: tuple[str, ...] = ()
    """Every tracked path this asset covers (a trailing "/" means the whole
    directory). `tools/build_commercial_release.py` drops these from a
    commercial export when the asset is not usable commercially."""

    def usable_in(self, *, commercial: bool) -> bool:
        """Whether a build of this kind may use the asset.

        UNREVIEWED fails closed. The default answer to "may we ship this?"
        when nobody has checked is no, not yes -- the opposite default is
        how a restricted asset reaches production.
        """
        if not commercial:
            return True
        return self.commercial_use in (
            CommercialUse.PERMITTED,
            CommercialUse.PERMITTED_WITH_ATTRIBUTION)


#: Verified 2026-09-13 by reading the license text or the publisher's own
#: policy page, never a search summary.
ASSETS: dict[str, DataAsset] = {
    "clinpgx": DataAsset(
        name="ClinPGx (formerly PharmGKB) clinical variant annotations",
        path="cpic_data/clinicalVariants.tsv",
        owner="ClinPGx / PharmGKB, Stanford University",
        licence="CC BY-SA 4.0 PLUS a publisher no-sale clause",
        commercial_use=CommercialUse.FORBIDDEN,
        redistribution="ShareAlike: any redistributed derivative must carry "
                       "the same license and recipients must first agree to "
                       "it.",
        attribution="Credit to ClinPGx with a link to the license, and any "
                    "modification must be indicated.",
        share_alike=True,
        version="snapshot dated 2026-09-05 (cpic_data/CREATED_2026-09-05.txt)",
        retrieval_date="2026-09-26",
        disposition="DO_NOT_BUNDLE",
        runtime_loaded=True,
        notes=("THE OPERATIVE SENTENCE is not in CC BY-SA at all. The "
               "publisher adds: 'Under no circumstances can PharmGKB data be "
               "sold for other's private or commercial use.' CC BY-SA 4.0 by "
               "itself permits commercial use, so this is a further "
               "restriction layered on top, and it is the clause that binds "
               "a commercial build.\n\n"
               "SCOPE IS SMALLER THAN IT LOOKS. 442 files are tracked under "
               "cpic_data/ but only ONE is loaded at runtime: "
               "clinicalVariants.tsv, 362 KB, 5,188 rows, of which the "
               "loader keeps six columns. The 229 JSON guideline annotations "
               "are cited in docstrings as evidence, not read by any code "
               "path.\n\n"
               "DO NOT CONFLATE FOUR SOURCES. These PA166* accessions are "
               "ClinPGx accessions. CPIC's own guideline publications, "
               "PharmVar allele definitions and FDA drug labels are "
               "different bodies with different terms, and an FDA label is a "
               "US government work in the public domain. A fact taken from "
               "an FDA label carries none of these obligations.\n\n"
               "THE LOADER ALREADY FAILS SOFT: a missing file yields zero "
               "rows and `available: False` with a reason, so unbundling "
               "degrades the feature honestly instead of crashing.\n\n"
               "2026-10-12: a second runtime reader was found and removed. "
               "econ/modeled_total read the guideline annotation "
               "PA166303941.json at import, ungated, for the malignant "
               "hyperthermia variant list; it now reads CPIC's own allele "
               "table (`cpic_cc0`). data/cpic_drugs_batch1.csv carries "
               "ClinPGx-written guideline summaries and is covered here."),
        bundle_paths=("cpic_data/", "data/cpic_drugs_batch1.csv"),
    ),
    "pgx_drug_database": DataAsset(
        name="data/drug_database.json (drug-gene guideline summaries)",
        path="data/drug_database.json",
        owner="derived from the ClinPGx bulk export (ClinPGx, Stanford University)",
        licence="CC BY-SA 4.0 PLUS the publisher no-sale clause, inherited from its source",
        commercial_use=CommercialUse.FORBIDDEN,
        redistribution="ShareAlike and no-sale, as for the source.",
        attribution="Credit ClinPGx with a link to the license.",
        share_alike=True,
        version="snapshot 2026-09-05; its own provenance block says "
                "'FORBIDDEN / DO_NOT_BUNDLE'",
        retrieval_date="2026-10-01",
        disposition="DO_NOT_BUNDLE",
        runtime_loaded=True,
        notes=("Registered 2026-10-01. The file's provenance block already "
               "declared it ClinPGx-derived and forbidden, but it had no "
               "registry entry and both loaders (pgx/core, pgx/top_drugs) "
               "read it ungated, so a commercial build carried 222 drug "
               "records (72 CYP2D6). The hand-written CPIC gene cards in "
               "pgx/core.GENES are a separate matter: CPIC curated content "
               "is CC0 per the ClinPGx data-usage page. Replacing this file "
               "with CPIC-only tables is the way to restore the drug list. "
               "Done 2026-10-12: a commercial build reads `cpic_cc0` instead."),
        bundle_paths=("data/drug_database.json",),
    ),
    "cpic_cc0": DataAsset(
        name="CPIC database tables (drug list, MH-associated RYR1/CACNA1S alleles)",
        path="data/cpic_cc0/",
        owner="Clinical Pharmacogenetics Implementation Consortium (CPIC)",
        licence="CC0 1.0 Universal (CPIC curated content; the CPIC database "
                "and API are bound by the same terms)",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Unrestricted (CC0).",
        attribution="Requested, not required: cite CPIC, the API URL, the "
                    "date accessed and the version; note that CPIC content is "
                    "updated. The CPIC logo and acronym may not be used in "
                    "advertising without NIH permission.",
        share_alike=False,
        version="api.cpicpgx.org/v1, accessed 2026-10-12 (sha256 of each "
                "raw table in the files' provenance blocks)",
        retrieval_date="2026-10-12",
        disposition="BUNDLE",
        runtime_loaded=True,
        notes=("Read at https://www.clinpgx.org/page/dataUsagePolicy, section "
               "'CPIC License' (cpicpgx.org/license redirects there): 'All "
               "curated content published by CPIC is available free of "
               "restriction under the CC0 1.0 Universal (CC0 1.0) Public "
               "Domain Dedication.' Built by scripts/build_cpic_cc0_tables.py "
               "from the API tables, never from the ClinPGx export. Scope is "
               "CPIC level A/B pairs only: DPWG and other non-CPIC guidelines "
               "are not in it, so a commercial build lists fewer drugs than a "
               "research build."),
        bundle_paths=("data/cpic_cc0/",),
    ),
    "array_ppv_weedon_2021": DataAsset(
        name="data/array_ppv/ (positive predictive value of genotyping-array calls, Weedon 2021, and the panel's frequency classes)",
        path="data/array_ppv/",
        owner="Weedon MN et al., BMJ 2021 (the figures); gnomAD allele frequencies (the class table derived from them)",
        licence="the figures come from an article the publisher licenses CC BY-NC (re-use permitted, no commercial re-use); numbers and a citation only are "
                "taken, no text or figure; the class table is derived from the gnomAD allele-frequency file",
        commercial_use=CommercialUse.FORBIDDEN,
        redistribution="With attribution to the article, for non-commercial use.",
        attribution="Weedon MN, et al. Use of SNP chips to detect rare pathogenic variants. BMJ 2021;372:n214, doi:10.1136/bmj.n214, PMID 33589468.",
        share_alike=False,
        version="article read in full 2026-11-24 (PubMed Central PMC7879796); class table built from the gnomAD file whose size and SHA-256 its own header records",
        retrieval_date="2026-11-24",
        disposition="DROP_FROM_COMMERCIAL_BUILD",
        runtime_loaded=True,
        notes=("Marked FORBIDDEN for a commercial build because the publisher's stated terms are non-commercial and this registry does not use the argument that facts "
               "are not copyrightable to get around a license. The figures are a handful of numbers with a citation and the sentences the product shows are its own words, so "
               "the owner may reclassify it after legal review. Without the folder the chip-reliability research note is simply absent, and the carrier "
               "result says so, so a commercial build lacks that note and nothing else."),
        bundle_paths=("data/array_ppv/",),
    ),
    "y_phylogeny": DataAsset(
        name="data/y_phylogeny.tsv (Y-chromosome clade/marker table) and its overlay",
        path="data/y_phylogeny.tsv",
        owner="UNKNOWN: upstream tree not recorded at build time",
        licence="unknown",
        commercial_use=CommercialUse.UNREVIEWED,
        redistribution="Unknown until the upstream source is identified.",
        attribution="Unknown.",
        share_alike=False,
        version="commit 88a5f98",
        retrieval_date="n/a",
        disposition="DO_NOT_BUNDLE until sourced",
        runtime_loaded=True,
        notes=("data/PROVENANCE.md marks it REVIEW_REQUIRED: the clade/marker "
               "associations came from an upstream tree nobody recorded. "
               "core/y_phylogeny fails soft without it (deep Y haplogroups "
               "are not reported). data/y_phylogeny_overlay.tsv (D8, 2026-11-23) "
               "records corrections beside it by the table's own clade and "
               "marker names, so it carries the same state and is dropped with "
               "it; without the overlay the tree is assembled as before. "
               "data/y_reference_bases.tsv (D8c, 2026-11-24) lists the GRCh38 "
               "reference bases that differ from the table's ancestral allele "
               "at the table's own positions, so it too is derived from the "
               "table and dropped with it; without it the reader offers no Y "
               "position to back-fill and a file is read as before. "
               "data/y_positions_grch37.tsv and data/y_reference_bases_grch37.tsv "
               "(D8d, 2026-11-25) give the same table's positions on GRCh37 (lifted "
               "through the UCSC hg38-to-hg19 chain) and the hg19 bases at them, so "
               "they too are derived from the table and dropped with it; without "
               "them a GRCh37 file is read as before. The chain is itself under "
               "UCSC's chain-file terms (free for non-commercial use, other use needs "
               "a license; read 2026-11-27), which the lifted positions inherit as "
               "a question: see `grch37_gene_lift`."),
        bundle_paths=("data/y_phylogeny.tsv", "data/y_phylogeny_overlay.tsv", "data/y_reference_bases.tsv",
                      "data/y_positions_grch37.tsv", "data/y_reference_bases_grch37.tsv"),
    ),
    "grch37_gene_lift": DataAsset(
        name="data/intelligence_transcripts/lift_grch37_to_grch38.tsv.gz (61 coordinate offsets for the 38 neurodevelopment genes, derived from the UCSC hg38-to-hg19 chain)",
        path="data/intelligence_transcripts/lift_grch37_to_grch38.tsv.gz",
        owner="UCSC Genome Browser (the chain file the offsets are derived from); the derivation is GenomeLens's",
        licence="UCSC liftOver chain files: 'free for non-commercial use' by independent researchers and nonprofit organizations, any other use needs a commercial "
                "license from UCSC (the README of goldenPath/hg38/liftOver/, read 2026-11-27); the license page names chain files as the exception to its 'freely "
                "available for public and commercial use' statement for raw table data; an EULA applies to downloads and has not been read",
        commercial_use=CommercialUse.UNREVIEWED,
        redistribution="The README asks that a chain file be redistributed with its restrictions. Whether 61 rows of offsets derived from one is a chain file, "
                       "or a work the restrictions follow, is not addressed by either page.",
        attribution="UCSC's downloads page asks users to acknowledge the contributors of the data they use; the table's header names the chain and its SHA-256.",
        share_alike=False,
        version="hg38ToHg19.over.chain.gz, 1,246,411 bytes, SHA-256 14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1 (the file fetched for the Y lift)",
        retrieval_date="2026-11-25",
        disposition="DO_NOT_BUNDLE until reviewed",
        runtime_loaded=True,
        notes=("D28b (2026-11-27): the rare-variant list reads GRCh37 files by moving each allele to GRCh38 through this table (risk/grch37_lift.py). "
               "A commercial build leaves the table out, and a GRCh37 file then gets one sentence saying the move is not in this build, in place of the list; "
               "a GRCh38 file is not affected. The same chain stands behind the Y tables (`y_phylogeny`, whose lifted positions carry the same question). "
               "Not legal advice: the state is UNREVIEWED, which fails closed, because the EULA and the derived-data question are unread. A checkout, and a "
               "personal build made from it, keeps the table (an individual's non-commercial use of his own files is what the terms allow); only the commercial "
               "export (`tools/build_commercial_release.py`) drops it, as it drops every asset listed here that a commercial build may not use."),
        bundle_paths=("data/intelligence_transcripts/lift_grch37_to_grch38.tsv.gz",),
    ),
    "grch37_pharmcat_lift": DataAsset(
        name="data/pharmcat/lift_grch37_pharmcat_positions.tsv.gz (PharmCAT v3.4.0's 1,226 GRCh38 positions placed on GRCh37 with both reference bases, through the UCSC hg38-to-hg19 chain)",
        path="data/pharmcat/lift_grch37_pharmcat_positions.tsv.gz",
        owner="UCSC Genome Browser (the chain the placements are derived from); PharmGKB and Stanford University (the positions, from PharmCAT's pharmcat_positions.vcf); "
              "the Genome Reference Consortium (the reference bases); the derivation is GenomeLens's",
        licence="The same question as `grch37_gene_lift`: UCSC liftOver chain files are 'free for non-commercial use' only (read 2026-11-27); PharmCAT is MPL-2.0 and the "
                "terms of its bundled data could not be retrieved (core/caller_licensing.py)",
        commercial_use=CommercialUse.UNREVIEWED,
        redistribution="As for `grch37_gene_lift`: whether positions placed through a chain file carry its restrictions is not addressed; nor are the terms of PharmCAT's data.",
        attribution="The table's header names the chain, PharmCAT's positions file and both genomes with their sizes and SHA-256.",
        share_alike=False,
        version="built 2026-12-06 by tools/builders/build_grch37_pharmcat_lift.py from hg38ToHg19.over.chain.gz (the D28 chain), PharmCAT v3.4.0 and hs37d5",
        retrieval_date="2026-12-06",
        disposition="DO_NOT_BUNDLE until reviewed",
        runtime_loaded=True,
        notes=("The PharmCAT second opinion on a GRCh37 file (core/pharmcat_lift37.py; owner approval 12-06): PharmCAT's own positions are read from the GRCh37 file and "
               "written as GRCh38 through this table; GenomeLens's own calls never read it. A commercial build leaves it out and a GRCh37 file's PharmCAT table then reads "
               "'not run'; a GRCh38 file is not affected. UNREVIEWED fails closed, as for `grch37_gene_lift`; a checkout and a personal build keep it."),
        bundle_paths=("data/pharmcat/lift_grch37_pharmcat_positions.tsv.gz",),
    ),
    "kgp_pca_panel": DataAsset(
        name="reference/ancestry/kgp_pca_panel.npz (individual-level genotypes of 2,575 unrelated 1000 Genomes samples at 30,000 common SNPs and at the polygenic panels' SNPs, with GRCh37 positions lifted through the UCSC chain)",
        path="reference/ancestry/kgp_pca_panel.npz",
        owner="1000 Genomes Project (IGSR) for the genotypes; the PGS Catalog team at EMBL-EBI for the PLINK 2 reference panel `pgsc_1000G_v1`; UCSC for the chain behind the GRCh37 positions; the selection and the file are GenomeLens's",
        licence="1000 Genomes data are distributed without restriction on use, with a request to cite the project (the IGSR data-use statement, not re-read for this file); the PGS Catalog's reference panel is distributed "
                "by EMBL-EBI under its terms of use (not read in this session); the GRCh37 positions were lifted through the UCSC hg38-to-hg19 chain, whose files are free for non-commercial use only "
                "(see `grch37_gene_lift`)",
        commercial_use=CommercialUse.UNREVIEWED,
        redistribution="Individual-level genotypes of reference participants: never tracked and never bundled (this repository holds the builder, `tools/builders/build_kgp_pca_panel.py`, not the file). "
                       "The file is built on a person's own machine from the public archive.",
        attribution="Cite the 1000 Genomes Project (IGSR) and the PGS Catalog's pgsc_calc reference panel; the file's own `meta` records the archive's URL, size and SHA-256 and the chain's SHA-256.",
        share_alike=False,
        version="pgsc_1000G_v1.tar.zst, 7,434,464,202 bytes, SHA-256 a3749573b7f2bdbafbe724a13bf111d7fe0ba4c9daa18db0b8a68bb95094fca9; chain SHA-256 14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1",
        retrieval_date="2026-11-27",
        disposition="DO_NOT_BUNDLE (never tracked); UNREVIEWED for a commercial build",
        runtime_loaded=True,
        notes=("X1 (2026-11-27): the ancestry principal-component model and the ancestry calibration of the polygenic percentiles read this file when it is installed under `reference/ancestry/`; without it they do "
               "nothing and the old percentile stands, labeled. It is not in the repository, so no bundle path names it and a commercial export cannot carry it; the installer does not offer it under "
               "`--commercial-safe`. Not legal advice: UNREVIEWED fails closed because the terms of the PGS Catalog's distribution and the chain's derived-data question are unread."),
        bundle_paths=(),
    ),
    "sprime_archaic": DataAsset(
        name="reference/archaic/sprime_grch37.npz (the Sprime archaic-segment calls of Browning et al. 2018, merged into one table of autosomal single-nucleotide sites with GRCh37 coordinates)",
        path="reference/archaic/sprime_grch37.npz",
        owner="Sharon Browning (University of Washington), the dataset's depositor, with Brian L. Browning, Ying Zhou, Serena Tucci and Joshua M. Akey (the article); the merged table is GenomeLens's",
        licence="Creative Commons Attribution 4.0 International (CC BY 4.0), the dataset's own license field on Mendeley Data (read 2026-12-13): share, copy and modify with credit, a link to the "
                "license and a note of changes; the Sprime program is Apache-2.0 (its README)",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Permitted under CC BY 4.0 with the credit, the license link and a note that the data were changed. Not redistributed here anyway: the table is built on a person's own machine from "
                       "files they download, and `reference/` is never tracked.",
        attribution="Browning, Sharon (2018), \"Sprime results for 1000 Genomes non-African populations and SGDP Papuans\", Mendeley Data, V1, doi:10.17632/y7hyt83vxr.1, CC BY 4.0; method: Browning SR, "
                    "Browning BL, Zhou Y, Tucci S, Akey JM, Cell 2018;173(1):53-61, doi:10.1016/j.cell.2018.02.031. The table's own `meta` carries this text and a notice that the data were transformed, and the "
                    "report prints it beside the count.",
        share_alike=False,
        version="Mendeley Data V1 (published 2018-02-23), twenty archives, 49,478,919 bytes; the size and SHA-256 of each were read from the dataset's public listing on 2026-12-13 "
                "(tools/builders/build_sprime_archaic.py SOURCE_FILES), not from a download",
        retrieval_date="2026-12-13 (the license and the listing); no file retrieved by the build session",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Optional pack (`python setup.py --archaic`): without the table the Deep Ancestry section is unchanged. The dataset's file URLs are behind the host's bot challenge (HTTP 403 with "
               "cf-mitigated: challenge), which is not gotten past, so the installer fetches nothing: a person downloads the files in a browser and names them. GRCh37 only; the table is never lifted to "
               "another build, so the UCSC chain question of `grch37_gene_lift` and `kgp_pca_panel` does not attach to it. The ALLELE column and the table's rows were first described from "
               "the Sprime documentation; the files themselves, read on 2026-12-13, passed every pinned size and SHA-256, carry the eight documented columns and two more, NMATCH and "
               "DMATCH (\"match\", \"mismatch\" or \"notcomp\" against the Altai Neanderthal and Altai Denisovan genomes, as the dataset's README defines them), which the table keeps "
               "from format 2 on, one code per site and genome."),
        bundle_paths=(),
    ),
    "lab_loinc_map": DataAsset(
        name="data/lab_loinc_map.tsv (LOINC codes for the catalog's lab markers, with LOINC's own names)",
        path="data/lab_loinc_map.tsv",
        owner="Regenstrief Institute, Inc. and the LOINC Committee (the codes and names); the marker assignment is GenomeLens's",
        licence="LOINC License (https://loinc.org/kb/license): free of fees and royalties for any commercial or "
                "non-commercial use, subject to the conditions below",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="A subset of the codes may be incorporated into a product, such as a data dictionary or a program, "
                       "if the product carries the license's notice, the contents of the LOINC fields are not changed, and "
                       "each code extracted is shown with an official LOINC name. The LOINC parts and hierarchies, the "
                       "RELMA files and third-party content (such as SNOMED CT) are not in this table. LOINC may not be "
                       "used to develop a different standard for identifying observations.",
        attribution="The notice in data/LOINC_short_license.txt, verbatim (wellness.lab_loinc.NOTICE), wherever the "
                    "table ships; it is also shown on any page that lists these codes.",
        share_alike=False,
        version="LOINC 2.83 (2026-08-19), as the National Library of Medicine's Clinical Table Search Service served it",
        retrieval_date="2026-11-23",
        disposition="BUNDLE",
        runtime_loaded=True,
        notes=("Read in full at https://loinc.org/kb/license on 2026-11-23 (the grant, the notice, 'The name of, or any "
               "contents of, any fields in the Group 1 Artifacts shall not be changed', and the notice of third-party "
               "content). Built by tools/research/build_lab_loinc_map.py from the 77 answers the NLM service gave for "
               "the codes looked at; 71 are mapped, 6 left out with a reason (LEFT_OUT in the builder). The full LOINC "
               "table needs a free account and was not used. The engine uses a code only to name a marker the label "
               "could not (wellness.lab_loinc)."),
        bundle_paths=("data/lab_loinc_map.tsv", "data/LOINC_short_license.txt"),
    ),
    "fhir_export_loinc": DataAsset(
        name="data/fhir_export_loinc.tsv (the LOINC codes the FHIR export writes, with LOINC's own names)",
        path="data/fhir_export_loinc.tsv",
        owner="Regenstrief Institute, Inc. and the LOINC Committee (the codes and names); what each code is used for is GenomeLens's",
        licence="LOINC License (https://loinc.org/kb/license): free of fees and royalties for any commercial or "
                "non-commercial use, subject to the conditions below",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="A subset of the codes may be incorporated into a product, such as a data dictionary or a program, "
                       "if the product carries the license's notice, the contents of the LOINC fields are not changed, and "
                       "each code extracted is shown with an official LOINC name. The LOINC parts and hierarchies, the "
                       "RELMA files and third-party content (such as SNOMED CT) are not in this table. LOINC may not be "
                       "used to develop a different standard for identifying observations.",
        attribution="The notice in data/LOINC_short_license.txt, verbatim (core.fhir_export.loinc_notice), in the narrative of the "
                    "DiagnosticReport of every bundle the export writes, and wherever the table ships.",
        share_alike=False,
        version="LOINC 2.83 (2026-08-19), as HL7's public terminology server (tx.fhir.org) served it",
        retrieval_date="2026-11-26",
        disposition="BUNDLE",
        runtime_loaded=True,
        notes=("33 codes looked up one by one on 2026-11-26 (22 tests with their status, 11 answers); the license was read in full "
               "on 2026-11-23 for `lab_loinc_map`. The FHIR export (D26, ledger E-259) wrote three codes that are not what it said: "
               "48006-2 and 82120-4 do not exist in LOINC 2.83 and 81244-6 is a document-section code, so none is in this table. "
               "Three codes have LOINC status TRIAL (84413-4, 81247-9, 81252-9): they are the HL7 Clinical Genomics guide's own. "
               "The full LOINC table needs a free account and was not used."),
        bundle_paths=("data/fhir_export_loinc.tsv", "data/LOINC_short_license.txt"),
    ),
    "top_prescribed_drugs": DataAsset(
        name="data/top_prescribed_drugs.json (reference menu of common US drugs)",
        path="data/top_prescribed_drugs.json",
        owner="compiled from ClinCalc DrugStats / prescription-audit summaries",
        licence="not reviewed",
        commercial_use=CommercialUse.UNREVIEWED,
        redistribution="Not reviewed.",
        attribution="ClinCalc DrugStats.",
        share_alike=False,
        version="~2020-2023 ranks",
        retrieval_date="n/a",
        disposition="DO_NOT_BUNDLE until reviewed",
        runtime_loaded=True,
        notes=("Only the Top Drugs screen reads it, and that screen is already "
               "refused in a commercial build (it needs the ClinPGx drug "
               "list). Re-sourcing from the public-domain AHRQ MEPS "
               "prescribed-medicines files would clear it."),
        bundle_paths=("data/top_prescribed_drugs.json",),
    ),
    "ipd_imgt_hla": DataAsset(
        name="IPD-IMGT/HLA allele database",
        path="(not bundled)",
        owner="EMBL-EBI / Anthony Nolan Research Institute",
        licence="Creative Commons Attribution-NoDerivs",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Mirroring discouraged in favor of linking. "
                       "Distributing a MODIFIED version requires prior "
                       "permission -- the NoDerivs clause.",
        attribution="Barker DJ et al., The IPD-IMGT/HLA Database: recent "
                    "developments in sequence submission, Nucleic Acids "
                    "Research 2026;54(D1):D1152-D1158; Robinson J et al., "
                    "HLA 2024;103(6):e15549; Robinson J et al., Tissue "
                    "Antigens 2000;55:280-287 (the three the database's "
                    "licence asks to be cited).",
        share_alike=False,
        version="not pinned -- T1K's own build step fetches the release its index is built from (core/hla_t1k.py, 2026-10-20)",
        retrieval_date="at T1K's build, into the tools folder",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=False,
        notes=("Commercial use IS permitted, which is the opposite of the "
               "ClinPGx position and the reason the two must not be "
               "generalized from one another. The binding clause here is "
               "NoDerivs: a restructured or trimmed allele table derived "
               "from IPD-IMGT/HLA may not be distributed without asking "
               "first, so it is never vendored."),
    ),
    "pgs_catalog_scores": DataAsset(
        name="PGS Catalog scoring files (per-score weights)",
        path="reference/pgs_scores/ (gitignored, never tracked)",
        owner="PGS Catalog / EMBL-EBI, and the ORIGINAL AUTHORS of each score",
        licence="NO BLANKET LICENCE. The Catalog states that individual "
                "scores are 'used in accordance with any licensing "
                "restrictions set by the authors', so the terms are "
                "PER SCORE and cannot be settled once for the collection.",
        commercial_use=CommercialUse.UNREVIEWED,
        redistribution="NOT PERFORMED. 536 MB on disk, 0 files tracked in "
                       "git, and reference/ is gitignored.",
        attribution="Cite the Catalog's flagship publication AND the "
                    "original publication for each score used.",
        share_alike=False,
        version="per-score; hmPOS harmonized builds",
        retrieval_date="local download, not a repository artifact",
        disposition="DO_NOT_BUNDLE; per-score policy in core/pgs_policy.py",
        runtime_loaded=True,
        notes=("THE EXPOSURE IS NARROWER THAN IT LOOKS, and the reason is "
               "structural rather than a policy decision made later: the "
               "weights were never redistributed. They are downloaded "
               "locally and reference/ has been gitignored throughout, so "
               "the redistribution question -- the one that actually "
               "attaches an obligation to a shipped artifact -- does not "
               "arise.\n\n"
               "WHAT REMAINS is per-score runtime terms, which the Catalog "
               "explicitly declines to answer centrally. PGS000014, "
               "PGS000016 and PGS000027 (Khera et al.) are the three "
               "flagged for review; each needs its own source publication "
               "checked rather than a blanket answer.\n\n"
               "COMMERCIAL USE IS MARKED UNREVIEWED, which fails closed. "
               "That is the honest state: not forbidden, not cleared, and "
               "not assumed permitted because the files download without a "
               "click-through.\n\n"
               "SUPERSEDED IN PART BY core/pgs_policy.py, which resolves "
               "this per score. An earlier disposition of "
               "USER_SUPPLIED_ONLY was wrong in a specific way: it treated "
               "one answer as three. Not redistributing a file settles "
               "BUNDLING and says nothing about whether this software may "
               "OPERATE the model commercially. Three of the fifteen scores "
               "named here (PGS000014, PGS000016, PGS000027, all Khera et "
               "al.) carry a license reading 'freely available to the "
               "academic community for research use' with commercial users "
               "directed to contact the Broad. Those fail closed in a "
               "commercial build with COMMERCIAL_PERMISSION_REQUIRED, and "
               "the user having supplied the weights does not change it."),
    ),
    "evidence_pack_clingen_dosage": DataAsset(
        name="ClinGen dosage sensitivity gene list (optional evidence pack)",
        path="reference/evidence_packs/clingen_dosage/ (gitignored, never tracked)",
        owner="Clinical Genome Resource (ClinGen)",
        licence="CC0 1.0 Universal (ClinGen curated content)",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Unrestricted (CC0). Not redistributed here: the file is downloaded onto the user's machine by `setup.py --evidence-packs`.",
        attribution="Requested: 'Clinical Genome Resource. https://clinicalgenome.org [date accessed]'; cite Rehm 2015 (N Engl J Med 372:2235, PMID 26014595) and ClinGen "
                    "Consortium 2025 (Genet Med 27:101228, PMID 39404758). The ClinGen logo is not used.",
        share_alike=False,
        version="ClinGen_gene_curation_list_GRCh38.tsv, header dated 13 Dec 2026 (the source rewrites it daily); reviewed copy SHA-256 1460af50551b..., 250,818 bytes",
        retrieval_date="2026-12-13",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Terms: https://clinicalgenome.org/docs/terms-of-use (CC0 1.0), checked 2026-12-13. Source: https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv. "
               "Optional: with the pack not installed no report page changes. The scores are context beside the genes of a structural call: they are never an input to a "
               "classification, a status, a headline or a value. Because the file changes daily, the installer accepts a copy that differs from the reviewed one when "
               "its columns check out, and records that it is not the reviewed copy."),
    ),
    "evidence_pack_clingen_validity": DataAsset(
        name="ClinGen gene-disease validity extract, shown beside findings (optional evidence pack)",
        path="data/clingen/ (the extract that ships in the repository); reference/evidence_packs/clingen_validity/ holds only the record that switches the display on",
        owner="Clinical Genome Resource (ClinGen)",
        licence="CC0 1.0 Universal (ClinGen curated content)",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Unrestricted (CC0).",
        attribution="Requested: 'Clinical Genome Resource. https://clinicalgenome.org [date accessed]'; cite Rehm 2015 (PMID 26014595) and ClinGen Consortium 2025 (PMID 39404758).",
        share_alike=False,
        version="gene_validity.json from the ClinGen download of 2026-12-01 (every classification, for the genes the gene-detection screen names); inheritance_modes.json from "
                "ClinGen's file of 2026-10-05 (Definitive, Strong and Moderate curations, plus Limited recessive ones, for every gene)",
        retrieval_date="2026-12-01 and 2026-10-05",
        disposition="BUNDLE",
        runtime_loaded=True,
        notes=("No new download: the data was already in the repository (row A10 of docs/USE-RIGHTS.md). The pack only switches on its display beside findings, so that a "
               "machine without the pack sees the pages as before. OMIM is not in this extract and is not added."),
        bundle_paths=("data/clingen/",),
    ),
    "evidence_pack_g2p": DataAsset(
        name="Gene2Phenotype gene-disease table, OMIM columns dropped (optional evidence pack)",
        path="reference/evidence_packs/g2p/ (gitignored, never tracked)",
        owner="Gene2Phenotype (G2P), EMBL-EBI",
        licence="EMBL-EBI terms of use (revision of 2026-10-14): no restriction beyond the data owner's own; attribution expected",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Not redistributed here: the file is downloaded onto the user's machine by `setup.py --evidence-packs`.",
        attribution="Gene2Phenotype (G2P), EMBL-EBI, https://www.ebi.ac.uk/gene2phenotype; cite Thormann 2019 (Nat Commun 10:2373, PMID 31147538).",
        share_alike=False,
        version="G2P data download 2026_11_28 (allG2P_2026-11-28.csv.gz), SHA-256 0873a10c3297..., 874,095 bytes",
        retrieval_date="2026-12-13",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Terms: https://www.ebi.ac.uk/about/terms-of-use, checked 2026-12-13. Source: "
               "https://ftp.ebi.ac.uk/pub/databases/gene2phenotype/G2P_data_downloads/2026_11_28/allG2P_2026-11-28.csv.gz. THIRD-PARTY RIGHTS: the file carries OMIM "
               "identifiers (gene and disease MIM numbers); OMIM is not part of this pack. The installer keeps only the columns named in core/evidence_packs.G2P_KEEP "
               "(no MIM column, no free-text comments) and the raw file is not kept. Gene-level context beside a finding that is already reported; never an input to a "
               "classification or a value."),
    ),
    "evidence_pack_mane": DataAsset(
        name="MANE transcript set summary (optional evidence pack)",
        path="reference/evidence_packs/mane/ (gitignored, never tracked)",
        owner="National Center for Biotechnology Information (NCBI, National Library of Medicine) and EMBL-EBI (the MANE collaboration)",
        licence="NCBI: no restrictions on use or distribution of the data; the National Library of Medicine requests acknowledgment",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Not redistributed here: the file is downloaded onto the user's machine by `setup.py --evidence-packs`.",
        attribution="Acknowledgment requested by the National Library of Medicine; cite Morales 2022 (Nature 604:310, PMID 35388217).",
        share_alike=False,
        version="MANE v1.5, MANE.GRCh38.v1.5.summary.txt.gz, SHA-256 d10ace272068..., 1,115,288 bytes",
        retrieval_date="2026-12-13",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Source: https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz, checked 2026-12-13. Used to say whether the transcript a "
               "page names is the MANE Select or a MANE Plus Clinical transcript of its gene. The `current/` folder moves to a new release, so the v1.5 file name can stop "
               "resolving; the installer then fails with the pin shown and keeps any installed copy."),
    ),
    "evidence_pack_gencc": DataAsset(
        name="GenCC gene-disease validity submissions, OMIM columns dropped (optional evidence pack)",
        path="reference/evidence_packs/gencc/ (gitignored, never tracked)",
        owner="The Gene Curation Coalition (GenCC) and its contributing submitters",
        licence="CC0 1.0 Universal (GenCC data); the disease names in it are MONDO's (CC BY 4.0)",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Unrestricted (CC0). Not redistributed here: the export is downloaded onto the user's machine by `setup.py --evidence-packs`, read in once, and not kept.",
        attribution="GenCC, the Gene Curation Coalition, https://thegencc.org, and its contributing submitters; disease names are MONDO's (CC BY 4.0); cite DiStefano 2022 "
                    "(Genet Med 24:1732, PMID 35507016).",
        share_alike=False,
        version="GenCC submissions export (format=new), last modified Sun, 13 Dec 2026 06:01:32 GMT (the file's own header); reviewed copy SHA-256 b2ae17f35cab..., 26,029,403 bytes",
        retrieval_date="2026-12-13",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Terms: https://thegencc.org/download (CC0 1.0), checked 2026-12-13. Source: https://thegencc.org/download/action/submissions-export-tsv?format=new, one GET, "
               "approved by the owner for its size (about 26 MB, the one download here over 5 MB); the site limits downloads to 20 per IP per day. THIRD-PARTY RIGHTS: although "
               "the export is described as leaving OMIM out, the file carries OMIM identifiers and OMIM's original disease titles in four columns "
               "(disease_original_curie, disease_original_title, submitted_as_disease_id, submitted_as_disease_name; 16,736 of its 31,853 rows on 2026-12-13) and the "
               "submitters' free-text notes. The installer keeps only the columns named in core/evidence_packs.GENCC_KEEP (gene, MONDO disease and its name, classification, "
               "mode of inheritance, submitter), refuses a file whose kept columns hold an OMIM identifier, and does not keep the raw export. Submitter names are shown "
               "as the export gives them, beside the classification each gave. Gene-level context beside a finding that is already reported; never an input to a "
               "classification or a value. The export is rewritten at the source, so the installer accepts a copy that differs from the reviewed one when its columns "
               "check out, and records that it is not the reviewed copy."),
    ),
    "evidence_pack_clingen_actionability": DataAsset(
        name="ClinGen clinical actionability summaries, adult and pediatric: overall scores and links only (optional evidence pack)",
        path="reference/evidence_packs/actionability_adult/ and reference/evidence_packs/actionability_pediatric/ (gitignored, never tracked)",
        owner="Clinical Genome Resource (ClinGen)",
        licence="CC0 1.0 Universal (ClinGen curated content)",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Unrestricted (CC0). Not redistributed here: the two exports are downloaded onto the user's machine by `setup.py --evidence-packs`, read in once, and not kept.",
        attribution="Requested: 'Clinical Genome Resource. https://clinicalgenome.org [date accessed]'; cite Rehm 2015 (N Engl J Med 372:2235, PMID 26014595) and ClinGen "
                    "Consortium 2025 (Genet Med 27:101228, PMID 39404758). The ClinGen logo is not used.",
        share_alike=False,
        version="adult export SHA-256 b796210e867b..., 118,787 bytes; pediatric export SHA-256 78d2fce87250..., 100,759 bytes; both retrieved 2026-12-13 (the source rewrites "
                "them as topics are released)",
        retrieval_date="2026-12-13",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Sources (one GET each): https://actionability.clinicalgenome.org/ac/Adult/api/summ?format=tsv and "
               "https://actionability.clinicalgenome.org/ac/Pediatric/api/summ?format=tsv. Terms: https://clinicalgenome.org/docs/terms-of-use (CC0 1.0), as approved by the owner "
               "for this pack. SCOPE, SET BY THE OWNER'S RULE THAT THE PUBLIC BUILD NEVER PRINTS WHAT TO DO ABOUT A FINDING: only the released gene-condition topics' overall "
               "score (ClinGen's own notation, shown as given) and the link ClinGen gives for the topic are kept. The exports' outcome and intervention text, the four "
               "component scores, the stage statuses and the curators' names are never carried, and the OMIM gene and disease numbers they hold are dropped (third-party "
               "rights). Retracted topics, variant-condition topics and topics with no overall score are not kept. The exports carry no actionability-assertion field, so "
               "none is shown and none is derived from a score. The link is ClinGen's own record address for the topic (a machine-readable record), kept only when it is an https "
               "address on ClinGen's actionability host. Context beside a gene that already has a reported finding, and only a finding the program reports as pathogenic or likely pathogenic for the person: never beside a "
               "carrier of a recessive condition, a limited-review finding, one marked not reportable, or one whose inheritance is not settled. Never an input to a classification "
               "or a value. The exports "
               "are rewritten at the source, so the installer accepts a copy that differs from the reviewed one when its columns check out, and records that it is not the "
               "reviewed copy."),
    ),
    "evidence_pack_civic": DataAsset(
        name="CIViC germline evidence (predisposing and drug-response items) for variants named exactly or by class (optional evidence pack)",
        path="reference/evidence_packs/civic/ (gitignored, never tracked)",
        owner="CIViC, the Clinical Interpretation of Variants in Cancer community knowledgebase",
        licence="CC0 1.0 Universal (CIViC data)",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Unrestricted (CC0). Not redistributed here: the file is downloaded onto the user's machine by `setup.py --evidence-packs`, read in once, and not kept.",
        attribution="CIViC, https://civicdb.org; cite Griffith 2017 (Nat Genet 49:170, PMID 28138153).",
        share_alike=False,
        version="CIViC release of 01-Dec-2026 (ClinicalEvidenceSummaries), last modified Tue, 01 Dec 2026 00:20:15 GMT; reviewed copy SHA-256 f0939052f19e..., 4,257,293 bytes",
        retrieval_date="2026-12-13",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Source (one GET): https://civicdb.org/downloads/01-Dec-2026/01-Dec-2026-ClinicalEvidenceSummaries.tsv, a dated release that does not change. Terms: CC0 1.0, as "
               "approved by the owner for this pack. SCOPE, SET BY THE OWNER: only evidence items of a Rare or Common Germline variant (never a Somatic, N/A, Unknown, Mixed or "
               "Combined one: those describe a tumor), accepted and not flagged, for a single variant named exactly as a protein change (a substitution, a stop, or a frameshift "
               "written in full with its new residue and length), by its dbSNP number alone, or (owner, 2026-12-13) by a class: 552 of the release's 5,030 items, 480 of type Predisposing "
               "and 72 of type Predictive, 46 of them class items. A class item ('Mutation', or a profile that names the gene alone) matches a variant the program reports in that gene as "
               "pathogenic or likely pathogenic for the person; a 'Loss-of-function' or 'Truncating Mutation' item matches only a frameshift, a stop gain or a canonical splice-site "
               "variant of that kind; never a VUS, a carrier-only finding or a limited-review finding, and the page says the match is by class. Any other class name (an Alu insertion, "
               "promoter methylation, a deletion or amplification, anything structural or somatic), a frameshift named by its first changed residue only, a methylation or insertion "
               "name and a name that adds a genotype are never matched. A Predictive item is kept only when it names a therapy and CIViC's direction is Supports; its drug names, "
               "evidence level, disease and citation are kept, and its significance, rating and the evidence statement are not, and it is not used for a gene the "
               "pharmacogenomics module already covers (core/pgx_display_policy.py). Predisposing items are printed with CIViC's own evidence direction and significance as "
               "given, beside a variant a page already reports as pathogenic and, for a dbSNP-numbered variant, beside the person's own genotype in the file. A drug-response item is "
               "printed only as 'Cancer-treatment evidence from CIViC' (drug names, level, disease, citation) ending in a pointer to the guideline, for a variant the gene screen read, "
               "a class match or a genotype in the file, and on the emergency card at level A or B for a variant the gene screen read or a class match. CIViC's export has no field for the allele, so no page "
               "says whether a genotype includes it. Prognostic, Diagnostic, Functional and Oncogenic evidence, every phenotype and trial column and the evidence statements are "
               "never carried. Context only; never an input to a classification or a value."),
    ),
    "evidence_pack_rmc": DataAsset(
        name="Regional missense constraint (includes data from the gnomAD v2.1.1 release): amino-acid regions and counts (optional evidence pack)",
        path="reference/evidence_packs/rmc/ (gitignored, never tracked)",
        owner="The gnomAD project (Broad Institute) and the authors of the regional missense constraint analysis",
        licence="gnomAD v2.1.1 data under the gnomAD CC0 terms",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="Unrestricted under the gnomAD terms. Not redistributed here: the file is downloaded onto the user's machine by `setup.py --evidence-packs`, read in once, and not kept.",
        attribution='Attribution line: "includes data from the gnomAD v2.1.1 release"; cite Chao et al. 2024 (bioRxiv preprint, PMID 38645134, doi 10.1101/2024.04.11.588920).',
        share_alike=False,
        version="regional missense constraint, gnomAD v2.1.1 release (transcripts_with_rmc), last modified Tue, 31 Oct 2023 00:00:36 GMT; reviewed copy SHA-256 a2785f7873e8..., "
                "2,184,736 bytes",
        retrieval_date="2026-12-13",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Source (one GET): https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/regional_missense_constraint/gnomAD_v2.1.1_transcripts_with_rmc.tsv, a "
               "release file that does not change. Terms: the gnomAD CC0 terms, as approved by the owner for this pack. SCOPE: the Ensembl transcript, the amino-acid span "
               "(build-independent), the observed and expected missense counts, their ratio and the region's p-value are kept; the table's GRCh37 genomic coordinates, gene "
               "names and ids and its chi-square are dropped, and the table carries no splicing score. The table lists only transcripts in which regions of differing missense "
               "tolerance were found, so a transcript that is absent from it says nothing and no line is printed for it. A region is matched to a missense variant by the "
               "variant's amino-acid position on the same Ensembl transcript, and only when the region edges' residues agree with the program's own protein model for "
               "that transcript. Context only; never an input to a classification or a value."),
    ),
    "mavedb_scores": DataAsset(
        name="MaveDB experimental functional-assay scores for the genes the program reports on, CC0 and CC BY 4.0 score sets only (optional pack)",
        path="reference/mavedb/ (gitignored, never tracked)",
        owner="Each score set's own submitters (the investigators of the assay); distributed by MaveDB (Brotman Baty Institute, University of Washington, and the "
              "Walter and Eliza Hall Institute)",
        licence="PER SCORE SET, as MaveDB's record of each set states it: only sets under CC0 1.0 or CC BY 4.0 are kept; CC BY-SA 4.0, CC BY-NC-SA 4.0 and "
                "\"Other - See Data Usage Guidelines\" sets are skipped (license list read from MaveDB's API, 2026-12-13). MaveDB's own code is AGPL-3.0 and none of it "
                "is used.",
        commercial_use=CommercialUse.PERMITTED_WITH_ATTRIBUTION,
        redistribution="CC0 sets are unrestricted; CC BY 4.0 sets need credit, a link to the license and a note of changes. Not redistributed here anyway: the "
                       "table is built on the user's machine by `setup.py --mavedb`, and `reference/` is never tracked.",
        attribution="Cite MaveDB (Esposito D et al., Genome Biol 2019;20:223, PMID 31679514; Rubin AF et al., Genome Biol 2025;26:13, PMID 39838450) and each "
                    "score set's own publication, which the pack's record carries per set and the report prints beside each score with the set's URN and "
                    "license; the source line states what was changed (core/mave_scores.CHANGES).",
        share_alike=False,
        version="Fetched live from the MaveDB API (https://api.mavedb.org/api/v1) when installed; the pack's record lists every score set kept, its license "
                "as read on the day of the install, and its publication",
        retrieval_date="2026-12-13 (the license list and a sample of score sets, read while the pack was built); each install records its own date",
        disposition="FETCH_OR_USER_SUPPLIED",
        runtime_loaded=True,
        notes=("Optional pack (`python setup.py --mavedb`; not part of `--all`): without it no report page changes. A score is research evidence from a "
               "laboratory assay shown beside a variant the program already reports; it never makes or changes a call, a status, a headline or a value, and "
               "carries no dollar figure. Only rows MaveDB itself maps onto a MANE Select transcript (protein-level sets) or onto a GRCh38 single-nucleotide "
               "change (nucleotide-level sets) are kept; the MANE Select accessions come from the MANE v1.5 summary (row evidence_pack_mane, the same pinned "
               "file), of which only the reported genes' accessions are kept. Sets with a data-usage policy of their own, private or superseded sets, and "
               "drug-selection arms are left out. A set's license can change after publication, so each set's record is read again right before its "
               "scores are fetched and a set no longer CC0 or CC BY 4.0 is refused."),
    ),
    "expansionhunter": DataAsset(
        name="ExpansionHunter repeat catalog and binary",
        path="(not bundled)",
        owner="Illumina",
        licence="Apache-2.0 AT TAG v5.0.0; PolyForm Strict 1.0.0 on master",
        commercial_use=CommercialUse.PERMITTED,
        redistribution="Permitted under Apache-2.0 at the pinned tag. NOT "
                       "permitted for anything taken from master.",
        attribution="Apache-2.0 notice retention.",
        share_alike=False,
        version="v5.0.0 (newest tag; pin is load-bearing)",
        retrieval_date="2026-09-13",
        disposition="PIN_TAG_ONLY",
        runtime_loaded=False,
        notes=("The version IS the license here. Illumina relicensed master "
               "to PolyForm Strict 1.0.0, which permits noncommercial "
               "purposes only and forbids sublicensing. An unpinned "
               "dependency that silently upgrades past v5.0.0 would move "
               "this build from permitted to forbidden without any code "
               "change."),
    ),
}


def usable(asset_key: str, *, commercial: bool = True) -> tuple[bool, str]:
    """Whether `asset_key` may be used, and why not when it may not."""
    a = ASSETS.get(asset_key)
    if a is None:
        return False, f"LICENSE_UNREVIEWED: no registry entry for {asset_key!r}"
    if a.usable_in(commercial=commercial):
        return True, ""
    return False, (
        f"LICENSE_DISABLED: {a.name} is licensed {a.licence}, and commercial "
        f"use is {a.commercial_use.value}. Disposition: {a.disposition}.")


def unreviewed() -> list[str]:
    """Assets nobody has checked. Should be empty before a release."""
    return sorted(k for k, a in ASSETS.items()
                  if a.commercial_use is CommercialUse.UNREVIEWED)
