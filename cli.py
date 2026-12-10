# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Command-line interface for the DNA analysis pipeline.

Layer: entry point. This module holds the argparse parser (``build_parser``),
so it can be tested on its own, and ``main``, the target of the
``dna-analyze`` console script declared in ``pyproject.toml``.

``main`` hands ``argv`` to ``analyze.main()``, which parses it with
``build_parser``, checks the optional input files and calls
``pipeline.run_pipeline``. The run loop and its stages live in ``pipeline/``
(``ARCHITECTURE.md`` section 1 traces a run). The import graph stays one-way
(``cli`` → ``analyze``, never the reverse), and ``python analyze.py …`` runs
the same path.
"""

from __future__ import annotations

import argparse
from collections.abc import Callable, Sequence

from core.privacy_mode import PERSONAL_DEFAULT_MODEL

# Importing ``analyze`` at function scope (inside ``main``) avoids paying the
# multi-second import cost when the parser is constructed for ``--help`` or for
# unit tests that only want to inspect the flags.

#: The local model a run asks for when `--model` is not given: the personal-mode default (`core/privacy_mode.py`, chosen on
#: the measured comparison in `docs/evidence/LOCAL-MODEL-BOARD.md`). One constant, so a bare run, the chat and the web page
#: name the same model, and `--help` and the documents state it (`tests/structure/test_docs_flags_and_defaults.py`). Until
#: 2026-11-25 this was a literal of its own (`qwen3:14b`, which the comparison never measured and this machine does not
#: have), so a bare run stopped at its first stage (ledger E-401).
DEFAULT_OLLAMA_MODEL = PERSONAL_DEFAULT_MODEL


def resolve_ai(args: argparse.Namespace) -> argparse.Namespace:
    """The local AI is opt-in (ledger E-985; the author, 12-09): it runs only when `--ai` or an explicit `--model NAME` is given.

    Sets `args.no_ai` (which every stage reads) and fills `args.model` with the default when none was named. `--no-ai` is still
    accepted: on a default run it changes nothing, and with `--ai` or `--model` it keeps the AI off, as it always did."""
    if not hasattr(args, "ai"):
        return args
    asked = bool(args.ai) or args.model is not None
    args.no_ai = bool(args.no_ai) or not asked
    if args.model is None:
        args.model = DEFAULT_OLLAMA_MODEL
    return args


class _Parser(argparse.ArgumentParser):
    """The pipeline's parser: every parse resolves the AI opt-in (`resolve_ai`), so `args.no_ai` is right wherever the parser is used."""

    def parse_known_args(  # type: ignore[override]
        self, args: Sequence[str] | None = None, namespace: argparse.Namespace | None = None
    ) -> tuple[argparse.Namespace, list[str]]:
        ns, rest = super().parse_known_args(args, namespace)
        return resolve_ai(ns), rest



def _bounded_age(v: str) -> int:
    """An age in whole years, 0-120; anything else is an argument error."""
    import argparse
    try:
        n = int(v)
    except (TypeError, ValueError):
        raise argparse.ArgumentTypeError(f"--age must be a whole number, got {v!r}")
    if not 0 <= n <= 120:
        raise argparse.ArgumentTypeError(f"--age must be between 0 and 120, got {n}")
    return n

def _bounded_body_size(flag: str, lo: float, hi: float) -> Callable[[str], float]:
    """An argparse type for a typed body measurement: a finite number in [lo, hi], else an argument error."""
    import argparse
    import math

    def parse(v: str) -> float:
        try:
            x = float(v)
        except (TypeError, ValueError):
            raise argparse.ArgumentTypeError(f"{flag} must be a number, got {v!r}")
        if not math.isfinite(x) or not lo <= x <= hi:
            raise argparse.ArgumentTypeError(f"{flag} must be between {lo:g} and {hi:g}, got {v}")
        return x
    return parse


def build_parser() -> argparse.ArgumentParser:
    """Construct the full argparse parser for the DNA analysis CLI.

    Returns a configured ``ArgumentParser`` ready for ``parse_args()`` — but
    deliberately does **not** call it. This lets tests assert on flag
    definitions, build help text, and inspect defaults without invoking the
    pipeline.

    The options are added by the ``_add_*`` helpers below, in the order ``--help``
    lists them. Each adds one contiguous run of options straight onto the parser
    (there are no argument groups), so the order of the calls is the order of
    ``parser._actions``, which the local web form (``tools/run/web.py``) follows.
    """
    parser = _Parser(
        prog="dna-analyze",
        description=(
            "Local, privacy-first DNA analysis tool — v2.0\n"
            "For Research Use Only — Not for Clinical Decision-Making\n"
            "Research-grade software, not clinically validated. Nothing here is medical advice: take any\n"
            "result to a practicing physician or a certified genetic counselor or clinical geneticist before\n"
            "acting on it. Provided as is and used at your own risk; the author accepts no liability for\n"
            "decisions made from these results (see LICENSE Sections 18–19).\n\n"
            "Reads a raw chip DNA file (23andMe / AncestryDNA / TellmeGen etc.),\n"
            "produces a comprehensive HTML report including curated variants,\n"
            "polygenic risk scores, CPIC pharmacogenomic phenotypes, compound\n"
            "heterozygosity, carrier status, trait predictions, ancestry, and\n"
            "optional local-AI interpretation (off unless you pass --ai or --model)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=(
            "Examples:\n"
            "  dna-analyze ~/Downloads/genome.csv\n"
            "  dna-analyze genome.txt --impute               # imputes via Beagle\n"
            "  dna-analyze genome.txt --pdf                  # also emit PDF\n"
            "  dna-analyze genome.txt --report-mode summary  # a short report: findings, coverage, what to do\n"
            "  dna-analyze genome.txt --bloodwork labs.json  # compare labs vs predictions\n"
            "  dna-analyze genome.txt --fhir                 # write an HL7 FHIR R4 bundle\n"
            "  dna-analyze genome.txt --carrier-report\n"
            "  dna-analyze genome.txt --ai                   # also write the local-AI interpretation\n"
            "  dna-analyze genome.txt --ai --chat\n"
            "  dna-analyze genome.txt --compare prev_results.json\n\n"
            "First-time setup (downloads ~3 GB once):\n"
            "  python setup.py --all\n"
        ),
    )

    # ── Positional / core ────────────────────────────────────────────────
    _add_main_inputs(parser)
    _add_companion_inputs(parser)
    _add_callset_scope(parser)
    _add_output_and_model(parser)

    # ── v3 / pipeline-stage flags ─────────────────────────────────────────
    _add_pipeline_stages(parser)
    _add_personal_facts(parser)
    _add_drug_plans(parser)
    _add_module_ai_and_genome_comparison(parser)

    # ── v5 flags ──────────────────────────────────────────────────────────
    _add_narrative_card_and_retry(parser)

    # ── v6 flags ──────────────────────────────────────────────────────────
    _add_labs_and_fhir(parser)

    # ── Phase-3 / WGS flags ───────────────────────────────────────────────
    _add_build_seed_and_licensing(parser)

    return parser


def _add_main_inputs(parser: argparse.ArgumentParser) -> None:
    """Add the DNA file, the BAM/CRAM read evidence beside it, and the FASTQ-only options."""
    parser.add_argument(
        "dna_file",
        nargs="?",
        default=None,
        help=("Path to your raw DNA file — a consumer chip export (CSV/TXT from "
              "23andMe, AncestryDNA, TellmeGen, …) OR a whole-genome/exome VCF "
              "(.vcf / .vcf.gz) OR reads: an R1 FASTQ (.fq.gz), or an indexed "
              "BAM/CRAM alone, from which variants are called first (hours for "
              "a whole genome; --genes-only takes minutes). Optional when "
              "--retry-failed is used."),
    )
    parser.add_argument(
        "--bam",
        default=None,
        help=("Path to an aligned BAM/CRAM of the same sample, alongside the "
              "VCF (to run from an alignment alone, give it as the main input "
              "instead). The VCF supplies variant calls; the "
              "BAM supplies read-level evidence — depth, allele balance and "
              "mapping quality — for analyses a VCF cannot support: copy "
              "number, short tandem repeats, HLA typing, mitochondrial "
              "heteroplasmy. Must be indexed (.bai/.crai) and built on the "
              "same reference as the VCF. Only the loci in question are read, "
              "so a 100 GB file is queried in seconds, not streamed."),
    )
    parser.add_argument("--fastq-r2", default=None, metavar="FQ", help="The R2 file when the main input is an R1 FASTQ (.fq.gz) and its name does not follow .1./.2. or _R1/_R2.")
    parser.add_argument("--work-dir", default=None, metavar="DIR", help="Where a run from reads writes (FASTQ alignment and calling, or calling from an alignment given as the main input; default ~/fastq-work.nosync/<sample>; never a cloud-synced folder).")
    parser.add_argument("--genes-only", action="store_true", help="A run from reads only (FASTQ, or an alignment as the main input): call variants over the screened gene spans (minutes) instead of the whole genome (hours).")
    parser.add_argument("--threads", type=int, default=None, help="A run from reads only: threads for alignment and calling (default: all but one core).")
    parser.add_argument("--sample-name", default=None, help="A run from reads only: the sample name of the read group and the called variant file, and of the work folder (default: from the file name).")


def _add_companion_inputs(parser: argparse.ArgumentParser) -> None:
    """Add the optional companion inputs: CNV, SV and SMN calls, HLA typing, ancestry, copy number, a CRAM's FASTA."""
    parser.add_argument(
        "--cnv-vcf", default=None, metavar="VCF",
        help=("The provider's copy-number (CNV) call file for the same sample. Optional: when omitted, a `<prefix>.cnv.vcf.gz` next to the main VCF is used if present. "
              "Read by the gene-detection screen to say whether a deletion or duplication of a gene's coding exons was called."),
    )
    parser.add_argument(
        "--sv-vcf", default=None, metavar="VCF",
        help=("The provider's structural-variant (SV) call file for the same sample (deletions, duplications, inversions, breakends). Optional: a `<prefix>.sv.vcf.gz` "
              "next to the main VCF is used if present."),
    )
    parser.add_argument(
        "--hla-typing", default=None, metavar="JSON",
        help=("A clinical or sequence-based HLA typing result for the same person, as JSON: "
              '{"alleles": ["B*57:01", "B*07:02"], "method": "direct", "resolution": "two_field", "source": "lab and accession"}. '
              "Optional. A typing that says \"method\": \"direct\" answers each HLA allele it lists both copies of, present or absent, in the HLA section, "
              "the emergency card and the drug-hypersensitivity economics, as well as the allergy section; an \"imputed\" typing reaches the allergy section only, labeled. "
              "Without it the allergy section says HLA-associated drug hypersensitivity cannot be assessed from a variant file; tag SNPs are never accepted as a substitute there."),
    )
    parser.add_argument(
        "--ancestry", default=None, metavar="GROUPS",
        help=("Your self-reported ancestry group(s), comma-separated (for example \"European\"). Optional. The allergy section uses it only to say whether each "
              "association was studied in your ancestry group; it is never inferred from the genome for that purpose, and it changes no reading."),
    )
    parser.add_argument(
        "--copy-number", default=None, metavar="JSON",
        help=("A validated copy-number result, as JSON: "
              '{"TPSAB1": {"copies": 4, "method": "ddPCR", "validated": true, "source": "lab and accession"}}. '
              "Optional. Hereditary alpha-tryptasemia cannot be read from a SNP and short-variant file."),
    )
    parser.add_argument(
        "--smn-calls", default=None, metavar="FILE",
        help=("The provider's DRAGEN SMN caller output for the same sample (`<prefix>.smn.tsv`, or `<prefix>.targeted.json` from DRAGEN 4.2 on). Optional: when omitted, "
              "either file next to the main VCF is used if present. Its SMN1 copy number decides whether a child's single SMN1 point-mutation allele is priced "
              "as deletion/point-mutation SMA."),
    )
    parser.add_argument(
        "--reference",
        default=None,
        help=("Reference FASTA matching --bam. Required only for CRAM, which "
              "is reference-compressed and cannot be decoded without the exact "
              "FASTA it was written against."),
    )


def _add_callset_scope(parser: argparse.ArgumentParser) -> None:
    """Add what the variant file vouches for: its callable regions, the one sample to read, and the assay's scope."""
    parser.add_argument(
        "--callable-regions",
        default=None,
        metavar="BED",
        help=("Optional BED of regions the CALLSET PRODUCER vouches for. Use "
              "with a variant-only VCF -- a benchmark truth set, an exome or "
              "filtered callset -- which carries no reference blocks, so an "
              "absent row is otherwise not evidence of anything. Inside these "
              "regions an absent variant is read as homozygous reference; "
              "outside them the locus is reported as outside the region "
              "definition, NOT as reference. Omit it and behavior is "
              "unchanged."),
    )
    parser.add_argument(
        "--callable-regions-assembly",
        default=None,
        help=("Assembly the BED is built on. Checked against the detected "
              "build and refused on mismatch: interval arithmetic cannot "
              "detect a GRCh37 mask applied to GRCh38 coordinates."),
    )
    parser.add_argument(
        "--callable-regions-source",
        default="",
        help="Provenance label for the region file, recorded in the report.",
    )
    parser.add_argument(
        "--callable-regions-vouch-indels",
        action="store_true",
        help=("Treat an absent INDEL inside the regions as homozygous "
              "reference too. Off by default, because most region files "
              "(capture targets, depth masks) say nothing about indel "
              "detectability. Set this only when the publisher states that "
              "ANY small variant not called inside the region is absent -- "
              "which is what a small-variant benchmark truth region asserts."),
    )
    parser.add_argument(
        "--sample",
        default=None,
        metavar="NAME",
        help=("For a multi-sample VCF: the ONE sample to analyze. A "
              "multi-sample file without it is refused (it used to analyze "
              "the first sample silently). A one-sample copy is written "
              "beside --output, never beside the input."),
    )
    parser.add_argument(
        "--assay-scope",
        default="UNKNOWN",
        choices=("WGS", "WES", "PANEL", "VCF_EXCERPT", "ARRAY", "UNKNOWN"),
        help=("What the VCF covers, declared by whoever produced it. ARRAY "
              "says the VCF holds a genotyping array's genotypes (a chip "
              "exported as VCF), so it is read as a chip, not as sequence. "
              "Default UNKNOWN, which is stated in the report: an absent "
              "variant is not read as an absent finding outside regions the "
              "file vouches for."),
    )


def _add_output_and_model(parser: argparse.ArgumentParser) -> None:
    """Add the report path, the switches that turn the local AI on (and the old one that turned it off), and the local AI model."""
    parser.add_argument(
        "--output",
        default=None,
        help="Output HTML path (default: report.html in project directory)",
    )
    parser.add_argument(
        "--ai",
        action="store_true",
        help=("Turn on the local AI interpretation (Tier 2, through Ollama on this machine). It is off by default: a run "
              "without --ai or --model makes no AI call and needs no model. The AI text is unverified and may contradict "
              "the report's findings; never use it for medical decisions."),
    )
    parser.add_argument(
        "--no-ai",
        action="store_true",
        help=("Kept so existing commands still work: the AI is already off by default. With --ai or --model it keeps "
              "the AI off."),
    )
    parser.add_argument(
        "--model",
        default=None,
        help=(f"Local Ollama model that writes the plain-language text; naming one also turns the AI on, like --ai "
              f"(default: {DEFAULT_OLLAMA_MODEL}, the personal default, which --ai uses; docs/evidence/LOCAL-MODEL-BOARD.md "
              "compares the models installed here). The model must already be installed on this machine (ollama pull "
              "NAME): a run stops before it reads your file when it is not, and a cloud model is refused. A run "
              "without --ai or --model needs no model."),
    )
    from core.report_modes import DEFAULT_MODE, MODES
    parser.add_argument(
        "--report-mode",
        choices=MODES,
        default=DEFAULT_MODE,
        help=("How much of the main report to write: summary (a few pages: the findings, the coverage, what to do), professional "
              "(clinical evidence, pharmacogenomics, economic decision pathways, references) or comprehensive (every section; the "
              f"default). One run writes one report.html; the other pages are unchanged. Default: {DEFAULT_MODE}."),
    )


def _add_pipeline_stages(parser: argparse.ArgumentParser) -> None:
    """Add the optional stages: imputation, PDF, medication review, carrier report, chat, run comparison."""
    parser.add_argument(
        "--impute",
        action="store_true",
        help=("Run Beagle 5.4 imputation against the 1000 Genomes Phase 3 panel "
              "before analysis. Requires `python setup.py --beagle` once. "
              "Adds ~30-90 min on first run; subsequent runs use cache."),
    )
    parser.add_argument(
        "--impute-min-r2",
        type=float, default=0.3,
        help="Minimum DR2 (R²) to keep an imputed variant (default 0.3).",
    )
    parser.add_argument(
        "--pdf",
        action="store_true",
        help="Also emit a paginated PDF report (uses Playwright or weasyprint).",
    )
    parser.add_argument(
        "--pdf-desktop",
        action="store_true",
        help="Like --pdf but also copies the PDF to ~/Desktop.",
    )
    parser.add_argument(
        "--medications",
        default=None,
        help=("Comma-separated list of medication names (brand or generic) to "
              "cross-reference against your PGx phenotypes. Adds a focused "
              "Medication Review section."),
    )
    parser.add_argument(
        "--carrier-report",
        action="store_true",
        help=("Generate a standalone Carrier Status / Family Planning HTML "
              "document organized by severity, alongside the main report."),
    )
    parser.add_argument(
        "--chat",
        action="store_true",
        help=("After analysis completes, drop into an interactive Q&A REPL "
              "backed by local Ollama with your full genetic context loaded."),
    )
    parser.add_argument(
        "--compare",
        default=None,
        help=("Path to a previous tier1_results.json. Prints a structured "
              "changelog of what changed between runs."),
    )


def _add_personal_facts(parser: argparse.ArgumentParser) -> None:
    """Add what the person states: latitude, age, weight, height, sex, and where a stated sex or age comes from."""
    parser.add_argument(
        "--latitude",
        type=float,
        default=40.0,
        help=("Your approximate latitude in degrees (e.g. 43 for Michigan, 51 "
              "for London). Tunes the Environmental Optimization section's "
              "vitamin-D seasonality. Default 40.0 (temperate N hemisphere)."),
    )
    parser.add_argument(
        "--age",
        # BOUNDED (audit round 7, A9): an unbounded int priced any value,
        # and the economics read it as an observed age.
        type=_bounded_age,
        default=None,
        help=("Your age in years. Highlights the current decade in the "
              "Life-Stage Playbook. If omitted, age is taken from --bloodwork "
              "labs if present; otherwise all decades are shown un-highlighted."),
    )
    parser.add_argument(
        "--weight-kg",
        type=_bounded_body_size("--weight-kg", 20.0, 400.0),
        default=None,
        metavar="KG",
        help=("Your weight in kilograms. With --height-cm it gives your BMI, which sets the vitamin D dose when a measured 25(OH)D "
              "in --bloodwork is low (the dose is computed from your level and BMI instead of a fixed range). Used for nothing else; "
              "the value is never printed in the run log."),
    )
    parser.add_argument(
        "--height-cm",
        type=_bounded_body_size("--height-cm", 100.0, 250.0),
        default=None,
        metavar="CM",
        help="Your height in centimeters. Used with --weight-kg to compute BMI (see --weight-kg).",
    )
    parser.add_argument(
        "--sex",
        choices=("male", "female"),
        default=None,
        help=("Your sex. Used only when the input carries no sex-chromosome "
              "data (an autosomal-only callset); a sex measured from the DNA "
              "always wins, and a conflict is logged."),
    )
    parser.add_argument(
        "--sex-source",
        default=None,
        metavar="URL",
        help=("Where --sex comes from, when it is a public sample's published "
              "metadata (e.g. its PGP-HMS profile page). A URL on an approved "
              "public source makes --sex VERIFIED PUBLIC METADATA, which "
              "precedes genomic inference; without one, --sex only fills a "
              "gap the DNA leaves and is labeled unverified."),
    )
    parser.add_argument(
        "--age-source",
        default=None,
        metavar="TEXT",
        help=("Declares --age a STATED ASSUMPTION rather than your age, and "
              "says why (e.g. 'demonstration age; the public profile gives "
              "only an age bracket'). The economics still run at that age, "
              "but every age-dependent value is labeled as resting on an "
              "assumed age and is research, never evidence-supported. "
              "Without it, --age is your self-reported age."),
    )


def _add_drug_plans(parser: argparse.ArgumentParser) -> None:
    """Add the drugs about to start and those already taken, which set when a drug decision is valued."""
    parser.add_argument(
        "--planned-drugs",
        default=None,
        metavar="NAMES",
        help=("Comma-separated drugs you are about to start, or a planned "
              "general anesthetic (e.g. 'clopidogrel,general anesthesia'). "
              "Where the evidence values the genotype at the start of a drug, "
              "that decision is valued as happening now."),
    )
    parser.add_argument(
        "--current-drugs",
        default=None,
        metavar="NAMES",
        help=("Comma-separated drugs you already take. The genotype's value "
              "for a drug comes when it is started, so for a drug already "
              "taken the value now is reported as not calculated."),
    )
    parser.add_argument(
        "--already-known",
        default=None,
        metavar="GENES",
        help=("Comma-separated genes (or a name such as Lynch, HBOC, FH or hemochromatosis) for findings you already know about, "
              "from earlier clinical testing. The genome adds nothing to knowing them, so its share of those findings' value is "
              "reported as zero; the value of acting on them is unchanged. Names that match no finding are listed as unmatched."),
    )


def _add_module_ai_and_genome_comparison(parser: argparse.ArgumentParser) -> None:
    """Add the per-module AI switch and the second-genome comparison page."""
    parser.add_argument(
        "--no-module-ai",
        action="store_true",
        help=("Skip the per-module AI interpretation pass ('AI on all tiers'). "
              "The executive summary and cross-category synthesis still run. "
              "Use for a faster run — each module interpretation is a separate "
              "local LLM call."),
    )
    parser.add_argument(
        "--compare-genome",
        default=None,
        metavar="PATH",
        help=("Path to a SECOND person's raw DNA file. Writes a standalone "
              "genome_comparison.html with a KING-robust relationship estimate "
              "(kinship + IBS0), genotype concordance, and shared recessive "
              "carrier risk for a couple. The second genome is never written "
              "to the repo and never committed."),
    )


def _add_narrative_card_and_retry(parser: argparse.ArgumentParser) -> None:
    """Add the narrative report, the emergency card (on by default) and the AI retry for failed categories."""
    parser.add_argument(
        "--narrative",
        action="store_true",
        help=("After analysis, send a comprehensive summary to local Ollama to "
              "generate a warmly-written 'genetic counselor explaining results' "
              "narrative_report.html. Requires Ollama running."),
    )
    # Opt-OUT, not opt-in. Every other companion page (supplements, exercise,
    # nutrition, economic analysis, longevity, master plan) is written on every
    # run; the emergency card was the only one gated behind a flag, so a normal
    # run produced no card and it looked like the feature had been dropped.
    parser.add_argument(
        "--emergency-card",
        action="store_true",
        default=True,
        help=("Write the one-page emergency_card.html — clinically actionable "
              "findings only (drug hypersensitivities, clotting disorders, PGx "
              "extremes) for emergency clinicians. On by default."),
    )
    parser.add_argument(
        "--no-emergency-card",
        dest="emergency_card",
        action="store_false",
        help="Skip the emergency card.",
    )
    parser.add_argument(
        "--retry-failed",
        action="store_true",
        help=("Re-run AI only for categories listed in failed_categories.json "
              "(written automatically when an earlier run hit Ollama timeouts) "
              "and patch the fresh interpretations into the existing report.html "
              "without regenerating the rest. dna_file is not required when "
              "this flag is used."),
    )


def _add_labs_and_fhir(parser: argparse.ArgumentParser) -> None:
    """Add the measured labs to compare with the predictions, and the FHIR export."""
    parser.add_argument(
        "--bloodwork",
        default=None,
        help=("Path to a JSON file of measured lab values (LDL, testosterone, "
              "vitamin D, CRP, glucose, ferritin, etc.). Generates a "
              "bloodwork.html comparing genetic predictions to actual labs. "
              "Optional: a \"history\" list of dated entries (the latest is the "
              "current panel), and \"d3_dose_iu_per_day\" (the daily vitamin D "
              "dose in IU you take, per entry or once at the top level), which "
              "lets the supplement section anchor its vitamin D dose on it and "
              "estimate your own response from two or more dated results."),
    )
    parser.add_argument(
        "--fhir",
        action="store_true",
        help=("Write the clinically actionable finding types (PGx, carrier, HLA, "
              "APOE) as an HL7 FHIR R4 Bundle JSON file (fhir_bundle.json) for a "
              "counselor or physician to review. It declares no implementation-guide "
              "profile, is not a certified clinical record, and has not been tried "
              "in a receiving system."),
    )


def _add_build_seed_and_licensing(parser: argparse.ArgumentParser) -> None:
    """Add the reference-build override, the analysis seed, and the two data-license switches."""
    parser.add_argument(
        "--assume-build",
        choices=["grch37", "grch38"],
        default=None,
        help=("Force the reference build instead of auto-detecting it. Useful "
              "for whole-genome VCFs whose variants lack rsIDs (e.g. GIAB "
              "benchmark callsets), where probe-based detection cannot resolve "
              "the build. Takes precedence over auto-detection."),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help=("Seed for the probabilistic analysis. Defaults to "
              "econ.params.DEFAULT_SEED, which is why the committed sample is "
              "byte-identical between runs: a demo that changed every time it "
              "was regenerated could not be diffed. Determinism is not "
              "certainty — the PSA still varies 61 parameters per draw; the "
              "seed fixes which draws are taken. Pass a different value to "
              "confirm the result is not an artifact of this one."),
    )
    parser.add_argument(
        "--licensed-sources", choices=("on", "off"), default=None,
        help=("on: PERSONAL, NON-COMMERCIAL use of this report only. Turns on the data whose licenses forbid commercial use or sale (the drug-gene guideline database behind the "
              "Top Drugs screen, ClinPGx annotations): they are shown, and the report says so and must not be shared or sold. off (the default): those sources are withheld "
              "and the report says which. Overrides GENOMELENS_BUILD."),
    )
    parser.add_argument(
        "--commercial-safe",
        action="store_true",
        help=("Restrict the Phase-3 novel-variant predictors to commercially "
              "licensed sources only (AlphaMissense + gnomAD). Disables REVEL, "
              "SpliceAI, and CADD, which are licensed for non-commercial use. "
              "Also tags the report footer accordingly."),
    )


def main(argv: Sequence[str] | None = None) -> int:
    """Console-script entry point declared in pyproject.toml: hands ``argv`` to
    ``analyze.main()``, which parses it and runs ``pipeline.run_pipeline``."""
    import analyze  # local import — see module docstring
    analyze.main(argv=argv)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
