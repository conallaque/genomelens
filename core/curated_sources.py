# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Discover every curated variant this repository can turn into a finding.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

THE INVARIANT THIS EXISTS TO ENFORCE:

    if a curated variant is production-reachable, it is identity-auditable.

It was violated in a way no amount of care would have caught by reading code.
All seven of the highest-risk curated rows are absent from
`core.snp_registry.SNPS`, so `risk/carrier.py`'s `audit_against_registry`
filed every one under `registry_missing` and never checked them -- while
`core/genome_input.py` still handed them coordinates via
`_carrier_position_map()`. Reachable by the back-fill, invisible to the audit.
A hand-maintained list of "tables to check" has exactly that failure mode: the
table that most needs checking is the one nobody remembered to add.

So discovery is STRUCTURAL. It walks the packages, finds anything that carries
rsIDs -- at any nesting depth, whether dicts or dataclasses -- and reports it.
A newly added curated table is therefore covered the moment it exists, and the
only way to exclude one is to declare it exempt with a written reason.

Two shapes had to be learned the hard way, and both are why a shallow scan is
not enough:
  * `pgx.hla.HLA_TAGS` nests its rsIDs under a per-allele `tags` sub-list, so a
    top-level key check misses the table that has a confirmed dead tag in it.
  * `core.cftr_panel.CFTR_PANEL` is a tuple of dataclasses with `.rsid`
    attributes rather than dicts.
"""
from __future__ import annotations

import importlib
import inspect
import pkgutil
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# Packages that can contain curated variant definitions. `core` and `econ` are
# included deliberately: identity leaks are not confined to the obvious places.
SEARCH_PACKAGES = ("risk", "pgx", "wellness", "ancestry", "core", "econ")

MAX_DEPTH = 4


@dataclass
class CuratedSource:
    """One curated table, and what it is allowed to say."""

    locator: str                      # "module.NAME" or "data/file.tsv"
    kind: str                         # python_table | data_file
    n_variants: int
    rsids: tuple[str, ...] = field(default_factory=tuple)
    finding_class: str = "UNKNOWN"
    """PATHOGENIC | CARRIER | PGX | REPRODUCTIVE | HIGH_RISK | RISK_SCORE |
    TRAIT_ONLY | ANCESTRY | REFERENCE_ONLY"""
    identity_gate: str = "NONE"
    """Which validator covers it, or NONE."""
    exempt_reason: str = ""

    @property
    def is_clinically_consequential(self) -> bool:
        return self.finding_class in ("PATHOGENIC", "CARRIER", "PGX",
                                      "REPRODUCTIVE", "HIGH_RISK")

    @property
    def covered(self) -> bool:
        return bool(self.exempt_reason) or self.identity_gate != "NONE"


def _harvest_rsids(obj, depth: int = 0, seen: set[int] | None = None) -> list[str]:
    """Every rsID reachable inside a structure, at any depth.

    Handles dicts keyed by rsID, dicts with an `rsid` field, lists of either,
    nested sub-lists (the HLA shape), and dataclass instances with an `rsid`
    attribute (the CFTR panel shape).
    """
    if depth > MAX_DEPTH:
        return []
    seen = seen if seen is not None else set()
    if id(obj) in seen:
        return []
    out: list[str] = []
    if isinstance(obj, str):
        return [obj] if obj.startswith("rs") and obj[2:3].isdigit() else []
    if isinstance(obj, dict):
        seen.add(id(obj))
        for k, v in obj.items():
            if isinstance(k, str) and k.startswith("rs") and k[2:3].isdigit():
                out.append(k)
            out.extend(_harvest_rsids(v, depth + 1, seen))
        return out
    if isinstance(obj, (list, tuple, set)):
        seen.add(id(obj))
        for v in obj:
            out.extend(_harvest_rsids(v, depth + 1, seen))
        return out
    # dataclass or plain object exposing .rsid
    rs = getattr(obj, "rsid", None)
    if isinstance(rs, str) and rs.startswith("rs"):
        out.append(rs)
    return out


def discover_python_tables(min_variants: int = 3) -> list[CuratedSource]:
    """Module-level curated tables, found structurally rather than listed."""
    import warnings
    warnings.filterwarnings("ignore")
    out: list[CuratedSource] = []
    for pkg_name in SEARCH_PACKAGES:
        try:
            pkg = importlib.import_module(pkg_name)
        except ImportError:
            continue
        module_names = [pkg_name]
        if hasattr(pkg, "__path__"):
            module_names += [f"{pkg_name}.{m.name}"
                             for m in pkgutil.iter_modules(pkg.__path__)]
        for mod_name in module_names:
            try:
                mod = importlib.import_module(mod_name)
            except ImportError:
                continue
            for name, obj in list(vars(mod).items()):
                if name.startswith("_") or not name[:1].isupper():
                    continue
                if inspect.ismodule(obj) or inspect.isroutine(obj) or inspect.isclass(obj):
                    continue
                if not isinstance(obj, (dict, list, tuple, set)):
                    continue
                rsids = sorted(set(_harvest_rsids(obj)))
                if len(rsids) >= min_variants:
                    out.append(CuratedSource(
                        locator=f"{mod_name}.{name}", kind="python_table",
                        n_variants=len(rsids), rsids=tuple(rsids)))
    # one entry per locator, largest first
    best: dict[str, CuratedSource] = {}
    for s in out:
        if s.locator not in best or s.n_variants > best[s.locator].n_variants:
            best[s.locator] = s
    return sorted(best.values(), key=lambda s: -s.n_variants)


def discover_data_files() -> list[CuratedSource]:
    """Curated variant definitions that live in data files, not code.

    `data/snp_database.json` is the largest curated table in the repository
    and the one that feeds the hereditary-condition dosage path, so a
    discovery limited to Python objects would miss the highest-volume source.
    """
    import csv
    import json
    out: list[CuratedSource] = []
    j = ROOT / "data" / "snp_database.json"
    if j.exists():
        d = json.loads(j.read_text())
        rs = sorted(k for k in d if isinstance(k, str) and k.startswith("rs"))
        out.append(CuratedSource("data/snp_database.json", "data_file",
                                 len(rs), tuple(rs)))
    for rel in ("data/carrier_coordinates.tsv", "data/pgx_plus_strand_ref.tsv",
                "data/hla_tag_plus_strand_ref.tsv",
                "data/key_variant_positions.tsv"):
        p = ROOT / rel
        if not p.exists():
            continue
        rs = []
        with open(p, newline="") as f:
            for row in csv.reader(f, delimiter="\t"):
                if row and row[0].startswith("rs") and row[0][2:3].isdigit():
                    rs.append(row[0])
        if rs:
            out.append(CuratedSource(rel, "data_file", len(set(rs)),
                                     tuple(sorted(set(rs)))))
    return out


def discover_all() -> list[CuratedSource]:
    return discover_python_tables() + discover_data_files()


# ── what each source is allowed to say, and what guards it today ────────────
#
# finding_class cannot be derived structurally -- only a human knows whether a
# table drives a carrier verdict or a coffee-metabolism paragraph. So it is
# DECLARED here, and anything undeclared is reported UNKNOWN and treated as a
# failure by the enumeration test. That is deliberate: the cost of adding a
# table is one line here, and the cost of forgetting is a red test rather than
# a silent bypass.
#
# identity_gate names the validator that actually covers the source. "A
# function called audit_X exists" is not coverage: `audit_against_registry`
# runs on CARRIER_VARIANTS but skips every rsID absent from
# core.snp_registry.SNPS, which is precisely where all seven highest-risk rows
# live. Such cases are recorded PARTIAL, not COVERED.
DECLARED: dict[str, tuple[str, str, str]] = {
    # locator: (finding_class, identity_gate, exempt_reason)
    "core.cftr_panel.CFTR_PANEL":
        ("CARRIER", "core.cftr_panel.validate_panel", ""),
    "risk.carrier.CARRIER_VARIANTS":
        ("CARRIER", "PARTIAL:risk.carrier.audit_against_registry", ""),
    # The same list object: defined in core/carrier_variants.py since 2026-11-15 (so `core` can read it without
    # importing `risk`) and re-exported by risk.carrier. Discovery finds it under both names, so both carry the same
    # declaration and the same PARTIAL gate.
    "core.carrier_variants.CARRIER_VARIANTS":
        ("CARRIER", "PARTIAL:risk.carrier.audit_against_registry", ""),
    # The clinical-state layer over CARRIER_VARIANTS. It curates no new
    # variants: every entry re-declares a row already counted under
    # CARRIER_VARIANTS, adding inheritance mode, penetrance, significance and
    # a per-variant identity status taken from the reconciliation ledger. It
    # is the layer that GATES identity rather than a source that bypasses one,
    # which is why the gate names its own field.
    "risk.carrier_clinical.BIOLOGICAL_VARIANTS":
        ("CARRIER", "risk.carrier_clinical.audit_identity_declarations",
         ""),
    # NOT A VARIANT PANEL. Nine hand-adjudication notes keyed by rsID,
    # relocated from `tools/build_allele_reconciliation.py` so that `core`
    # stops importing from `tools`. Each value is a (population, argument)
    # pair used to TRIAGE a variant another table curates; it introduces no
    # variant, asserts no genotype and makes no clinical claim. Discovered
    # here because the scan is structural and finds anything carrying
    # rsIDs, which is the mechanism working -- it caught this table the
    # moment it was added.
    "core.curated_identity.ADJUDICATED":
        ("REFERENCE_ONLY", "", "nine adjudication notes keyed by rsID; "
                        "triage evidence about variants curated elsewhere, "
                        "introducing no variant and making no clinical "
                        "claim of its own"),
    "risk.carrier_clinical.RSID_TO_CANONICAL":
        ("REFERENCE_ONLY", "", "an rsID -> canonical-id index over "
                        "BIOLOGICAL_VARIANTS; introduces no variant and "
                        "makes no clinical claim of its own"),
    #
    # THE GATE EXISTED AND WAS UNDECLARED. `analyze.curated_row_is_orientable`
    # runs inside `tier1_lookup` on every curated row, refuses any whose
    # stored risk allele equals the GRCh38 reference base, and a traced
    # `analyze.py` run executes both. It was absent from this table, so the
    # stop-condition test counted 610 variants as ungated when they were
    # gated by code nobody had written down.
    #
    # Recorded honestly: it currently refuses NOTHING. Its docstring names
    # four rows and the state has moved under it -- BTD rs80338686 and MLH1
    # rs63750449 have left `snp_database.json` entirely, BRCA1 rs80357906
    # stores the `INS` sentinel, and ALDOB rs1800546 now stores G against a
    # REF of C. It is a live guard with no current subject, which is a
    # different thing from an absent one, and it is what would catch the
    # regression that reintroduced any of them.
    #
    # It is also NARROWER than the audit: it gates only the
    # `Hereditary Conditions` category. That is deliberate and matches the
    # reconciliation audit's own triage -- for a common GWAS tag the
    # risk-associated allele may legitimately BE the reference base, and
    # 151 of the 195 REF-equalling rows are that case.
    "data/snp_database.json":
        ("PATHOGENIC", "analyze.curated_row_is_orientable", ""),
    "data/carrier_coordinates.tsv":
        ("CARRIER", "PARTIAL:REF-verified only, not ALT-verified", ""),
    # Directional quantitative-trait associations for circulating hormone
    # concentrations. TRAIT_ONLY, not a clinical class: no entry asserts a
    # disease, a carrier state or a drug response, and none may motivate
    # advice without a measured phenotype to reconcile against. The gate is
    # real and fails closed at import -- an entry whose effect allele is not
    # in its own REF/ALT pair, or which sits on a palindromic site, or which
    # omits its build, raises OrientationUnresolved and the module does not
    # load. validate_registry re-runs those rules and adds the two the
    # dataclass cannot express: tier, and stated sex/population
    # applicability.
    "core.indel_no_call_estimates.ESTIMATED_ROWS":
        ("CARRIER", "PARTIAL:REF-verified only, not ALT-verified; the table sets no genotype (it shows a labeled Estimated reading beside the unchanged no-call)", ""),
    "wellness.hormone_genetics.HORMONE_VARIANTS":
        ("TRAIT_ONLY", "wellness.hormone_genetics.validate_registry", ""),
    # GATE: core.curated_identity.tag_verdict
    # consulted by `analyze_hla` per tag. Validates the TAG SNP's own carrier 
    # allele against the authority and nothing more -- `HlaTypingMethod.TAG_PR
    # OXY` and `supports_allele_level_claim` are untouched, so a verified tag 
    # does not become an observed HLA allele. 6 verify, 6 lack authority, 0 co
    # nflict.
    "pgx.hla.HLA_TAGS":
        ("PGX", "core.curated_identity.tag_verdict", ""),
    "data/hla_tag_plus_strand_ref.tsv":
        ("PGX", "PARTIAL:records a plus-strand REF but nothing compares the "
                "code's counted allele against it", ""),
    "pgx.core.GENES":
        ("PGX", "PARTIAL:data/pgx_plus_strand_ref.tsv now covers all 22, "
                "including the three DPYD alleles, but nothing compares the "
                "code's counted effect allele against that REF", ""),
    # GATE: core.curated_identity.panel_variant_verdict
    # consulted by `analyze_novelty_panels` per gene. These entries store no a
    # llele, so the question is whether the authority knows the site at all; a
    # n entry with rsid None is a declared absence, not a claim. 6 verify, 11 
    # lack authority or declare no rsID, 0 conflict.
    "pgx.novelty_panels.NOVELTY_PANELS":
        ("PGX", "core.curated_identity.panel_variant_verdict", ""),
    # The DPYD allele definitions. Unlike the sources above it does not
    # bypass an identity gate -- it IS one: each allele carries a
    # plus-strand identity established by a strand check against the
    # REF-verified dbSNP extract, and `audit_identity_declarations` refuses
    # to compute an activity score from an unverified allele.
    "pgx.dpyd.DPYD_ALLELES":
        ("PGX", "pgx.dpyd.audit_identity_declarations", ""),
    # GATE: core.curated_identity.registry_entry_verdict
    # consulted by `risk_dose_from_df` at the point a registry entry's own anc
    # estral/derived pair becomes the basis for counting copies. Asks whether 
    # both alleles are registered at the site on either strand; deliberately n
    # ot whether ancestral == REF, which would refuse 19 of 109 correct entrie
    # s. 107 verify, 2 lack authority, 0 conflict.
    "core.snp_registry.SNPS":
        ("HIGH_RISK", "core.curated_identity.registry_entry_verdict", ""),
    "data/key_variant_positions.tsv":
        ("HIGH_RISK", "PARTIAL:coordinate-only, classified in "
                      "data/coordinate_quality.tsv", ""),
    "data/pgx_plus_strand_ref.tsv":
        ("PGX", "PARTIAL:plus-strand REF recorded, allele use unverified", ""),
    "core.qc.KEY_VARIANTS_BY_DOMAIN":
        ("REFERENCE_ONLY", "", "coverage/QC telemetry only; emits no clinical "
                               "claim about a variant"),
    "core.references.REFERENCES":
        ("REFERENCE_ONLY", "", "bibliography; rsIDs appear inside citation "
                               "text and drive no computation"),
    "risk.phewas.PHEWAS_TRAITS":
        ("RISK_SCORE", "NONE", ""),
    "risk.prs.PRS_PANELS":
        ("RISK_SCORE", "NONE", ""),
    "risk.mendelian_randomization.MR_LIBRARY":
        ("RISK_SCORE", "NONE", ""),
    "risk.mendelian_randomization.MR_SOURCES":
        ("REFERENCE_ONLY", "", "the source of each MR_LIBRARY entry (citation, DOI, PMID, the printed estimate and, for two sources, the "
                               "variants they used); rsIDs here drive no computation, a test holds the library to it"),
    "risk.single_variant_calls.SITES":
        ("TRAIT_ONLY", "NONE", ""),
    "risk.single_variant_calls.HETEROZYGOTE_NOTE":
        ("TRAIT_ONLY", "NONE", ""),
    "wellness.genetic_age.LONGEVITY_VARIANTS":
        ("TRAIT_ONLY", "NONE", ""),
    "wellness.genetic_age.SKIN_AGING_VARIANTS":
        ("TRAIT_ONLY", "NONE", ""),
    "ancestry.mt_haplogroup.MTDNA_MARKERS":
        ("ANCESTRY", "", "mitochondrial haplogroup assignment; makes no "
                         "clinical or economic claim"),
    "ancestry.y_haplogroup.HAPLOGROUP_TREE":
        ("ANCESTRY", "", "Y haplogroup assignment; no clinical claim"),
    "ancestry.local.AIMS_PRIORS":
        ("ANCESTRY", "", "ancestry-informative markers; no clinical claim"),
    "ancestry.pca.AIMS_PRIORS":
        ("ANCESTRY", "", "ancestry-informative markers; no clinical claim"),
    # The 14-marker panel of the ancient-DNA novelty page (`data/ancient_dna/markers.tsv`, loaded at import).
    # ANCESTRY, not a clinical class: the page compares allele frequencies with Viking-age and Iron Age genomes for
    # fun, reads only the six trait markers from a genome, shows the four medical markers (MC1R red-hair alleles, HFE
    # C282Y) and the four markers near diet and immune genes as population history only, and makes no health claim.
    # The gate checks every row against Ensembl's GRCh38 allele record, `data/dbsnp_alleles.tsv` and the installed
    # GRCh38 FASTA, and `analyze_ancient_dna` refuses to read a marker that fails it.
    "ancestry.ancient_dna_data.PANEL_MARKERS":
        ("ANCESTRY", "ancestry.ancient_dna_data.validate_markers", ""),
}


def annotate(sources: list[CuratedSource]) -> list[CuratedSource]:
    for s in sources:
        fc, gate, exempt = DECLARED.get(s.locator, ("UNKNOWN", "NONE", ""))
        s.finding_class = fc
        s.identity_gate = gate
        s.exempt_reason = exempt
    return sources


def bypasses(sources: list[CuratedSource] | None = None) -> list[CuratedSource]:
    """Clinically consequential sources with no identity gate at all.

    PARTIAL gates are reported separately: partial coverage is a known,
    recorded gap rather than an invisible one, and conflating the two would
    hide which sources have nothing looking at them.
    """
    sources = annotate(discover_all()) if sources is None else sources
    return [s for s in sources
            if s.is_clinically_consequential and not s.exempt_reason
            and (s.identity_gate == "NONE" or not s.identity_gate)]


def partial_coverage(sources: list[CuratedSource] | None = None) -> list[CuratedSource]:
    sources = annotate(discover_all()) if sources is None else sources
    return [s for s in sources
            if s.is_clinically_consequential
            and s.identity_gate.startswith("PARTIAL")]


def undeclared(sources: list[CuratedSource] | None = None) -> list[CuratedSource]:
    sources = annotate(discover_all()) if sources is None else sources
    return [s for s in sources if s.finding_class == "UNKNOWN"]
