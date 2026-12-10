# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A module may not decide that a locus is absent by asking whether its rsID is a row of the frame (route 03, lane B, B14, 2026-11-24).

WHY. On a variant-only callset a homozygous-reference locus has NO row, and on a gVCF it has a row with no genotype string, so `rsid in snps_df.index` answers "is this locus
a variant" and not "was this locus read". Every consumer that used it as the test for absence read only the loci carrying an alternate allele (the local-ancestry, polygenic-score
and carrier-screen defects of `validation/open_blockers.md`). The canonical answer is `core.locus_resolution` (`resolve_locus`, `allele_dose`, `genotype_or_reference`), which tells an explicit
genotype, a reference block, a vouched callable region, a no-call and an unread locus apart.

The sites that remain are listed here, each with why it is not that defect. The test counts membership tests on a frame's `.index` in product code (an AST walk, so a docstring or a comment is
not counted) and fails when a file gains one, so a new consumer reaches for the layer or says why not. A file that loses one must lower its count: the inventory only ever shrinks.
"""
from __future__ import annotations

import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SKIP_TOP = {"tests", "tools", "docs", "validation", "data", "reference", "node_modules", "build", "dist"}

#: file -> (count, why each is not the defect). THE ONE KNOWN OPEN SITE IS `risk/pgs_catalog.py`.
ALLOWED: dict[str, tuple[int, str]] = {
    "ancestry/ancient_dna_reads.py": (1, "the reads answer first; the frame row is only the chip or VCF record, and an absent one is reported NOT_READ with its reason"),
    "ancestry/mt_haplogroup.py": (1, "mitochondrial markers; the module classifies the file's shape (gvcf, variant_only, other) and refuses a variant-only callset itself"),
    "ancestry/pca.py": (2, "an explicit row is read first; where there is none the evidence layer (`ancestry.aim_evidence.resolve_aim`) answers, and a variant-only callset is held to the symmetry rule"),
    "core/locus_resolution.py": (2, "the canonical layer itself"),
    "core/provenance.py": (1, "build detection: asks whether a probe position is present to read its coordinates, and makes no claim about the person"),
    "core/qc.py": (3, "counts which key positions are present; a coverage figure, not a genotype claim"),
    "core/snp_registry.py": (1, "an explicit row is read first, then the layer's rescue for a locus with none"),
    "core/tier1.py": (2, "an explicit row, or a producer-vouched callable-region mask (`_mask_on`) that the layer then resolves"),
    "pgx/core.py": (3, "an explicit row is read first; every dosage then goes through `allele_dose` / `resolve_locus`, and an unresolved locus is reported not called"),
    "risk/carrier.py": (3, "two are asked only after `allele_dose` has declined, to say WHY there is no answer (`not_in_callset` against `no_genotype`); the third is the chip indel reader "
                           "(S1): it reads an explicit I or D call of a chip row, and a locus with no row returns no call (it claims no absence)"),
    "risk/family_planning.py": (1, "mitochondrial disease variants: reports a variant that is present, and claims no absence"),
    "risk/intelligence_markers.py": (1, "reads the genotype of a marker that has a row; a marker with none is reported not read"),
    "risk/pgs_catalog.py": (1, "KNOWN OPEN: the PGS Catalog scorer drops an absent variant, which on a variant-only or gVCF callset is a homozygous-reference locus; it is held by the "
                               "informative-missingness gate (a percentile is withheld when the carried dose is more than 1.5 times what the frequencies predict) instead of the layer. "
                               "The scoring files are harmonized to GRCh38 positions, so a position-keyed read of the reference blocks could score the absent variants; not built"),
    "risk/prs.py": (1, "display-only: the genotype text of a variant the layer has already scored"),
    "risk/tnrc18_marker.py": (1, "the rsID lookup is the first of several routes (chip, calls, reads); the others do not use the frame"),
    "risk/traits.py": (1, "guards duplicate rows (`rsid in index and index.duplicated()`)"),
    "wellness/blood_type.py": (2, "guards duplicate rows"),
    "wellness/hormone_genetics.py": (1, "asked after `genotype_or_reference` returned nothing, to skip a locus that has neither a row nor a reference observation"),
    "wellness/immunogenetics.py": (2, "guards duplicate rows"),
    "wellness/neurochemistry.py": (1, "guards duplicate rows"),
    "wellness/supplements.py": (1, "guards duplicate rows"),
}


def _count_by_file() -> dict[str, list[int]]:
    found: dict[str, list[int]] = {}
    for path in sorted(ROOT.rglob("*.py")):
        rel = path.relative_to(ROOT)
        if rel.parts[0] in SKIP_TOP or any(part.startswith(".") for part in rel.parts) or ".nosync" in str(rel):
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        for node in ast.walk(tree):
            if (isinstance(node, ast.Compare) and any(isinstance(op, ast.In | ast.NotIn) for op in node.ops)
                    and any(isinstance(c, ast.Attribute) and c.attr == "index" for c in node.comparators)):
                found.setdefault(str(rel), []).append(node.lineno)
    return found


def test_no_file_gains_a_membership_test_on_a_frame_index():
    found = _count_by_file()
    new = {f: lines for f, lines in found.items() if f not in ALLOWED or len(lines) > ALLOWED[f][0]}
    assert not new, (
        f"a locus is being tested for absence by `rsid in <frame>.index` in {sorted(new)} (lines {new}). On a variant-only callset or a gVCF that is not a test of absence: "
        "ask `core.locus_resolution` (`allele_dose`, `resolve_locus`, `genotype_or_reference`), or add the file here with the reason it is not that defect.")


def test_the_inventory_only_shrinks():
    found = _count_by_file()
    stale = {f: (len(found.get(f, [])), n) for f, (n, _why) in ALLOWED.items() if len(found.get(f, [])) < n}
    assert not stale, f"these files now have fewer membership tests than the inventory says (found, listed): {stale}; lower the counts"


def test_every_listed_file_says_why():
    for f, (n, why) in ALLOWED.items():
        assert n >= 1 and len(why) > 15, f
        assert (ROOT / f).exists(), f


def test_the_one_known_open_site_is_named_as_open():
    n, why = ALLOWED["risk/pgs_catalog.py"]
    assert n == 1 and why.startswith("KNOWN OPEN")
