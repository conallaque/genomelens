# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A deterministic synthetic pilot cohort. No personal data, ever.

WHY A GENERATOR AND NOT A FIXTURE FILE. The cohort has to contain the awkward
cases -- a genome that genuinely fails, one that genuinely partials, two that
share a benefit id, and two that encode the SAME biology in different file
representations. Hand-written fixtures drift from the totals a test asserts;
a generator makes the cohort composition itself inspectable and reproducible,
and lets the reconciliation tests derive their expectations from the same
source the report reads.

EVERY GENOME HERE IS SYNTHETIC. Genotypes are chosen to exercise a named
analytic behavior, not sampled from any person. The cohort is scientifically
plausible in structure and explicitly not a sample of any population, so no
prevalence in it should be read as an epidemiological estimate.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.synthetic_cohort` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.synthetic_cohort"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "synthetic_cohort", _sys.modules[__name__])

from dataclasses import dataclass, field

import pandas as pd

from core import assay
from core.rsid_coordinates import lookup

#: Marker for a locus deliberately left silent inside a reference block.
REFBLOCK = "__refblock__"

ARRAY = "array"
WGS_BLOCK = "wgs_block_compressed"
WGS_ALLSITES = "wgs_all_sites"


@dataclass(frozen=True)
class GenomeSpec:
    """One synthetic genome and the analytic behavior it exists to exercise."""

    study_id: str
    intent: str
    genotypes: dict[str, str] = field(default_factory=dict)
    source_type: str = ARRAY
    genome_build: str = "GRCh38"
    #: Loci the WGS representation leaves to a reference block rather than
    #: writing down. Only meaningful when source_type is WGS_BLOCK.
    refblock: tuple[str, ...] = ()
    #: Set to force a processing failure, so the cohort exercises the
    #: failure-isolation path rather than only the happy one.
    unsupported_reason: str = ""
    #: Loci dropped entirely, to drive callability below threshold.
    omit: tuple[str, ...] = ()

    @property
    def expected_status(self) -> str:
        from econ.audit.cohort_contract import FAILED, SUCCESS
        return FAILED if self.unsupported_reason else SUCCESS


# ── genotype vocabulary ────────────────────────────────────────────────────
# Each entry names the rsIDs a gene's phenotype is driven by in
# `pgx.core.GENES`. Written out rather than imported so a change to the gene
# registry shows up as a test failure instead of silently restructuring the
# synthetic cohort.

CYP2C19_LOF = {"rs4244285": "AA", "rs12248560": "CC"}      # *2/*2  -> PM
CYP2C19_RAPID = {"rs4244285": "GG", "rs12248560": "TT"}    # *17/*17 -> UM
CYP2C19_WT = {"rs4244285": "GG", "rs12248560": "CC"}       # *1/*1  -> NM

DPYD_WT = {"rs3918290": "CC", "rs55886062": "AA", "rs67376798": "TT"}
DPYD_DEFICIENT = {"rs3918290": "CT", "rs55886062": "AA", "rs67376798": "TT"}

TPMT_WT = {"rs1800460": "CC", "rs1142345": "TT"}
TPMT_DEFICIENT = {"rs1800460": "CT", "rs1142345": "TC"}
NUDT15_DEFICIENT = {"rs116855232": "CT"}
NUDT15_WT = {"rs116855232": "CC"}

VKORC1_SENSITIVE = {"rs9923231": "TT"}                     # warfarin dosing
VKORC1_WT = {"rs9923231": "CC"}
CYP2C9_WT = {"rs1799853": "CC", "rs1057910": "AA"}

CYP3A5_EXPRESSOR = {"rs776746": "TT"}                      # tacrolimus
SLCO1B1_WT = {"rs4149056": "TT"}
UGT1A1_WT = {"rs887829": "CC"}
HLAB5701_TAG = {"rs2395029": "TG"}                         # tag proxy only

def _wild_type_panel() -> dict[str, str]:
    """Every PGx locus the gene registry reads, homozygous reference.

    DERIVED FROM THE REGISTRY, not hand-listed. A hand-list of "all PGx loci"
    goes stale the moment a gene gains a defining variant, and the genome it
    describes then silently has a coverage hole that reads as a callability
    finding rather than as a fixture defect. The reference base comes from the
    coordinate registry, so a wild-type genome is hom-ref by construction
    rather than by a genotype someone typed in.
    """
    from pgx.core import GENES

    out: dict[str, str] = {}
    for gene_def in GENES.values():
        for v in gene_def.get("variants", ()):
            rsid = v.get("rsid")
            coord = lookup(rsid) if rsid else None
            if coord is None or not coord.ref or len(coord.ref) != 1:
                continue
            out[rsid] = coord.ref.upper() * 2
    return out


#: Every PGx locus, wild-type. The baseline every synthetic genome starts from.
ALL_PGX = _wild_type_panel()

#: CYP2D6's SNP loci, taken from the same registry. Present so SNP callability
#: can be high while the diplotype stays structurally unresolved -- the
#: distinction Stage 36 turns on.
CYP2D6_SNPS = {v["rsid"]: ALL_PGX[v["rsid"]]
               for v in __import__("pgx.core", fromlist=["GENES"])
               .GENES["CYP2D6"]["variants"]
               if v.get("rsid") in ALL_PGX}


def _indel_rsids() -> frozenset:
    """PGx defining variants that are indels, from the gene registry."""
    from pgx.core import GENES
    return frozenset(v["rsid"] for g in GENES.values()
                     for v in g.get("variants", ()) if v.get("indel"))


def _merge(*parts) -> dict[str, str]:
    out: dict[str, str] = {}
    for p in parts:
        out.update(p)
    return out


def cohort_specs() -> list[GenomeSpec]:
    """The pilot cohort, in a fixed order. Deterministic by construction."""
    base = _merge(ALL_PGX, CYP2D6_SNPS)
    specs: list[GenomeSpec] = []
    add = specs.append

    # ── the zero-value genome ──────────────────────────────────────────────
    add(GenomeSpec("SYN-001", "all wild-type: no actionable PGx pathway",
                   genotypes=base))

    # ── PGx-heavy ──────────────────────────────────────────────────────────
    add(GenomeSpec("SYN-002", "CYP2C19 poor metabolizer: clopidogrel pathway",
                   genotypes=_merge(base, CYP2C19_LOF)))
    add(GenomeSpec("SYN-003", "DPYD deficient: fluoropyrimidine pathway",
                   genotypes=_merge(base, DPYD_DEFICIENT)))
    add(GenomeSpec("SYN-004", "multiple PGx findings in one genome",
                   genotypes=_merge(base, CYP2C19_LOF, DPYD_DEFICIENT,
                                    TPMT_DEFICIENT)))

    # ── the shared-benefit case: TPMT and NUDT15 are ONE thiopurine decision
    add(GenomeSpec("SYN-005", "TPMT deficient: thiopurine decision",
                   genotypes=_merge(base, TPMT_DEFICIENT)))
    add(GenomeSpec("SYN-006", "NUDT15 deficient: the SAME thiopurine decision",
                   genotypes=_merge(base, NUDT15_DEFICIENT)))
    add(GenomeSpec("SYN-007",
                   "TPMT and NUDT15 both deficient: one decision, two routes",
                   genotypes=_merge(base, TPMT_DEFICIENT, NUDT15_DEFICIENT)))

    # ── warfarin: two genes feeding one dosing decision ────────────────────
    add(GenomeSpec("SYN-008", "VKORC1 warfarin-sensitive",
                   genotypes=_merge(base, VKORC1_SENSITIVE)))
    add(GenomeSpec("SYN-009", "VKORC1 and CYP2C9 both warfarin-relevant",
                   genotypes=_merge(base, VKORC1_SENSITIVE,
                                    {"rs1799853": "CT"})))

    # ── tag-proxy identity ─────────────────────────────────────────────────
    add(GenomeSpec("SYN-010", "HLA-B*57:01 reached by tag proxy only",
                   genotypes=_merge(base, HLAB5701_TAG)))

    # ── CYP2D6: SNPs callable, structural state not ────────────────────────
    add(GenomeSpec("SYN-011",
                   "CYP2D6 SNPs fully callable, copy number unmeasured",
                   genotypes=_merge(base, {"rs3892097": "TT"})))

    # ── callability ────────────────────────────────────────────────────────
    add(GenomeSpec("SYN-012", "excellent panel callability",
                   genotypes=base))
    add(GenomeSpec("SYN-013", "poor panel callability: most PGx loci absent",
                   genotypes=_merge(CYP2C19_WT, {"rs1800460": "CC"}),
                   omit=tuple(k for k in base
                              if k not in CYP2C19_WT
                              and k != "rs1800460")))

    # ── representation invariance: ONE biology, THREE spellings ────────────
    twin = _merge(base, CYP2C19_LOF, DPYD_DEFICIENT)
    hom_ref_loci = tuple(r for r, g in twin.items() if len(set(g)) == 1
                         and r not in CYP2C19_LOF and r not in DPYD_DEFICIENT)
    add(GenomeSpec("SYN-014", "representation twin A: array, all sites written",
                   genotypes=twin, source_type=ARRAY))
    add(GenomeSpec("SYN-015",
                   "representation twin B: WGS, hom-ref loci in reference blocks",
                   genotypes=twin, source_type=WGS_BLOCK,
                   refblock=hom_ref_loci))
    add(GenomeSpec("SYN-016",
                   "representation twin C: WGS, every site written explicitly",
                   genotypes=twin, source_type=WGS_ALLSITES))

    # ── the genome that genuinely fails ────────────────────────────────────
    add(GenomeSpec("SYN-017", "unsupported genome build: must fail, not coerce",
                   genotypes=base, genome_build="GRCh37",
                   unsupported_reason="genome build GRCh37 is not supported; "
                                      "coordinates were not lifted over"))

    # ── the remainder: plausible variation across the panel ────────────────
    rest = [
        ("SYN-018", "CYP2C19 ultrarapid", _merge(base, CYP2C19_RAPID)),
        ("SYN-019", "CYP3A5 expressor: tacrolimus dosing",
         _merge(base, CYP3A5_EXPRESSOR)),
        ("SYN-020", "SLCO1B1 reduced function", _merge(base, {"rs4149056": "TC"})),
        ("SYN-021", "UGT1A1 reduced function", _merge(base, {"rs887829": "TT"})),
        ("SYN-022", "CYP2C9 intermediate", _merge(base, {"rs1799853": "CT"})),
        ("SYN-023", "CYP2C19 PM on a WGS block callset",
         _merge(base, CYP2C19_LOF)),
        ("SYN-024", "DPYD deficient on a WGS block callset",
         _merge(base, DPYD_DEFICIENT)),
        ("SYN-025", "two PGx findings, different mechanisms",
         _merge(base, CYP2C19_LOF, CYP3A5_EXPRESSOR)),
        ("SYN-026", "wild-type across the panel, WGS representation", base),
        ("SYN-027", "TPMT intermediate only", _merge(base, TPMT_DEFICIENT)),
        ("SYN-028", "CYP2C19 PM with poor CYP2D6 callability",
         _merge(ALL_PGX, CYP2C19_LOF)),
        ("SYN-029", "DPYD and VKORC1", _merge(base, DPYD_DEFICIENT,
                                              VKORC1_SENSITIVE)),
        ("SYN-030", "all wild-type, WGS all-sites", base),
    ]
    for i, (sid, intent, gts) in enumerate(rest):
        src = (WGS_BLOCK if sid in ("SYN-023", "SYN-024", "SYN-026")
               else WGS_ALLSITES if sid == "SYN-030" else ARRAY)
        rb = ()
        if src == WGS_BLOCK:
            rb = tuple(r for r, g in gts.items() if len(set(g)) == 1
                       and g[0] in "ACGT")
        omit = CYP2D6_SNPS.keys() if sid == "SYN-028" else ()
        add(GenomeSpec(sid, intent, genotypes=gts, source_type=src,
                       refblock=rb, omit=tuple(omit)))
    return specs


def materialize(spec: GenomeSpec) -> pd.DataFrame:
    """Turn a spec into a parsed-genome frame, stamped with its assay.

    A locus in `spec.refblock` is written the way a block-compressed callset
    writes it: no genotype string, dosage zero, source `wgs_refblock`. That is
    the whole point of the WGS arm -- the hom-reference call is real evidence
    and it is not spelled out.
    """
    rows = []
    for rsid, gt in spec.genotypes.items():
        if rsid in spec.omit:
            continue
        coord = lookup(rsid)
        if coord is None:
            continue
        base = {"rsid": rsid, "chrom": coord.chrom, "pos": coord.pos,
                "depth": 30}
        if rsid in _indel_rsids():
            # A registry INDEL is never a letter pair. A sequenced genome that
            # covers it carries the ALT count the coordinate back-fill writes
            # (0 here: wild-type), with no genotype string. Writing the
            # reference base twice would read as "typed" to a letter counter
            # and as nothing to the indel path.
            # The array arm models a pharmacogenomic chip that types these two
            # deletions (the Illumina GSA PGx content does), so the three
            # representations stay one body of evidence.
            rows.append({**base, "genotype": None, "alt_dosage": 0,
                         "source": ("explicit" if spec.source_type == ARRAY
                                    else "wgs")})
        elif spec.source_type == WGS_BLOCK and rsid in spec.refblock:
            rows.append({**base, "genotype": None, "alt_dosage": 0,
                         "source": "wgs_refblock"})
        else:
            rows.append({**base, "genotype": gt, "alt_dosage": None,
                         "source": "explicit"})
    if not rows:
        frame = pd.DataFrame(
            columns=["rsid", "chrom", "pos", "genotype", "alt_dosage",
                     "depth", "source"]).set_index("rsid")
    else:
        frame = pd.DataFrame(rows).set_index("rsid")
    kind = assay.ARRAY if spec.source_type == ARRAY else assay.WGS
    return assay.stamp(frame, kind)


def build_cohort() -> list[tuple[GenomeSpec, pd.DataFrame]]:
    return [(s, materialize(s)) for s in cohort_specs()]


__all__ = ["GenomeSpec", "cohort_specs", "materialize", "build_cohort",
           "ARRAY", "WGS_BLOCK", "WGS_ALLSITES", "REFBLOCK"]
