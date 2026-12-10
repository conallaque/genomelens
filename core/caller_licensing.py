"""License terms for specialized callers, pinned to the version consumed.

THE LICENCE AT A REPOSITORY'S DEFAULT BRANCH IS THE WRONG UNIT. What
binds is the license on the version actually consumed, and for the
highest-value callers in this domain the two differ.

FIVE CALLERS WERE RELICENSED AFTER THEIR LAST RELEASE. At their release
tags they are Apache-2.0 or GPL-3.0 and usable commercially. At the
default branch they are PolyForm Strict 1.0.0, which is not merely
"non-commercial": the copyright grant itself excludes distributing the
software or making derivative works FOR EVERYONE, research users
included. So a routine dependency bump past the relicense commit
silently converts a permissive dependency into one that cannot be
shipped at all.

THE PRACTICAL CONSEQUENCE IS A BUILD RULE, NOT A LEGAL OPINION: pin
every one of these to its release tag and archive that tag's license
text beside the artifact, so the grant is evidenced at the version
shipped. Building from the default branch is the failure mode.

TWO DEPENDENCIES ARE BLOCKED OUTRIGHT AND THE REASONS DIFFER. One
star-allele caller forbids commercial use AND use "in clinical trials,
or for diagnostic purposes involving human subjects" AND providing data
processing services to a third party -- three independent bars, any one
of which is fatal to a clinical interpretation service. One HLA caller
prohibits commercial use and offers a commercial license on request.

THE INTUITION INVERTS IN BOTH DIRECTIONS. Vendor-published callers that
look proprietary are permissive at their releases; an open allele
reference database that looks freely usable grants commercial use but
FORBIDS derivatives and mirroring, which a reformatted internal index
arguably is. Neither could be predicted from the project's reputation.

NOTHING HERE IS INTEGRATED YET, so this is a procurement decision
rather than a live exposure -- which is exactly when it is cheapest to
get right.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class LicenceBucket(str, Enum):
    PERMISSIVE = "PERMISSIVE"
    COPYLEFT_WITH_OBLIGATIONS = "COPYLEFT_WITH_OBLIGATIONS"
    RESTRICTED = "RESTRICTED"
    UNVERIFIED = "UNVERIFIED"

    @property
    def shippable_commercially(self) -> bool:
        """UNVERIFIED is not shippable. An unread license is a risk, not
        a permission."""
        return self in (LicenceBucket.PERMISSIVE,
                        LicenceBucket.COPYLEFT_WITH_OBLIGATIONS)


@dataclass(frozen=True)
class Dependency:
    name: str
    purpose: str
    pinned_version: str | None
    licence_at_pin: str
    bucket_at_pin: LicenceBucket
    licence_at_default_branch: str | None
    bucket_at_default_branch: LicenceBucket | None
    commercial_route: str | None = None
    note: str = ""

    @property
    def relicensed_after_release(self) -> bool:
        return (self.licence_at_default_branch is not None
                and self.licence_at_default_branch != self.licence_at_pin)

    @property
    def upgrade_is_hazardous(self) -> bool:
        """True when moving off the pin loses commercial rights."""
        return (self.relicensed_after_release
                and self.bucket_at_pin.shippable_commercially
                and self.bucket_at_default_branch is not None
                and not self.bucket_at_default_branch.shippable_commercially)


_POLYFORM = "PolyForm Strict 1.0.0"
_POLYFORM_BAR = (
    "The grant excludes distributing the software or making changes or "
    "new works based on it, for every user including noncommercial ones.")

DEPENDENCIES: dict[str, Dependency] = {
    "expansion_hunter": Dependency(
        "ExpansionHunter", "repeat expansion calling", "v5.0.0",
        "Apache-2.0", LicenceBucket.PERMISSIVE,
        _POLYFORM, LicenceBucket.RESTRICTED, note=_POLYFORM_BAR),
    "expansion_hunter_denovo": Dependency(
        "ExpansionHunter Denovo", "novel repeat discovery", "v0.9.0",
        "Apache-2.0", LicenceBucket.PERMISSIVE,
        _POLYFORM, LicenceBucket.RESTRICTED, note=_POLYFORM_BAR),
    "cyrius": Dependency(
        "Cyrius", "CYP2D6 star-allele and structural calling", "v1.1.1",
        "Apache-2.0", LicenceBucket.PERMISSIVE,
        _POLYFORM, LicenceBucket.RESTRICTED, note=_POLYFORM_BAR),
    "smn_copy_number_caller": Dependency(
        "SMNCopyNumberCaller", "SMN1/SMN2 copy number", "v1.1.2",
        "Apache-2.0", LicenceBucket.PERMISSIVE,
        _POLYFORM, LicenceBucket.RESTRICTED, note=_POLYFORM_BAR),
    "manta": Dependency(
        "Manta", "structural variant calling", "v1.6.0",
        "GPL-3.0", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS,
        _POLYFORM, LicenceBucket.RESTRICTED,
        note="Relicensed only recently, so a routine bump is a live "
             "hazard. GPL-3.0 at the pin is usable commercially but "
             "distributing a bundled binary triggers source disclosure "
             "on the combined work."),
    "aldy": Dependency(
        "Aldy", "CYP2D6 star-allele calling", None,
        "institutional research license", LicenceBucket.RESTRICTED,
        None, None,
        commercial_route="negotiate with the institution, which states "
                         "it has no obligation to grant a license",
        note="THREE INDEPENDENT BARS, any one fatal here: non-commercial "
             "only; no use in clinical trials or for diagnostic purposes "
             "involving human subjects; and no providing data processing "
             "services to a third party, which blocks hosted delivery."),
    "xhla": Dependency(
        "xHLA", "HLA typing", None,
        "proprietary, academic research only", LicenceBucket.RESTRICTED,
        None, None,
        commercial_route="a commercial license is offered on request",
        note="Commercial use expressly prohibited."),
    "gatk": Dependency(
        "GATK", "mitochondrial and general variant calling", "4.7.0.0",
        "Apache-2.0", LicenceBucket.PERMISSIVE, None, None,
        note="Bundles third-party dependencies under separate terms, "
             "which were not audited."),
    "pharmcat": Dependency(
        "PharmCAT", "pharmacogenomic allele interpretation", "v3.4.0",
        "MPL-2.0", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS, None, None,
        note="File-level copyleft on modified files. Its BUNDLED DATA is "
             "governed separately and that policy could not be "
             "retrieved."),
    "hla_la": Dependency(
        "HLA*LA", "HLA typing", None, "GPL-3.0",
        LicenceBucket.COPYLEFT_WITH_OBLIGATIONS, None, None),
    "stellarpgx": Dependency(
        "StellarPGx", "CYP2D6 star-allele calling", None, "MIT",
        LicenceBucket.PERMISSIVE, None, None,
        note="The only permissively licensed CYP2D6 caller of the three."),
    "whatshap": Dependency(
        "WhatsHap", "read-backed phasing", None, "MIT",
        LicenceBucket.PERMISSIVE, None, None),
    "hapcut2": Dependency(
        "HapCUT2", "read-backed phasing", None, "BSD-2-Clause",
        LicenceBucket.PERMISSIVE, None, None),
    "optitype": Dependency(
        "OptiType", "HLA typing", None, "BSD-3-Clause",
        LicenceBucket.PERMISSIVE, None, None),
    # Added 2026-10-20: LICENSE read from each repository at the tag named here (same at the default branch). All four are permissive.
    "mutserve": Dependency(
        "mutserve", "mitochondrial heteroplasmy calling from a BAM", "v2.0.3",
        "MIT", LicenceBucket.PERMISSIVE, "MIT", LicenceBucket.PERMISSIVE,
        note="Java tool (needs Java 17). Repository: seppinho/mutserve."),
    "haplogrep3": Dependency(
        "HaploGrep 3", "mitochondrial haplogroup classification", "v3.3.2",
        "MIT", LicenceBucket.PERMISSIVE, "MIT", LicenceBucket.PERMISSIVE,
        note="Java tool (needs Java 17). Repository: genepi/haplogrep3."),
    "haplocheck": Dependency(
        "Haplocheck", "mitochondrial contamination check", "v1.3.3",
        "MIT", LicenceBucket.PERMISSIVE, "MIT", LicenceBucket.PERMISSIVE,
        note="Java tool (needs Java 17). Repository: genepi/haplocheck."),
    "t1k": Dependency(
        "T1K", "HLA and KIR genotyping from reads", "v1.0.10",
        "MIT", LicenceBucket.PERMISSIVE, "MIT", LicenceBucket.PERMISSIVE,
        note="Repository: mourisl/T1K. Needs an HLA reference fetched or user-supplied, never vendored (IPD-IMGT/HLA is CC BY-ND)."),
    # Added 2026-12-04 (lane E, T1 stage 2). A test-time tool only: it aligns GRCh38 query windows to public assemblies for the public-truth checks and is never run on a person's data.
    "minimap2": Dependency(
        "minimap2", "aligns GRCh38 windows to public assemblies (tools/benchmark/public_truth_hprc.py); never run on a person's genome", "v2.31",
        "MIT", LicenceBucket.PERMISSIVE, "MIT", LicenceBucket.PERMISSIVE,
        note="Repository: lh3/minimap2. The v2.31 source archive is pinned by SHA-256 (tools/builders/install_pinned_tool.py::ARCHIVE_SHA256, the value Homebrew's formula also pins) and built "
             "at install (the project's arm64 target on Apple Silicon)."),
    # Added 2026-12-04 (lane E). The Java 17 runtime the Java tools need (PharmCAT, mutserve, HaploGrep, Haplocheck, GATK); the author approved installing it under the tools folder (12-04). Run as a
    # separate program the person's machine hosts: nothing is linked, vendored or redistributed, and the Classpath Exception keeps programs run on it outside the GPL.
    "temurin_jre17": Dependency(
        "Eclipse Temurin JRE 17", "Java 17 runtime for the Java tools (never bundled)", "jdk-17.0.21.1+2",
        "GPL-2.0-only WITH Classpath-exception-2.0", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS, None, None,
        note="Official Adoptium tarball (aarch64 macOS JRE), SHA-256 from its published .sha256.txt. The license read is the runtime's own legal/java.base/LICENSE."),
    # Added 2026-11-23 (lane B, B10). Two programs the FASTQ and alignment inputs have always run as separate processes (tools/run/fastq_to_bam.py), installed by the person with a package
    # manager rather than unpacked under the tools folder. Recorded so the license at the version used is written down. `licence_at_default_branch` stays None: neither is relicensed, and
    # the count of relicensed callers (audit) is unchanged. Neither goes through resolve_tool; core/external_callers.py::resolve_system_tool checks the installed version against the pin.
    "bwa": Dependency(
        "BWA", "short-read alignment for FASTQ input", "0.7.19",
        "GPL-3.0", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS, None, None,
        note="COPYING in the 0.7.19 release is the GPL-3.0 text. Run as a separate program the person installs: nothing is linked, vendored or redistributed, so the "
             "product's license is unaffected. A bundled binary would trigger source disclosure on the combined work, so none is bundled."),
    "bcftools": Dependency(
        "bcftools", "pileup calling and variant-file handling for FASTQ and alignment inputs; the runs-of-homozygosity backbone build", "1.24",
        "MIT/Expat, or GPL-3.0 when built with GSL (the Homebrew build the program runs is)", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS, None, None,
        note="The 1.24 LICENSE offers a choice of MIT/Expat or GPL and says a build with the GNU Scientific Library is governed by the GPL. The Homebrew binary links GSL "
             "(13 gsl_ symbols; tools/builders/build_roh_backbone.py::bcftools_provenance reads the same from the binary), so it is recorded as copyleft. Run as a separate "
             "program: nothing is linked or redistributed. The bcftools bundled in pysam 0.24.0 has no gsl_ symbols (nm, 2026-11-23) and is the permissive route for "
             "concatenating VCFs (core/germline_calls.py)."),
}


@dataclass(frozen=True)
class RefusedCandidate:
    """A caller reviewed for a hard gene and NOT adopted, with the license text that decided it.

    Kept apart from `DEPENDENCIES`: nothing here is consumed, installed or importable, so the counts of consumed dependencies (and the relicensing audit of them) do not move. A candidate
    stays on this list while the license at the version reviewed is not permissive; a test holds that, so a tool whose license later becomes permissive is reviewed again, not left refused."""
    name: str
    genes: tuple[str, ...]
    purpose: str
    version_reviewed: str
    license_at_version: str
    bucket_at_version: LicenceBucket
    license_at_default_branch: str | None
    bucket_at_default_branch: LicenceBucket | None
    read_on: str
    evidence: tuple[tuple[str, str, str], ...]      # (ref, file, SHA-256 of the file as read)
    reason: str


REFUSED_CANDIDATES: dict[str, RefusedCandidate] = {
    "gauchian": RefusedCandidate(
        "Gauchian", ("GBA",), "GBA and GBAP1 variants and copy number from short-read whole-genome alignments", "v1.0.2",
        "GPL-3.0", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS, _POLYFORM, LicenceBucket.RESTRICTED, "2026-11-24",
        (("v1.0.2", "LICENSE.txt", "3972dc9744f6499f0f9b2dbf76696f2ae7ad8af9b23dde66d6af86c9dfb36986"),
         ("master", "LICENSE.txt", "e2361f52ad5be22b937a6e983c824a534c5cffa454b6c34af2f8ce0c2cdf7c1a")),
        "Repository Illumina/Gauchian (tags v1.0, v1.0.1, v1.0.2). Copyleft at every release tag and PolyForm Strict at the default branch. The lane's rule is permissive only, so it is "
        "not adopted, and a release-tag pin does not help: the tag is the GPL. " + _POLYFORM_BAR),
    "paraphase": RefusedCandidate(
        "Paraphase", ("GBA", "HBA1", "HBA2", "PMS2", "SMN1", "SMN2"), "paralogous genes (GBA, HBA1/HBA2, PMS2, SMN and others) phased from PacBio HiFi alignments", "v4.1.0",
        "Pacific Biosciences Software License Agreement", LicenceBucket.RESTRICTED, None, None, "2026-11-24",
        (("main", "LICENSE.md", "433d7241e94086f7534b091686b761f32a06cf5d5995b4ca346ae7a655a49aa5"),),
        "Repository PacificBiosciences/paraphase (tags up to v4.1.0; the same agreement at v3.5.0). A proprietary agreement: use is limited to data generated on a PacBio instrument, the "
        "license is non-transferable and carries confidentiality and indemnification terms. It also reads HiFi alignments only, not the Illumina reads this program takes."),
}

#: The genes the reads cannot answer with a permissive adapter today, and the candidates reviewed for each. GBA, HBA1, HBA2 and PMS2 are the paralogous or pseudogene-confounded genes whose
#: copy number or variants a general caller reads wrongly; CYP2D6 (Cyrius), HLA (T1K) and SMN1/SMN2 (SMNCopyNumberCaller) each have a permissive caller behind an adapter.
HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER: dict[str, tuple[str, ...]] = {
    "GBA": ("gauchian", "paraphase"),
    "HBA1": ("paraphase",),
    "HBA2": ("paraphase",),
    "PMS2": ("paraphase",),
}

#: The in-house readers built for those genes (B21, 2026-11-27): written from the product's own reference, public data and published descriptions of the problem, with no third-party caller's source read,
#: so the only license is this repository's own. Each is a screen validated on public data as its module and its validation record say, never a diagnosis.
IN_HOUSE_READERS: dict[str, str] = {
    "GBA": "core/gba_reads.py on core/paralog_pooled.py (pooled allele counts at the GBA1 and GBAP1 difference sites; validation/paralog_panel_gba1_gbap1_2026-11-28.json)",
    "HBA1": "core/hba_reads.py on core/paralog_pooled.py (the alpha-globin gene unit's copies, from pooled counts at the HBA2 and HBA1 difference sites and depth; validation/paralog_panel_hba2_hba1_2026-11-28.json)",
    "HBA2": "core/hba_reads.py on core/paralog_pooled.py (the same reader as HBA1: the two genes are read as one unit)",
    "PMS2": "core/pms2_reads.py on core/paralog_pooled.py (the copies of PMS2 and PMS2CL and runs of shared sequence; exons 12 to 15 stay unreadable by short reads; validation/paralog_panel_pms2_pms2cl_2026-11-28.json)",
}


@dataclass(frozen=True)
class ReferenceData:
    name: str
    licence: str
    bucket: LicenceBucket
    commercial_use: bool | None
    redistribution_note: str


REFERENCE_DATA: dict[str, ReferenceData] = {
    "imgt_hla": ReferenceData(
        "IMGT/HLA allele reference",
        "Creative Commons Attribution-NoDerivs", LicenceBucket.RESTRICTED,
        commercial_use=True,
        redistribution_note="COMMERCIAL USE IS GRANTED and derivatives "
                            "are NOT. Reformatting, subsetting or "
                            "shipping an internal index is arguably a "
                            "derivative under NoDerivs, and mirroring is "
                            "explicitly opposed. Needs legal sign-off "
                            "rather than an engineering judgment."),
    "cpic": ReferenceData(
        "CPIC guidelines and allele frequencies",
        "CC0 1.0 Universal", LicenceBucket.PERMISSIVE,
        commercial_use=True,
        redistribution_note="Free of restriction. The logo and acronym "
                            "are separately protected and may not be "
                            "reproduced without permission."),
    "clingen_acmg_sf": ReferenceData(
        "ClinGen mirror of the secondary-findings list",
        "CC0 1.0 Universal", LicenceBucket.PERMISSIVE,
        commercial_use=True,
        redistribution_note="The route that avoids the journal table's "
                            "unresolved reuse question."),
    "pharmvar": ReferenceData(
        "PharmVar star-allele definitions", "NOT RETRIEVED",
        LicenceBucket.UNVERIFIED, commercial_use=None,
        redistribution_note="Terms are behind a client-rendered page "
                            "with no archived snapshot and no source "
                            "repository. Resolve by written enquiry."),
    "clinvar_dbsnp": ReferenceData(
        "ClinVar and dbSNP", "no archive-level restriction",
        LicenceBucket.PERMISSIVE, commercial_use=True,
        redistribution_note="The archive places no restriction, but it "
                            "also cannot grant rights it never held: "
                            "individual submitters may assert their own, "
                            "so a blanket permission does not exist."),
}


def hazardous_upgrades() -> tuple[str, ...]:
    """Dependencies where moving off the pin loses commercial rights."""
    return tuple(sorted(k for k, d in DEPENDENCIES.items()
                        if d.upgrade_is_hazardous))


def blocked() -> tuple[str, ...]:
    return tuple(sorted(k for k, d in DEPENDENCIES.items()
                        if not d.bucket_at_pin.shippable_commercially))


def audit() -> dict:
    return {
        "dependencies": len(DEPENDENCIES),
        "shippable_at_pin": sum(
            d.bucket_at_pin.shippable_commercially
            for d in DEPENDENCIES.values()),
        "blocked_at_pin": list(blocked()),
        "relicensed_after_release": sum(
            d.relicensed_after_release for d in DEPENDENCIES.values()),
        "refused_candidates": sorted(REFUSED_CANDIDATES),
        "hard_genes_without_a_permissive_caller": sorted(HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER),
        "in_house_readers": sorted(IN_HOUSE_READERS),
        "hazardous_upgrades": list(hazardous_upgrades()),
        "reference_data": len(REFERENCE_DATA),
        "reference_data_unverified": [
            k for k, r in REFERENCE_DATA.items()
            if r.bucket is LicenceBucket.UNVERIFIED],
    }
