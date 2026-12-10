# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read per-locus sequence evidence out of a VCF/gVCF.

WHY. The evidence was always in the file and was always discarded. On the
public 30x genome: FORMAT ``DP`` and ``GQ`` on 100% of variant records, ``AD``
per allele, ``MinDP`` on every gVCF reference block, and the caller with its
exact command line in the header. Interpretation received a two-character
genotype string.

This module does not call variants and does not add findings. It answers one
question per locus -- "what does this callset actually say here, and who said
it" -- and hands back a :class:`core.findings.LocusEvidence`.

Reads are indexed point lookups when a ``.tbi``/``.csi`` is present, which it
is for the validation genome, so asking about fifty loci costs fifty seeks
rather than a 397 MB scan. htslib resolves ``END`` on reference blocks, so a
one-base query returns the block that spans it -- verified against a block
covering 27,074 bp.
"""
from __future__ import annotations

import gzip
import logging
import re

from core.caller_profile import UNKNOWN, capability_for
from core.findings import LocusEvidence, assign_state, variant_class_of
from core.variant_norm import NormalizationError

logger = logging.getLogger(__name__)

# Header keys that name the program which produced the calls, most specific
# first. Resolution happens AFTER the whole header is read, not on first match:
# `##source=` appears before `##bcftoolsVersion=` in the validation genome, so
# first-wins let a generic vendor string shadow the actual caller. That failed
# safe -- an unrecognized caller supports no negative claim -- but it reported
# the wrong provenance, and provenance is the point.
_CALLER_KEYS: tuple[tuple[str, str], ...] = (
    ("bcftools_callversion", "bcftools"),
    ("deepvariant_version", "deepvariant"),
    ("gatkcommandline", "gatk"),
    ("dragenversion", "dragen"),
    ("dragencommandline", "dragen"),
    ("bcftoolsversion", "bcftools"),
    ("source", ""),          # generic vendor string; last resort
)


#: GATK tools that make germline calls. A GATK file's header carries one `##GATKCommandLine` line for EACH tool that touched it (HaplotypeCaller, then
#: GenotypeGVCFs, then SelectVariants, VariantFiltration...), and only the first group says who made the calls.
_GATK_CALLING_TOOLS = ("haplotypecaller", "haplotypecallerspark", "genotypegvcfs", "unifiedgenotyper")


def _gatk_caller(lines: list[str]) -> dict | None:
    """The GATK command line that made a file's calls, from every `##GATKCommandLine` value in its header.

    HaplotypeCaller is preferred: it is the tool whose assembly the evidence rests on, and a later GenotypeGVCFs, SelectVariants or VariantFiltration step in the same
    header re-genotypes, subsets or filters what it produced. Failing that, the first calling tool, then the first line. `tool`, `version` (the `Version=` value, not the
    whole line) and `command` are returned."""
    parsed = []
    for raw in lines:
        tool = re.search(r"ID=([^,>]+)", raw)
        version = re.search(r'Version="?([^",>]+)', raw)
        command = re.search(r'CommandLine="(.*?)"(?:,Version=|,Date=|>)', raw)
        parsed.append({"tool": tool.group(1) if tool else "", "version": version.group(1).strip() if version else "",
                       "command": command.group(1) if command else ""})
    for want in ("haplotypecaller",):
        for p in parsed:
            if p["tool"].lower() == want:
                return p
    for p in parsed:
        if p["tool"].lower() in _GATK_CALLING_TOOLS:
            return p
    return parsed[0] if parsed else None


def header_provenance(path: str) -> dict:
    """Caller, version, command line and reference, read from the header.

    Returned as data rather than interpreted here, so a run records what
    produced its calls even when the caller is one this repository has no
    capability profile for.

    A GATK header names the tool that made the calls (`caller_tool`) and its version: the HaplotypeCaller line when there is one (see `_gatk_caller`), so a
    HaplotypeCaller gVCF reaches the HaplotypeCaller capability profile and not the generic GATK one, and `caller_version` is the `Version=` value, not the whole line.
    """
    out = {"caller_token": "", "caller_version": "", "caller_command": "", "caller_tool": "",
           "source": "", "reference": "", "filters": [], "header_lines": 0}
    seen: dict[str, str] = {}
    gatk_lines: list[str] = []
    opener = gzip.open if str(path).lower().endswith((".gz", ".bgz")) else open
    try:
        with opener(path, "rt", errors="ignore") as f:
            for line in f:
                if not line.startswith("#"):
                    break
                out["header_lines"] += 1
                low = line.lower()
                val = line.split("=", 1)[1].strip() if "=" in line else ""
                if low.startswith("##source=") and not out["source"]:
                    out["source"] = val
                elif low.startswith("##reference=") and not out["reference"]:
                    out["reference"] = val
                elif low.startswith("##filter=<id="):
                    m = re.search(r"ID=([^,>]+)", line)
                    if m and m.group(1) not in out["filters"]:
                        out["filters"].append(m.group(1))
                for key, _tok in _CALLER_KEYS:
                    if low.startswith(f"##{key}") and key not in seen:
                        seen[key] = val
                if low.startswith("##gatkcommandline="):
                    gatk_lines.append(val)
                if (low.startswith("##bcftools_callcommand")
                        or low.startswith("##bcftoolscommand")) and \
                        not out["caller_command"]:
                    out["caller_command"] = val[:400]
    except OSError:
        return out
    for key, token in _CALLER_KEYS:
        if key in seen:
            out["caller_token"] = token or seen[key]
            out["caller_version"] = seen[key] if token else ""
            break
    if out["caller_token"] == "gatk" and (gatk := _gatk_caller(gatk_lines)):
        out["caller_tool"] = gatk["tool"]
        out["caller_version"] = gatk["version"]
        if gatk["tool"].lower() == "haplotypecaller":
            out["caller_token"] = "haplotypecaller"
        if gatk["command"] and not out["caller_command"]:
            out["caller_command"] = gatk["command"][:400]
    if not out["caller_token"] and out["source"]:
        out["caller_token"] = out["source"]
    return out


def capability_from_header(path: str):
    """The declared capability of whatever produced this callset."""
    p = header_provenance(path)
    if not p["caller_token"]:
        return UNKNOWN, p
    return capability_for(p["caller_token"], p["caller_version"]), p


#: ALT placeholders a gVCF writes on a reference block or beside a real ALT:
#: DeepVariant/Strelka use `<*>`, GATK uses `<NON_REF>`, bcftools and others
#: use `*` for an overlapping deletion. None of them is a called variant, so a
#: record whose only ALTs are these is a REFERENCE BLOCK. Treating it as a
#: variant record meant a DeepVariant or GATK gVCF block never reached the
#: reference-block path at all.
_NON_VARIANT_ALTS = frozenset({"<*>", "<NON_REF>", "<NON-REF>", "*"})


def _real_alts(rec) -> tuple:
    """The record's ALT alleles that are actual variants."""
    return tuple(a for a in (rec.alts or ()) if str(a).upper() not in
                 {x.upper() for x in _NON_VARIANT_ALTS})


class EvidenceReader:
    """Per-locus evidence from one callset.

    Not a variant caller. Every method answers a question about a locus the
    caller already reported on, or reports honestly that it did not.
    """

    def __init__(self, path: str, assembly: str = "GRCh38"):
        self.path = str(path)
        self.assembly = assembly
        self.capability, self.provenance = capability_from_header(self.path)
        self._vf = None
        self._indexed = False
        self._contig_map: dict[str, str] = {}
        try:
            import pysam
            self._vf = pysam.VariantFile(self.path)
            self._indexed = self._vf.index is not None
            for c in self._vf.header.contigs:
                self._contig_map[str(c).replace("chr", "").upper()] = str(c)
        except (ImportError, OSError, ValueError):
            self._vf = None

    # ── contig naming ──
    def resolve_contig(self, chrom: str) -> str | None:
        key = str(chrom).replace("chr", "").upper()
        if key in ("M", "MT"):
            for cand in ("MT", "M"):
                if cand in self._contig_map:
                    return self._contig_map[cand]
        return self._contig_map.get(key)

    @property
    def available(self) -> bool:
        return self._vf is not None and self._indexed

    def close(self) -> None:
        try:
            if self._vf is not None:
                self._vf.close()
        except OSError:
            pass
        self._vf = None

    def __enter__(self) -> "EvidenceReader":
        return self

    def __exit__(self, *_exc) -> None:
        self.close()

    # ── the one question ──
    def at(self, chrom: str, pos: int, ref: str, alt: str) -> LocusEvidence:
        """Evidence for one asked-about variant.

        ``pos``/``ref``/``alt`` are the target's canonical left-aligned form.
        The record found may be a variant call, a reference block, or nothing.
        """
        vclass = variant_class_of(ref, alt)
        base = dict(assembly=self.assembly, chrom=str(chrom), pos=int(pos),
                    ref=ref, alt=alt, variant_class=vclass,
                    capability=self.capability)

        contig = self.resolve_contig(chrom)
        if not self.available or contig is None:
            ev = LocusEvidence(evidence_source="absent", **base)
            st, why = assign_state(ev)
            return LocusEvidence(evidence_source="absent", state=st,
                                 reason=why, **base)

        rec = self._spanning_record(contig, int(pos))
        if rec is None:
            ev = LocusEvidence(evidence_source="absent", **base)
            st, why = assign_state(ev)
            return LocusEvidence(evidence_source="absent", state=st,
                                 reason=why, **base)

        ev = self._evidence_from_record(rec, base, alt)
        st, why = assign_state(ev)
        return LocusEvidence(**{**ev.__dict__, "state": st, "reason": why})

    def region_depth(self, chrom: str, start: int, end: int) -> dict | None:
        """Base-weighted read depth over [start, end] (1-based, inclusive).

        A reference block counts its MIN_DP (the depth it guarantees across
        its span), a variant record its DP, a no-call genotype zero, and a
        base no record covers zero. `covered_fraction` is the share of bases
        some record spans, so a caller can tell a gVCF (blocks everywhere)
        from a variant-only VCF, where low depth means "not reported", not
        "no DNA". None when the file cannot be queried.
        """
        contig = self.resolve_contig(chrom)
        if not self.available or contig is None or end < start:
            return None
        total = covered = 0.0
        n_blocks = n_records = 0
        try:
            for r in self._vf.fetch(contig, start - 1, end):
                lo, hi = max(start, int(r.pos)), min(end, int(r.stop))
                if lo > hi:
                    continue
                smp = dict(list(r.samples.values())[0]) if r.samples else {}
                gt = smp.get("GT")
                nocall = isinstance(gt, (tuple, list)) and all(a is None for a in gt)
                is_block = not _real_alts(r)
                dp = _as_int(smp.get("MIN_DP")) if is_block else None
                if dp is None:
                    dp = _as_int(smp.get("DP"))
                if nocall or dp is None:
                    dp = 0
                n_records += 1
                n_blocks += int(is_block)
                total += dp * (hi - lo + 1)
                covered += hi - lo + 1
        except (ValueError, OSError):
            return None
        span = end - start + 1
        return {"mean_depth": total / span, "covered_fraction": min(1.0, covered / span),
                "n_records": n_records, "n_blocks": n_blocks}

    # ── internals ──
    def _spanning_record(self, contig: str, pos: int):
        """The record covering ``pos``, preferring a variant call over a block.

        A gVCF can carry both a call and an enclosing block; the call is the
        more specific statement.
        """
        best_block = None
        try:
            for r in self._vf.fetch(contig, max(0, pos - 1), pos):
                if not (r.start <= pos - 1 < max(r.stop, r.start + 1)):
                    continue
                if _real_alts(r):
                    return r
                best_block = best_block or r
        except (ValueError, OSError):
            return None
        return best_block

    def _evidence_from_record(self, rec, base: dict, target_alt: str) -> LocusEvidence:
        info = dict(rec.info) if rec.info is not None else {}
        smp = None
        try:
            if rec.samples:
                smp = dict(list(rec.samples.values())[0])
        except Exception as exc:
            logger.warning("reading the sample columns of a VCF record failed (%s: %s); the evidence is read "
                           "without the sample's genotype and depth", type(exc).__name__, exc)
            smp = None
        smp = smp or {}

        gt = smp.get("GT")
        gt_str = ("/".join("." if a is None else str(a) for a in gt)
                  if isinstance(gt, (tuple, list)) else None)
        dp = _as_int(smp.get("DP"))
        if dp is None:
            dp = _as_int(info.get("DP"))
        gq = _as_int(smp.get("GQ"))
        ad = smp.get("AD")
        ad_t = (tuple(int(x) for x in ad if x is not None)
                if isinstance(ad, (tuple, list)) else None)
        filt = ";".join(rec.filter.keys()) if rec.filter and len(rec.filter) else "PASS"

        # ── reference block ──
        if not _real_alts(rec):
            # E-862: THE BLOCK'S DEPTH IS THE LOWEST OF WHAT THE PRODUCER STATES. GATK and DRAGEN write FORMAT MIN_DP (and a mean DP), older producers INFO MinDP, and DeepVariant writes FORMAT MIN_DP and no
            # DP at all, so a reader that took INFO MinDP or FORMAT DP alone found no depth in a DeepVariant gVCF and gave no negative anywhere. Every value present counts, the minimum is the guarantee.
            stated = [x for x in (_as_int(smp.get("MIN_DP")), _as_int(info.get("MinDP")), dp) if x is not None]
            mindp = min(stated) if stated else None
            if dp is None:
                dp = mindp
            return LocusEvidence(
                evidence_source="reference_block", genotype=gt_str,
                zygosity="hom_ref" if gt_str in ("0/0", "0|0") else None,
                alt_dosage=None, depth=dp, allele_depths=ad_t,
                genotype_quality=gq, filter_status=filt,
                min_block_depth=mindp,
                block_span=(int(rec.pos), int(rec.stop)),
                observed_alleles=(), **base)

        # ── variant record ──
        alts = tuple(str(a) for a in rec.alts)
        # Index of the asked-about ALT among this record's alleles. Compared on
        # the record's own coordinates, so a target written in a different but
        # equivalent representation simply does not match -- which is reported,
        # not guessed at.
        alt_idx = None
        if str(rec.ref).upper() == str(base["ref"]).upper() and int(rec.pos) == base["pos"]:
            for i, a in enumerate(alts):
                if a.upper() == str(target_alt).upper():
                    alt_idx = i + 1
                    break
        dosage = None
        if alt_idx is not None and isinstance(gt, (tuple, list)):
            called = [a for a in gt if a is not None]
            dosage = sum(1 for a in called if a == alt_idx) if called else None
        alt_depth = None
        af = None
        if ad_t and alt_idx is not None and alt_idx < len(ad_t):
            alt_depth = ad_t[alt_idx]
            tot = sum(ad_t)
            af = (alt_depth / tot) if tot else None
        zyg = None
        if dosage == 2:
            zyg = "hom_alt"
        elif dosage == 1:
            zyg = "het"
        elif dosage == 0:
            zyg = "hom_ref"
        return LocusEvidence(
            evidence_source="variant_record", genotype=gt_str, zygosity=zyg,
            alt_dosage=dosage, depth=dp, allele_depths=ad_t,
            alt_depth=alt_depth, allele_fraction=af, genotype_quality=gq,
            filter_status=filt, min_block_depth=None,
            block_span=None, observed_alleles=alts, **base)


def _as_int(v):
    if v is None:
        return None
    if isinstance(v, (tuple, list)):
        v = v[0] if v else None
    try:
        return int(v)
    except (TypeError, ValueError):
        return None


# ── the callset's own evidence, readable from modules that never see the reader ──
#
# `EvidenceReader` was handed only to the carrier panel. Every other consumer
# that needs "what does THIS callset say at this position" -- depth, a covering
# reference block, the caller's own capability -- had no way to ask, so a
# module deciding whether a deletion is absent could only fall back on a
# producer-supplied region mask. A whole-genome gVCF from a local-assembly
# caller (DeepVariant, GATK, Strelka) already states it: a reference block at
# adequate depth excludes a short indel, and `assign_state` encodes exactly
# that rule per caller. The pipeline installs its reader here once, the same
# way it installs the callable-region mask.
_ACTIVE_READER = None
_REF_CACHE: dict = {}


def active_reader():
    """The installed reader, or None."""
    return _ACTIVE_READER


def set_active_reader(reader) -> None:
    global _ACTIVE_READER
    _ACTIVE_READER = reader


import contextlib as _contextlib


@_contextlib.contextmanager
def use_reader(reader):
    """Install `reader` for the duration of the block, then restore."""
    global _ACTIVE_READER
    previous = _ACTIVE_READER
    _ACTIVE_READER = reader
    try:
        yield reader
    finally:
        _ACTIVE_READER = previous


def indel_dose_from_evidence(rsid: str, reader=None) -> int | None:
    """Copies of a curated INDEL's alternate allele as the callset's own
    evidence states them, or None.

    Returns the called ALT count when a variant record matches the curated
    allele with adequate quality, 0 when the callset's evidence supports a
    negative for this variant class (a covering reference block at adequate
    depth from a caller that performs local reassembly, or a variant record at
    the position that does not carry the allele), and None for every other
    state -- no record, low quality, thin depth, a pileup caller whose blocks
    do not exclude an indel, an unidentified caller. The caller's capability
    decides; nothing here assumes it.
    """
    reader = reader or _ACTIVE_READER
    if reader is None or not getattr(reader, "available", False):
        return None
    from core.position_resolver import norm_build
    if norm_build(getattr(reader, "assembly", "grch38")) != "grch38":
        return None                      # E-860 family: the registry position below is GRCh38; a callset of another or an unreadable build is not asked at it (a block over the wrong place reads as "no variant")
    try:
        from core.rsid_coordinates import lookup
        from core.variant_norm import Reference, normalize
        from core.findings import EvidenceState
        c = lookup(rsid)
        if c is None or not c.chrom or not c.pos:
            return None
        ref = (c.ref or "").strip().upper()
        alts = [a for a in (c.alt or "").strip().upper().split(",") if a]
        if "ref" not in _REF_CACHE:
            _REF_CACHE["ref"] = Reference()
        fa = _REF_CACHE["ref"]
        pos = int(c.pos)
        if ref and not alts:            # SPDI deletion: anchor on the base before
            anchor = fa.fetch(c.chrom, pos - 2, pos - 1)
            vpos, vref, valt = pos - 1, anchor + ref, anchor
        elif alts and not ref:          # SPDI insertion: anchor on the base at pos
            anchor = fa.fetch(c.chrom, pos - 1, pos)
            vpos, vref, valt = pos, anchor, anchor + alts[0]
        elif ref and alts:
            vpos, vref, valt = pos, ref, alts[0]
        else:
            return None
        if len(vref) == len(valt):
            return None                  # a substitution is not this path
        can = normalize(fa, c.chrom, vpos, vref, valt)
        ev = reader.at(can.chrom, can.pos, can.ref, can.alt)
    except NormalizationError:
        return None
    except Exception as exc:
        logger.warning("reading the callset's evidence for the indel %s failed (%s: %s); no dose is taken from "
                       "the evidence", rsid, type(exc).__name__, exc)
        return None
    if ev.state is EvidenceState.POSITIVE and ev.alt_dosage in (1, 2):
        return int(ev.alt_dosage)
    if ev.state is EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE:
        return 0
    return None
