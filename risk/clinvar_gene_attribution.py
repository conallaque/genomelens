# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which of a ClinVar variant's listed genes it is ON (ledger E-409, severity S0; 2026-11-26; revised the same day after the independent review: E-413, E-414, E-415, E-416; and E-419, 27 November, found by the re-check of that revision).

THE DEFECT. The ClinVar VCF lists every gene a variant overlaps (`GENEINFO=DLG4:1742|ACADVL:37`), in no order that says which one the variant belongs to, and the distiller kept the first. Where genes overlap, the first
listed won whatever the variant's own transcript names say: 14 ACADVL variants were counted as DLG4's (DLG4 125 where 111 is right) and a 3-star Pathogenic "very long chain acyl-CoA dehydrogenase deficiency" finding
was shown under DLG4; on the 24 November 2026 release 60,009 of the 496,583 main-table records list more than one gene, and among the pathogenic ones 39 FBXO11 variants were shown as MSH6 (a Lynch syndrome
secondary finding), 17 LPAR6 variants as RB1, and one each as MUTYH, ACTA2, TSC2, TNNI3 and GLA.

THE EVIDENCE. The VCF carries only a genomic HGVS name. The transcript-level names (`NM_000018.4:c.37C>T`, `p.Gln13Ter`) are in ClinVar's public `hgvs4variation.txt.gz`, one row per expression, with the symbol of the gene
the transcript belongs to. For each listed gene, the strongest of its CODING expressions (the file's `Type` is "coding": an NM_ transcript; a non-coding NR_, a RefSeqGene NG_ and a transcript the file types "genomic"
are not evidence, because an antisense or divergent RNA gene over a promoter, LDLR-AS1 over LDLR and RB1-DT over RB1, would otherwise take the protein gene's promoter variants):
  3     an expression with a protein change: the variant is in the gene's coding sequence;
  2     an expression at a canonical splice site (c.N+1, c.N+2, c.N-1, c.N-2);
  1.5   a promoter or UTR position (c.-N or c.*N; a range that stays inside the untranslated ends);
  1.25  any other exonic position the file gives no protein change for (a coding indel, a range that crosses the start codon);
  1     an intronic expression (c.N+k, c.N-k, k above 2).
Also read: whether a submitter CURRENTLY describes the variant on a coding transcript of that gene (the file's `Submitted` column is "Current"). It is not a position, so it never moves a variant; it settles a tie.

THE RULE (the coordinator's rulings of 26 November, from the independent review).
  (a) A variant leaves the first listed gene only for a gene with a PROTEIN CHANGE or a CANONICAL SPLICE SITE: a UTR or intron expression is never enough. Measured on the 24 November release against ClinVar's own preferred
      name (variant_summary.txt.gz): a protein-change or splice-site win agrees with it 1,786 of 1,829 times, a UTR or intron win 30 of 77. With no such gene the first listed stays ("listed_first") and the page says so.
      A tie at the strongest evidence goes to a gene on the ACMG list, then to a gene a submitter currently describes the variant on (92.5% agreement with ClinVar's name over the 1,153 tied records, against 60.1% for the
      first listed), then to the first listed; a readthrough gene (BIVM-ERCC5) never wins a tie against a part of it that is listed too.
  (b) An UNCERTAIN variant whose first listed gene is on the ACMG list and lies in that gene's PROMOTER or UTR (a c.-N or c.*N expression, and no stronger evidence there) stays on that gene, unless a submitter currently
      describes it on the gene that would take it ("acmg_uncertain"). It cannot be a finding either way; the point is that a variant ClinVar names on PTEN's promoter does not leave PTEN's uncertain list because a neighbor
      has a coding change. A splice site or a coding indel of the ACMG gene is not a promoter or UTR: it competes on its strength like any other evidence.
  (c) E-419. Nothing competes with the first listed gene when it is the ONLY listed gene with any coding expression (a UTR, intron or exonic position without a protein change, as DMPK's repeat, HBB's and VHL's
      intronic records and TERC's have, with locus symbols and antisense genes listed beside them that have no transcript expression at all): the variant stays on it, as ruling (a) says weak evidence never moves one,
      and the page says nothing, because no other gene has any evidence against it ("only_coding_gene"). Before this, those records read as "could not be told" and carried the warning: 2,550 main-table rows on the
      24 November release, 1,253 of them pathogenic. A record where only ANOTHER listed gene has weak evidence, or several do, is still "listed_first" with the warning.
Every listed gene stays in the table (`genes`), the ones the evidence names (`tx_genes`, protein change or splice site) and the ones with any coding expression (`ev_genes`) are kept beside them, so the page can say what
it did and did not decide.
"""
from __future__ import annotations

import gzip
import re
from collections.abc import Collection, Iterable, Mapping, Sequence
from typing import NamedTuple

#: c.N+1, c.N+2, c.N-1, c.N-2 (and ranges that end on one): a canonical splice site of that transcript
_SPLICE_SITE = re.compile(r"c\.[0-9_*+-]*[0-9][+-][12](?![0-9])")
#: an intronic position of a coding transcript (c.N+k, c.N-k, c.*N+k, c.-N-k): the variant is in an intron of that gene, not in its exons
_INTRONIC = re.compile(r"[0-9*][+-][0-9]")
#: a promoter or UTR position: the change lies upstream of the start codon (c.-907T>G, c.-10_-7del) or downstream of the stop codon (c.*12G>A, c.*3_*9del), and if it is a range both ends are on the same
#: side; a range that reaches the coding sequence (c.-10_5del), spans it (c.-4_*3del) or reaches an intron (c.-47+3170T>C) is not one
_UTR_POSITION = re.compile(r"^c\.(?:-[0-9]+(?:_-[0-9]+)?|\*[0-9]+(?:_\*[0-9]+)?)(?![0-9+_-])")

SINGLE = "single"                  # ClinVar lists one gene
HGVS = "hgvs"                      # several listed, decided by a protein change or a canonical splice site
LISTED_FIRST = "listed_first"      # several listed, not decided (no listed gene has such evidence and the first listed is not the only one with a coding expression, or there is no file to read): the first listed
ONLY_CODING_GENE = "only_coding_gene"  # several listed, nothing strong enough to move the variant, and the first listed gene is the only listed gene with any coding expression (E-419): the first listed, no note
ACMG_UNCERTAIN = "acmg_uncertain"  # an uncertain variant kept on its first listed ACMG gene because its position there is a promoter or UTR (ruling b)
UNKNOWN = "unknown"                # a table distilled before the attribution columns existed cannot say

PROTEIN, SPLICE, UTR, EXONIC, INTRONIC = 3.0, 2.0, 1.5, 1.25, 1.0
#: the weakest evidence that moves a variant off the first listed gene: a canonical splice site (ruling a)
MOVES_ON = SPLICE

#: the columns of `hgvs4variation.txt.gz` this reader uses, by position; a file that does not start with them is refused, not read as "no evidence"
HEADER = ["#Symbol", "GeneID", "VariationID", "AlleleID", "Type", "Assembly", "NucleotideExpression", "NucleotideChange", "ProteinExpression", "ProteinChange", "UsedForNaming", "Submitted"]


class HgvsFormatError(ValueError):
    """The expression file's column header is not the one this reader was written for (or there is none)."""


class GeneEvidence(NamedTuple):
    strength: float      # the best coding expression's strength: 3, 2, 1.5, 1.25 or 1
    current: bool        # a submitter currently describes the variant on a coding transcript of this gene


NO_EVIDENCE = GeneEvidence(0.0, False)


def parse_geneinfo(geneinfo: str) -> list[str]:
    """The gene symbols of a `GENEINFO` value (`SYMBOL:id|SYMBOL:id`), in the order ClinVar lists them."""
    out = []
    for part in (geneinfo or "").split("|"):
        sym = part.split(":")[0].strip()
        if sym:
            out.append(sym)
    return out


def expression_strength(nucleotide_change: str, protein_change: str) -> float:
    """The strength (3, 2, 1.5, 1.25 or 1) of one coding expression of a variant for its gene."""
    if (protein_change or "-") != "-":
        return PROTEIN
    nc = nucleotide_change or ""
    if _SPLICE_SITE.search(nc):
        return SPLICE
    if _INTRONIC.search(nc):
        return INTRONIC
    return UTR if _UTR_POSITION.match(nc) else EXONIC


def multi_gene_variation_ids(vcf_lines: Iterable[str]) -> set[str]:
    """The VariationIDs (the VCF's ID column) of the records that list more than one gene."""
    ids: set[str] = set()
    for line in vcf_lines:
        if not line or line[0] == "#":
            continue
        cols = line.split("\t", 8)
        if len(cols) < 8:
            continue
        i = cols[7].find("GENEINFO=")
        if i < 0:
            continue
        j = cols[7].find(";", i)
        if "|" in cols[7][i + 9:(j if j >= 0 else None)]:
            ids.add(cols[2])
    return ids


def check_header(hgvs_path: str, max_lines: int = 200) -> None:
    """Raise `HgvsFormatError` unless the expression file's column header (one of its first lines) is the expected one. The weekly job calls it on the file it has just fetched, so a changed format is
    caught before the two 200 MB VCFs are downloaded to find out; it reads a few lines, not the file."""
    opener = gzip.open if str(hgvs_path).lower().endswith((".gz", ".bgz")) else open
    with opener(hgvs_path, "rt", errors="replace") as fh:
        for i, line in enumerate(fh):
            if line.startswith("#Symbol\t"):
                if line.rstrip("\n").split("\t")[:len(HEADER)] != HEADER:
                    raise HgvsFormatError(f"unexpected hgvs4variation column header: {line[:240]!r}")
                return
            if i >= max_lines or not line.startswith("#"):
                break
    raise HgvsFormatError("the hgvs4variation file has no column header")


def load_gene_evidence(hgvs_path: str, variation_ids: Collection[str]) -> dict[str, dict[str, GeneEvidence]]:
    """{VariationID: {gene: GeneEvidence}} from ClinVar's `hgvs4variation.txt.gz`, for the given variations only (a stream: the file is about 2.5 GB uncompressed).

    Raises `HgvsFormatError` for a file whose column header is not the expected one, and lets a damaged archive raise its own error (OSError, EOFError, zlib.error): the caller must treat either as "the expression
    file cannot be used", never as "no variant has evidence"."""
    opener = gzip.open if str(hgvs_path).lower().endswith((".gz", ".bgz")) else open
    out: dict[str, dict[str, GeneEvidence]] = {}
    header_ok = False
    with opener(hgvs_path, "rt", errors="replace") as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == "#":
                if line.startswith("#Symbol\t"):
                    if line.rstrip("\n").split("\t")[:len(HEADER)] != HEADER:
                        raise HgvsFormatError(f"unexpected hgvs4variation column header: {line[:240]!r}")
                    header_ok = True
                continue
            if not header_ok:
                raise HgvsFormatError("the hgvs4variation file has no column header before its rows")
            c = line.rstrip("\n").split("\t")
            if len(c) < len(HEADER) or c[2] not in variation_ids or c[0] in ("-", "") or not c[4].startswith("coding"):
                continue
            s = expression_strength(c[7], c[9])
            cur = c[11] == "Current"
            genes = out.setdefault(c[2], {})
            have = genes.get(c[0], NO_EVIDENCE)
            genes[c[0]] = GeneEvidence(max(have.strength, s), have.current or cur)
    if not header_ok:
        raise HgvsFormatError("the hgvs4variation file has no column header")
    return out


def _demote_readthrough(tied: list[str], listed: Sequence[str]) -> list[str]:
    """A readthrough symbol (BIVM-ERCC5, RPL36A-HNRNPH2) whose parts are listed too shares their exons: it never wins a tie against them."""
    ls = set(listed)
    plain = [g for g in tied if not ("-" in g and any(part in ls for part in g.split("-")))]
    return plain or tied


def genes_with_evidence(genes: Sequence[str], evidence: Mapping[str, GeneEvidence] | None) -> tuple[str, ...]:
    """The listed genes that have ANY coding expression in the file (whatever its position), in listed order: what the `ev_genes` column keeps (E-419)."""
    ev = evidence or {}
    return tuple(g for g in genes if ev.get(g, NO_EVIDENCE).strength > 0)


def choose_gene(genes: Sequence[str], evidence: Mapping[str, GeneEvidence] | None, acmg_genes: Collection[str] = (), *, uncertain: bool = False) -> tuple[str, str, tuple[str, ...]]:
    """(the primary gene, how it was decided, the listed genes with a protein change or a canonical splice site there, in listed order).

    `genes` are the listed genes in ClinVar's order, `evidence` the per-gene evidence from `load_gene_evidence` (None when there is no expression file to read) and `uncertain` whether the variant is an uncertain one
    (ruling b). The third value is empty for a record that stays on the first listed gene because nothing decided it (`LISTED_FIRST`) or because nothing competes with it (`ONLY_CODING_GENE`)."""
    if not genes:
        return "", SINGLE, ()
    if len(genes) == 1:
        return genes[0], SINGLE, ()
    ev = evidence or {}
    first = genes[0]
    strong = tuple(g for g in genes if ev.get(g, NO_EVIDENCE).strength >= MOVES_ON)
    if strong:
        top = max(ev[g].strength for g in strong)
        tied = _demote_readthrough([g for g in strong if ev[g].strength == top], genes)
        primary = next((g for g in tied if g in acmg_genes), None) or next((g for g in tied if ev[g].current), None) or tied[0]
        how = HGVS
    else:
        # E-419: weak evidence never moves a variant, but when the first listed gene is the only one with any coding expression nothing competes with it, and there is nothing to warn about
        primary, how = first, (ONLY_CODING_GENE if genes_with_evidence(genes, ev) == (first,) else LISTED_FIRST)
    # ruling (b): the first listed gene's own best evidence must BE a promoter or UTR position (so it is never one of `strong`, and `attribution_of` can read the row back from `tx_genes`)
    if uncertain and primary != first and first in acmg_genes and ev.get(first, NO_EVIDENCE).strength == UTR and not ev[primary].current:
        return first, ACMG_UNCERTAIN, strong
    return primary, how, (strong if how == HGVS else ())


def attribution_of(gene: str, genes: Sequence[str], tx_genes: Sequence[str], has_columns: bool = True, ev_genes: Sequence[str] | None = None) -> str:
    """What a table row says about how its gene was chosen, from the row's own columns: `unknown` for a table without the columns, `single` for one listed gene, `only_coding_gene` when no gene has a protein change or a
    splice site and the first listed gene is the only listed gene with any coding expression (`ev_genes`, E-419; a table without that column cannot say it and reads as `listed_first`), `listed_first` when nothing else
    decided it, `hgvs` when the gene is one the evidence names, `acmg_uncertain` when the evidence names other genes and the row was kept on its ACMG gene."""
    if not has_columns:
        return UNKNOWN
    if not genes:
        return SINGLE
    if not tx_genes:
        return ONLY_CODING_GENE if ev_genes and tuple(ev_genes) == (gene,) and gene == genes[0] else LISTED_FIRST
    return HGVS if gene in tx_genes else ACMG_UNCERTAIN
