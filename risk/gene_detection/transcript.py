# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One transcript: where a variant sits and what it does. HGVS names, consequence class, exon/intron position.

The model is deliberately small: ONE transcript per gene (the MANE Select transcript), exons and CDS limits in GRCh38 coordinates, and the
reference sequence of every exon plus a flank. It needs no reference genome at run time. The reference sequence is vendored with its
provenance (data/gene_detection), so a clean clone annotates identically.

All naming is done in a TRANSCRIPT-ORIENTED coordinate system, "t-space": t = g for a plus-strand gene and t = -g for a minus-strand gene,
with every base complemented in the minus case. Ascending t then runs 5' to 3' along the transcript, exons are ascending intervals, the
HGVS 3' rule is "shift toward higher t", and an HGVS allele is just the t-space allele. Strand handling therefore lives in `to_t`,
`obase` and the one allele conversion in `annotate`, and nowhere else. That is the same discipline the audits applied to allele letters:
a coding-strand letter read as a plus-strand letter is a silent wrong answer.

Consequence terms follow the Sequence Ontology names Ensembl VEP and ClinVar use, ranked by VEP's severity order with one deliberate
change: a frameshift outranks a stop-gained, because "frameshift" is what the DNA change IS even when its new frame ends at once. The
strongest consequence is the one reported as the variant type; splice_region_variant is carried as a flag, not as a type, so a synonymous
or missense change near a splice site still reads as synonymous or missense.
"""
from __future__ import annotations

import bisect
import hashlib
from dataclasses import dataclass, field

from .seq import aa3, comp, is_acgt, plus_left, revcomp, shift, translate, trim_allele

#: strongest first (Ensembl VEP severity order, restricted to what a single-transcript small-variant annotator can say)
SEVERITY = (
    "splice_acceptor_variant", "splice_donor_variant", "start_lost", "frameshift_variant", "stop_gained", "stop_lost",
    "inframe_insertion", "inframe_deletion", "protein_altering_variant", "missense_variant", "splice_region_variant",
    "stop_retained_variant", "synonymous_variant", "5_prime_UTR_variant", "3_prime_UTR_variant", "intron_variant",
    "upstream_gene_variant", "downstream_gene_variant",
)
_RANK = {t: i for i, t in enumerate(SEVERITY)}

#: the report's variant-type vocabulary
TYPE_OF = {
    "splice_acceptor_variant": "splice", "splice_donor_variant": "splice", "start_lost": "start lost", "stop_gained": "nonsense",
    "frameshift_variant": "frameshift", "stop_lost": "stop lost", "inframe_insertion": "inframe indel",
    "inframe_deletion": "inframe indel", "protein_altering_variant": "protein altering", "missense_variant": "missense",
    "splice_region_variant": "splice region", "stop_retained_variant": "synonymous", "synonymous_variant": "synonymous",
    "5_prime_UTR_variant": "5' UTR", "3_prime_UTR_variant": "3' UTR", "intron_variant": "intronic",
    "upstream_gene_variant": "outside transcript", "downstream_gene_variant": "outside transcript",
}

#: HGVS splice-region definition used by Ensembl: 1-3 bases into the exon, 3-8 bases into the intron
EXON_SIDE, INTRON_SIDE = 3, (3, 8)
#: anything bigger than this, or touching more than one exon, is named but not translated
LARGE_ALLELE = 100


@dataclass(frozen=True)
class Annotation:
    hgvs_c: str                     # "c.68_69del"; transcript-strand alleles
    hgvs_p: str                     # "p.Glu23ValfsTer17"; "" for non-coding consequences; "p.?" when a coding effect cannot be named
    effect: str                     # what the report shows in its Effect column
    variant_type: str               # one of TYPE_OF's values, or "complex"
    consequence: str                # strongest Sequence Ontology term
    consequences: tuple             # every term, strongest first
    location: str                   # "exon 2 of 23", "intron 9 of 22", "outside the transcript"
    exon: int | None                # transcript-order exon number when the variant is in an exon
    legacy_exon: str | None         # traditional numbering where it differs (BRCA1 has no exon 4)
    splice_region: bool
    intron_distance: int            # bases from the nearest exon for an intronic variant, else 0
    normalized: tuple               # (pos, ref, alt) plus strand, minimal, shifted left: the matching form
    ref_check: str                  # "match", "mismatch" (REF differs from the vendored reference) or "unchecked" (outside the vendored windows)
    flags: tuple = field(default_factory=tuple)


@dataclass(frozen=True)
class _Loc:
    kind: str                       # exon | intron | upstream | downstream
    index: int                      # exon number (1-based); for an intron, the number of the exon before it
    d_up: int = 0                   # introns: distance after the previous exon
    d_down: int = 0                 # introns: distance before the next exon


class GeneModel:
    """A single transcript, ready to annotate small variants."""

    def __init__(self, d: dict):
        self.symbol: str = d["symbol"]
        self.chrom: str = str(d["chrom"])
        self.strand: int = int(d["strand"])
        self.ensembl_transcript: str = d["ensembl_transcript"]
        self.refseq_transcript: str = d["refseq_transcript"]
        self.refseq_protein: str = d.get("refseq_protein", "")
        self.ensembl_protein: str = d.get("ensembl_protein", "")
        self.protein_length: int = int(d["protein_length"])
        self.protein_sha256: str = d.get("protein_sha256", "")
        self.legacy_exon_labels: list | None = d.get("legacy_exon_labels")
        #: the codon translation starts on. ATG for almost every gene; a few transcripts (WT1's MANE Select) are annotated with a near-cognate
        #: start such as CTG, read as the initiator methionine. Declared per gene in genes.json, never guessed from the sequence.
        self.start_codon: str = d.get("start_codon", "ATG")
        self.exons_g: list[tuple[int, int]] = [(int(a), int(b)) for a, b in d["exons"]]      # transcript order, genomic (lo, hi)
        self.cds_start_g: int = int(d["cds"]["start"])                                       # first base of the start codon
        self.cds_end_g: int = int(d["cds"]["end"])                                           # last base of the stop codon
        self._windows = sorted((int(lo), int(hi), seq.upper()) for lo, hi, seq in d["windows"])
        self._wlo = [w[0] for w in self._windows]
        for lo, hi, seq in self._windows:
            if len(seq) != hi - lo + 1:
                raise ValueError(f"{self.symbol}: window {lo}-{hi} has {len(seq)} bases")

        # exons in t-space, ascending
        self._a, self._b = [], []
        for lo, hi in self.exons_g:
            ta, tb = (lo, hi) if self.strand > 0 else (-hi, -lo)
            self._a.append(ta)
            self._b.append(tb)
        if any(self._a[i] >= self._a[i + 1] for i in range(len(self._a) - 1)):
            raise ValueError(f"{self.symbol}: exons are not in transcript order")
        self._off = [0]
        for a, b in zip(self._a, self._b):
            self._off.append(self._off[-1] + (b - a + 1))
        self.n_exons = len(self._a)
        self.mrna_len = self._off[-1]
        self._s_t, self._e_t = self.to_t(self.cds_start_g), self.to_t(self.cds_end_g)
        self._mrna: str | None = None

        # canonical splice dinucleotides and splice-region spans, t-space
        self._donor, self._acceptor, self._sregion = [], [], []
        for i in range(self.n_exons):
            if i < self.n_exons - 1:
                self._donor.append((self._b[i] + 1, self._b[i] + 2, i + 1))
                self._sregion.append((self._b[i] - EXON_SIDE + 1, self._b[i]))
                self._sregion.append((self._b[i] + INTRON_SIDE[0], self._b[i] + INTRON_SIDE[1]))
            if i > 0:
                self._acceptor.append((self._a[i] - 2, self._a[i] - 1, i + 1))
                self._sregion.append((self._a[i] - INTRON_SIDE[1], self._a[i] - INTRON_SIDE[0]))
                self._sregion.append((self._a[i], self._a[i] + EXON_SIDE - 1))

    # ── coordinates ────────────────────────────────────────────────────────────────────────────────────────────────
    def to_t(self, g: int) -> int:
        return g if self.strand > 0 else -g

    def to_g(self, t: int) -> int:
        return t if self.strand > 0 else -t

    def span_g(self) -> tuple[int, int]:
        """Genomic span of the transcript, 1-based inclusive."""
        return min(lo for lo, _ in self.exons_g), max(hi for _, hi in self.exons_g)

    def plus_base(self, g: int) -> str | None:
        i = bisect.bisect_right(self._wlo, g) - 1
        if i < 0:
            return None
        lo, hi, seq = self._windows[i]
        return seq[g - lo] if g <= hi else None

    def obase(self, t: int) -> str | None:
        b = self.plus_base(self.to_g(t))
        if b is None or self.strand > 0:
            return b
        return comp(b)

    def plus_left_key(self, pos: int, ref: str, alt: str) -> tuple[int, str, str]:
        """The matching form of a plus-strand allele: minimal and shifted left wherever the vendored sequence reaches."""
        return plus_left(pos, ref, alt, self.plus_base)

    # ── transcript sequence ────────────────────────────────────────────────────────────────────────────────────────
    @property
    def mrna(self) -> str:
        if self._mrna is None:
            parts = []
            for a, b in zip(self._a, self._b):
                seg = [self.obase(t) for t in range(a, b + 1)]
                if None in seg:
                    raise ValueError(f"{self.symbol}: exon {a}-{b} is not covered by the vendored sequence")
                parts.append("".join(seg))
            self._mrna = "".join(parts)
        return self._mrna

    def _tx(self, t: int) -> int | None:
        """1-based transcript position of an exonic t, else None."""
        i = bisect.bisect_right(self._a, t) - 1
        if i < 0 or t > self._b[i]:
            return None
        return self._off[i] + (t - self._a[i]) + 1

    @property
    def s_tx(self) -> int:
        return self._tx(self._s_t)

    @property
    def e_tx(self) -> int:
        return self._tx(self._e_t)

    @property
    def cds(self) -> str:
        return self.mrna[self.s_tx - 1:self.e_tx]

    def _translate(self, dna: str, to_stop: bool = False) -> str:
        """`seq.translate`, with a declared non-ATG start codon read as the initiator methionine (translation begins on it)."""
        p = translate(dna, to_stop=to_stop)
        if self.start_codon != "ATG" and p and dna[:3] == self.start_codon:
            p = "M" + p[1:]
        return p

    @property
    def protein(self) -> str:
        """The reference protein without the stop. Verified against the vendored sha256 and length."""
        p = self._translate(self.cds)
        return p[:-1] if p.endswith("*") else p

    def check(self) -> list[str]:
        """Self-consistency of the vendored model; an empty list means it translates to the recorded protein."""
        out = []
        if len(self.cds) % 3:
            out.append("CDS length is not a multiple of 3")
        p = self.protein
        if "*" in p:
            out.append("internal stop codon in the reference CDS")
        if len(p) != self.protein_length:
            out.append(f"protein is {len(p)} aa, record says {self.protein_length}")
        if self.protein_sha256 and hashlib.sha256(p.encode()).hexdigest() != self.protein_sha256:
            out.append("protein sha256 differs from the record")
        if not self.cds.startswith(self.start_codon):
            out.append(f"CDS does not start with {self.start_codon}")
        if translate(self.cds)[-1:] != "*":
            out.append("CDS does not end in a stop codon")
        return out

    # ── where is it ────────────────────────────────────────────────────────────────────────────────────────────────
    def _locate(self, t: int) -> _Loc:
        if t < self._a[0]:
            return _Loc("upstream", 0, d_down=self._a[0] - t)
        if t > self._b[-1]:
            return _Loc("downstream", self.n_exons, d_up=t - self._b[-1])
        i = bisect.bisect_right(self._a, t) - 1
        if t <= self._b[i]:
            return _Loc("exon", i + 1)
        return _Loc("intron", i + 1, d_up=t - self._b[i], d_down=self._a[i + 1] - t)

    def _cpos_exonic(self, tx: int) -> str:
        s, e = self.s_tx, self.e_tx
        if tx < s:
            return str(tx - s)
        if tx > e:
            return f"*{tx - e}"
        return str(tx - s + 1)

    def cpos(self, t: int) -> str:
        """HGVS c. position of a t-space base: 68, -19, *10, 4986+1, 5075-2, -19+1, *10+5."""
        loc = self._locate(t)
        if loc.kind == "exon":
            return self._cpos_exonic(self._tx(t))
        if loc.kind == "upstream":
            return self._cpos_exonic(1 - loc.d_down)
        if loc.kind == "downstream":
            return self._cpos_exonic(self.mrna_len + loc.d_up)
        i = loc.index - 1
        if loc.d_up <= loc.d_down:                       # the middle base of an odd intron is counted from the 5' exon
            return f"{self._cpos_exonic(self._tx(self._b[i]))}+{loc.d_up}"
        return f"{self._cpos_exonic(self._tx(self._a[i + 1]))}-{loc.d_down}"

    def _legacy(self, exon: int) -> str | None:
        if not self.legacy_exon_labels:
            return None
        lab = str(self.legacy_exon_labels[exon - 1])
        return lab if lab != str(exon) else None

    def _where(self, loc: _Loc) -> str:
        if loc.kind == "exon":
            leg = self._legacy(loc.index)
            return f"exon {loc.index} of {self.n_exons}" + (f" (traditional exon {leg})" if leg else "")
        if loc.kind == "intron":
            return f"intron {loc.index} of {self.n_exons - 1}"
        return "outside the transcript"

    # ── the annotator ──────────────────────────────────────────────────────────────────────────────────────────────
    def annotate(self, pos: int, ref: str, alt: str) -> Annotation | None:
        """Annotate one plus-strand allele (VCF POS, REF, ALT). None for a symbolic, empty or reference allele."""
        ref, alt = ref.upper(), alt.upper()
        if not (is_acgt(ref) and is_acgt(alt)) or ref == alt:
            return None
        flags: list[str] = []

        # REF against the vendored reference: a mismatch means a different build, a swapped REF/ALT, or a bad record
        ref_check = "unchecked"
        got = [self.plus_base(pos + i) for i in range(len(ref))]
        if None not in got:
            ref_check = "match" if "".join(got) == ref else "mismatch"
        norm = self.plus_left_key(pos, ref, alt)

        p, r, a = trim_allele(pos, ref, alt)
        L = len(r)
        if self.strand > 0:
            t0, ro, ao = p, r, a
        else:
            t0, ro, ao = -(p + L - 1), revcomp(r), revcomp(a)
        t0, ro, ao, complete = shift(t0, ro, ao, self.obase, +1)
        if not complete:
            flags.append("not_normalized")
        L = len(ro)
        end_t = t0 + L - 1                                            # t0 - 1 for an insertion

        dup = None
        if not ro and ao:                                             # an insertion that copies what precedes it is a duplication
            n_ins = len(ao)
            before = [self.obase(t0 - n_ins + i) for i in range(n_ins)]
            if None not in before and "".join(before) == ao:
                dup = (t0 - n_ins, t0 - 1)
        hgvs_c = self._name_dna(t0, ro, ao, end_t, dup)

        # position classes -------------------------------------------------------------------------------------------
        # The span a change is judged over: the bases it replaces; for a duplication, the bases it copies (an extra copy of a splice
        # site or of an exon is a change to that site or exon, which is how ClinVar reads it); for any other insertion, the gap between
        # two bases.
        span = (t0, end_t) if L else dup
        if span:
            lo_, hi_ = span
            loc0, loc1 = self._locate(lo_), self._locate(hi_)
            exons_hit = [i + 1 for i in range(self.n_exons) if self._a[i] <= hi_ and self._b[i] >= lo_]
            inside_one = len(exons_hit) == 1 and self._a[exons_hit[0] - 1] <= lo_ and hi_ <= self._b[exons_hit[0] - 1]
        else:                                                         # an insertion sits between t0 - 1 and t0
            loc0, loc1 = self._locate(t0 - 1), self._locate(t0)
            ex0 = loc0.index if loc0.kind == "exon" else None
            ex1 = loc1.index if loc1.kind == "exon" else None
            exons_hit = sorted({x for x in (ex0, ex1) if x})
            inside_one = ex0 is not None and ex0 == ex1
        terms: list[str] = []

        def hits(sp) -> bool:
            lo, hi = sp
            if span:
                return span[0] <= hi and span[1] >= lo
            return lo <= t0 - 1 <= hi or lo <= t0 <= hi

        for t1, t2, _ in self._donor:
            if (span and span[0] <= t2 and span[1] >= t1) or (not span and t0 - 1 == t1 and t0 == t2):
                terms.append("splice_donor_variant")
        for t1, t2, _ in self._acceptor:
            if (span and span[0] <= t2 and span[1] >= t1) or (not span and t0 - 1 == t1 and t0 == t2):
                terms.append("splice_acceptor_variant")
        splice_region = any(hits(sp) for sp in self._sregion)
        canonical_hit = any(t in ("splice_donor_variant", "splice_acceptor_variant") for t in terms)

        large = L > LARGE_ALLELE or len(ao) > LARGE_ALLELE
        coding_hgvs_p = ""
        if inside_one and not large:
            coding_terms, coding_hgvs_p = self._coding(t0, ro, ao, L)
            terms += coding_terms
        elif exons_hit:
            # touches an exon without lying wholly inside one (or is large): named, not translated
            if len(exons_hit) > 1 or large:
                flags.append("spans_exons" if len(exons_hit) > 1 else "large_allele")
            else:
                flags.append("spans_exon_boundary")
            if span:
                coding_hgvs_p = "p.?"
                if not canonical_hit:
                    terms.append("protein_altering_variant")
            else:
                terms.append("intron_variant")                         # an insertion at an exon edge changes no residue by itself
        elif "upstream" in (loc0.kind, loc1.kind):
            terms.append("upstream_gene_variant")
        elif "downstream" in (loc0.kind, loc1.kind):
            terms.append("downstream_gene_variant")
        else:
            terms.append("intron_variant")
        if splice_region:
            terms.append("splice_region_variant")

        terms = sorted(set(terms), key=lambda t: _RANK[t])
        core = [t for t in terms if t != "splice_region_variant"]
        primary = core[0] if core else "splice_region_variant"
        vtype = TYPE_OF[primary]
        if primary == "intron_variant" and splice_region:
            vtype = "splice region"
        if primary == "protein_altering_variant" and any(f in flags for f in ("spans_exons", "spans_exon_boundary", "large_allele")):
            vtype = "complex"

        # the strongest location label: exon of the first touched base if exonic, else the intron
        if inside_one:
            loc = _Loc("exon", exons_hit[0])
        elif loc0.kind == "exon" or loc1.kind == "exon":
            loc = loc0 if loc0.kind == "exon" else loc1
        else:
            loc = loc0 if loc0.kind == "intron" else loc1 if loc1.kind == "intron" else loc0
        where = self._where(loc)
        exon_no = loc.index if loc.kind == "exon" else None
        legacy = self._legacy(exon_no) if exon_no else None

        intron_distance = 0
        if not exons_hit and loc0.kind == "intron" and loc1.kind == "intron":
            intron_distance = min(loc0.d_up, loc0.d_down, loc1.d_up, loc1.d_down)

        effect = self._effect(primary, coding_hgvs_p, hgvs_c)
        return Annotation(hgvs_c=hgvs_c, hgvs_p=coding_hgvs_p, effect=effect, variant_type=vtype, consequence=primary,
                          consequences=tuple(terms), location=where, exon=exon_no, legacy_exon=legacy, splice_region=splice_region,
                          intron_distance=intron_distance, normalized=norm, ref_check=ref_check, flags=tuple(flags))

    # ── DNA-level HGVS ─────────────────────────────────────────────────────────────────────────────────────────────
    def _name_dna(self, t0: int, ro: str, ao: str, end_t: int, dup: tuple | None = None) -> str:
        c = self.cpos
        if len(ro) == 1 and len(ao) == 1:
            return f"c.{c(t0)}{ro}>{ao}"
        if not ao:
            return f"c.{c(t0)}del" if len(ro) == 1 else f"c.{c(t0)}_{c(end_t)}del"
        if not ro:
            if dup:
                s, e = dup
                return f"c.{c(s)}dup" if s == e else f"c.{c(s)}_{c(e)}dup"
            return f"c.{c(t0 - 1)}_{c(t0)}ins{ao}"
        if len(ro) > 1 and ao == revcomp(ro):
            return f"c.{c(t0)}_{c(end_t)}inv"
        return f"c.{c(t0)}delins{ao}" if len(ro) == 1 else f"c.{c(t0)}_{c(end_t)}delins{ao}"

    # ── coding consequences ────────────────────────────────────────────────────────────────────────────────────────
    def _coding(self, t0: int, ro: str, ao: str, L: int) -> tuple[list[str], str]:
        """Terms and protein HGVS for an allele wholly inside one exon."""
        s, e = self.s_tx, self.e_tx
        # first affected transcript base; for an insertion, the base after it. A duplication at an exon's edge has t0 in the intron, so
        # the position is taken from the exonic base before it.
        x0 = self._tx(t0) if L else self._tx(t0 - 1) + 1
        x1 = x0 + L - 1
        if L:
            before_cds, after_cds = x1 < s, x0 > e
        else:
            before_cds, after_cds = x0 <= s, x0 - 1 >= e    # inserted before the A of ATG / after the last base of the stop
        if before_cds:
            return ["5_prime_UTR_variant"], ""
        if after_cds:
            return ["3_prime_UTR_variant"], ""

        mrna = self.mrna
        mut = mrna[:x0 - 1] + ao + mrna[x0 - 1 + L:]
        net = len(ao) - L
        ref_prot = self.protein + "*"

        touches_start = (x0 <= s + 2 and x1 >= s) if L else (s <= x0 <= s + 2)
        spans_into = L and x0 < s <= x1
        if touches_start or spans_into:
            if mut[s - 1:s + 2] != self.start_codon:
                return ["start_lost"], "p.Met1?"

        new = self._translate(mut[s - 1:], to_stop=True)
        if new == ref_prot:
            overlaps_stop = (x1 >= e - 2) if L else (x0 >= e - 1)
            if overlaps_stop:
                return ["stop_retained_variant"], f"p.Ter{len(ref_prot)}="
            idx = max(x0 - s, 0) // 3
            return ["synonymous_variant"], f"p.{aa3(ref_prot[idx])}{idx + 1}="
        ci0 = max(x0 - s, 0)                               # 0-based CDS index of the first affected base
        ci1 = ci0 + L - 1                                  # ci0 - 1 for an insertion
        return self._protein_effect(ref_prot, new, net, ci0, ci1)

    def _protein_effect(self, P: str, Q: str, net: int, ci0: int, ci1: int) -> tuple[list[str], str]:
        i0 = 0
        n = min(len(P), len(Q))
        while i0 < n and P[i0] == Q[i0]:
            i0 += 1
        frameshift = net % 3 != 0
        terms: list[str] = []

        if i0 < len(Q) and Q[i0] == "*" and P[i0:i0 + 1] != "*":                 # a stop where a residue was
            if frameshift:
                terms.append("frameshift_variant")
            terms.append("stop_gained")
            return terms, f"p.{aa3(P[i0])}{i0 + 1}Ter"
        if P[i0:i0 + 1] == "*" and i0 < len(P):                                      # the stop codon itself changed
            if i0 >= len(Q) or Q[i0] == "*":
                return ["stop_retained_variant"], f"p.Ter{i0 + 1}="
            ext = Q.find("*", i0)
            tail = f"extTer{ext - i0}" if ext >= 0 else "extTer?"
            return ["stop_lost"], f"p.Ter{i0 + 1}{aa3(Q[i0])}{tail}"
        if frameshift:
            if i0 >= len(Q):
                return ["frameshift_variant"], "p.?"
            stop = Q.find("*", i0)
            tail = f"fsTer{stop - i0 + 1}" if stop >= 0 else "fsTer?"
            return ["frameshift_variant"], f"p.{aa3(P[i0])}{i0 + 1}{aa3(Q[i0])}{tail}"

        # in frame. A premature stop is not the protein's own stop, so it must not be matched against it as a "shared tail".
        expected_len = len(P) + net // 3
        star = Q.find("*")
        if 0 <= star < expected_len - 1:
            a = i0
            b = max(ci1 // 3, a) if ci1 >= ci0 else a
            b = min(b, len(P) - 2)
            new = "".join(aa3(x) for x in Q[a:star + 1])
            nm = (f"p.{aa3(P[a])}{a + 1}delins{new}" if a == b else f"p.{aa3(P[a])}{a + 1}_{aa3(P[b])}{b + 1}delins{new}")
            return ["stop_gained"], nm

        # strip the shared tail, then name the residue-level change. The class follows the DNA length change (what NCBI and ClinVar do):
        # a net loss is an in-frame deletion and a net gain an in-frame insertion even when the residue-level name is a delins.
        by_net = "inframe_deletion" if net < 0 else "inframe_insertion" if net > 0 else "missense_variant"
        m = 0
        while m < min(len(P), len(Q)) - i0 and P[len(P) - 1 - m] == Q[len(Q) - 1 - m]:
            m += 1
        Pd, Qd = P[i0:len(P) - m], Q[i0:len(Q) - m]
        if not Pd and not Qd:
            return ["synonymous_variant"], f"p.{aa3(P[i0])}{i0 + 1}="
        if len(Pd) == 1 and len(Qd) == 1:
            return ["missense_variant"], f"p.{aa3(Pd)}{i0 + 1}{aa3(Qd)}"
        if not Qd:                                                                  # deletion; HGVS 3' rule on the protein
            pos = i0
            while pos + len(Pd) < len(P) and P[pos] == P[pos + len(Pd)]:
                pos += 1
            span = P[pos:pos + len(Pd)]
            nm = (f"p.{aa3(span[0])}{pos + 1}del" if len(span) == 1
                  else f"p.{aa3(span[0])}{pos + 1}_{aa3(span[-1])}{pos + len(span)}del")
            return ["inframe_deletion"], nm
        if not Pd:                                                                  # insertion, or a duplication of what precedes it
            pos, ins = i0, Qd
            while pos < len(P) and ins[0] == P[pos]:
                ins, pos = ins[1:] + ins[0], pos + 1
            k = len(ins)
            if pos >= k and P[pos - k:pos] == ins:
                lo, hi = pos - k, pos - 1
                nm = (f"p.{aa3(P[lo])}{lo + 1}dup" if k == 1 else f"p.{aa3(P[lo])}{lo + 1}_{aa3(P[hi])}{hi + 1}dup")
            else:
                nm = f"p.{aa3(P[pos - 1])}{pos}_{aa3(P[pos])}{pos + 1}ins{''.join(aa3(x) for x in ins)}"
            return ["inframe_insertion"], nm
        ins_txt = "".join(aa3(x) for x in Qd)
        nm = (f"p.{aa3(Pd[0])}{i0 + 1}delins{ins_txt}" if len(Pd) == 1
              else f"p.{aa3(Pd[0])}{i0 + 1}_{aa3(Pd[-1])}{i0 + len(Pd)}delins{ins_txt}")
        return [by_net], nm

    # ── the report's Effect column ─────────────────────────────────────────────────────────────────────────────────
    @staticmethod
    def _effect(primary: str, hgvs_p: str, hgvs_c: str) -> str:
        if hgvs_p and hgvs_p != "p.?" and primary in ("missense_variant", "stop_gained", "frameshift_variant", "stop_lost",
                                                      "inframe_insertion", "inframe_deletion", "protein_altering_variant",
                                                      "synonymous_variant", "stop_retained_variant", "start_lost"):
            return hgvs_p.replace("Ter", "*")
        if primary in ("splice_donor_variant", "splice_acceptor_variant"):
            return f"{hgvs_c} (canonical splice site)"
        return hgvs_c
