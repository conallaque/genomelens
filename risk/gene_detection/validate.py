# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External-truth validation of a gene's annotator and snapshot against ClinVar's own names and consequences.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

ClinVar writes a variant name (HGVS c. and p. on the MANE Select transcript) and a molecular-consequence list for every record. Neither comes from
this module, so comparing them with this module's own output over EVERY record of a gene is a check that cannot be passed by being internally
consistent. `compare_gene` does it; `tools.build_gene_detection_data` records the result in `data/gene_detection/validation.json`; the tests pin it, so
a gene whose names or classes drift from ClinVar's fails the suite.

What counts as agreement, and what does not:
* c. name: exact string equality with ClinVar's, for single-base variants and for indels, counted separately. ClinVar has notations this module does
  not write (repeat counts such as `GA[5]`, an explicit deleted sequence, a length suffix); those differ by construction and their share is recorded.
* p. name: ClinVar writes frameshifts in a short form (`p.Glu23fs`) and stop-losses without the extension length, so those are compared in that short form.
* consequence: the strongest consequence assigned here, or any other term assigned here, must appear in ClinVar's molecular-consequence list for the
  record. ClinVar lists terms for several transcripts and omits the splice-region term, so this is a necessary condition, not an exact match.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from .clinvar_snapshot import DATA_DIR, load_snapshot
from .transcript import GeneModel

_SO = {"nonsense": "stop_gained", "initiator_codon_variant": "start_lost", "inframe_indel": "inframe_deletion"}
_IGNORED_SO = {"non-coding_transcript_variant"}


def short_p(p: str) -> str:
    """ClinVar's short protein form: 'p.Glu23ValfsTer17' and 'p.Glu23Valfs*17' -> 'p.Glu23fs'."""
    p = re.sub(r"ext(?:Ter|\*)[0-9?]+$", "", p)                                  # ClinVar writes a stop-loss without its extension length
    return re.sub(r"(p\.[A-Za-z]{3}\d+)[A-Za-z]{3}fs(?:Ter|\*)?[0-9?]*", r"\1fs", p)


def compare_gene(gene: str, data_dir: Path = DATA_DIR) -> dict:
    d = json.loads((Path(data_dir) / "transcripts.json").read_text())["genes"][gene]
    model = GeneModel(d)
    snap = load_snapshot(gene, Path(data_dir))
    if snap is None:
        raise FileNotFoundError(f"no ClinVar snapshot for {gene} in {data_dir}")
    name = re.compile(re.escape(model.refseq_transcript) + r"\(" + re.escape(gene) + r"\):(c\.[^ ]+)(?: \((p\.[^)]+)\))?")
    m = {"gene": gene, "transcript": model.refseq_transcript, "clinvar_release": snap.release_date, "records": len(snap),
         "snv_n": 0, "snv_c_ok": 0, "snv_p_n": 0, "snv_p_ok": 0, "indel_n": 0, "indel_c_ok": 0, "indel_p_n": 0, "indel_p_ok": 0,
         "cons_n": 0, "cons_ok": 0, "unannotatable": 0, "other_transcript_titles": 0, "ref_mismatch": 0, "repeat_notation": 0}
    for r in snap.records():
        a = model.annotate(r.pos, r.ref, r.alt)
        if a is None:
            m["unannotatable"] += 1
            continue
        if a.ref_check == "mismatch":
            m["ref_mismatch"] += 1
        if r.molecular_consequence:
            cv = {_SO.get(e.split("|")[-1], e.split("|")[-1]) for e in r.molecular_consequence.split(",")} - _IGNORED_SO
            if cv:
                m["cons_n"] += 1
                m["cons_ok"] += (a.consequence in cv) or bool(set(a.consequences) & cv)
        mm = name.match(r.title)
        if not mm:
            m["other_transcript_titles"] += 1
            continue
        if "[" in mm.group(1):                                  # ClinVar's repeat-count notation (c.809-58TG[24]) is not an HGVS substitution/indel name: counted apart
            m["repeat_notation"] += 1
            continue
        k = "snv" if len(r.ref) == 1 and len(r.alt) == 1 else "indel"
        m[f"{k}_n"] += 1
        m[f"{k}_c_ok"] += a.hgvs_c == mm.group(1)
        if mm.group(2):
            m[f"{k}_p_n"] += 1
            m[f"{k}_p_ok"] += short_p(a.hgvs_p) == mm.group(2)
    return m


def rates(m: dict) -> dict:
    def r(ok, n):
        return ok / n if n else 1.0
    return {"snv_c": r(m["snv_c_ok"], m["snv_n"]), "snv_p": r(m["snv_p_ok"], m["snv_p_n"]), "indel_c": r(m["indel_c_ok"], m["indel_n"]),
            "cons": r(m["cons_ok"], m["cons_n"])}
