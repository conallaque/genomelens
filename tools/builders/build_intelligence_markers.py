# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/intelligence_markers.json: the genes behind the report's "Biological intelligence markers" section.

THE PROJECT'S LISTS, NOT A DISCOVERY. The 38 genes are the project's: 19 on 2026-11-10 and 19 more on 2026-11-12 ("Genes +
published IQ score"; FOXP2 and TBR1 were on both lists). Nothing here claims they mark
intelligence: the report section opens by saying it does not measure or predict it. Each gene carries three things,
each from a named source:

* ROLE -- a plain-English paraphrase of its UniProtKB/Swiss-Prot function annotation, with the accession. The
  grouping follows that text: "brain" when the annotation describes brain development or nerve signaling, "other"
  otherwise (RAB3B, RAB11B and TSHZ1 included: their annotations name no brain-specific role; so are KDM5C, whose
  annotation describes switching neuronal genes off rather than brain development, and ATP2B1, whose synaptic role
  UniProt gives only as "may"). PTEN is "brain" on its annotation's adult-neurogenesis and synaptic-plasticity roles,
  though its main role is a growth-pathway brake in many tissues.
* CLINVAR -- how many pathogenic or likely pathogenic variants the distilled ClinVar table lists in the gene, and the
  conditions they name most often (generic labels such as "Inborn genetic diseases" left out).
* COMMON VARIANTS -- what the GWAS Catalog holds near the gene, under a rule fixed before any result was seen:
  every EFO trait on an association must be intelligence (EFO_0004337) or cognitive function measurement
  (EFO_0008354); p < 5e-8; one SNP, not a haplotype or an interaction. A qualifying association is readable from a
  genome only with an explicit effect allele that dbSNP's GRCh38 alleles settle (the allele or, for a non-palindromic
  site, its complement is registered, and not both). `mapped_genes` is assigned by distance, so a result is "near"
  the gene, never "in" it. On 2026-11-10 no association met the rule for any of the first 19 genes.
* SPAN -- the gene's extent from NCBI Gene on GRCh38 (the current annotation) and on GRCh37 (the latest annotation
  release on assembly GCF_000001405.25), with the gene ID, RefSeq chromosome accession and 1-based start and end, so a
  run on either build can count the variants a genome file carries inside each gene and, with a BAM, read depth across
  it.

Network at build time only (GWAS Catalog v2, dbSNP esummary and NCBI Gene, with gene symbols and rsIDs and nothing
else). The run reads the committed JSON and makes no request.

    python3 -m tools.builders.build_intelligence_markers            # ClinVar from reference/clinvar; GWAS, spans fetched
    python3 -m tools.builders.build_intelligence_markers --offline  # refresh ClinVar only; keep GWAS and spans

The ClinVar fields describe ONE release, which the file records (`sources.clinvar`). The weekly refresh replaces the installed table every Monday, so a check that
the committed file is what this builder writes cannot be run against whatever table is installed: it would fail every week the table moves, with nothing wrong in
the file. `table_for_release` finds the table of the recorded release, the installed one while it is that release and the archived copy the refresh keeps after,
and the tests pin to it (and skip, saying why, when that release is on no disk).
"""
from __future__ import annotations

import argparse
import collections
import gzip
import json
import pathlib
import re
import time
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]

#: The section's heading. It was "Biological intelligence markers" (the project's wording of 2026-11-10); the project's external review of
#: 2026-11-24 asks for the heading below, which says what the section is: research-stage genetics, not a measure of anything.
TITLE = "Neurodevelopment and Cognitive Genetics (exploratory research)"
OUT = ROOT / "data" / "intelligence_markers.json"
CLINVAR = ROOT / "reference" / "clinvar" / "clinvar_plp_grch38.tsv.gz"
CLINVAR_META = ROOT / "reference" / "clinvar" / "clinvar_plp_grch38.meta.json"
GWAS_API = "https://www.ebi.ac.uk/gwas/rest/api/v2/associations"
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=snp&retmode=json&id="
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
COGNITION_EFO = {"EFO_0004337": "intelligence", "EFO_0008354": "cognitive function measurement"}
P_MAX = 5e-8
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}

#: (gene, group, UniProt accession, protein name, role). Roles paraphrase the UniProt FUNCTION annotation.
CURATED: tuple[tuple[str, str, str, str, str], ...] = (
    ("FOXP2", "brain", "O15409", "Forkhead box protein P2",
     "A gene-control protein involved in the brain mechanisms behind speech and language, and in synapse formation."),
    ("TBR1", "brain", "Q16650", "T-box brain protein 1",
     "A gene-control protein that shapes the cerebral cortex: how neurons migrate, which layer they form and where "
     "their axons project."),
    ("PAX6", "brain", "P26367", "Paired box protein Pax-6",
     "A gene-control protein needed to develop the eye, nose, central nervous system and pancreas."),
    ("TSHZ3", "brain", "Q63HK5", "Teashirt homolog 3",
     "A developmental gene-control protein; it regulates the development of neurons involved in breathing rhythm and "
     "airflow control, and is involved in modulating glutamate signaling and the long-term strengthening of synapses."),
    ("GRIN2A", "brain", "Q12879", "Glutamate receptor ionotropic, NMDA 2A",
     "A subunit of the NMDA glutamate receptor, which takes part in the synaptic plasticity behind learning and "
     "memory."),
    ("CHRNA4", "brain", "P43681", "Neuronal acetylcholine receptor subunit alpha-4",
     "A subunit of the most common nicotinic acetylcholine receptor in the brain; it influences the release of "
     "dopamine, glutamate and GABA."),
    ("SLC17A7", "brain", "Q9P2U7", "Vesicular glutamate transporter 1",
     "Loads glutamate into synaptic vesicles at the nerve endings of excitatory neurons."),
    ("KHDRBS3", "brain", "O75525",
     "KH domain-containing, RNA-binding, signal transduction-associated protein 3",
     "An RNA-binding protein that helps regulate splicing, including the splicing of neurexins, which is thought "
     "to be involved in the function and plasticity of glutamate synapses."),
    ("RAB10", "brain", "P61026", "Ras-related protein Rab-10",
     "Moves membrane vesicles inside cells; in neurons it helps axons grow."),
    # 2026-11-12, the project's second list ("Genes + published IQ score"). Same rule: roles paraphrase the UniProt
    # FUNCTION text; "brain" when it describes brain development or nerve signaling.
    ("CNTNAP2", "brain", "Q9UHC6", "Contactin-associated protein-like 2",
     "Organizes myelinated nerve fibers around the nodes where nerve impulses jump, which fast nerve conduction "
     "needs."),
    ("CNTN4", "brain", "Q8IWV2", "Contactin-4",
     "A cell-surface protein that mediates contacts between cells as the nervous system develops; it promotes "
     "neurite outgrowth and may help form synapses."),
    ("CNTN5", "brain", "O94779", "Contactin-5",
     "A cell-surface protein that mediates contacts between cells as the nervous system develops; it promotes "
     "neurite outgrowth in cortical neurons and probably acts in the auditory system."),
    ("SHANK3", "brain", "Q9BYB0", "SH3 and multiple ankyrin repeat domains protein 3",
     "A main scaffold of the postsynaptic density: it builds and maintains dendritic spines and links glutamate "
     "receptors to the cell skeleton."),
    ("NRXN1", "brain", "Q9ULB1", "Neurexin-1",
     "A neuronal cell-surface protein that helps regulate calcium-triggered neurotransmitter release and NMDA "
     "receptor activity, and may help form or maintain synaptic junctions."),
    ("DLG4", "brain", "P78352", "MAGUK scaffold protein DLG4",
     "A postsynaptic scaffold that clusters receptors at the synapse; it promotes synapse maturation and is needed "
     "for the synaptic plasticity driven by NMDA receptors."),
    ("PTEN", "brain", "P60484",
     "Phosphatidylinositol 3,4,5-trisphosphate 3-phosphatase and dual-specificity protein phosphatase PTEN",
     "A phosphatase that restrains the PI3K-AKT growth pathway in many tissues; UniProt also names roles in how "
     "newborn neurons integrate and in synaptic plasticity."),
    ("SYNGAP1", "brain", "Q96PV0", "Ras/Rap GTPase-activating protein SynGAP",
     "A major protein of the postsynaptic density at excitatory synapses; it regulates AMPA receptor-driven "
     "currents and may help control AMPA receptor trafficking and synaptic plasticity."),
    ("ARID1B", "brain", "Q8NFD5", "AT-rich interactive domain-containing protein 1B",
     "Part of the SWI/SNF chromatin-remodeling complexes, including the neural-stem-cell and neuron-specific "
     "forms that steer neuron development and dendrite growth."),
    ("BDNF", "brain", "P23560", "Neurotrophic factor BDNF precursor form",
     "A growth factor that acts through NTRK2: it supports neuron survival and growth and is a major regulator of "
     "synaptic transmission and plasticity."),
    ("GABRA2", "brain", "P47869", "Gamma-aminobutyric acid receptor subunit alpha-2",
     "A subunit of the GABA-A receptor, the chloride channel through which GABA, the brain's main inhibitory "
     "transmitter, dampens nerve signaling."),
    ("CHRM2", "brain", "P08172", "Muscarinic acetylcholine receptor M2",
     "A receptor for acetylcholine in the brain, at nerve-muscle junctions and in autonomic ganglia; it signals by "
     "inhibiting adenylate cyclase."),
    ("CRTC1", "brain", "Q6UUV9", "CREB-regulated transcription coactivator 1",
     "A coactivator of the gene-control protein CREB1; in the hippocampus it helps maintain long-term "
     "potentiation, and it may be needed for dendrite growth."),
    ("NTRK2", "brain", "Q16620", "BDNF/NT-3 growth factors receptor",
     "The receptor for BDNF: it regulates neuron survival, differentiation and synapse formation, and synaptic "
     "plasticity in learning and memory."),
    ("CUX1", "brain", "P39880", "Homeobox protein cut-like 1",
     "A gene-control protein that steers neuron differentiation in the brain, including dendrite and spine "
     "formation in the upper cortical layers."),
    ("RAB3B", "other", "P20337", "Ras-related protein Rab-3B",
     "Controls how membrane vesicles form, move and fuse inside cells; its UniProt entry names no brain-specific "
     "role."),
    ("RAB11B", "other", "Q15907", "Ras-related protein Rab-11B",
     "Recycles membrane proteins, including ion channels, back to the cell surface; its UniProt entry names no "
     "brain-specific role."),
    ("TSHZ1", "other", "Q6ZSZ6", "Teashirt homolog 1",
     "Probably a developmental gene-control protein; UniProt describes its role only in general terms."),
    ("TARDBP", "other", "Q13148", "TAR DNA-binding protein 43",
     "Processes RNA, including RNAs for proteins that neurons need to survive and for proteins tied to "
     "neurodegenerative diseases; its UniProt entry names no brain-development role."),
    ("MTHFD1", "other", "P11586", "C-1-tetrahydrofolate synthase, cytoplasmic",
     "A folate enzyme that supplies the one-carbon units used to make DNA building blocks and amino acids."),
    ("MTHFD2", "other", "P13995",
     "Bifunctional methylenetetrahydrofolate dehydrogenase/cyclohydrolase, mitochondrial",
     "A mitochondrial enzyme of folate (one-carbon) metabolism."),
    ("SPATA16", "other", "Q9BXB7", "Spermatogenesis-associated protein 16",
     "Takes part in forming the sperm acrosome; UniProt calls it essential for sperm development and male "
     "fertility."),
    ("OVOL2", "other", "Q9BRP0", "Transcription factor Ovo-like 2",
     "A gene-control protein that keeps epithelial (lining) cells in their identity; it also promotes neuron "
     "differentiation."),
    ("SP140", "other", "Q13342", "Nuclear body protein SP140",
     "A nuclear-body protein that may regulate genes through chromatin; UniProt links it to leukemia and viral "
     "infection."),
    ("ZNF580", "other", "Q9UK33", "Zinc finger protein 580",
     "Regulates the growth and migration of blood-vessel lining cells and may play a role in inflammation."),
    ("KDM5C", "other", "P41229", "Lysine-specific demethylase 5C",
     "Removes methyl marks from histone H3 to switch genes off, among them neuronal genes it represses together "
     "with REST; its UniProt entry names no brain-development role. X-linked."),
    ("HLA-DRB1", "other", "P01911", "HLA class II histocompatibility antigen, DRB1 beta chain",
     "Part of the HLA class II molecule that shows fragments of foreign proteins to helper T cells, steering the "
     "immune response."),
    ("ATP2B1", "other", "P20020", "Plasma membrane calcium-transporting ATPase 1",
     "Pumps calcium out of cells; it helps regulate blood pressure and bone mineralization, and UniProt says it "
     "may play a role in synaptic transmission."),
    ("CPEB2", "other", "Q7Z5Q1", "Cytoplasmic polyadenylation element-binding protein 2",
     "May control the translation of stored messenger RNAs in developing sperm cells; also needed for cell "
     "division."),
)

#: ClinVar condition labels that name no condition.
_GENERIC = re.compile(r"^(inborn genetic diseases|not provided|not specified|see cases|.+-related disorders?)$",
                      re.IGNORECASE)


def _tidy(label: str) -> str:
    """An all-capitals ClinVar label in sentence case, keeping tokens with a digit or a gene-like symbol upper."""
    if not label.isupper():
        return label
    words = []
    for w in label.lower().split(" "):
        core = w.split("-")[0].upper()
        if any(ch.isdigit() for ch in w) or (len(core) > 3 and core in {c[0] for c in CURATED}):
            w = core + w[len(core):]
        words.append(w)
    out = " ".join(words)
    return out[:1].upper() + out[1:]


def recorded_release(doc: dict) -> str:
    """The ClinVar release a markers table says it was built from: the source date after "source " in `sources.clinvar`, or "" when it names none."""
    text = str((doc.get("sources") or {}).get("clinvar") or "")
    return text.rsplit("source ", 1)[1].strip() if "source " in text else ""


def table_for_release(source: str) -> tuple[pathlib.Path, pathlib.Path] | None:
    """The distilled GRCh38 table and its sidecar for the ClinVar release whose source date is `source`: the installed table when it is that release, otherwise
    the archived copy the weekly refresh keeps (`archive/clinvar_plp_grch38_<date>.tsv.gz`), or None when that release is on no disk."""
    if not source:
        return None

    def released(meta: pathlib.Path) -> bool:
        try:
            return str(json.loads(meta.read_text()).get("source_last_modified") or "") == source
        except (OSError, ValueError):
            return False
    if CLINVAR.exists() and released(CLINVAR_META):
        return CLINVAR, CLINVAR_META
    for meta in sorted((CLINVAR.parent / "archive").glob("clinvar_plp_grch38_*.meta.json")):
        table = meta.with_name(meta.name.removesuffix(".meta.json") + ".tsv.gz")
        if table.exists() and released(meta):
            return table, meta
    return None


def clinvar_summary(genes: set[str]) -> tuple[dict[str, dict], str]:
    """{gene: {count, conditions}} from the distilled ClinVar P/LP table, and its source date."""
    counts: collections.Counter[str] = collections.Counter()
    conds: dict[str, collections.Counter[str]] = {g: collections.Counter() for g in genes}
    with gzip.open(CLINVAR, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        gi, ci, vi = hdr.index("gene"), hdr.index("condition"), hdr.index("is_vus")
        for line in fh:
            x = line.rstrip("\n").split("\t")
            if x[gi] not in conds or x[vi] == "1":
                continue
            counts[x[gi]] += 1
            for c in x[ci].replace("_", " ").split("|"):
                c = c.strip()
                if c and not _GENERIC.match(c):
                    conds[x[gi]][_tidy(c)] += 1
    meta = json.loads(CLINVAR_META.read_text()) if CLINVAR_META.exists() else {}
    out = {g: {"count": counts[g], "conditions": [c for c, _ in conds[g].most_common(3)]} for g in genes}
    return out, str(meta.get("source_last_modified") or meta.get("distilled") or "")


def _get(url: str) -> dict:
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=90) as fh:
                return json.load(fh)
        except Exception:                              # retried, then raised
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))
    return {}


def _associations(gene: str) -> list[dict]:
    out, page = [], 0
    while True:
        d = _get(f"{GWAS_API}?{urllib.parse.urlencode({'mapped_gene': gene, 'size': 200, 'page': page})}")
        out.extend(d.get("_embedded", {}).get("associations", []))
        page += 1
        if page >= int((d.get("page") or {}).get("totalPages") or 0):
            return out
        time.sleep(0.3)


def _genome_wide_cognition(a: dict) -> bool:
    efo = {t.get("efo_id") for t in a.get("efo_traits") or []}
    if not efo or not efo <= set(COGNITION_EFO):
        return False
    if a.get("multi_snp_haplotype") or a.get("snp_interaction") or len(a.get("snp_allele") or []) != 1:
        return False
    try:
        return float(a.get("p_value")) < P_MAX
    except (TypeError, ValueError):
        return False


def _dbsnp(rsids: list[str]) -> tuple[dict[str, set[str]], dict[str, dict]]:
    """Each single-base rsID's registered alleles, and its GRCh38 and GRCh37 positions with the reference base."""
    out: dict[str, set[str]] = {}
    pos: dict[str, dict] = {}
    for i in range(0, len(rsids), 150):
        batch = rsids[i:i + 150]
        res = _get(ESUMMARY + ",".join(r[2:] for r in batch)).get("result", {})
        for rs in batch:
            rec = res.get(rs[2:])
            if isinstance(rec, dict) and not rec.get("error"):
                spdi = [p.split(":") for p in str(rec.get("spdi") or "").split(",") if p.count(":") == 3]
                if spdi and len(spdi[0][2]) == 1 and all(len(s[3]) == 1 for s in spdi):
                    out[rs] = {spdi[0][2].upper(), *(s[3].upper() for s in spdi)}
                    p38, p37 = str(rec.get("chrpos") or ""), str(rec.get("chrpos_prev_assm") or "")
                    pos[rs] = {"ref": spdi[0][2].upper(),
                               "grch38": ({"chrom": p38.split(":")[0], "pos": int(p38.split(":")[1])}
                                          if p38.count(":") == 1 else None),
                               "grch37": ({"chrom": p37.split(":")[0], "pos": int(p37.split(":")[1])}
                                          if p37.count(":") == 1 else None)}
        time.sleep(0.4)
    return out, pos


def _split_beta(r: dict) -> dict:
    """The Catalog's v2 API gives beta as one string ("0.0194 unit decrease"): number, unit and direction, apart.

    Idempotent, so a record already split (or kept with --offline) comes back unchanged."""
    b = r.get("beta")
    if isinstance(b, str):
        parts = b.split()
        try:
            num = float(parts[0])
        except (IndexError, ValueError):
            num = None
        direction = parts[-1] if len(parts) > 1 and parts[-1] in ("increase", "decrease") else ""
        unit = " ".join(parts[1:-1] if direction else parts[1:])
        r = {**r, "beta": num, "beta_unit": r.get("beta_unit") or unit,
             "beta_direction": r.get("beta_direction") or direction}
    return r


def gwas_summary(genes: list[str]) -> dict[str, dict]:
    """Per gene: the genome-wide cognition results near it, and why each can or cannot be read from a genome."""
    per_gene: dict[str, list[dict]] = {}
    for g in genes:
        hits: dict[str, dict] = {}
        for a in _associations(g):
            if not _genome_wide_cognition(a):
                continue
            al = a["snp_allele"][0]
            rs, eff = al["rs_id"], str(al.get("effect_allele") or "").upper()
            rec = {"rsid": rs, "effect_allele": eff, "p_value": float(a["p_value"]),
                   "pubmed_id": str(a.get("pubmed_id") or ""), "first_author": a.get("first_author") or "",
                   "accession": a.get("accession_id") or "",
                   # as the Catalog records them; shown as published, never converted or added up
                   "beta": a.get("beta"), "beta_unit": a.get("beta_unit") or "",
                   "beta_direction": a.get("beta_direction") or "", "ci": [a.get("ci_lower"), a.get("ci_upper")]}
            if rs not in hits or rec["p_value"] < hits[rs]["p_value"]:
                hits[rs] = rec
        per_gene[g] = sorted((_split_beta(r) for r in hits.values()), key=lambda r: r["p_value"])
    truth, where = _dbsnp(sorted({r["rsid"] for v in per_gene.values() for r in v if r["effect_allele"] in COMP}))
    out = {}
    for g, recs in per_gene.items():
        for r in recs:
            reg = truth.get(r["rsid"])
            if r["effect_allele"] not in COMP:
                r["readable"], r["why"] = False, "no effect allele recorded"
            elif reg is None:
                r["readable"], r["why"] = False, "no single-base dbSNP record"
            elif r["effect_allele"] in reg and COMP[r["effect_allele"]] in reg:
                r["readable"], r["why"] = False, "strand cannot be settled from the letters"
            elif r["effect_allele"] in reg or COMP[r["effect_allele"]] in reg:
                r["readable"], r["why"] = True, ""
                # the effect allele on the plus strand, the strand genome files and the reads use
                r["effect_allele_plus"] = r["effect_allele"] if r["effect_allele"] in reg else COMP[r["effect_allele"]]
                r["position"] = where.get(r["rsid"])
            else:
                r["readable"], r["why"] = False, "effect allele not registered in dbSNP"
        studies = sorted({f"{r['first_author']} (PMID {r['pubmed_id']})" for r in recs if r["pubmed_id"]})
        out[g] = {"n_genome_wide": len(recs), "n_readable": sum(r["readable"] for r in recs),
                  "reasons": dict(collections.Counter(r["why"] for r in recs if not r["readable"])),
                  "studies": studies, "results": recs}
    return out


#: NCBI's assembly accession for GRCh37.p13. A GRCh37 extent comes from the gene's location history on this assembly.
GRCH37_ASSEMBLY = "GCF_000001405.25"


def _grch37_extent(rec: dict) -> dict:
    """The gene's GRCh37 extent from NCBI's location history: the latest annotation release on GRCh37.p13."""
    hist = [h for h in rec.get("locationhist") or [] if str(h.get("assemblyaccver", "")) == GRCH37_ASSEMBLY]
    if not hist:
        raise RuntimeError(f"NCBI Gene {rec.get('uid')} ({rec.get('name')}) has no GRCh37 location")

    def release(h: dict) -> tuple[int, str]:
        r = str(h.get("annotationrelease", ""))
        return (1, r) if r.startswith("RS_") else (0, r)
    h = max(hist, key=release)
    start, end = sorted((int(h["chrstart"]) + 1, int(h["chrstop"]) + 1))
    return {"chrom": str(rec["genomicinfo"][0]["chrloc"]), "start": start, "end": end, "accession": h["chraccver"],
            "annotation_release": str(h.get("annotationrelease", ""))}


def gene_spans(genes: list[str]) -> dict[str, dict]:
    """Each gene's extent from NCBI Gene, 1-based inclusive: {"grch38": ..., "grch37": ...}."""
    ids: dict[str, str] = {}
    for g in genes:
        q = urllib.parse.urlencode({"db": "gene", "term": f"{g}[sym] AND Homo sapiens[orgn]", "retmode": "json"})
        found = _get(f"{EUTILS}esearch.fcgi?{q}").get("esearchresult", {}).get("idlist", [])
        if not found:
            raise RuntimeError(f"NCBI Gene has no human gene with symbol {g}")
        ids[g] = found[0]
        time.sleep(0.35)
    res = _get(f"{EUTILS}esummary.fcgi?db=gene&retmode=json&id={','.join(ids.values())}").get("result", {})
    out = {}
    for g, gid in ids.items():
        rec = res[gid]
        if rec.get("name") != g:
            raise RuntimeError(f"NCBI Gene {gid} is {rec.get('name')}, not {g}")
        info = rec["genomicinfo"][0]
        start, end = sorted((int(info["chrstart"]) + 1, int(info["chrstop"]) + 1))
        out[g] = {"grch38": {"ncbi_gene": gid, "chrom": str(info["chrloc"]), "start": start, "end": end,
                             "accession": info["chraccver"]},
                  "grch37": {"ncbi_gene": gid, **_grch37_extent(rec)}}
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python3 -m tools.builders.build_intelligence_markers")
    ap.add_argument("--offline", action="store_true",
                    help="reuse the committed GWAS fields and gene spans; refresh ClinVar only")
    ns = ap.parse_args(argv)
    genes = [c[0] for c in CURATED]
    old = json.loads(OUT.read_text()) if OUT.exists() else {}
    clinvar, clinvar_release = clinvar_summary(set(genes))
    if ns.offline:
        gwas = {g["gene"]: g["gwas"] for g in old.get("genes", [])}
        for gw in gwas.values():
            gw["results"] = [_split_beta(r) for r in gw.get("results") or []]
        gwas_date = old.get("sources", {}).get("gwas_catalog_queried", "")
        spans = {g["gene"]: {"grch38": g["span_grch38"], "grch37": g["span_grch37"]} for g in old.get("genes", [])
                 if g.get("span_grch38") and g.get("span_grch37")}
        spans_date = old.get("sources", {}).get("ncbi_gene_queried", "")
        if set(spans) != set(genes):
            spans, spans_date = gene_spans(genes), time.strftime("%Y-%m-%d")
    else:
        gwas, gwas_date = gwas_summary(genes), time.strftime("%Y-%m-%d")
        spans, spans_date = gene_spans(genes), time.strftime("%Y-%m-%d")
    doc = {
        "title": TITLE,
        "caveat": ("This section does not measure or predict intelligence. It lists a set of genes, those involved "
                   "in brain development and nerve signaling first and then the rest, with what this file shows in "
                   "each. Rare disease-causing variants in many of them cause speech, learning, seizure or other "
                   "conditions. The genes are not added up into any score. One published polygenic score for a "
                   "cognitive test is shown apart, as research only: it is not clinically supported, is not placed "
                   "on any intelligence scale and is not priced."),
        "owner_decision": ("2026-11-10: the owner's heading and gene list; every gene shown with its own role, the "
                           "non-brain genes in their own group, common variants from the GWAS Catalog. 2026-11-12: "
                           "19 more genes (FOXP2 and TBR1 already in) and one published cognitive-test polygenic score, "
                           "research only, beside its caveat. 2026-11-24: the heading is now "
                           f"\"{TITLE}\" (the owner's external review), "
                           "and the section sits in the report's exploratory part."),
        "sources": {
            "roles": "UniProtKB/Swiss-Prot FUNCTION annotations (CC BY 4.0), paraphrased; accession per gene",
            "clinvar": f"ClinVar pathogenic/likely pathogenic, distilled table, source {clinvar_release}",
            "gwas_catalog_queried": gwas_date,
            "spans": ("NCBI Gene: the GRCh38 extent of the current annotation release, and the GRCh37 extent of the "
                      "latest annotation release on GRCh37.p13 (GCF_000001405.25)"),
            "ncbi_gene_queried": spans_date,
            "gwas_rule": ("every trait on it is intelligence (EFO_0004337) or cognitive function measurement "
                          "(EFO_0008354), p < 5e-8 and a single SNP; it can be read from a genome only with an "
                          "explicit effect allele whose strand dbSNP's GRCh38 alleles settle"),
        },
        "genes": [{"gene": g, "group": grp, "uniprot": acc, "protein": prot, "role": role,
                   "clinvar": clinvar[g], "gwas": gwas.get(g, {}), "span_grch38": spans[g]["grch38"],
                   "span_grch37": spans[g]["grch37"]}
                  for g, grp, acc, prot, role in CURATED],
    }
    OUT.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {OUT.name}: {len(genes)} genes; readable common variants: "
          f"{sum(g['gwas'].get('n_readable', 0) for g in doc['genes'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
