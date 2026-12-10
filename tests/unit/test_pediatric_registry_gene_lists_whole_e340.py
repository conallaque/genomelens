# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No pediatric-registry gene list is cut (E-340, 2026-11-30).

Lane E's check against Orphanet (June 2026) and MONDO (2026-11-03) found 24 of the 111 conditions in `data/pediatric_registry/registry.json`
storing a `genes` list that ends in an ellipsis or a cut symbol ("RIT1", "…"; "ABCA4", "R…"; "P3H…"): the input spreadsheet's "Genes (supplied)"
cells (`docs/research/pediatric/GenomeLens_Pediatric_100_Evidence_Map_Stage3.xlsx`, sheet "Conditions") were cut at about 28 characters, and
the import kept the cut. `pediatric_registry_values.genes_of` drops anything that is not a gene symbol, so the genes after the cut were
silently missing. The lists are restored from the registry's own input research, the same workbook's "Repository match" sheet ("Genes
matched", which each row also carries as `repo.genes_matched`), and, where that list itself stops short, from Orphanet's gene associations for
the condition the row names (en_product6.xml, 2026-06-23 export, SHA-256 f1c039f7...0e39):
  * ped046, oculocutaneous albinism: SLC24A5, LRMDA and DCT (OCA types 6, 7 and 8, ORPHA 370097, 352745, 597733);
  * ped099, neonatal diabetes: the cut "6…" is the 6q24 imprinting locus, PLAGL1 and HYMAI (transient neonatal diabetes, ORPHA 99886);
  * ped100, epidermolysis bullosa: the research list's own "COL17A" is COL17A1 (junctional EB, ORPHA 79402).
The guard found one more row cut the other way: ped077, aniridia, whose cell "PAX6 (11p13, WT1 in WAGR)" was split at the comma inside its
parenthesis ("PAX6 (11p13", "WT1 in WAGR)"); it is PAX6 and the 11p13 contiguous-gene label (the research list: PAX6).
An imprinting or contiguous-gene locus stays one declared label, so `genes_of` reads no short-variant gene out of it, as before.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = ROOT / "data" / "pediatric_registry" / "registry.json"

#: every way a cut cell has shown itself: an ellipsis (either form), or an opening parenthesis the entry never closes
_CUT = re.compile(r"…|\.\.\.|\([^)]*$")
#: a gene symbol as the registry types one (pediatric_registry_values._GENE), or a declared label: a symbol or band with its note in balanced
#: parentheses, or a named group of mitochondrial genes
_SYMBOL = re.compile(r"^[A-Z][A-Z0-9-]{1,10}$")
_LABEL = re.compile(r"^(?:[A-Z0-9][A-Za-z0-9-]*(?:\.[0-9]+)?(?:-[a-z][0-9.]+)?|[0-9]{1,2}[pq][0-9.]+(?:-[pq]?[0-9.]+)?)(?: [a-z]+)? \([^()]+\)$"
                    r"|^MT-ND genes$")

#: the restored lists, with the source each was read from (the test fails if the data and this record disagree)
RESTORED = {
    "ped002": (["PTPN11", "SOS1", "RAF1", "RIT1", "KRAS"], "research"),
    "ped004": (["ANK1", "SPTB", "SLC4A1", "SPTA1", "EPB42"], "research"),
    "ped007": (["PMP22 (duplication)", "GJB1", "MPZ", "MFN2"], "research"),
    "ped009": (["RHO", "USH2A", "RPGR", "ABCA4", "RPE65"], "research"),
    "ped013": (["TPO", "TG", "DUOX2", "DUOXA2", "SLC5A5", "IYD", "TSHR", "PAX8"], "research"),
    "ped021": (["15q11-q13 paternal (SNRPN, MAGEL2, NDN)"], "research"),
    "ped023": (["DNAH5", "DNAI1", "CCDC39", "CCDC40"], "research"),
    "ped032": (["NIPBL", "SMC1A", "SMC3", "RAD21", "HDAC8"], "research"),
    "ped034": (["COL1A1", "COL1A2", "CRTAP", "P3H1"], "research"),
    "ped036": (["11p15.5 (KCNQ1OT1, H19/IGF2)", "CDKN1C"], "research"),
    "ped041": (["RET", "EDNRB", "EDN3", "SOX10", "GDNF"], "research"),
    "ped046": (["TYR", "OCA2", "TYRP1", "SLC45A2", "SLC24A5", "LRMDA", "DCT"], "research + Orphanet OCA6-8"),
    "ped055": (["POLG", "SURF1", "MT-ND1", "MT-ATP6"], "research"),
    "ped057": (["MYO7A", "USH2A", "CDH23", "PCDH15", "ADGRV1"], "research"),
    "ped065": (["CNGA3", "CNGB3", "GNAT2", "PDE6C", "ATF6"], "research"),
    "ped069": (["CEP290", "GUCY2D", "RPE65", "CRB1"], "research"),
    "ped077": (["PAX6", "11p13 (WT1 in WAGR)"], "research"),
    "ped078": (["PAX3", "MITF", "SOX10", "EDNRB", "EDN3", "SNAI2"], "research"),
    "ped079": (["MT-ATP6", "MT-ND genes", "SURF1"], "research"),
    "ped082": (["IL2RG", "ADA", "RAG1", "RAG2", "DCLRE1C", "JAK3", "IL7R"], "research"),
    "ped086": (["ABCC8", "KCNJ11", "GCK", "GLUD1", "HADH", "HK1", "HNF4A"], "research"),
    "ped088": (["NPHP1", "NPHP3", "NPHP4", "CEP290"], "research"),
    "ped096": (["AHI1", "CEP290", "TMEM67", "CPLANE1"], "research"),
    "ped099": (["KCNJ11", "ABCC8", "INS", "GCK", "6q24 (PLAGL1, HYMAI)"], "research + Orphanet TNDM 6q24"),
    "ped100": (["KRT5", "KRT14", "COL7A1", "LAMA3", "LAMB3", "LAMC2", "COL17A1"], "research, COL17A completed to COL17A1 by Orphanet"),
}


@pytest.fixture(scope="module")
def conditions() -> list[dict]:
    return json.loads(REGISTRY.read_text(encoding="utf-8"))["conditions"]


def test_no_gene_list_holds_an_ellipsis_or_a_cut_entry(conditions):
    cut = [(c["id"], g) for c in conditions for g in c.get("genes") or () if _CUT.search(g)]
    assert len(conditions) == 111, "anti-vacuity: the whole registry is read"
    assert not cut, f"gene lists cut on import: {cut}"


def test_the_guard_catches_every_shape_the_cut_took():
    for g in ("…", "R…", "SL…", "P3H…", "H19/IGF…", "15q11-q13 paternal (SNRPN", "PAX6 (11p13", "ABC..."):
        assert _CUT.search(g), g
    for g in ("KRAS", "PMP22 (duplication)", "6q24 (PLAGL1, HYMAI)", "DMPK (CTG repeat expansion)", "MT-ND genes"):
        assert not _CUT.search(g), g


def test_every_entry_is_a_gene_symbol_or_a_declared_label(conditions):
    odd = [(c["id"], g) for c in conditions for g in c.get("genes") or () if not (_SYMBOL.match(g) or _LABEL.match(g))]
    assert not odd, odd


@pytest.mark.parametrize("cid", sorted(RESTORED))
def test_each_restored_list_is_the_one_its_source_gives(conditions, cid):
    row = next(c for c in conditions if c["id"] == cid)
    genes, source = RESTORED[cid]
    assert row["genes"] == genes
    research = [g.strip() for g in str((row.get("repo") or {}).get("genes_matched") or "").split(",") if g.strip()]
    symbols = [g for g in genes if _SYMBOL.match(g)]
    if source == "research":
        # every symbol of the research list is restored, and nothing is added beyond it (labels carry its symbols in their note)
        labels = " ".join(g for g in genes if not _SYMBOL.match(g))
        assert all(g in symbols or g in labels or g.startswith(("PMP22", "MT-ND")) for g in research), (cid, research)
        assert all(g in research for g in symbols), (cid, symbols, research)
    else:
        assert set(research) - {"COL17A"} <= set(symbols) | {"COL17A1"}, (cid, research)


def test_a_locus_label_gives_no_short_variant_gene():
    from econ.parameters import pediatric_registry_values as P
    assert P.genes_of({"genes": ["15q11-q13 paternal (SNRPN, MAGEL2, NDN)"]}) == frozenset()
    assert P.genes_of({"genes": ["KCNJ11", "6q24 (PLAGL1, HYMAI)"]}) == frozenset({"KCNJ11"})
