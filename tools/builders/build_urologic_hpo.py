# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/urologic/hpo.json from a downloaded HPO obo release.

Every id below is looked up in the obo; the build refuses an id that is missing, obsolete, or whose name differs from the one written here, so an id typed
from memory cannot reach the data. Usage:  python3 -m tools.build_urologic_hpo /path/to/hp.obo
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_urologic_hpo` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_urologic_hpo"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_urologic_hpo", _sys.modules[__name__])

import json
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "data" / "urologic" / "hpo.json"

# concept -> (HPO id, expected name, fit). fit: exact | closest | none. "none" carries id None: HPO (release below) has no such term, so the framework
# records the gap instead of borrowing a neighbor's id.
CONCEPTS: dict[str, tuple[str | None, str, str, str]] = {
    "urinary_urgency": ("HP:0000012", "Urinary urgency", "exact", "HPO lists 'Overactive bladder' as an exact (layperson) synonym of this term."),
    "urinary_frequency": (None, "", "none", "No HPO term for increased urinary frequency exists in this release; 'Urgency frequency syndrome' is only a RELATED synonym of urinary urgency."),
    "urinary_retention": ("HP:0000016", "Urinary retention", "exact", ""),
    "urinary_hesitancy": ("HP:0000019", "Urinary hesitancy", "exact", ""),
    "nocturia": ("HP:0000017", "Nocturia", "exact", ""),
    "urinary_incontinence": ("HP:0000020", "Urinary incontinence", "exact", ""),
    "enuresis": ("HP:0000805", "Enuresis", "exact", ""),
    "abnormal_bladder_physiology": ("HP:0000009", "Functional abnormality of the bladder", "closest", "HPO's physiology term for the bladder; there is no term literally named 'abnormal urinary bladder physiology'."),
    "hyperactive_bladder": ("HP:0005340", "Spastic/hyperactive bladder", "closest", "Nearest HPO term for detrusor overactivity; HPO has no 'detrusor overactivity' term."),
    "detrusor_underactivity": (None, "", "none", "No HPO term for detrusor underactivity or underactive bladder in this release."),
    "detrusor_dysfunction": ("HP:0000009", "Functional abnormality of the bladder", "closest", "No HPO term named detrusor dysfunction; the functional-abnormality parent is the nearest."),
    "dysfunctional_voiding": (None, "", "none", "No HPO term for dysfunctional voiding in this release; detrusor sphincter dyssynergia (HP:0025488) is a different, narrower concept."),
    "detrusor_sphincter_dyssynergia": ("HP:0025488", "Detrusor sphincter dyssynergia", "exact", ""),
    "bladder_sphincter_dysfunction": ("HP:0002839", "Urinary bladder sphincter dysfunction", "exact", ""),
    "bladder_outlet_obstruction": ("HP:0041047", "Bladder outlet obstruction", "exact", ""),
    "neurogenic_bladder": ("HP:0000011", "Neurogenic bladder", "exact", ""),
    "autonomic_bladder_dysfunction": ("HP:0005341", "Autonomic bladder dysfunction", "exact", ""),
    "autonomic_dysfunction": ("HP:0012332", "Abnormal autonomic nervous system physiology", "closest", "Physiology term; 'Abnormality of the autonomic nervous system' (HP:0002270) is the broader parent."),
    "abnormality_of_autonomic_nervous_system": ("HP:0002270", "Abnormality of the autonomic nervous system", "exact", ""),
    "abnormality_of_bladder": ("HP:0000014", "Abnormality of the bladder", "exact", ""),
    "abnormal_bladder_morphology": ("HP:0025487", "Abnormal bladder morphology", "exact", ""),
    "megacystis": ("HP:0000021", "Megacystis", "exact", ""),
    "prune_belly": ("HP:0004392", "Prune belly", "exact", ""),
    "bladder_diverticulum": ("HP:0000015", "Bladder diverticulum", "exact", ""),
    "abnormality_of_urethra": ("HP:0000795", "Abnormality of the urethra", "exact", ""),
    "posterior_urethral_valve": ("HP:0010957", "Congenital posterior urethral valve", "exact", ""),
    "abnormality_of_ureter": ("HP:0000069", "Abnormality of the ureter", "exact", ""),
    "hydroureter": ("HP:0000072", "Hydroureter", "exact", ""),
    "vesicoureteral_reflux": ("HP:0000076", "Vesicoureteral reflux", "exact", ""),
    "hydronephrosis": ("HP:0000126", "Hydronephrosis", "exact", ""),
    "abnormality_of_kidney": ("HP:0000077", "Abnormality of the kidney", "exact", ""),
    "abnormal_renal_morphology": ("HP:0012210", "Abnormal renal morphology", "exact", "HPO's renal structural-abnormality term."),
    "renal_hypoplasia_aplasia": ("HP:0008678", "Renal hypoplasia/aplasia", "exact", ""),
    "renal_dysplasia": ("HP:0000110", "Renal dysplasia", "exact", ""),
    "multicystic_kidney_dysplasia": ("HP:0000003", "Multicystic kidney dysplasia", "exact", ""),
    "renal_cyst": ("HP:0000107", "Renal cyst", "exact", ""),
    "abnormality_of_urinary_system": ("HP:0000079", "Abnormality of the urinary system", "exact", ""),
    "congenital_urinary_tract_abnormality": (None, "", "none", "No HPO term for CAKUT or congenital anomaly of the kidney and urinary tract in this release; the framework carries CAKUT as a GenomeLens category over HPO terms, not as an HPO id."),
    "recurrent_urinary_tract_infections": ("HP:0000010", "Recurrent urinary tract infections", "exact", ""),
    "spastic_paraplegia": ("HP:0001258", "Spastic paraplegia", "exact", ""),
}

# The six phenotype classes the engine separates. Each is a set of HPO roots; a term belongs to a class if it is a root or a descendant of one.
# Class 6 (syndromic) is not an HPO subtree: it is defined by urinary features co-occurring with non-urinary organ-system features, so it carries no roots.
CLASSES: dict[str, dict] = {
    "isolated_luts": {"label": "Isolated lower urinary tract symptoms", "roots": ["urinary_urgency", "urinary_retention", "urinary_hesitancy", "nocturia", "urinary_incontinence", "enuresis"]},
    "bladder_functional": {"label": "Bladder functional disease", "roots": ["abnormal_bladder_physiology", "hyperactive_bladder", "detrusor_sphincter_dyssynergia", "bladder_sphincter_dysfunction", "bladder_outlet_obstruction"]},
    "structural_urinary": {"label": "Structural urinary tract disease", "roots": ["abnormal_bladder_morphology", "abnormality_of_urethra", "abnormality_of_ureter", "vesicoureteral_reflux", "hydronephrosis", "megacystis"]},
    "renal_developmental": {"label": "Renal-developmental disease", "roots": ["abnormal_renal_morphology", "renal_hypoplasia_aplasia", "renal_dysplasia", "multicystic_kidney_dysplasia", "renal_cyst"]},
    "neuro_urologic": {"label": "Neuro-urologic disease", "roots": ["neurogenic_bladder", "autonomic_bladder_dysfunction", "autonomic_dysfunction", "abnormality_of_autonomic_nervous_system", "spastic_paraplegia"]},
    "syndromic_urinary": {"label": "Syndromic urinary disease", "roots": []},
}


def parse(obo: str) -> tuple[str, dict[str, dict]]:
    version = ""
    terms: dict[str, dict] = {}
    head, *blocks = obo.split("\n[Term]\n")
    for line in head.splitlines():
        if line.startswith("data-version:"):
            version = line.split(":", 1)[1].strip()
    for blk in blocks:
        t: dict = {"is_a": [], "alt": [], "synonyms": [], "obsolete": False}
        for line in blk.splitlines():
            if line.startswith("id: "):
                t["id"] = line[4:].strip()
            elif line.startswith("name: "):
                t["name"] = line[6:].strip()
            elif line.startswith("is_a: "):
                t["is_a"].append(line[6:].split(" !")[0].strip())
            elif line.startswith("alt_id: "):
                t["alt"].append(line[8:].strip())
            elif line.startswith("is_obsolete: true"):
                t["obsolete"] = True
            elif line.startswith("synonym: "):
                t["synonyms"].append(line.split('"')[1])
        if "id" in t:
            terms[t["id"]] = t
    return version, terms


def ancestors(terms: dict[str, dict], tid: str) -> list[str]:
    seen: list[str] = []
    stack = list(terms[tid]["is_a"])
    while stack:
        p = stack.pop()
        if p not in seen:
            seen.append(p)
            stack.extend(terms[p]["is_a"])
    return seen


def build(obo_path: Path) -> dict:
    version, terms = parse(obo_path.read_text(encoding="utf-8"))
    concepts, used = {}, set()
    for key, (hid, name, fit, note) in CONCEPTS.items():
        if hid is None:
            concepts[key] = {"hpo_id": None, "name": None, "fit": "none", "note": note}
            continue
        t = terms.get(hid)
        if t is None or t["obsolete"]:
            raise SystemExit(f"{key}: {hid} is missing or obsolete in {version}")
        if t["name"] != name:
            raise SystemExit(f"{key}: {hid} is '{t['name']}' in {version}, not '{name}'")
        concepts[key] = {"hpo_id": hid, "name": name, "fit": fit, "note": note}
        used.add(hid)
    table = {}
    for hid in sorted(used):
        anc = ancestors(terms, hid)
        used.update(anc)
    for hid in sorted(used):
        t = terms[hid]
        table[hid] = {"name": t["name"], "is_a": t["is_a"]}
    classes = {}
    for cid, c in CLASSES.items():
        roots = [concepts[r]["hpo_id"] for r in c["roots"]]
        if any(r is None for r in roots):
            raise SystemExit(f"class {cid} has a root with no HPO id")
        classes[cid] = {"label": c["label"], "roots": roots}
    return {"hpo_release": version, "source": "http://purl.obolibrary.org/obo/hp.obo", "concepts": concepts, "classes": classes, "terms": table}


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    doc = build(Path(sys.argv[1]))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {OUT} ({len(doc['concepts'])} concepts, {len(doc['terms'])} terms, release {doc['hpo_release']})")
