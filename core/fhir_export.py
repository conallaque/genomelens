# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
HL7 FHIR R4 Clinical Export
===========================

Exports clinically *actionable finding types* as one FHIR R4 Bundle for review by a
genetic counselor or physician. It is NOT a certified clinical record. It is
genotype-derived and requires confirmatory clinical testing before any clinical
action. Specifically:

  • PGx phenotypes        → Observation (LOINC genotype code, an activity-score
                            component where LOINC has a code for the gene)
  • Carrier status        → Observation (LOINC variant assessment, one coded variant)
  • HLA risk alleles      → Observation (the allele's own LOINC "[Presence]" code
                            where LOINC has one, text otherwise)
  • APOE genotype         → Observation (LOINC 21619-2, the genotype as a LOINC answer)

We deliberately exclude PRS, trait predictions, ancestry, wellness, exercise,
nutrition, supplement, and bloodwork output — none of those are clinically
validated for individual decision-making per CPIC/ACMG/ESHG guidance.

WHAT THE BUNDLE CLAIMS, AND WHAT IT DOES NOT (D26, 2026-11-26, ledger E-259).
It is a plain FHIR R4 collection Bundle. No receiving system has been tried.

  * It declares NO profile of any implementation guide. The HL7 Clinical Genomics
    guide (2.0.0, `CG_IG_VERSION`) was the model for what to put in the resources,
    but conformance to its profiles is not established (the official validator has
    not been run), and a profile a resource does not meet makes a validating
    receiver reject it. The earlier export declared seven things the guide does not
    support (`tools/research/fhir_bundle_check.py --package` found them): a Patient
    profile and a DiagnosticReport profile that do not exist, the latter also on the
    Bundle, an Extension profile on an Observation, two profiles whose fixed codes
    the export did not use, and a code the code system does not have.
  * Every LOINC code is looked up, not remembered. `data/fhir_export_loinc.tsv`
    holds each code the export can write with LOINC's own name (LOINC 2.83, from
    HL7's terminology server, 2026-11-26); a code the table does not hold cannot be
    written. The earlier export wrote three codes LOINC does not have or means
    something else by (APOE 48006-2, the activity score 82120-4, HLA 81244-6 is a
    document section) and "Homozygous" for every variant call. The license's notice
    is in the report's narrative, as the license asks.
  * It does not say what the input was. The assay (array or whole genome) and the
    genome build are in the run's own report, and the input file's name, which is
    usually the person's, is not in the bundle.
  * Inside the bundle every resource is addressed by `urn:uuid:<uuid>` and every
    reference uses that address, as the FHIR bundle rules for urn:uuid entries ask.

Output is a single FHIR R4 Bundle (type=collection) JSON file.

Reference:
  HL7 FHIR R4 https://hl7.org/fhir/R4/
  CG-IG Clinical Genomics implementation guide https://hl7.org/fhir/uv/genomics-reporting/
"""

from __future__ import annotations

import csv
import datetime
import functools
import html
import math
import re
import uuid
from pathlib import Path
from typing import TYPE_CHECKING

from core.artifact_emission import ArtifactKind, emit_json
from core.pgx_display_policy import display_text, guideline_citation, hidden_drug_text

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

FHIR_VERSION = "4.0.1"
CG_IG_VERSION = "2.0.0"  # the Clinical Genomics IG the content is modeled on; no profile conformance is claimed

LOINC_SYSTEM = "http://loinc.org"
DBSNP_SYSTEM = "http://www.ncbi.nlm.nih.gov/projects/SNP"  # the system the HL7 guide itself uses for dbSNP
CATEGORY_SYSTEM = "http://terminology.hl7.org/CodeSystem/observation-category"
GENETICS_SECTION = ("http://terminology.hl7.org/CodeSystem/v2-0074", "GE", "Genetics")  # HL7 v2 table 0074, diagnostic service section

_DATA = Path(__file__).resolve().parents[1] / "data"
LOINC_TABLE = _DATA / "fhir_export_loinc.tsv"
LOINC_NOTICE_PATH = _DATA / "LOINC_short_license.txt"

#: where the engine's own names meet LOINC: every value is a code of `data/fhir_export_loinc.tsv`
_ACTIVITY_SCORE_CODE = {"CYP2B6": "104666-3", "CYP2C19": "104667-1", "CYP2C9": "104668-9", "CYP2D6": "104669-7", "DPYD": "104665-5"}
_ZYGOSITY_ANSWER = {1: "LA6706-1", 2: "LA6705-3"}  # the number of copies of the variant allele; no copy has no LOINC answer
_HLA_PRESENCE = {
    "HLA-B*57:01": "50956-2", "HLA-B*58:01": "79711-8", "HLA-B*15:02": "57979-7", "HLA-A*31:01": "79712-6", "HLA-B*27": "4821-5",
    "HLA-DRB1*15:01": "59029-9", "HLA-DQB1*06:02": "63558-1", "HLA-B*51": "44726-8", "HLA-DQ8 (DQA1*03:01 / DQB1*03:02)": "41283-3",
}
#: the engine's alleles LOINC has no code for, written as text: DQ2.5 is narrower than LOINC's HLA-DQ2, and LOINC has no HLA-C*06:02
_HLA_WITHOUT_CODE = frozenset({"HLA-DQ2.5 (DQA1*05:01 / DQB1*02:01)", "HLA-C*06:02"})
_APOE_ANSWER = {"22": "LA21356-3", "23": "LA21357-1", "24": "LA21361-3", "33": "LA21358-9", "34": "LA21359-7", "44": "LA21360-5"}
_APOE_PAIR = re.compile(r"^\s*[εeE]?\s*([234])\s*[/,\-]\s*[εeE]?\s*([234])\s*$")


# ── Helpers ──────────────────────────────────────────────────────────────────

def _uid() -> str:
    """A new resource id: a hyphenated UUID, which is also the tail of the entry's `urn:uuid:` address."""
    return str(uuid.uuid4())


def _url(uid: str) -> str:
    return f"urn:uuid:{uid}"


def _now_iso() -> str:
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


@functools.lru_cache(maxsize=1)
def loinc_table() -> dict[str, dict[str, str]]:
    """LOINC code -> its row of `data/fhir_export_loinc.tsv` (the official name, the status, the version)."""
    with LOINC_TABLE.open(newline="", encoding="utf-8") as fh:
        return {r["loinc_num"]: r for r in csv.DictReader(fh, delimiter="\t")}


def loinc_notice() -> str:
    """The notice the LOINC license requires of a product that carries LOINC content, verbatim."""
    return LOINC_NOTICE_PATH.read_text(encoding="utf-8").strip()


def _loinc(code: str) -> dict:
    """A LOINC coding with LOINC's own name. A code the table does not hold is refused: it is never written from memory."""
    row = loinc_table().get(code)
    if row is None:
        raise KeyError(f"LOINC {code} is not in {LOINC_TABLE.name}, so it cannot be written")
    return {"system": LOINC_SYSTEM, "code": code, "display": row["long_common_name"]}


def _coding(system: str, code: str, display: str) -> dict:
    return {"system": system, "code": code, "display": display}


def _codeable(*codings: dict, text: str = "") -> dict:
    cc: dict = {}
    if codings:
        cc["coding"] = list(codings)  # FHIR does not allow an empty array
    if text:
        cc["text"] = text
    return cc


def _genetics_category() -> list[dict]:
    return [_codeable(_coding(CATEGORY_SYSTEM, "laboratory", "Laboratory"), _coding(*GENETICS_SECTION))]


def _narrative(*paragraphs: str) -> dict:
    """A FHIR Narrative: generated XHTML text, which is where a human-readable statement belongs."""
    body = "".join(f"<p>{html.escape(p)}</p>" for p in paragraphs)
    return {"status": "generated", "div": f'<div xmlns="http://www.w3.org/1999/xhtml">{body}</div>'}


def _copies(dosage: object) -> int | None:
    """The number of copies of the variant allele as a whole number, or None when it is not one (a fraction, text, nothing)."""
    try:
        n = float(dosage)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        return None
    return int(n) if math.isfinite(n) and n == int(n) else None


def _not_reported(value: object) -> str:
    """Text for an element FHIR does not allow to be empty."""
    return str(value or "").strip() or "not reported"


def _allelic_state(dosage: object, genotype: str = "") -> dict:
    """The allelic state of one variant: the LOINC answer for one or two copies of the variant allele, and for no copy
    (or a count that is not a whole number) text only, since LOINC's allelic-state answers have none for it."""
    answer = _ZYGOSITY_ANSWER.get(_copies(dosage) or 0)
    if answer:
        return _codeable(_loinc(answer), text=_not_reported(genotype))
    return _codeable(text=f"{genotype} (no copy of the variant allele)".strip() if _copies(dosage) == 0 else _not_reported(genotype))


def _apoe_answer(genotype: str) -> str | None:
    """The LOINC answer code for an APOE diplotype written e3/e4, ε3/ε4, 3/4 and so on; None for anything else."""
    m = _APOE_PAIR.match(str(genotype or ""))
    return _APOE_ANSWER["".join(sorted(m.groups()))] if m else None


def _patient(patient_id: str, sex: str | None) -> dict:
    res: dict = {
        "resourceType": "Patient",
        "id": patient_id,
        "active": True,
    }
    if sex:
        # FHIR R4 AdministrativeGender is male | female | other | unknown, so
        # "unknown" is a valid code and coercion is unnecessary. Anything that
        # is not an explicit male/female reading must not land on "female":
        # an autosomal-only input carries no sex evidence, and publishing a
        # fabricated gender into an interoperability payload is worse than
        # publishing none.
        _s = sex.lower()
        res["gender"] = ("male" if _s.startswith("m")
                         else "female" if _s.startswith("f") else "unknown")
    return res


# ── PGx Observation builders ────────────────────────────────────────────────

def _pgx_observation(patient_ref: str, gene_name: str, gene_data: dict, hidden_citations: frozenset[str] = frozenset()) -> dict:
    """Build a genotype/phenotype Observation for one PGx gene. `hidden_citations`: the citations of the drug-gene results, which
    print as the one display policy gives them (DRUG-HIDE-01, `core/pgx_display_policy.py`), as on the report's gene card."""
    phenotype = gene_data.get("phenotype", "")
    activity = gene_data.get("activity_score")
    is_binary = gene_data.get("is_binary", False)

    components: list[dict] = []

    # Activity score component (where applicable): LOINC has a code per gene for five genes; any other gene is text only
    if activity is not None and not is_binary:
        score_code = _ACTIVITY_SCORE_CODE.get(gene_name)
        components.append({
            "code": _codeable(*([_loinc(score_code)] if score_code else []), text=f"{gene_name} CPIC activity score"),
            "valueQuantity": {
                "value": activity, "unit": "score",
                "system": "http://unitsofmeasure.org", "code": "1",
            },
        })

    # Per-variant genotype components: the variant by its dbSNP identifier, then its allelic state
    for call in gene_data.get("variant_calls", []):
        if not call.get("called"):
            continue
        rsid = call["rsid"]
        components.append({
            "code": _codeable(_loinc("81252-9"), text="variant"),
            "valueCodeableConcept": _codeable(_coding(DBSNP_SYSTEM, rsid, rsid), text=rsid),
        })
        components.append({
            "code": _codeable(_loinc("53034-5"), text=f"{rsid} allelic state"),
            "valueCodeableConcept": _allelic_state(call.get("dosage", 0), call.get("genotype", "")),
        })

    res = {
        "resourceType": "Observation",
        "id": _uid(),
        "status": "final",
        "category": _genetics_category(),
        "code": _codeable(_loinc("84413-4"), text=f"{gene_name} phenotype: {phenotype}"),
        "subject": {"reference": patient_ref},
        "effectiveDateTime": _now_iso(),
        "valueCodeableConcept": _codeable(text=_not_reported(phenotype)),
    }
    if components:
        res["component"] = components  # FHIR does not allow an empty array

    # Add cpic guideline as note (DRUG-HIDE-01: a drug-gene result's citation goes through the one display policy)
    if gene_data.get("cpic_guideline"):
        res["note"] = [{"text": f"CPIC: {guideline_citation(gene_name, gene_data['cpic_guideline'], hidden_citations)}"}]

    return res


def _pgx_drug_recommendation_observations(patient_ref: str,
                                          actionable: list[dict]) -> list[dict]:
    """One Observation per actionable drug recommendation. The recommendation and its guideline are what the one display policy
    gives (DRUG-HIDE-01, `core/pgx_display_policy.py`): by default the pointer to the guideline, never the program's wording."""
    out: list[dict] = []
    for f in actionable:
        out.append({
            "resourceType": "Observation",
            "id": _uid(),
            "status": "final",
            "category": [_codeable(_coding(CATEGORY_SYSTEM, "laboratory", "Laboratory"))],
            "code": _codeable(_loinc("51963-7"),
                              text=f"{f['gene']} → {f['drug']} ({f['phenotype']})"),
            "subject": {"reference": patient_ref},
            "effectiveDateTime": _now_iso(),
            "valueString": display_text(f["gene"], f["drug"], f["phenotype"], f["recommendation"], actionable=True),
            "note": [{"text": f"Guideline: {display_text(f['gene'], f['drug'], f['phenotype'], f.get('guideline', 'CPIC'))}"}],
        })
    return out


# ── Carrier Observation builder ─────────────────────────────────────────────

def _carrier_observation(patient_ref: str, record: dict, status: str) -> dict:
    """
    status: 'affected' (homozygous), 'carrier' (heterozygous), or
            'not-carrier' (homozygous reference).
    """
    dosage = record.get("dosage")
    if dosage == 2:
        clin_sig = "Pathogenic — biallelic"
    elif dosage == 1:
        clin_sig = "Pathogenic — carrier (one allele)"
    else:
        clin_sig = "No pathogenic allele"

    return {
        "resourceType": "Observation",
        "id": _uid(),
        "status": "final",
        "category": _genetics_category(),
        "code": _codeable(
            _loinc("69548-6"),
            text=f"{record.get('gene','')} {record.get('variant','')} — {record.get('disease','')}",
        ),
        "subject": {"reference": patient_ref},
        "effectiveDateTime": _now_iso(),
        "valueCodeableConcept": _codeable(
            _loinc("LA9633-4"),
            text=clin_sig,
        ) if dosage and dosage > 0 else _codeable(
            _loinc("LA9634-2"),
            text=clin_sig,
        ),
        "component": [
            {
                "code": _codeable(_loinc("48018-6")),
                "valueCodeableConcept": _codeable(text=_not_reported(record.get("gene"))),
            },
            {
                "code": _codeable(_loinc("48005-3")),
                "valueCodeableConcept": _codeable(text=_not_reported(record.get("variant"))),
            },
            {
                "code": _codeable(_loinc("53034-5")),
                "valueCodeableConcept": _allelic_state(dosage, record.get("genotype", "")),
            },
            {
                "code": _codeable(_loinc("81252-9")),
                "valueCodeableConcept": _codeable(_coding(
                    DBSNP_SYSTEM, record.get("rsid", ""), record.get("rsid", ""))),
            },
        ],
        "note": [{"text": (
            record.get("affected_implication") if dosage == 2 else
            record.get("carrier_implication", "")
        )}],
    }


# ── HLA Observation builder ─────────────────────────────────────────────────

def _hla_observation(patient_ref: str, allele_result: dict) -> dict:
    allele = allele_result["allele"]
    code = _HLA_PRESENCE.get(allele)
    return {
        "resourceType": "Observation",
        "id": _uid(),
        "status": "final",
        "category": _genetics_category(),
        # the allele's own LOINC "[Presence]" code, or text alone where LOINC has none (never a neighbor's code)
        "code": _codeable(*([_loinc(code)] if code else []), text=f"{allele} (tag-SNP imputed)"),
        "subject": {"reference": patient_ref},
        "effectiveDateTime": _now_iso(),
        "valueCodeableConcept": _codeable(
            _loinc("LA9633-4"),
            text=f"{allele} status: {allele_result.get('status')}",
        ),
        "note": [{"text": (
            f"Confidence: {allele_result.get('confidence', 'unknown')}. "
            f"Tag-SNP imputation, not direct typing. "
            f"For transplant matching or definitive abacavir screening, "
            f"order serotype-level HLA typing."
        )}],
    }


# ── APOE genotype Observation ───────────────────────────────────────────────

def _apoe_observation(patient_ref: str, apoe_genotype: str) -> dict:
    answer = _apoe_answer(apoe_genotype)
    return {
        "resourceType": "Observation",
        "id": _uid(),
        "status": "final",
        "category": _genetics_category(),
        "code": _codeable(_loinc("21619-2"), text="APOE Alzheimer's risk genotype"),
        "subject": {"reference": patient_ref},
        "effectiveDateTime": _now_iso(),
        "valueCodeableConcept": _codeable(*([_loinc(answer)] if answer else []), text=_not_reported(apoe_genotype)),
        "note": [{"text": (
            "APOE genotype is a clinically recognized risk modifier for "
            "late-onset Alzheimer's disease. ε4/ε4 carries highest lifetime "
            "risk; ε2/ε2 and ε2/ε3 may be protective."
        )}],
    }


# ── DiagnosticReport (the report envelope) ──────────────────────────────────

#: what the bundle is limited to and what it leaves out, in words a reader of the report sees first
SCOPE_STATEMENT = (
    "Findings limited to clinically actionable finding TYPES (not clinically validated results): PGx (CPIC), carrier status "
    "(autosomal recessive screening panels), HLA tag-SNP imputation, and APOE genotype. Genotype-derived; requires confirmatory "
    "clinical testing before any clinical action. PRS, ancestry, traits, wellness, and lifestyle modules are excluded from this "
    "clinical bundle.")


def _diagnostic_report(
    patient_ref: str,
    observation_refs: list[dict],
    summary_text: str,
) -> dict:
    """
    A genomic report is a DiagnosticReport that *contains* (via `result` references)
    the per-finding Observations: the envelope a clinician's EHR expects to ingest.
    No profile is declared (see the module docstring).
    """
    return {
        "resourceType": "DiagnosticReport",
        "id": _uid(),
        "text": _narrative(SCOPE_STATEMENT, loinc_notice()),
        "status": "final",
        "category": [_codeable(_coding(*GENETICS_SECTION))],
        "code": _codeable(
            _loinc("81247-9"),
            text="Genomics report from personal genotype data (not a clinical laboratory report)",
        ),
        "subject": {"reference": patient_ref},
        "effectiveDateTime": _now_iso(),
        "issued": _now_iso(),
        "performer": [{
            "display": "Local DNA Analysis Tool",
        }],
        "result": observation_refs,
        "conclusion": summary_text,
    }


def _provenance(target_refs: list[dict]) -> dict:
    """
    A Provenance resource records the chain of custody / derivation: what
    software produced the resources, and when. EHRs use this to attribute
    findings. It says nothing about the input's assay, build or file name.
    """
    return {
        "resourceType": "Provenance",
        "id": _uid(),
        "target": target_refs,
        "recorded": _now_iso(),
        "occurredDateTime": _now_iso(),
        "agent": [{
            "type": _codeable(_coding(
                "http://terminology.hl7.org/CodeSystem/provenance-participant-type",
                "assembler", "Assembler",
            )),
            "who": {"display": "Local DNA Analysis Tool"},
        }],
        "entity": [{
            "role": "source",
            "what": {
                "display": (
                    "The genotype data file the run read. Its assay and genome build are in the run's own "
                    "report; its name is not recorded in this bundle."
                ),
            },
        }],
    }


# ── Bundle builder ──────────────────────────────────────────────────────────

def build_fhir_bundle(
    pgx_result: Mapping[str, Any] | None = None,
    carrier_result: Mapping[str, Any] | None = None,
    hla_result: dict | None = None,
    apoe_genotype: str | None = None,
    patient_id: str = "patient-1",
    inferred_sex: str | None = None,
    file_label: str = "",
) -> dict:
    """Assemble a FHIR R4 Bundle of clinically-validated findings only.

    `file_label` is returned in the summary for the caller's own log and is NOT written into the bundle: it is usually the
    person's file name.
    """
    patient_uid = _uid()
    patient_ref = _url(patient_uid)
    entries: list[dict] = []
    obs_refs: list[dict] = []  # collected for DiagnosticReport.result

    # Patient resource
    patient_res = _patient(patient_id, inferred_sex)
    entries.append({
        "fullUrl": patient_ref,
        "resource": patient_res,
    })

    def _add(res: dict) -> None:
        entries.append({"fullUrl": _url(res["id"]), "resource": res})
        obs_refs.append({"reference": _url(res["id"])})

    # APOE
    if apoe_genotype:
        _add(_apoe_observation(patient_ref, apoe_genotype))

    # PGx genotype + phenotype observations
    n_pgx = 0
    n_pgx_actionable = 0
    if pgx_result and pgx_result.get("per_gene"):
        _hidden_citations = frozenset(hidden_drug_text(pgx_result)[2])
        for gene_name, gene_data in pgx_result["per_gene"].items():
            if gene_data.get("callable_variants", 0) == 0:
                continue
            _add(_pgx_observation(patient_ref, gene_name, gene_data, _hidden_citations))
            n_pgx += 1

        # Actionable drug recommendations
        for drug_obs in _pgx_drug_recommendation_observations(
            patient_ref, pgx_result.get("actionable_findings", [])
        ):
            _add(drug_obs)
            n_pgx_actionable += 1

    # Carrier (affected + carrier only — not_carrier and untested skipped)
    n_carrier = 0
    if carrier_result:
        for rec in carrier_result.get("affected", []):
            _add(_carrier_observation(patient_ref, rec, "affected"))
            n_carrier += 1
        for rec in carrier_result.get("carriers", []):
            _add(_carrier_observation(patient_ref, rec, "carrier"))
            n_carrier += 1

    # HLA: only carrier/homozygous called alleles
    n_hla = 0
    if hla_result and hla_result.get("alleles"):
        for allele in hla_result["alleles"]:
            if allele.get("status") in ("carrier (heterozygous)", "homozygous"):
                _add(_hla_observation(patient_ref, allele))
                n_hla += 1

    # Build a human-readable conclusion paragraph for the DiagnosticReport
    conclusion_parts: list[str] = []
    if apoe_genotype:
        conclusion_parts.append(f"APOE genotype: {apoe_genotype}.")
    if n_pgx:
        conclusion_parts.append(
            f"{n_pgx} pharmacogenomic genes evaluated; "
            f"{n_pgx_actionable} actionable drug-level guidance entries."
        )
    if n_carrier:
        conclusion_parts.append(
            f"{n_carrier} pathogenic-allele carrier/affected finding(s)."
        )
    if n_hla:
        conclusion_parts.append(
            f"{n_hla} HLA risk allele(s) imputed via tag-SNP method "
            f"(not direct typing)."
        )
    if not conclusion_parts:
        conclusion_parts.append("No clinically actionable finding types reported.")
    conclusion = " ".join(conclusion_parts)

    # DiagnosticReport: the report envelope, placed immediately after the Patient
    diag_report = _diagnostic_report(patient_ref, list(obs_refs), conclusion)
    entries.insert(1, {
        "fullUrl": _url(diag_report["id"]),
        "resource": diag_report,
    })

    # Provenance — chain of custody for ALL resources we just emitted, by their addresses
    all_refs = [{"reference": e["fullUrl"]} for e in entries]
    prov = _provenance(all_refs)
    entries.append({"fullUrl": _url(prov["id"]), "resource": prov})

    bundle = {
        "resourceType": "Bundle",
        "id": _uid(),
        "meta": {"lastUpdated": _now_iso()},
        "type": "collection",
        "timestamp": _now_iso(),
        "entry": entries,
    }

    summary = {
        "fhir_version": FHIR_VERSION,
        "cg_ig_version": CG_IG_VERSION,
        "profile_conformance": "not claimed",
        "n_pgx_observations": n_pgx,
        "n_pgx_actionable": n_pgx_actionable,
        "n_carrier_observations": n_carrier,
        "n_hla_observations": n_hla,
        "apoe_included": bool(apoe_genotype),
        "n_total_entries": len(entries),
        "has_diagnostic_report": True,
        "has_provenance": True,
        "file_label": file_label,
    }
    return {"bundle": bundle, "summary": summary}


def export_fhir(
    out_path: Path,
    pgx_result: Mapping[str, Any] | None = None,
    carrier_result: Mapping[str, Any] | None = None,
    hla_result: Mapping[str, Any] | None = None,
    apoe_genotype: str | None = None,
    inferred_sex: str | None = None,
    file_label: str = "",
) -> dict:
    """Write the FHIR bundle to disk; return the summary dict."""
    result = build_fhir_bundle(
        pgx_result=pgx_result,
        carrier_result=carrier_result,
        hla_result=hla_result,
        apoe_genotype=apoe_genotype,
        inferred_sex=inferred_sex,
        file_label=file_label,
    )
    out_path = Path(out_path)
    # A FHIR bundle IS the clinical record. It carries diplotypes,
    # carrier states and an APOE genotype under a patient reference, so
    # it is the most directly identifying artifact this pipeline emits.
    emit_json(out_path, result["bundle"], indent=2,
              writer_id="fhir_export.bundle",
              artifact_kind=ArtifactKind.CLINICAL_INTERCHANGE)
    return result["summary"]
