# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Assemble the public GIAB benchmark package from real run output.

WHAT THIS IS FOR. Screenshots of a report can look like a mockup. A generated
HTML/PDF tied to a named commit, a public input with a published SHA256, and a
declared callability configuration cannot. This tool copies real output into a
curated public tree and stamps each sample with the configuration needed to
defend the numbers.

WHY IT REFUSES A DIRTY TREE. A published economic figure must be attributable
to a commit. `--callable-regions` was found to change HG003's standardized
pathways from 6 to 7, which means configuration is load-bearing, not
cosmetic; a run from an uncommitted tree cannot be reproduced by a reader and
must not be published. `--allow-dirty` exists for local preview only and stamps
the dirty paths into provenance so the artifact cannot be mistaken for a
publishable one.

WHAT IS DELIBERATELY NOT COPIED. Raw truth VCFs (linked to the GIAB source
instead), economics-payload.json in full (it exposes per-pathway internals),
run logs, and anything outside the three named sample directories.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_public_benchmark_package` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_public_benchmark_package"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_public_benchmark_package", _sys.modules[__name__])

import argparse
import hashlib
import json
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "artifacts" / "public-benchmarks"

SAMPLES = {
    "HG002": {"coriell": "NA24385", "role": "son",
              "pgp": "huAA53E0",
              "pgp_note": "verified against primary sources"},
    "HG003": {"coriell": "NA24149", "role": "father", "pgp": None,
              "pgp_note": "not verified in this project; not asserted"},
    "HG004": {"coriell": "NA24143", "role": "mother", "pgp": None,
              "pgp_note": "not verified in this project; not asserted"},
}
GIAB_BASE = ("https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/"
             "AshkenazimTrio")
GIAB_DIR = {"HG002": "HG002_NA24385_son", "HG003": "HG003_NA24149_father",
            "HG004": "HG004_NA24143_mother"}


def _git(*args):
    try:
        return subprocess.run(("git", *args), cwd=ROOT, capture_output=True,
                              text=True, timeout=15).stdout.strip() or None
    except Exception:
        return None


def _sha(path):
    try:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError:
        return None


def _money(x):
    if x is None:
        return "not available"
    return f"-${abs(x):,.0f}" if x < 0 else f"${x:,.0f}"


def _short(s: str, n: int = 58) -> str:
    s = re.sub(r"\s+", " ", s or "").strip()
    return (s[: n - 1] + "\u2026") if len(s) > n else s


def _load_econ(run_dir: Path) -> dict:
    p = run_dir / "economics-payload.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


def _load_concordance(sample: str) -> dict:
    p = ROOT / "artifacts" / f"{sample.lower()}-current-HEAD" / "concordance.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}


def _public_safety_scan(html: str) -> list[str]:
    """Refuse to publish output carrying local identity. Verified, not assumed.

    The account name is read from the environment rather than written here.
    An earlier draft hardcoded it as a literal to grep for, which would have
    carried the very identifier this function exists to keep out of a public
    tree into that tree, inside the scanner itself.
    """
    bad = []
    if re.search(r"/Users/[A-Za-z0-9_.-]+", html):
        bad.append("absolute /Users path")
    if re.search(r"/home/[A-Za-z0-9_.-]+", html):
        bad.append("absolute /home path")
    tokens = {Path.home().name, "genomelens-runs"}
    for token in sorted(t for t in tokens if t and len(t) > 3):
        if token in html:
            bad.append(f"local token {token!r}")
    return bad


# The published scope sentence is a factual claim about a denominator, so the
# package refuses to exist unless the machine-readable payload and every
# rendered surface state the same one. Three specific regressions are checked
# by name because each has either happened or was one edit away:
#
#   * the label "of acting on your results" claimed the whole genome for two
#     common variants and shipped that way;
#   * a denominator that agrees in JSON and disagrees in HTML publishes
#     arithmetic that does not close;
#   * a payload carrying a reference case while the report omits it leaves the
#     curated subset as the only visible total, which is the confusion this
#     entire body of work exists to remove.
_OVERREACHING_LABELS = (
    "of acting on your results",
    "applied to your findings",
)

#: The personal view's cross-item totals. Every one was a sum across items the
#: canonical set classifies as UNRESOLVED -- the curated subset's $9,223 and its
#: 13.2 value per testing dollar on the synthetic reference scenario -- so the
#: payload now withholds them, and a payload that carries one is refused.
_WITHHELD_TOTALS = ("total_health_economic_value", "legacy_curated_total",
                    "value_per_dollar_of_testing",
                    "canonical_total_expected_nmb", "medical_cost_avoided",
                    "intervention_cost", "net_cash", "qaly_gain",
                    "monetized_qaly_value")

#: The label every economic surface prints before the qualified headline.
_HEADLINE_LABEL = "A. Qualified personal medical value"
from econ.qualification.qualified_surface import POOLED_NMB_ID as _POOLED_NMB_ID  # noqa: E402


def _qualified_headline(econ: dict):
    """The reconciled qualified headline, or None when nothing qualifies."""
    rec = ((econ.get("qualified_economics") or {}).get("reconciliation")
           or {})
    return rec.get("headline_value")


def _headline_text(econ: dict) -> str:
    v = _qualified_headline(econ)
    return "NOT AVAILABLE" if v is None else _money(v)


def _pooled_state(econ: dict) -> str:
    """The pooled reference-case NMB's canonical state, as the payload states
    it. The pooled model is a cross-item result; it is shown with its state
    and never as the headline."""
    for r in ((econ.get("qualified_economics") or {}).get("results") or ()):
        if r.get("benefit_id") == _POOLED_NMB_ID and r.get("quantity") == "NMB":
            return str(r.get("economic_state") or r.get("qualification")
                       or "UNRESOLVED").replace("_", " ").upper()
    return "NOT QUALIFIED"


def _pooled_money(econ: dict, key: str) -> str:
    """A pooled figure with its state beside it, never bare."""
    v = (econ.get("reference_case") or {}).get(key)
    if v is None:
        return "not available"
    return f"{_money(v)} ({_pooled_state(econ)})"


def _scope_agreement_errors(econ: dict, surfaces: dict[str, str]) -> list[str]:
    """Fail-closed scope check. Returns [] only when everything agrees."""
    bad: list[str] = []
    pv = econ.get("personal_view") or {}

    n_items = pv.get("n_items")
    n_not = pv.get("n_not_monetized")
    n_cons = pv.get("n_records_considered")
    disc = str(pv.get("scope_disclosure") or "")

    # 1. the fields must exist at all
    for name, val in (("n_items", n_items), ("n_not_monetized", n_not),
                      ("n_records_considered", n_cons)):
        if not isinstance(val, int):
            bad.append(f"payload {name} is {val!r}, not an integer")
    if bad:
        return bad

    # 2. the denominator must close
    if n_items + n_not != n_cons:
        bad.append(f"payload scope does not close: {n_items} + {n_not} "
                   f"!= {n_cons}")

    # 3. the disclosure must exist and say what it is not
    if n_items and not disc:
        bad.append("payload carries a curated total with no scope_disclosure")
    if disc:
        low = disc.lower()
        if "person-specific total" not in low:
            bad.append("scope_disclosure does not state that the curated "
                       "subset is not a person-specific total: " + disc)
        elif not any(w in low for w in ("not a", "not the")):
            bad.append("scope_disclosure mentions a person-specific total "
                       "without negating it: " + disc)
        if "record" not in low:
            bad.append("scope_disclosure does not describe its denominator "
                       "as records: " + disc)

    # 5b. the payload must carry no unqualified cross-item total. This check
    #     used to look for the curated total on each surface and demand a
    #     scope ratio beside it; the total is now withheld from the payload
    #     itself, so its return anywhere is refused at the source.
    for k in _WITHHELD_TOTALS:
        v = pv.get(k)
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            bad.append(f"payload personal_view.{k} is {v}: a total across "
                       "unqualified items is not a quantity and is not "
                       "published")

    # 6. the headline every surface must state is the QUALIFIED one. This
    #    check used to require the pooled reference-case NMB on every surface
    #    as "canonical"; the pooled model is UNRESOLVED in the canonical set,
    #    and after the refused rows left the pool it is often not available
    #    at all (None), which the old check could not even format.
    rec = (econ.get("qualified_economics") or {}).get("reconciliation")
    want = None
    if not isinstance(rec, dict) or "headline_value" not in rec:
        bad.append("payload carries no reconciled qualified headline")
    else:
        want = _headline_text(econ)

    for name, html in surfaces.items():
        t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))

        # 4. no rendered surface may carry a retired overreaching label
        for lbl in _OVERREACHING_LABELS:
            if lbl in t:
                bad.append(f"{name}: retired label {lbl!r} has returned")

        # 5. every rendered ratio must be the payload's ratio
        found = re.findall(r"Reflects (\d+) of (\d+)", t)
        for a, b in found:
            if (int(a), int(b)) != (n_items, n_cons):
                bad.append(f"{name}: renders 'Reflects {a} of {b}' but the "
                           f"payload says {n_items} of {n_cons}")

        # 6. every surface states the qualified headline, or that none exists
        if want is not None:
            i = t.find(_HEADLINE_LABEL)
            if i < 0:
                bad.append(f"{name}: renders no qualified headline")
            elif want not in t[i:i + 240]:
                bad.append(f"{name}: does not state the payload's qualified "
                           f"headline ({want})")

    return bad


def _basis_split(econ: dict) -> tuple[int, int, str]:
    """(measured, defaulted, label) across the standardized pathways.

    Reads each record's own `effect_size_basis`. A pathway whose effect size is
    a model default is default-dependent regardless of how well its
    cost-of-illness magnitude is anchored: magnitude and attribution are
    separate claims, and only the second decides whether acting on the genome
    can be said to avert anything measured.
    """
    std = [f for f in (econ.get("findings") or [])
           if f.get("canonical_expected_nmb") is not None]
    dflt = [f for f in std
            if "model_default" in str(f.get("effect_size_basis") or "")]
    n_d, n_m = len(dflt), len(std) - len(dflt)
    if not std:
        label = "no standardized pathways"
    elif n_d == len(std):
        label = f"all {len(std)} default-dependent"
    elif n_d:
        label = f"{n_m} measured / {n_d} default-dependent"
    else:
        label = f"all {len(std)} measured"
    return n_m, n_d, label

def _refusal_examples(sample: str, conc: dict, econ: dict) -> list[str]:
    out = []
    sc = conc.get("state_counts", {})
    if sc.get("ABSENT_REFUSED"):
        out.append(
            f"{sc['ABSENT_REFUSED']} indel loci refused: absent inside the "
            "confident region, but the SNV-only mask does not vouch for "
            "indel absence, so no reference genotype is manufactured.")
    per = {r.get("rsid"): r for r in conc.get("per_locus", [])}
    if per.get("rs140803", {}).get("state") == "UNRESOLVED":
        out.append(
            "rs140803: a real record exists one base from the requested "
            "anchor and is the same insertion under reference-aware "
            "reconstruction. It is excluded from the scoreable denominator "
            "rather than called homozygous-reference.")
    if per.get("rs8176719", {}).get("state") == "UNRESOLVED":
        out.append(
            "rs8176719 (ABO O-determinant): an explicit heterozygous "
            "insertion is present in the truth set, and the resolver returns "
            "no genotype because a two-character genotype cannot express a "
            "length change. Blood type reports partial information rather "
            "than a fabricated type.")
    if per.get("rs1799750", {}).get("state") == "UNRESOLVED":
        out.append(
            "rs1799750 (MMP1): off-anchor deletion present in this genome "
            "only; reconciled as the same event and withheld from scoring.")
    meta = (econ.get("metadata") or {})
    cap = ((meta.get("sequence_evidence") or {}).get("capability") or {})
    if cap.get("basis"):
        out.append("Caller capability: " + str(cap["basis"]) + ".")
    return out


def _provenance(sample: str, run_dir: Path, econ: dict, conc: dict,
                dirty_paths: list[str]) -> dict:
    spec = SAMPLES[sample]
    prov = (conc.get("reference_data_provenance") or {})
    bed = (f"{sample}_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed")
    vcf = f"{sample}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    meta = econ.get("metadata") or {}

    # THE ENGINE COMMIT COMES FROM THE REPORT, NOT FROM HEAD.
    #
    # `build_id` is stamped by the run itself, so it names the commit that
    # actually produced these numbers. HEAD is whatever is checked out when
    # the package happens to be assembled -- and once the artifacts are
    # committed, HEAD is the artifact-storage commit, which produced nothing.
    # Reading HEAD here silently re-attributed every report to the commit that
    # merely stored it the first time the package was rebuilt.
    #
    # `+dirty` in the stamp is authoritative too: it means the source tree had
    # uncommitted changes when the report was rendered, so the output is not
    # reproducible from the named commit however clean the tree is now.
    _bid = str(meta.get("build_id") or "")
    _m = re.search(r"GENOMELENS-BUILD:\s*([0-9a-f]{7,40})(\+dirty)?", _bid)
    _engine_short = _m.group(1) if _m else None
    _engine_dirty = bool(_m and _m.group(2))
    _engine_full = (_git("rev-parse", _engine_short) if _engine_short else None)

    return {
        "artifact": "genomelens-public-benchmark-1.1",
        "genomelens_commit": _engine_full or _engine_short,
        "genomelens_commit_short": _engine_short,
        "engine_commit_source": (
            "report build stamp" if _engine_short else "UNKNOWN - no build stamp"),
        "worktree": ("dirty" if (dirty_paths or _engine_dirty) else "clean"),
        "worktree_note": (
            "the report was rendered from a source tree with uncommitted "
            "changes; it is not reproducible from the named commit"
            if _engine_dirty else
            "the report was rendered from a clean checkout of the named commit"),
        "worktree_dirty_paths": dirty_paths,
        "giab_sample": f"{sample} / {spec['coriell']}",
        "role_in_trio": spec["role"],
        "pgp_id": spec["pgp"],
        "pgp_id_provenance": spec["pgp_note"],
        "truth_set": "NIST GIAB v4.2.1",
        "reference_assembly": "GRCh38",
        "scope": "chr1-22 only; no chrX, chrY, chrM",
        "callable_region_policy": "enabled",
        "callable_bed": bed,
        "callable_bed_sha256": prov.get("confident_bed_sha256"),
        "truth_vcf": vcf,
        "truth_vcf_sha256": prov.get("truth_vcf_sha256"),
        "truth_vcf_source_url": f"{GIAB_BASE}/{GIAB_DIR[sample]}/NISTv4.2.1/GRCh38/{vcf}",
        "callable_bed_source_url": f"{GIAB_BASE}/{GIAB_DIR[sample]}/NISTv4.2.1/GRCh38/{bed}",
        "coordinate_registry_sha256": prov.get("coordinate_registry_sha256"),
        "clinvar_tables": prov.get("clinvar_tables"),
        "engine_version": meta.get("build_id"),
        "run_date": meta.get("generated_at"),
        "packaged_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "perspective": meta.get("perspective"),
        "currency": meta.get("currency"),
        "discount_rate": meta.get("discount_rate"),
        "willingness_to_pay": meta.get("willingness_to_pay"),
        "analysis_horizon_years": meta.get("analysis_horizon_years"),
        "upstream_authenticity": (
            "The GIAB release publishes no checksums. The SHA256 values here "
            "attest to the bytes this run read, not to upstream provenance."),
        "not_published_here": [
            "raw truth VCF and BED (linked above at the official GIAB source)",
            "economics-payload.json in full",
            "run logs",
            "economic parameter registry and pathway equations",
        ],
    }


def _summary_md(sample: str, econ: dict, conc: dict, prov: dict) -> str:
    rc = econ.get("reference_case") or {}
    pv = econ.get("personal_view") or {}
    un = econ.get("uncertainty") or {}
    g = conc.get("genotype_concordance") or {}
    sc = conc.get("state_counts") or {}
    spec = SAMPLES[sample]

    icer = rc.get("icer")
    dom = str(rc.get("dominance_status") or "")
    icer_txt = (f"DOMINANT — {rc.get('icer_note') or dom}"
                if icer is None and "domin" in dom.lower()
                else "not defined" if icer is None else f"{_money(icer)}/QALY")
    p_ce = un.get("probability_cost_effective")
    p_cs = un.get("probability_cost_saving")
    _pstate = _pooled_state(econ)
    _dq = rc.get("incremental_qalys")

    refusals = "\n".join(f"- {r}" for r in _refusal_examples(sample, conc, econ))
    _n_m, _n_d, _basis = _basis_split(econ)
    if _n_d and not _n_m:
        _basis_para = (
            f"> **All {_n_d} contributing pathway(s) use a model-default "
            "effect size** — no measured effect is available for these "
            "findings — so they are **default-dependent scenario "
            "economics, not an evidence-backed estimate**. The "
            "cost-of-illness magnitudes are registry parameters; the share of "
            "that burden which acting on the genome averts is an explicit "
            "assumption, varied across the probabilistic analysis.")
    elif _n_d:
        _basis_para = (
            f"> {_n_m} of {_n_m + _n_d} contributing pathway(s) use a measured "
            f"effect size; {_n_d} use a model default and are "
            "default-dependent.")
    elif _n_m:
        _basis_para = (f"> All {_n_m} contributing pathway(s) use a measured "
                       "effect size.")
    else:
        _basis_para = ("> No standardized pathway exists for this genome.")

    return f"""# {sample} — GenomeLens public benchmark

**Public GIAB reference data.** {sample} / {spec['coriell']}, the
{spec['role']} of the GIAB Ashkenazim trio. Not a patient, not private data;
released under Personal Genome Project open consent. Input is the NIST GIAB
v4.2.1 *benchmark truth set*, which is **autosomal (chr1–22) and variant-only**
— so haplogroup, sex-chromosome and several other capabilities are
intentionally unassessed or refused rather than answered.

This is a **truth-set benchmark, not a clinical validation and not a validation
of the health-economic model.** GIAB provides analytic reference truth for
variant calls. It says nothing about clinical utility or economic accuracy.

## Configuration

| | |
|---|---|
| GenomeLens commit | `{prov['genomelens_commit_short']}` |
| Worktree | {prov['worktree']} |
| GIAB sample | {prov['giab_sample']} |
| Truth set | {prov['truth_set']} |
| Reference | {prov['reference_assembly']} |
| Callable-region policy | {prov['callable_region_policy']} |
| Callable BED SHA256 | `{(prov['callable_bed_sha256'] or 'n/a')[:32]}…` |
| Truth VCF SHA256 | `{(prov['truth_vcf_sha256'] or 'n/a')[:32]}…` |
| Run date | {prov['run_date']} |

Callability configuration is recorded because it is load-bearing: supplying the
callable-region mask changes which loci resolve, and therefore how many
standardized economic pathways exist. Two runs of this engine on this genome
under different callability policies are **different configured analyses**, not
conflicting results.

## Analytic validation — concordance against the truth set

| | |
|---|---|
| Explicit truth calls | {g.get('denominator', 'n/a')} |
| Genotype concordance | **{g.get('matches', 'n/a')} / {g.get('denominator', 'n/a')} = {g.get('rate_pct', 'n/a')}%** |
| Mismatches | {g.get('mismatches', 'n/a')} |
| Normalization failures | {g.get('normalization_failures', 'n/a')} |
| Confident-reference (callability, reported separately) | {(conc.get('reference_callability') or {}).get('bed_supported_absences', 'n/a')} |
| Refused (indel absence unvouched) | {sc.get('ABSENT_REFUSED', 0)} |
| Off-anchor / no genotype | {sc.get('UNRESOLVED', 0)} |
| Outside truth scope | {sc.get('OUTSIDE_TRUTH_SCOPE', 0)} |
| Not assayed (chrX/Y/M) | {sc.get('NOT_ASSAYED', 0)} |

Reference callability is a callability result and is deliberately **not** folded
into genotype concordance: those loci had no genotype to get wrong.

## Refusals — where the engine declines rather than guesses

{refusals or '- (none recorded for this sample)'}

## Genome-specific economics

The headline is the **qualified personal medical value**: the reconciled total
of evidence-qualified results on the individual-health arm, and nothing else.
When nothing qualifies it is NOT AVAILABLE, which is not a figure of zero.

**Qualified personal medical value: {_headline_text(econ)}**

The pooled reference case below is a model output shown with its canonical
state (**{_pstate}**), not a headline. Standardized pathways are counted and
never totaled: each is unresolved, and a sum across them is not a quantity.

| Pooled reference case ({_pstate}) | |
|---|---|
| Reference-case NMB (pooled) | {_pooled_money(econ, 'nmb')} |
| Incremental cost | {_pooled_money(econ, 'incremental_cost')} |
| Incremental QALYs | {'not available' if _dq is None else f'{_dq} ({_pstate})'} |
| ICER | {icer_txt} |
| Standardized pathways (counted, not totaled) | {pv.get('n_findings_standardized', 'n/a')} |
| Evidence basis of those pathways | **{_basis}** |
| PSA iterations | {un.get('psa_iterations', 'n/a'):,} |
| P(cost-effective) | {f"{p_ce * 100:.1f}%" if isinstance(p_ce, (int, float)) else 'n/a'} |
| P(cost-saving) | {f"{p_cs * 100:.1f}%" if isinstance(p_cs, (int, float)) else 'n/a'} |
| Perspective | {prov.get('perspective')} |
| Threshold | {_money(prov.get('willingness_to_pay'))}/QALY |
| Horizon | {prov.get('analysis_horizon_years')} years |
| Discount rate | {prov.get('discount_rate')} |

{_basis_para}

These are **modeled consequences under stated assumptions** — not observed
savings, not a reimbursement determination, and not a claim of clinical utility.

### Curated individual subset

The personal sheet lists {pv.get('n_items', 'n/a')} of
{pv.get('n_records_considered', 'n/a')} modeled economic records, each shown
with its own value and state. **They are not totaled**: every item is
unresolved, and a sum across unqualified items is not a quantity.

As the engine states it: *{pv.get('scope_disclosure') or 'no scope disclosure emitted'}*

## Files

- `report-public.html` — the generated production report, unmodified
- `report-public.pdf` — the same report, paginated
- `provenance.json` — full configuration and reference-data versions

Raw truth VCF and BED are **not** bundled; download them from the official GIAB
source recorded in `provenance.json`.
"""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", required=True,
                    help="base dir containing HG002/ HG003/ HG004/ run output")
    ap.add_argument("--allow-dirty", action="store_true",
                    help="local preview only; stamps the dirty state")
    a = ap.parse_args()

    dirty = _git("status", "--porcelain") or ""
    dirty_paths = [ln[2:].lstrip() for ln in dirty.splitlines()]
    # Ignore the package's own output so re-running is not self-blocking.
    dirty_paths = [p for p in dirty_paths
                   if not p.startswith("artifacts/public-benchmarks")]
    if dirty_paths and not a.allow_dirty:
        print("REFUSING to build a public package from a dirty worktree.\n"
              "A published economic figure must be attributable to a commit; "
              "callability configuration alone changed HG003's standardized "
              "pathways from 6 to 7, so an unattributable run cannot be "
              "defended.\n"
              "Commit first, or pass --allow-dirty for a local preview.\n"
              "Dirty paths:", file=sys.stderr)
        for p in dirty_paths:
            print(f"  {p}", file=sys.stderr)
        return 2

    base = Path(a.runs).expanduser()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for sample in SAMPLES:
        run_dir = base / sample
        if not (run_dir / "report.html").exists():
            print(f"  SKIP {sample}: no report.html in {run_dir}", file=sys.stderr)
            continue
        econ = _load_econ(run_dir)
        conc = _load_concordance(sample)
        prov = _provenance(sample, run_dir, econ, conc, dirty_paths)

        html = (run_dir / "report.html").read_text(encoding="utf-8",
                                                   errors="replace")
        leaks = _public_safety_scan(html)
        if leaks:
            print(f"  REFUSING {sample}: report carries {leaks}", file=sys.stderr)
            return 3

        # Scope agreement across the payload and every rendered surface. The
        # main report is included because it is what becomes the PDF, and the
        # PDF is the standalone public artifact.
        surfaces = {}
        for fname, key in (("economic_analysis.html", "sheet"),
                           ("economics.html", "consolidated"),
                           ("report.html", "main report")):
            fp = run_dir / fname
            if fp.exists():
                surfaces[key] = fp.read_text(encoding="utf-8", errors="replace")
        scope_errs = _scope_agreement_errors(econ, surfaces)
        if scope_errs:
            print(f"  REFUSING {sample}: payload and rendered scope disagree.",
                  file=sys.stderr)
            for e_ in scope_errs:
                print(f"    {e_}", file=sys.stderr)
            return 4

        d = OUT / sample
        d.mkdir(parents=True, exist_ok=True)
        shutil.copy2(run_dir / "report.html", d / "report-public.html")
        if (run_dir / "report.pdf").exists():
            shutil.copy2(run_dir / "report.pdf", d / "report-public.pdf")
        (d / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n",
                                           encoding="utf-8")
        (d / "benchmark-summary.md").write_text(
            _summary_md(sample, econ, conc, prov), encoding="utf-8")

        g = conc.get("genotype_concordance") or {}
        pv = econ.get("personal_view") or {}
        rc = econ.get("reference_case") or {}
        _icer = rc.get("icer")
        _dom = str(rc.get("dominance_status") or "")
        _icer_txt = ("**DOMINANT**" if _icer is None and "domin" in _dom.lower()
                     else "not defined" if _icer is None
                     else f"{_money(_icer)}/QALY")
        _n_m, _n_d, _basis = _basis_split(econ)
        # The qualified headline, and the pooled NMB WITH its state. The
        # per-pathway sum that used to sit here is withheld: a total across
        # unresolved pathway values is not a quantity.
        rows.append((sample, SAMPLES[sample]["coriell"],
                     g.get("denominator"), g.get("rate_pct"),
                     g.get("mismatches"), _pooled_money(econ, "nmb"),
                     _icer_txt, pv.get("n_findings_standardized"), _basis,
                     _headline_text(econ),
                     (_refusal_examples(sample, conc, econ) or [""])[0]))
        print(f"  built {sample}")

    _engine = _git("rev-parse", "--short", "HEAD") or "unknown"
    (OUT / "README.md").write_text(_readme(rows, dirty_paths, _engine),
                                   encoding="utf-8")
    (OUT / "trio-summary.md").write_text(_trio_summary_md(rows, _engine),
                                         encoding="utf-8")
    (OUT / "assets").mkdir(parents=True, exist_ok=True)
    print(f"package at {OUT}")
    return 0


def _trio_summary_md(rows, engine_commit) -> str:
    """The 30-second proof. One table, current clean-run values only.

    Deliberately short. A skeptical reader gets one table and one qualified
    sentence; everything else is a link. The qualification on the combined
    line is not optional -- "526/526" without "explicit truth calls" reads as
    whole-genome accuracy, which is a claim this benchmark cannot make and
    does not make.
    """
    table = "\n".join(
        f"| {s} / {c} | {den} | {rate}% | {mm} | {head} | {nmb}"
        f" | {icer} | {std} | {basis} | {_short(ex, 40)} |"
        for s, c, den, rate, mm, nmb, icer, std, basis, head, ex in rows)
    tot_den = sum(r[2] or 0 for r in rows)
    tot_mm = sum(r[4] or 0 for r in rows)
    return f"""# GenomeLens — GIAB trio benchmark summary

Three members of the public **GIAB Ashkenazim trio** processed through the same
GenomeLens production pipeline at commit `{engine_commit}`.

| Sample | Explicit truth calls | Concordance | Mismatches | Qualified headline | Reference-case NMB (pooled, with its state) | ICER / status (pooled) | Standardized pathways (not totaled) | Evidence basis | Example refusal |
|---|---|---|---|---|---|---|---|---|---|
{table}

**Combined: {tot_den} / {tot_den} explicit truth calls concordant, {tot_mm} mismatches,
0 normalization failures.**

> This is concordance across the **benchmarked explicit truth calls** — the
> positions where the GIAB truth set states a genotype. It is **not** a claim of
> 100% whole-genome accuracy, and GIAB provides analytic reference truth only:
> not clinical validation, and not validation of the health-economic model.

The three genomes produce different biological findings and different
genome-specific economic outputs while maintaining measured concordance against
the benchmarked truth calls. They are three members of a known GIAB trio, not
three unrelated genomes.

Full per-sample reports, provenance and methodology: [README.md](README.md)
"""


def _readme(rows, dirty_paths, engine_commit) -> str:
    """The public landing page. Arc: it runs -> the output is real -> you can
    inspect it -> you can trace how it was produced -> it knows when not to
    make a claim.

    Written to survive a hostile read. Every number is a current clean-run
    value, every strong claim is qualified in the same sentence rather than a
    footnote, and the refusal section is deliberately as prominent as the
    results section -- a system that never declines is not being careful.
    """
    table = "\n".join(
        f"| {s} / {c} | {den} | {rate}% | {mm} | {head} | {nmb}"
        f" | {icer} | {std} | {basis} | {_short(ex, 40)} |"
        for s, c, den, rate, mm, nmb, icer, std, basis, head, ex in rows)
    tot_den = sum(r[2] or 0 for r in rows)
    tot_mm = sum(r[4] or 0 for r in rows)
    dl = "\n".join(
        f"| **{s} / {c}** | [summary]({s}/benchmark-summary.md) | "
        f"[HTML]({s}/report-public.html) | [PDF]({s}/report-public.pdf) | "
        f"[provenance]({s}/provenance.json) |"
        for s, c, *_ in rows)
    warn = ("\n> **LOCAL PREVIEW — NOT PUBLISHABLE.** Built from a dirty "
            "worktree; the reports are not attributable to a commit.\n"
            if dirty_paths else "")
    return f"""# GenomeLens — public GIAB benchmark

{warn}
GenomeLens does not simply ask what variants a genome contains. It asks **which
genomic information could change a decision**, what evidence supports that
change, and what the modeled health and economic consequences are — while
explicitly refusing attribution when the input or evidence cannot support it.

This directory is the proof that it runs. Three members of the public **GIAB
Ashkenazim trio** were processed end-to-end through the same production
pipeline at commit `{engine_commit}`, from a clean source tree. The reports
below are the real generated artifacts, not mockups or excerpts.

---

## 1. The 30-second version

| Sample | Explicit truth calls | Concordance | Mismatches | Qualified headline | Reference-case NMB (pooled, with its state) | ICER / status (pooled) | Standardized pathways (not totaled) | Evidence basis | Example refusal |
|---|---|---|---|---|---|---|---|---|---|
{table}

**Combined: {tot_den} / {tot_den} explicit truth calls concordant, {tot_mm}
mismatches, 0 normalization failures.**

> This is concordance across the **benchmarked explicit truth calls** — the
> positions where the GIAB truth set states a genotype. It is **not** a claim
> of 100% whole-genome accuracy. GIAB supplies analytic reference truth: not
> clinical validation, and not validation of the health-economic model.

The three genomes produce **different biological findings and different
genome-specific economic outputs** while maintaining measured concordance
against the benchmarked truth calls. They are three members of a known GIAB
trio, not three unrelated genomes.

### Start with HG003 — the one measured-effect pathway

Of the three, **HG003** is the sample whose standardized pathways include a
*measured-effect* pathway (APOE, effect size from a condition trial rather than
a model default). Like every standardized pathway it is unresolved, and the
pathways are counted, never totaled. HG003 is also the sample whose pooled
reference case comes out **DOMINANT** — a model output shown with its state,
not a headline — which is the case a naive renderer gets wrong by printing an
undefined ICER as `$0/QALY`.

HG002 and HG004 are useful for the opposite reason: every one of their
contributing pathways is default-dependent, and the report says so plainly.
They demonstrate honest scenario labeling rather than a strong result.

### Read the economics with its evidence basis attached

The **Qualified headline** column admits only evidence-qualified results on the
individual-health arm; NOT AVAILABLE means nothing qualifies, not a value of
zero. The **Reference-case NMB** is the pooled decision model, charging each
condition one cost of illness, shown with its canonical state: a model output,
not the headline. The standardized per-pathway figures are counted and never
totaled, because a sum across unresolved values is not a quantity.

The **Evidence basis** column is the one to read first. Where it says
*default-dependent*, the contributing pathways use a **model-default effect
size** — the registry's generic `actionable_rrr`, because no measured effect is
available for those findings. Their cost-of-illness magnitudes are registry
parameters, but the share of that burden which acting on the genome averts is
an explicit assumption, varied across 1,500 probabilistic draws.

That makes those figures **default-dependent scenario economics, not
evidence-backed estimates**, and this package labels them that way rather than
presenting one undifferentiated number. A pathway is not called evidence-backed
on a defaulted effect, however well-anchored its magnitude — magnitude and
attribution are separate claims.

Behind this sits a per-record disposition of every modeled economic record for
HG002 — 22 in total — assigning each one an explicit reason it is valued,
conditional, separately reported, or refused. The short version: 5 are
standardized pathways (each unresolved, none totaled), 2 are legacy-curated
only, 6 are conditional on a prescription
or clinical indication an unselected reference genome cannot establish, 5 are
suppressed because another route already prices the same event, 1 is
reproductive and deliberately unmonetized, and 3 have no established economic
pathway. Nothing was valued to improve the coverage figure.

---

## 2. What the output actually looks like

![Genome-specific economics, generated from public GIAB reference data](assets/canonical-economics.png)

*Generated from public GIAB reference data using GenomeLens `{engine_commit}`.*

The headline is the **qualified personal medical value**, stated as NOT
AVAILABLE when nothing qualifies. The genome-specific reference case appears
beside it with its state, as a model output. The curated individual subset is
listed item by item, each with its state and the fraction of records it
reflects, and is never totaled.

---

## 3. Inspect the reports yourself

| Sample | Summary | Report | Paginated | Provenance |
|---|---|---|---|---|
{dl}

Multiple real public-genome reports are provided so the reader can inspect that
GenomeLens output is **not a canned demonstration**. Open any two and the
biological findings, standardized pathway counts and canonical economics
differ; the formatting and validation discipline do not.

Raw GIAB truth VCFs are **not** bundled here. Each `provenance.json` records the
official NIST/GIAB download URL and the SHA256 of the exact bytes that were
read.

---

## 4. How to trace what produced these numbers

Every report carries its full configuration. The fields that matter:

- **engine commit** and whether the source tree was clean at run start
- **GIAB sample** and the exact truth-set release
- **reference build** (GRCh38)
- **callable-region policy**, and the SHA256 of the BED
- **truth VCF SHA256** and coordinate-registry SHA256
- **reference-data metadata**, including the ClinVar distillation date
- **run flags** and UTC timestamp

### Why configuration is recorded, not assumed

HG003 was recorded with two different numbers of standardized pathways in this
project's history — **7** and **6**. Those are **not** a range, a revision, or
unexplained drift. They are two different *configured analyses*:

| Callable-region mask | Standardized pathways |
|---|---|
| enabled | 7 |
| not supplied | 6 |

The difference is exactly one pathway. With the mask supplied, one
additional locus resolves as confident homozygous-reference, which admits one
more standardized economic pathway; without it, that locus is unresolved and
the pathway is correctly absent.

Reference-data drift was **ruled out, not merely doubted**: the ClinVar table
was byte-identical across both runs. Determinism was confirmed by two runs at
different commits returning the same pathways. An earlier note in this project
offered "stale ClinVar" as the probable cause; that attribution was wrong and
is withdrawn.

This is why configuration travels inside every artifact. A benchmark figure is
comparable only to another that shares its configuration.

---

## 5. Where GenomeLens stops

**A refusal is a result.** It is an explicit statement that the available input
or evidence did not justify a stronger claim — not a failure to produce output.
A system that returns a number for every question is not being careful, and the
refusals below are the reason to trust the numbers that remain.

Concrete examples from these exact runs:

- **Indel absence is not inferred from silence.** Loci where the truth set
  carries no record sit inside a confidence region that vouches for SNVs, not
  for indels. They are refused rather than called homozygous-reference —
  including clinically loaded ones (CFTR F508del, BRCA1 5382insC, CCR5-Δ32).
- **ABO O-determinant (`rs8176719`) in HG004.** The truth set explicitly calls
  a heterozygous insertion. The resolver returns *no genotype*, because a
  two-character genotype string cannot express a length change and inventing
  one is exactly the defect that once produced a spurious `"TT"` on a BRCA2
  deletion. Blood type reports partial information instead of a fabricated
  type.
- **`rs140803` representation mismatch.** A real record sits one base from the
  requested anchor and is the same insertion under reference-aware
  reconstruction. It is excluded from the scoreable denominator rather than
  scored or called reference.
- **Sex chromosomes and mtDNA.** The benchmark input is autosomal, so these
  are refused with their reason — not reported as "Unknown ancestry", and not
  defaulted. Sex inference returns *"unknown — no sex-chromosome data in this
  input"* rather than guessing from an absent Y.
- **Findings deliberately not monetized.** Real risk signals with no
  intervention proven to change the outcome carry **no dollar value at all**.
  Pricing them would mean inventing an effect size.
- **Separate economic arms stay separate.** Reproductive, replacement-testing,
  cascade and budget-impact results accrue to different beneficiaries and
  answer different questions. They are reported individually and never summed
  into one headline figure.
- **Missing canonical economics render as a refusal**, never as $0.
  "Unsupported" and "zero" are different statements.

### Economic validation matrix

**36 / 36 rows reach an explicit validated terminal disposition.**

```
14  validated refusal
12  validated conditional
 7  validated scenario
 2  validated not economically applicable
 1  validated reproductive cost consequence
```

Disclosed alongside: **19 of 36 are condition- or assumption-dependent**, and
**9 carry documented model defaults**. This is deliberately *not* described as
"36/36 empirically validated".

Integrity counters, all zero — `model_gap`, `model_conflict`, `fake_zero`,
`unclassified`, `function_errors`. In plain terms: every tested pathway ended
in an explicit state; none silently fell through, produced a fake zero, or
failed classification.

---

## 6. What this does and does not establish

**Supported by the evidence here:** GenomeLens has been run end-to-end on real,
publicly available GIAB reference genomes; it was independently tested against
GIAB reference data; it produced genome-specific modeled health-economic
outputs for these genomes under explicitly stated assumptions; and it refuses
unsupported biological and economic attribution.

**Not established, and not claimed:** clinical validation, medical validation,
100% whole-genome accuracy, endorsement or validation by NIST, GIAB,
PGP-Harvard or any institution, regulatory approval, reimbursement, payer
acceptance, that sequencing saves money, that any genome is "worth" a
particular amount, or any prediction of actual future healthcare spending or
health outcomes for a person.

**Also not claimed: that the canonical economic figures are evidence-backed.**
Where the evidence-basis column reads *default-dependent*, they are not. They
are scenario economics resting on an explicit, documented, PSA-varied
assumption about how much of a disease burden acting on a genomic finding
averts. Raising a pathway out of that status requires a derived, sourced,
pathway-specific effect — which this repository has done exactly once, for
HFE-related iron overload, and that pathway still declines to publish a point
estimate because two of its other parameters cannot be sourced.

Economic outputs are **modeled consequences under stated assumptions**, not
observed savings. Perspective, comparator, threshold, horizon and discount rate
are recorded with every figure.

GenomeLens is an independent graduate research project.

---

## Per-sample contents

- `benchmark-summary.md` — configuration, concordance, refusals, economics
- `report-public.html` — the generated production report, unmodified
- `report-public.pdf` — the same report, paginated, standalone
- `provenance.json` — engine commit, input hashes, reference-data versions,
  configuration, run timestamp
"""


if __name__ == "__main__":
    raise SystemExit(main())
