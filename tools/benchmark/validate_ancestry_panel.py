# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the program's ancestry fallback panel is worth, measured on public 1000 Genomes founders (D17, 2026-11-24).

Layer: outside the product (benchmark tooling). It reads per-locus region files cut from the public 1000 Genomes high-coverage
panel (the same files and readers D9 uses) and calls the engine's own fallback, `ancestry.pca.estimate_ancestry_heuristic`. It reads
no other genome, no lab file and no run folder, and it downloads nothing.

WHY. Without `reference/ancestry/kgp_aims.npz` (the full PCA panel) the program's autosomal ancestry output is the 12-marker fallback
in `ancestry/pca.py`. Its allele frequencies are numbers typed into the code, and its code comments give two reasons it makes no
ancestry call: the panel is small, and some of its markers are under natural selection. This measures both, on 2,590 founders whose
superpopulation is known, so the reasons are numbers and not impressions.

WHAT IS MEASURED.
  1. THE SHIPPED FREQUENCIES. For each marker and each superpopulation: the effect-allele frequency in the founders (with its 95%
     Wilson interval, from the alleles read), the frequency the code carries, and whether the code's value lies outside the interval.
     A value outside it differs by more than sampling error. The code's values are rounded and were meant as Phase 3 frequencies;
     these founders are the high-coverage resequencing of the same people plus relatives, so agreement is expected to be close.
  2. WHAT THE FALLBACK WOULD SAY. For each founder, the fallback is run on that founder's genotypes at the 12 markers, as a whole-genome
     genotype table, and `marker_best_affinity` (the single population its likelihood prefers; the engine does not show it as an
     ancestry call) is compared with the founder's recorded superpopulation. Reported: how often it matches, by true superpopulation,
     with a confusion table, and how that depends on the engine's own "ambiguous" flag and on the evidence margin it computes.
  3. WHAT IT WOULD SAY WITH THE MEASURED FREQUENCIES. The same run with the code's frequencies replaced by these founders' own. This is
     in-sample (the frequencies come from the same people), so it is an upper bound for this panel: it separates "the typed
     numbers are off" from "twelve markers cannot do it".

WHAT IT DOES NOT SAY. A match rate here is not the accuracy of any ancestry result a person sees, because the engine shows none
(the call is suppressed by design). It says how good the best single-population match would be, if it were shown. Superpopulation
labels are coarse: the AMR group is recently admixed, so a "wrong" answer for an AMR founder is often a true statement about
their ancestors. The founders are people who chose to join a public sequencing project.

    python -m tools.benchmark.validate_ancestry_panel --pedigree PED --regions DIR --samples-from VCF --out OUT_DIR
"""
from __future__ import annotations

import argparse
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from unittest import mock

from tools.benchmark.validate_supplement_rules import founders, genotype_table, read_region_files

SUPERPOPS = ("EUR", "AFR", "EAS", "SAS", "AMR")
OUTPUT_NAMES = ("ancestry_fallback_check.json", "ancestry_fallback_check.md")
#: evidence-margin bins (nats): the engine calls a margin under 2.3 ambiguous; the bins say whether more margin means more matches
MARGIN_BINS = ((0.0, 1.0), (1.0, 2.3), (2.3, 5.0), (5.0, 10.0), (10.0, math.inf))


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """The 95% Wilson score interval for k in n, as (low, high); (0, 1) for n = 0."""
    if n <= 0:
        return 0.0, 1.0
    p = k / n
    d = 1 + z * z / n
    center = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)


def _share(k: int, n: int) -> dict:
    low, high = wilson(k, n)
    return {"k": k, "n": n, "rate": round(k / n, 4) if n else None, "low": low, "high": high}


def priors() -> dict[str, dict]:
    """The fallback's own table, `ancestry.pca.AIMS_PRIORS` (read, never edited)."""
    from ancestry import pca
    return pca.AIMS_PRIORS


_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def effect_dose(genotype: str, effect: str, other: str) -> int | None:
    """The number of effect alleles in a two-letter genotype, read on either strand as the engine's own dosage read does: a genotype whose letters
    are the table's two alleles is counted as given, one whose letters are their complements is counted on the other strand, and anything else
    (a third allele, a missing call) is None, never guessed. A palindromic marker (A/T, C/G) cannot be oriented and is counted as given."""
    gt, eff, oth = genotype.upper(), effect.upper(), other.upper()
    if len(gt) != 2:
        return None
    letters = set(gt)
    if letters <= {eff, oth}:
        return gt.count(eff)
    if letters <= {_COMPLEMENT.get(eff, eff), _COMPLEMENT.get(oth, oth)}:
        return gt.count(_COMPLEMENT.get(eff, eff))
    return None


def measured_frequencies(genotypes: dict[str, dict[str, str]], superpop: dict[str, str], table: dict[str, dict]) -> dict:
    """For each marker and superpopulation, the effect-allele frequency among founders' alleles, next to the code's value.

    The strand is handled as the engine handles it (`effect_dose`). A founder with no genotype at a marker, or one that is not the table's two
    alleles on either strand, adds nothing to it, and is counted in `excluded`."""
    out: dict[str, dict] = {}
    for rsid, info in table.items():
        eff, oth = str(info["effect_allele"]).upper(), str(info.get("other_allele", "")).upper()
        counts: dict[str, list[int]] = {sp: [0, 0] for sp in (*SUPERPOPS, "ALL")}
        excluded = 0
        for sample, sp in superpop.items():
            gt = (genotypes.get(sample) or {}).get(rsid)
            if not gt:
                continue
            k = effect_dose(gt, eff, oth)
            if k is None:
                excluded += 1
                continue
            for group in (sp, "ALL"):
                if group in counts:
                    counts[group][0] += k
                    counts[group][1] += 2
        rows = {}
        for group, (k, n) in counts.items():
            low, high = wilson(k, n)
            row = {"effect_alleles": k, "alleles": n, "measured": round(k / n, 4) if n else None, "low": low, "high": high}
            shipped = info.get(group)
            if shipped is not None:
                row["shipped"] = shipped
                row["difference"] = round(shipped - k / n, 4) if n else None
                row["outside_interval"] = bool(n) and not (low <= shipped <= high)
            rows[group] = row
        out[rsid] = {"gene": info.get("gene"), "effect_allele": eff, "excluded": excluded, "palindromic": bool(info.get("palindromic")),
                     "selection": bool(info.get("selection")), "ld_block": info.get("ld_block"), "by_superpopulation": rows}
    return out


def _bin(margin: float) -> str:
    for low, high in MARGIN_BINS:
        if low <= margin < high:
            return f"{low:g} to {high:g}" if math.isfinite(high) else f"{low:g} or more"
    return "other"


def fallback_rows(genotypes: dict[str, dict[str, str]], superpop: dict[str, str], table: dict[str, dict]) -> list[dict]:
    """Run the engine's fallback on each founder's genotypes at the markers in `table`, one row per founder who has at least one."""
    from ancestry import pca
    markers = set(table)
    rows: list[dict] = []
    for sample, truth in sorted(superpop.items()):
        mine = {r: g for r, g in (genotypes.get(sample) or {}).items() if r in markers}
        if not mine:
            continue
        res = pca.estimate_ancestry_heuristic(genotype_table(mine))
        rows.append({"sample": sample, "truth": truth, "available": bool(res.get("available")),
                     "best": res.get("marker_best_affinity"), "ambiguous": bool(res.get("ambiguous")),
                     "margin": res.get("evidence_margin_nats"), "independent": res.get("n_aims_independent"),
                     "call_made": res.get("primary_population") is not None})
    return rows


def summarize_rows(rows: list[dict]) -> dict:
    """How often the engine's best single-population affinity equals the founder's recorded superpopulation."""
    scored = [r for r in rows if r["available"] and r["best"]]
    by_truth: dict[str, dict] = {}
    for sp in SUPERPOPS:
        mine = [r for r in scored if r["truth"] == sp]
        by_truth[sp] = _share(sum(1 for r in mine if r["best"] == sp), len(mine))
    confusion = {sp: dict(Counter(r["best"] for r in scored if r["truth"] == sp)) for sp in SUPERPOPS}
    flag = {}
    for name, keep in (("ambiguous", True), ("not ambiguous", False)):
        mine = [r for r in scored if r["ambiguous"] is keep]
        flag[name] = _share(sum(1 for r in mine if r["best"] == r["truth"]), len(mine))
    margin_bins: dict[str, list[dict]] = defaultdict(list)
    for r in scored:
        if r["margin"] is not None:
            margin_bins[_bin(float(r["margin"]))].append(r)
    by_margin = {b: _share(sum(1 for r in v if r["best"] == r["truth"]), len(v))
                 for b, v in sorted(margin_bins.items(), key=lambda kv: float(kv[0].split()[0]))}
    return {"founders_run": len(rows), "founders_scored": len(scored),
            "any_call_made": sum(1 for r in rows if r["call_made"]),
            "overall": _share(sum(1 for r in scored if r["best"] == r["truth"]), len(scored)),
            "overall_without_AMR": _share(sum(1 for r in scored if r["truth"] != "AMR" and r["best"] == r["truth"]),
                                          sum(1 for r in scored if r["truth"] != "AMR")),
            "by_true_superpopulation": by_truth, "confusion": confusion, "by_ambiguous_flag": flag,
            "by_evidence_margin_nats": by_margin}


def run_fallback(genotypes: dict[str, dict[str, str]], superpop: dict[str, str], table: dict[str, dict]) -> dict:
    """Run the engine's fallback on each founder and compare with the recorded group (see `fallback_rows`, `summarize_rows`)."""
    return summarize_rows(fallback_rows(genotypes, superpop, table))


FLOOR = 0.001            # a frequency measured as zero in several hundred founders is written as this, never as zero


def held_out(genotypes: dict[str, dict[str, str]], superpop: dict[str, str], table: dict[str, dict]) -> dict:
    """Two-fold check: the frequencies are measured on one half of the founders (every other one, in name order) and the fallback is run with them on
    the other half, then the halves swap. Each founder is scored once, with frequencies measured on people who were not scored."""
    from ancestry import pca
    names = sorted(s for s in superpop if s in genotypes)
    halves = [{s: superpop[s] for s in names[i::2]} for i in (0, 1)]
    rows: list[dict] = []
    for test, train in ((halves[0], halves[1]), (halves[1], halves[0])):
        freq = measured_frequencies(genotypes, train, table)
        patched = with_measured_frequencies(table, freq, floor=FLOOR)
        with mock.patch.dict(pca.AIMS_PRIORS, patched):
            rows += fallback_rows(genotypes, test, pca.AIMS_PRIORS)
    return summarize_rows(rows)


def with_measured_frequencies(table: dict[str, dict], measured: dict, *, floor: float = 0.0) -> dict[str, dict]:
    """The fallback's table with each superpopulation's frequency replaced by the founders' own (where one was measured), never below `floor`."""
    out = {}
    for rsid, info in table.items():
        new = dict(info)
        for sp in SUPERPOPS:
            m = measured[rsid]["by_superpopulation"][sp].get("measured")
            if m is not None:
                new[sp] = max(m, floor)
        out[rsid] = new
    return out


def build_report(genotypes: dict[str, dict[str, str]], superpop: dict[str, str], *, sources: list[str],
                 not_read: dict[str, str]) -> dict:
    from ancestry import pca
    table = priors()
    freq = measured_frequencies(genotypes, superpop, table)
    shipped_run = run_fallback(genotypes, superpop, table)
    with mock.patch.dict(pca.AIMS_PRIORS, with_measured_frequencies(table, freq, floor=FLOOR)):
        measured_run = run_fallback(genotypes, superpop, pca.AIMS_PRIORS)
    held = held_out(genotypes, superpop, table)
    off = [(rsid, sp, row) for rsid, m in freq.items() for sp, row in m["by_superpopulation"].items()
           if sp != "ALL" and row.get("outside_interval")]
    return {"what": "the ancestry fallback panel, measured on public 1000 Genomes founders; a match rate is not the accuracy of "
                    "any result a person sees, because the engine shows no ancestry call from this panel",
            "sources": sources, "founders_counted": sum(1 for s in genotypes if s in superpop),
            "founders_by_superpopulation": dict(Counter(superpop[s] for s in genotypes if s in superpop)),
            "region_files_not_read": not_read, "markers": len(table),
            "independent_markers": pca.N_INDEPENDENT_AIMS,
            "frequencies": freq,
            "frequencies_outside_interval": [{"rsid": r, "superpopulation": sp, "shipped": row["shipped"],
                                              "measured": row["measured"], "interval": [row["low"], row["high"]],
                                              "difference": row["difference"]} for r, sp, row in off],
            "with_shipped_frequencies": shipped_run,
            "with_measured_frequencies": measured_run,
            "held_out": held}


def _pct(r: dict) -> str:
    return "n/a" if not r["n"] else f"{r['k']} of {r['n']} ({100 * r['rate']:.0f}%; {100 * r['low']:.0f}% to {100 * r['high']:.0f}%)"


def render_markdown(report: dict) -> str:
    lines = ["# Ancestry fallback panel, measured on public founders", "",
             f"{report['what'].capitalize()}.", "",
             f"Sources: {'; '.join(report['sources'])}. Founders: {report['founders_counted']} "
             f"({', '.join(f'{k} {v}' for k, v in report['founders_by_superpopulation'].items())}). "
             f"{report['markers']} markers, {report['independent_markers']} independent after the engine's one-per-block rule.", ""]
    if report["region_files_not_read"]:
        lines += ["Region files not read: " + "; ".join(f"{k}: {v}" for k, v in report["region_files_not_read"].items()), ""]
    lines += ["## The shipped frequencies against the founders'", "",
              "Effect-allele frequency. A shipped value outside the founders' 95% interval is marked with `!`.", "",
              "| Marker | Gene | Effect allele | " + " | ".join(SUPERPOPS) + " |", "|---|---|---|" + "---|" * len(SUPERPOPS)]
    for rsid, m in report["frequencies"].items():
        cells = []
        for sp in SUPERPOPS:
            row = m["by_superpopulation"][sp]
            if row["measured"] is None:
                cells.append("not read")
                continue
            mark = " !" if row.get("outside_interval") else ""
            cells.append(f"{row['shipped']:g} vs {row['measured']:.3f}{mark}")
        flags = ", ".join(x for x, on in (("palindromic", m["palindromic"]), ("selection", m["selection"])) if on)
        lines.append(f"| {rsid} | {m['gene']}{' (' + flags + ')' if flags else ''} | {m['effect_allele']} | " + " | ".join(cells) + " |")
    n_off = len(report["frequencies_outside_interval"])
    lines += ["", f"**{n_off} of {report['markers'] * len(SUPERPOPS)}** shipped values lie outside the founders' interval.", ""]
    for key, title in (("with_shipped_frequencies", "What the fallback prefers, with the code's frequencies"),
                       ("with_measured_frequencies", "The same, with the founders' own frequencies (in-sample: an upper bound for this panel)"),
                       ("held_out", "The same, held out: frequencies measured on one half of the founders, scored on the other half (two folds)")):
        r = report[key]
        lines += [f"## {title}", "",
                  f"Founders scored: {r['founders_scored']}. Matches the recorded superpopulation: {_pct(r['overall'])}; "
                  f"without the admixed AMR group: {_pct(r['overall_without_AMR'])}. "
                  f"Founders for whom the engine made an ancestry call: {r['any_call_made']}.", "",
                  "| True group | Match | " + " | ".join(f"said {sp}" for sp in SUPERPOPS) + " |",
                  "|---|---|" + "---|" * len(SUPERPOPS)]
        for sp in SUPERPOPS:
            conf = r["confusion"].get(sp, {})
            lines.append(f"| {sp} | {_pct(r['by_true_superpopulation'][sp])} | " + " | ".join(str(conf.get(c, 0)) for c in SUPERPOPS) + " |")
        lines += ["", "| The engine's own flag or margin | Matches |", "|---|---|"]
        for k, v in r["by_ambiguous_flag"].items():
            lines.append(f"| {k} | {_pct(v)} |")
        for k, v in r["by_evidence_margin_nats"].items():
            lines.append(f"| margin {k} nats | {_pct(v)} |")
        lines.append("")
    lines += ["## How to read this", "",
              "- A match is the engine's best single-population affinity equaling the founder's recorded superpopulation. The engine shows no ancestry call from "
              "this panel, so this is what the best match would be if it were shown, not the accuracy of anything on a report.",
              "- The AMR group is recently admixed, so a different answer for one of them is often true of their ancestors.",
              "- The measured-frequency run is in-sample, so it is an upper bound for twelve markers; the held-out run measures the frequencies on one half of the founders and "
              "scores the other half, so it is the honest estimate for a table measured this way. The gap between the code's own numbers and these is what the typed numbers cost.",
              "- Founders are people in a public sequencing project, not a sample of any population.", ""]
    return "\n".join(lines)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pedigree", type=Path, required=True)
    ap.add_argument("--regions", type=Path, required=True)
    ap.add_argument("--samples-from", type=Path, required=True, help="a VCF whose header names the region files' sample columns")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    import pysam
    names = list(pysam.VariantFile(str(args.samples_from)).header.samples)
    genotypes, not_read = read_region_files(args.regions, names)
    superpop = founders(args.pedigree)
    report = build_report(genotypes, superpop, sources=[f"per-locus region files ({len(list(args.regions.glob('rs*.tsv')))} positions, "
                                                        f"{len(names)} samples) of the 1000 Genomes high-coverage panel"],
                          not_read=not_read)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / OUTPUT_NAMES[0]).write_text(json.dumps(report, indent=1) + "\n")
    (args.out / OUTPUT_NAMES[1]).write_text(render_markdown(report))
    print(f"{report['founders_counted']} founders; wrote {', '.join(OUTPUT_NAMES)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())


from core import release_notice as _rn  # noqa: E402  (public release: every Markdown page carries the notice)
_render_markdown_body = render_markdown


def render_markdown(*args, **kwargs) -> str:  # noqa: F811
    return _rn.apply("docs/evidence/page.md", _render_markdown_body(*args, **kwargs))
