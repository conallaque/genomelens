# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Coverage panel for the monetization inventory. SYNTHETIC GENOMES ONLY.

    python -m tools.monetization_panel build OUTDIR
    python -m tools.monetization_panel run OUTDIR --repo WORKTREE
    python -m tools.monetization_panel count OUTDIR [--json]

Each panel genome is the plus-strand registry sample (every curated registry
variant heterozygous, as `scripts/make_econ_sample.py` emits it) plus a few
real ClinVar pathogenic SNVs at their real GRCh37 coordinates, grouped so each
genome's findings stay clinically coherent (organ systems, one sex, one age).
No genome here is a person; several carry combinations far rarer than any
real individual, which is acceptable because the panel counts PATHWAYS, not
people. Its figures are never quoted as a person's value.

`run` executes the full pipeline from a separate worktree so the repository
root stays clean, and checks every tier-1 output's input hash. `count`
classifies every economic row in each run (modeled total and the per-finding
"reported without a dollar figure" block) with `econ.monetization_state`.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.monetization_panel` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.monetization_panel"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "monetization_panel", _sys.modules[__name__])

import argparse
import hashlib
import html
import json
import pathlib
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

#: (chrom, pos, ref, alt, gene, genotype) -- ClinVar P/LP, >=2 stars, GRCh37,
#: taken from the distilled table on 2026-09-26 (ClinVar 2026-09-24).
CLINVAR = {
    "PALB2": ("16", 23614792, "G", "T"), "MSH2": ("2", 47630358, "C", "T"),
    "MLH1": ("3", 37035039, "A", "G"), "MSH6": ("2", 48018231, "G", "A"),
    "PMS2": ("7", 6017260, "G", "A"), "BRCA2": ("13", 32890600, "G", "A"),
    "ATM": ("11", 108098353, "T", "C"), "CHEK2": ("22", 29083962, "G", "A"),
    "RAD51C": ("17", 56770101, "C", "T"), "BRIP1": ("17", 59763196, "C", "A"),
    "CDH1": ("16", 68771319, "A", "G"), "APC": ("5", 112102108, "G", "A"),
    "TP53": ("17", 7573987, "G", "T"), "MUTYH": ("1", 45795111, "T", "A"),
    "MYBPC3": ("11", 47364248, "C", "T"), "MYH7": ("14", 23884860, "C", "T"),
    "KCNQ1": ("11", 2593319, "G", "A"), "KCNH2": ("7", 150644102, "G", "A"),
    "SCN5A": ("3", 38592479, "T", "C"), "LMNA": ("1", 156084711, "T", "A"),
    "PKP2": ("12", 32945662, "A", "T"), "TTR": ("18", 29172877, "T", "C"),
    "RYR1": ("19", 38931442, "T", "C"), "CACNA1S": ("1", 201016293, "G", "A"),
    "DPYD": ("1", 97770839, "G", "A"), "PCSK9": ("1", 55509689, "T", "A"),
    "APOB": ("2", 21228410, "G", "T"), "CFTR": ("7", 117149177, "G", "A"),
    "MEFV": ("16", 3293205, "C", "T"), "HEXA": ("15", 72636465, "G", "A"),
    "GAA": ("17", 78078341, "T", "G"), "RET": ("10", 43596062, "C", "T"),
    "VHL": ("3", 10183722, "G", "C"), "PTEN": ("10", 89624227, "A", "G"),
    "STK11": ("19", 1206931, "C", "T"),
}

#: name -> (extra genes, CLI args). Registry sample underneath every one.
PANEL = {
    "f35_breast_lynch_repro": (("PALB2", "MSH2", "CFTR", "MEFV", "HEXA"),
                               "--age 35 --sex female"),
    "m45_cardiac_mh": (("MYBPC3", "KCNQ1", "RYR1", "TTR", "APC"),
                       "--age 45 --sex male"),
    "f50_cancer_pgx": (("MLH1", "BRCA2", "ATM", "CHEK2", "DPYD", "GAA"),
                       "--age 50 --sex female"),
    "m30_lipid_arrhythmia": (("PCSK9", "LMNA", "SCN5A", "MUTYH", "APOB"),
                             "--age 30 --sex male"),
    "f60_rare_cancer": (("PMS2", "MSH6", "RAD51C", "BRIP1", "CDH1", "PTEN",
                         "STK11", "VHL", "RET", "TP53"), "--age 60 --sex female"),
    "m55_planned_drugs": (("DPYD", "KCNH2", "PKP2", "MYH7", "CACNA1S"),
                          "--age 55 --sex male --planned-drugs "
                          "clopidogrel,warfarin,fluorouracil,sevoflurane"),
    "f40_no_age_sex": (("PALB2", "BRCA2"), ""),
}


def build(out: pathlib.Path) -> None:
    sys.path.insert(0, str(ROOT / "scripts"))
    import make_econ_sample as mes
    out.mkdir(parents=True, exist_ok=True)
    base = mes._registry_rows()
    for name, (genes, _args) in PANEL.items():
        p = out / f"{name}.vcf"
        with p.open("w") as w:
            w.write("##fileformat=VCFv4.2\n##source=GenomeLens-synthetic-panel\n"
                    "##reference=GRCh37\n")
            for c, ln in mes.GRCH37_CONTIGS + [("5", 180915260), ("8", 146364022),
                                                ("9", 141213431), ("15", 102531392),
                                                ("16", 90354753), ("18", 78077248),
                                                ("21", 48129895), ("4", 191154276),
                                                ("X", 155270560)]:
                w.write(f"##contig=<ID={c},length={ln}>\n")
            w.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            w.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
            rows = [(c, pos, rs, ref, alt, "0/1") for c, pos, ref, alt, rs in base]
            rows += [(c, pos, rs, ref, alt, "0/1") for c, pos, ref, alt, rs in mes.PGX_VARIANTS]
            rows += [(*CLINVAR[g][:2], ".", *CLINVAR[g][2:], "0/1") for g in genes]
            order = {str(i): i for i in range(1, 23)} | {"X": 23, "Y": 24}
            for c, pos, rs, ref, alt, gt in sorted(rows, key=lambda r: (order[r[0]], r[1])):
                w.write(f"{c}\t{pos}\t{rs}\t{ref}\t{alt}\t100\tPASS\t.\tGT\t{gt}\n")
        subprocess.run(["bgzip", "-f", str(p)], check=True)
    print(f"built {len(PANEL)} panel genomes in {out}")


def run(out: pathlib.Path, repo: pathlib.Path) -> None:
    for name, (_g, args) in PANEL.items():
        vcf = out / f"{name}.vcf.gz"
        dest = out / "runs" / name
        dest.mkdir(parents=True, exist_ok=True)
        t1 = repo / "tier1_results.json"
        t1.unlink(missing_ok=True)
        cmd = [sys.executable, "analyze.py", str(vcf), "--no-ai", *args.split(),
               "--output", str(dest / "report.html")]
        with (dest / "run.log").open("w") as log:
            rc = subprocess.call(cmd, cwd=repo, stdout=log, stderr=subprocess.STDOUT)
        want = hashlib.sha256(vcf.read_bytes()).hexdigest()[:16]
        state = "no tier1"
        if t1.exists():
            got = json.loads(t1.read_text()).get("file_hash")
            state = "hash ok" if got == want else f"HASH MISMATCH {got}"
            t1.replace(dest / "tier1_results.json")
        print(f"{name}: rc={rc} {state}", flush=True)


_ROW = re.compile(r'<div style="font-weight:600;color:#2b3440">(.*?)</div>\s*<div[^>]*>\s*'
                  r'<strong>Decision:</strong>(.*?)</div>\s*<div[^>]*>(.*?)</div>\s*'
                  r'<div[^>]*>(.*?)</div>', re.S)


def unpriced_rows(econ_html: str) -> list[dict]:
    """The per-finding 'Reported without a dollar figure' rows of one run."""
    i = econ_html.find("Reported without a dollar figure")
    if i < 0:
        return []
    clean = lambda s: " ".join(html.unescape(re.sub(r"<[^>]+>", " ", s)).split())
    return [{"finding": clean(f), "decision": clean(d), "reason": clean(r)}
            for f, d, _c, r in _ROW.findall(econ_html[i:])]


def count(out: pathlib.Path) -> dict:
    from econ.qualification import monetization_state as ms
    per_run = {}
    for name in PANEL:
        d = out / "runs" / name
        pay = d / "economics-payload.json"
        if not pay.exists():
            continue
        doc = json.loads(pay.read_text())
        mt = doc.get("modeled_total") or {}
        eh = (d / "economics.html")
        legacy = (doc["unpriced_findings"] if "unpriced_findings" in doc
                  else unpriced_rows(eh.read_text(errors="ignore"))
                  if eh.exists() else [])
        per_run[name] = ms.inventory(mt, legacy)
    return {"runs": per_run, "panel": ms.merge_inventories(per_run.values())}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=("build", "run", "count"))
    ap.add_argument("out")
    ap.add_argument("--repo", default=str(ROOT))
    ap.add_argument("--json", action="store_true")
    a = ap.parse_args()
    out = pathlib.Path(a.out).expanduser()
    if a.cmd == "build":
        build(out)
    elif a.cmd == "run":
        run(out, pathlib.Path(a.repo).expanduser())
    else:
        res = count(out)
        if a.json:
            print(json.dumps(res, indent=1))
        else:
            from econ.qualification import monetization_state as ms
            print(ms.render_counts(res["panel"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
