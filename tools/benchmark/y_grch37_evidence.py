# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The evidence behind the GRCh37 Y lift (D8d, 2026-11-25): what the committed tables say about themselves, and the page `docs/evidence/Y-GRCH37-LIFT.md` rendered from `Y-GRCH37-LIFT.json`.

Layer: outside the product (benchmark tooling). The JSON holds two kinds of fact. Some can be recomputed from the committed files and are, by `lift_facts()`: the lift's counts and hashes, the round trip against the
hand-written backbone coordinates, the reference-base exceptions. The rest are RUN RESULTS on public genomes (the 18 public 1000 Genomes men, and the PGP genomes of the change audit) that this repository cannot
re-run without those files; they are recorded as they came out, with the tree they came from. `tests/unit/test_y_grch37_evidence.py` ties the first kind to the files and the page to the JSON.

    python -m tools.benchmark.y_grch37_evidence --check     exit 1 if the page is not the rendering of the JSON or the JSON's recomputable facts are stale
    python -m tools.benchmark.y_grch37_evidence --write     write the page from the JSON
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
JSON_PATH = ROOT / "docs" / "evidence" / "Y-GRCH37-LIFT.json"
MD_PATH = ROOT / "docs" / "evidence" / "Y-GRCH37-LIFT.md"
LIFT_FILE = ROOT / "data" / "y_positions_grch37.tsv"
_COUNT_NAMES = ("positions", "unmapped", "other_contig_or_strand", "ambiguous", "collision", "neither_allele", "no_base", "lifted")


def _header_counts(path: Path) -> dict[str, int]:
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("# positions "):
            return {name: int(n.replace(",", "")) for name, n in re.findall(r"([a-z_]+) ([\d,]+)", line.rstrip(".")) if name in _COUNT_NAMES}
        if not line.startswith("#"):
            break
    raise ValueError(f"{path.name}: no line of counts in the header")


def _header_sha(path: Path, label: str) -> str:
    text = "\n".join(ln for ln in path.read_text(encoding="utf-8").splitlines() if ln.startswith("#"))
    m = re.search(label + r"[^#]*?SHA-256( of the upper-case chrY)? ([0-9a-f]{64})", text)
    if not m:
        raise ValueError(f"{path.name}: no SHA-256 for {label}")
    return m.group(2)


def lift_facts() -> dict:
    """What the committed GRCh37 tables say about themselves, recomputed from the files."""
    from core import y_coordinates, y_phylogeny, y_reference
    lift = y_phylogeny.grch37_lift()
    coords = sorted(y_coordinates._by_marker().values(), key=lambda r: r.grch38_pos)
    backbone = [{"marker": r.marker, "grch38": r.grch38_pos, "lifted": lift.get(r.grch38_pos), "hand_written_grch37": r.grch37_pos} for r in coords if r.grch38_pos in lift]
    at = {}
    for hg, marker, pos, a, d in y_phylogeny.position_rows():
        at.setdefault(int(pos), []).append((hg, marker, a, d))
    chain_rows = [r for r in coords if r.lift_source.startswith("UCSC")]
    named = [{"marker": r.marker, "table_marker": m, "clade": hg} for r in chain_rows for hg, m, a, d in at.get(r.grch38_pos, []) if (hg, a, d) == (r.haplogroup, r.ancestral, r.derived)]
    inverse = {v: k for k, v in lift.items()}
    p38, p37 = y_reference.positions("grch38"), y_reference.positions("grch37")
    differ = sum(1 for q, yp in p37.items() if q in inverse and inverse[q] in p38 and p38[inverse[q]].ref != yp.ref)
    return {
        "chain_sha256": _header_sha(LIFT_FILE, "Chain"),
        "sequence_sha256": _header_sha(LIFT_FILE, "Sequence"),
        "header_counts": _header_counts(LIFT_FILE),
        "rows": len(lift),
        "round_trip": {"markers": len(backbone), "agree": sum(1 for b in backbone if b["lifted"] == b["hand_written_grch37"]), "rows": backbone},
        "backbone_coordinates": {"rows": len(coords), "ensembl_rows": len(coords) - len(chain_rows), "chain_rows": len(chain_rows), "chain_rows_the_table_also_names": named},
        "reference_bases": {"grch38_positions": len(p38), "grch37_positions": len(p37), "grch38_exceptions": len(y_reference.exceptions("grch38")),
                            "grch37_exceptions": len(y_reference.exceptions("grch37")), "positions_where_the_two_references_differ": differ},
    }


def _backbone_section(e: dict) -> list[str]:
    """The D8e section: the backbone's markers that had no GRCh38 address, what was done and what it did to the men's GRCh38 calls."""
    bc, d8e = e["lift"]["backbone_coordinates"], e["d8e"]
    named = ", ".join(f"{n['marker']} and {n['table_marker']} at {n['clade']}" for n in bc["chain_rows_the_table_also_names"])
    out = ["## The backbone on GRCh38 (D8e)", "", d8e["text"], "",
           f"The coordinates file holds {bc['rows']} rows: {bc['ensembl_rows']} lifted through Ensembl's endpoint (2026-09-12) and {bc['chain_rows']} made from the chain read the other way. "
           f"Where the published table independently names a lifted position, it is in the same clade with the same alleles: {len(bc['chain_rows_the_table_also_names'])} of {len(bc['chain_rows_the_table_also_names'])} ({named}).", ""]
    if d8e["changed"]:
        out += ["| Man | GRCh37 call | GRCh38 call before | GRCh38 call after | Moved by |", "|---|---|---|---|---|"]
        out += [f"| {c['sample']} | {c['grch37']} | {c['before']} | {c['after']} | {c.get('by', 'D8e')} |" for c in d8e["changed"]] + [""]
    if d8e["backbone_check"]:
        out += ["Every node of the hand-written backbone, read on each man's GRCh38 gVCF, that reads ancestral or in conflict although the node is on the man's own path (his GRCh37 call) is listed here. A marker that defines a clade is derived in every man of it, so a node that reads "
                f"ancestral for a man of its clade has a marker that does not define it ({d8e.get('backbone_check_status', 'E-258, open')}):", "",
                "| Node | Man | His GRCh37 call | The node reads | Markers (reference-block or explicit call; – ancestral, ✓ derived) |", "|---|---|---|---|---|"]
        out += [f"| {b['node']} | {b['sample']} | {b['grch37_terminal']} | {b['reads']} | {', '.join(b['evidence'])} |" for b in d8e["backbone_check"]] + [""]
    if d8e.get("backbone_check_after") is not None:
        out += [d8e["backbone_check_after"], ""]
    return out


def render_markdown(e: dict) -> str:
    from tools.benchmark import validate_y_grch37 as V
    lf, men, pgp = e["lift"], e["men"], e["pgp"]
    c, rb, rt = lf["header_counts"], lf["reference_bases"], lf["round_trip"]
    out = [f"# The Y table on GRCh37: the lift, and what it does to a call ({e['lane']}, {e['date']})", "", e["summary"], "",
           "## The lift", "",
           f"Each of the table's {c['positions']:,} GRCh38 positions is lifted through the UCSC `hg38ToHg19` chain (SHA-256 `{lf['chain_sha256']}`) and kept only where the hg19 base is an allele of a marker at the position "
           f"(hg19 `chrY.fa.gz`, SHA-256 of the upper-case sequence `{lf['sequence_sha256']}`). **{c['lifted']:,} lift**; {c['unmapped']} is in no block of the chain, {c['neither_allele']} carry a base that is neither allele "
           f"(dropped, not guessed), and {c['other_contig_or_strand'] + c['ambiguous'] + c['collision'] + c['no_base']} fall to the other rules (other contig or strand, ambiguous, two positions to one, no base).", "",
           f"Round trip: the hand-written backbone has {rt['markers']} markers whose coordinate in each build is also a table position. The lift of that position equals their GRCh37 coordinate in **{rt['agree']} of {rt['markers']}**.", "",
           f"Reference bases: the table's rule is the ancestral allele of the first row at a position, except where a sidecar lists it. GRCh38 lists {rb['grch38_exceptions']} of {rb['grch38_positions']:,} positions; GRCh37 lists "
           f"{rb['grch37_exceptions']} of {rb['grch37_positions']:,} (all donor line). The two references carry a different base at {rb['positions_where_the_two_references_differ']} positions the two share. "
           "The positions offered are the table's and the backbone's own coordinates (D8e).", "", *_backbone_section(e),
           "## 18 public men, both builds", "", men["method"], "", V.render_markdown(men["rows"]),
           "## The PGP genomes of the change audit", "", pgp["method"], "",
           "| Genome | chrX sex call | v1.11 | main before D8d | D8d without the floor | D8d | Table positions read (floor 500 over 10 megabases) |", "|---|---|---|---|---|---|---|"]
    for g in pgp["genomes"]:
        def cell(x):
            if not x:
                return "-"
            tail = f" ({x['confirmed']} of {x['on_path']}, {x['confidence']})" if x.get("confirmed") else f" ({x['status']})"
            return f"{x['terminal']}{tail}"
        f = g["floor"]
        sx = g["sex"]
        out.append(f"| {g['genome']} | {sx['call']} ({sx['heterozygous_fraction']:.2f}) | {cell(g.get('v1_11'))} | {cell(g.get('main'))} | {cell(g.get('d8d_without_floor'))} | {cell(g.get('d8d'))} | "
                   f"{f['frame_positions']} over {f['frame_megabases']} ({'cleared' if f['cleared'] else 'withheld'}); the file's own readable calls {f['vcf_positions']} over {f['vcf_megabases']} |")
    out += ["", pgp["women"], "", "## What this does not show", ""] + [f"* {s}" for s in e["limits"]]
    return "\n".join(out) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    e = json.loads(JSON_PATH.read_text(encoding="utf-8"))
    if args.write:
        MD_PATH.write_text(render_markdown(e), encoding="utf-8")
        print("wrote", MD_PATH)
        return 0
    bad = []
    if e["lift"] != lift_facts():
        bad.append("the JSON's lift facts differ from the committed tables")
    if not MD_PATH.exists() or MD_PATH.read_text(encoding="utf-8") != render_markdown(e):
        bad.append("the page is not the rendering of the JSON")
    for b in bad:
        print(b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())


from core import release_notice as _rn  # noqa: E402  (public release: every Markdown page carries the notice)
_render_markdown_body = render_markdown


def render_markdown(*args, **kwargs) -> str:  # noqa: F811
    return _rn.apply("docs/evidence/page.md", _render_markdown_body(*args, **kwargs))
