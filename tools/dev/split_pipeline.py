# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One-off codemod (restructure Phase 3a): split `pipeline.run_pipeline` into ordered stage functions.

Layer: outside the product (developer tooling). Kept in the repository so the split can be audited and reproduced.
Historical: it ran on the single-file `pipeline.py`, which Phase 3b replaced with the `pipeline/` package
(`tools/dev/package_pipeline.py`); it no longer applies to the current code.

Each stage function receives the body of `run_pipeline` between two seams, copied verbatim (same indentation, same
statements). Data that one stage produces and a later stage reads travels through a `RunContext`: a stage loads the
names it needs at the top and saves the names later stages need at the bottom. A name is loaded only if an earlier
stage saved it, so reading a name that was never assigned still raises the same `UnboundLocalError` as before.

    python -m tools.dev.split_pipeline --check    report stages, sizes, inputs and outputs; change nothing
    python -m tools.dev.split_pipeline --write    rewrite pipeline.py in place
"""
from __future__ import annotations

import argparse
import ast
import symtable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGET = ROOT / "pipeline.py"

# (function name suffix, first line of the stage in pipeline.py at the split commit, what the stage does)
STAGES = [
    ("setup", 0, "privacy classification, local-model check, retry mode and argument validation"),
    ("intake", 831, "load the genome, detect the build, apply the region mask"),
    ("reads", 982, "attach BAM/CRAM; CYP2D6 and HLA from the reads"),
    ("vcf", 1106, "VCF enrichment and profiling; sequence evidence"),
    ("compare_impute", 1172, "second-genome comparison; optional imputation"),
    ("tier1", 1248, "tier-1 lookup, APOE, Y-DNA and mtDNA haplogroups"),
    ("risk", 1279, "carrier screen, polygenic scores, PGS Catalog panels, reconciliation"),
    ("ancestry", 1451, "ancestry estimation"),
    ("pgx", 1477, "medication review"),
    ("wellness", 1490, "wellness predictions, HLA imputation, runs of homozygosity, local ancestry, PheWAS, "
                       "Mendelian randomization, longevity, quantitative PGx, reproductive simulator, bloodwork, "
                       "exercise, nutrition"),
    ("panels", 1717, "metals, detox, urologic, gut, deep ancestry, blood type, neurochemistry, addiction, traits, "
                     "environment"),
    ("clinical", 1864, "ClinVar clinical variants; gene detection"),
    ("supplements_novel", 1922, "supplement stack; novel-variant predictors"),
    ("family", 2039, "family planning, reproductive risk costs, immunogenetics"),
    ("annotations", 2087, "ancestral story, PharmGKB annotations, top-drugs screen"),
    ("separate_arms", 2175, "separate-arm valuation (reproductive and other non-personal arms)"),
    ("health_economics", 2386, "per-finding health economics"),
    ("synthesis", 2434, "stated drug intake; holistic cross-panel synthesis; module context"),
    ("interpretation", 2649, "local-model interpretation, life-stage playbook, per-finding verdicts, personal "
                             "economics, keratoconus, allergy"),
    ("render", 2825, "the main HTML report"),
    ("consistency", 2970, "report consistency checks, canonical economics headline, PDF"),
    ("documents", 3118, "carrier report, emergency card, narrative report"),
    ("pages", 3261, "supplements, exercise, nutrition and bloodwork pages"),
    ("economic_outputs", 3312, "findings-first economics and the economic-impact analysis"),
    ("dashboard", 3517, "master dashboard, longevity plan, FHIR export, compare"),
    ("summary", 3612, "console summary; optional chat; exit code"),
]

CONTEXT_CLASS = '''

class RunContext:
    """Values one pipeline stage produces and a later stage reads (see `run_pipeline`).

    A stage loads a name only if an earlier stage saved it, so a stage that reads a name no earlier stage assigned
    still fails with the same `UnboundLocalError` the single-function pipeline raised.
    """

    def __init__(self, args):
        self.args = args

    def __contains__(self, name):
        return name in self.__dict__

    def save(self, scope, names):
        for name in names:
            if name in scope:
                setattr(self, name, scope[name])
'''


def function_locals(source: str) -> set[str]:
    table = symtable.symtable(source, str(TARGET), "exec")
    fn = next(c for c in table.get_children() if c.get_name() == "run_pipeline")
    return {s.get_name() for s in fn.get_symbols() if s.is_local()}


def names_used(nodes, locals_: set[str]) -> tuple[set[str], set[str]]:
    """Function-scope names a segment reads and writes.

    Not counted: exception-handler names (Python deletes them at the end of the handler, so they cannot carry a
    value to a later stage) and names bound by a comprehension (they never leave the comprehension).
    """
    reads, writes = set(), set()

    def visit(node, hidden):
        if isinstance(node, (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)):
            bound = {n.id for g in node.generators for n in ast.walk(g.target) if isinstance(n, ast.Name)}
            for child in ast.iter_child_nodes(node):
                visit(child, hidden | bound)
            return
        if isinstance(node, ast.ExceptHandler):
            for child in ast.iter_child_nodes(node):
                visit(child, hidden | ({node.name} if node.name else set()))
            return
        if isinstance(node, ast.Name) and node.id in locals_ and node.id not in hidden:
            (reads if isinstance(node.ctx, ast.Load) else writes).add(node.id)
        elif isinstance(node, ast.AugAssign) and isinstance(node.target, ast.Name) and node.target.id in locals_:
            reads.add(node.target.id)
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            for a in node.names:
                bound = (a.asname or a.name).split(".", 1)[0]
                if bound in locals_:
                    writes.add(bound)
        for child in ast.iter_child_nodes(node):
            visit(child, hidden)

    for top in nodes:
        visit(top, set())
    return reads, writes


def plan(source: str):
    tree = ast.parse(source)
    fn = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "run_pipeline")
    body = list(fn.body)
    doc = body.pop(0) if ast.get_docstring(fn) else None
    locals_ = function_locals(source)
    groups, starts = [], [s for _, s, _ in STAGES[1:]]
    idx = 0
    for k, (name, _, desc) in enumerate(STAGES):
        stop = starts[k] if k < len(starts) else float("inf")
        chunk = []
        while idx < len(body) and body[idx].lineno < stop:
            chunk.append(body[idx]); idx += 1
        if not chunk:
            raise SystemExit(f"stage {name} is empty: check the seam lines")
        groups.append((name, desc, chunk))
    rw = [names_used(chunk, locals_) for _, _, chunk in groups]
    out = []
    for k, (name, desc, chunk) in enumerate(groups):
        reads, writes = rw[k]
        earlier = {"args"}.union(*(w for _, w in rw[:k]))
        later = set().union(*(r for r, _ in rw[k + 1:]))
        inputs = sorted((reads | writes) & earlier - {"args"})  # load anything an earlier stage may have set
        needs_args = "args" in reads or "args" in writes
        outputs = sorted(writes & later)
        out.append((name, desc, chunk, inputs, outputs, needs_args))
    return fn, doc, out


def render(source: str) -> str:
    lines = source.splitlines(keepends=True)
    fn, doc, stages = plan(source)
    first_body_line = (doc.end_lineno if doc else fn.lineno)  # 1-based last line before the body
    pieces, prev_end = [], first_body_line
    n = len(stages)
    for k, (name, desc, chunk, inputs, outputs, needs_args) in enumerate(stages, 1):
        seg = "".join(lines[prev_end:chunk[-1].end_lineno])
        prev_end = chunk[-1].end_lineno
        reads = ", ".join(inputs) or "nothing from earlier stages"
        writes = ", ".join(outputs) or "nothing later stages read"
        head = [f"def _stage_{name}(ctx: RunContext):\n",
                f'    """Stage {k} of {n}: {desc}.\n\n',
                f"    Reads: {reads}.\n",
                f'    Writes: {writes}.\n    """\n']
        if needs_args:
            head.append("    args = ctx.args\n")
        head += [f'    if "{v}" in ctx:\n        {v} = ctx.{v}\n' for v in inputs]
        tail = []
        if outputs:
            tail.append("    ctx.save(locals(), (" + ", ".join(f'"{v}"' for v in outputs) + ",))\n")
        pieces.append("".join(head) + seg + "".join(tail) + "\n\n")
    stage_list = "".join(f"    _stage_{name},\n" for name, *_ in stages)
    doc_text = ('    """Run the whole analysis for parsed command-line arguments; return the exit code.\n\n'
                "    The run is the ordered list of stage functions in `_STAGES` (see ARCHITECTURE.md). Each stage reads\n"
                "    what earlier stages produced from a `RunContext` and saves what later stages need; its docstring lists\n"
                "    both. A stage returns an exit code only to stop the run early.\n"
                '    """\n')
    orchestrator = (f"def run_pipeline(args: argparse.Namespace) -> int:\n{doc_text}"
                    "    ctx = RunContext(args)\n"
                    "    for stage in _STAGES:\n"
                    "        exit_code = stage(ctx)\n"
                    "        if exit_code is not None:\n"
                    "            return exit_code\n"
                    "    return 0\n")
    prefix = "".join(lines[:fn.lineno - 1])
    suffix = "".join(lines[fn.end_lineno:])
    return (prefix.rstrip("\n") + "\n" + CONTEXT_CLASS + "\n\n" + "".join(pieces)
            + "# The run, in order. Each stage is a function above; see ARCHITECTURE.md for what each one does.\n"
            + "_STAGES = (\n" + stage_list + ")\n\n\n" + orchestrator + suffix)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    source = TARGET.read_text(encoding="utf-8")
    _, _, stages = plan(source)
    for name, _, chunk, inputs, outputs, _ in stages:
        size = chunk[-1].end_lineno - chunk[0].lineno + 1
        print(f"{name:18s} lines {chunk[0].lineno:>5}-{chunk[-1].end_lineno:<5} ({size:>3})  in {len(inputs):>2}  out {len(outputs):>2}")
    if args.write:
        new = render(source)
        compile(new, str(TARGET), "exec")
        TARGET.write_text(new, encoding="utf-8")
        print(f"rewrote {TARGET.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
