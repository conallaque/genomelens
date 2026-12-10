# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 1 of 29: privacy classification, local-model check, retry mode and argument validation.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    Path, SCRIPT_DIR, _emit, log, retry_failed_categories, sys,
)
from pipeline.context import RunContext


def private_roots_for(output_path: Path) -> tuple[Path, ...]:
    """The folders this run may write personal artifacts into without git vouching for them: the report's own folder, the private run
    folders, the imputation cache, and the data home when the operator named one with `GENOMELENS_HOME` (ledger E-792). A run with
    the model on keeps `failed_categories.json` in that home, which is outside any checkout, so without it every such run ended at
    stage 22 with `EmissionDenied`. A checkout (no variable) gets no wider boundary: git still vouches for what it ignores there."""
    from core import paths
    from core.imputation import CACHE_DIR
    from core.personal_run import DEFAULT_RUN_ROOT
    roots = [Path(output_path).parent, DEFAULT_RUN_ROOT, CACHE_DIR]
    named = paths.explicit_home()
    if named is not None:
        roots.append(named)
    return tuple(roots)


def run(ctx: RunContext):
    """Stage 1 of 29: privacy classification, local-model check, retry mode and argument validation.

    Reads: nothing from earlier stages.
    Writes: output_path.
    """
    args = ctx.args
    # A guarded import that failed leaves its names as None and its sections out of the report; say so first.
    from pipeline.modules import IMPORT_FAILURES
    for _mod, _err in sorted(IMPORT_FAILURES.items()):
        log(f"WARNING: {_mod} did not import ({_err}); the sections that need it are left out of this run")
    # ── Privacy classification, established once, before anything is
    # read or written. It sits HERE and not lower down for two reasons.
    # The `--compare-genome` block writes a second person's kinship data
    # roughly 300 lines below, and the earlier establishment site was
    # below that write. And `--retry-failed` exits from this function
    # before the rest of the body runs while still writing two
    # artifacts, so an establishment further down would leave that path
    # ungoverned.
    #
    # Not wrapped in a try. An establishment that can fail silently is
    # the defect this replaces: every writer downstream refuses to emit
    # when no classification exists, so a swallowed failure here would
    # halt the run anyway, several hundred lines later and with a
    # misleading message.
    _out_for_roots = (Path(args.output) if getattr(args, "output", None)
                      else SCRIPT_DIR / "report.html")
    _emit.establish(
        established_by="pipeline.run_pipeline",
        private_roots=private_roots_for(_out_for_roots))

    # ── Local-model preflight (2026-10-04): the Ollama daemon and the model, verified BEFORE any input is parsed and before any batch is
    # built. Any model the daemon reports as installed on this machine passes; a cloud model, a local alias of one, a missing model or a
    # daemon that is not answering stops the run here with one error that says what to do. The per-call gate in analyze.call_ollama stays
    # behind this; this is where an operator finds out and that is where a send is prevented. A --no-ai run uses no model and needs none.
    if args.retry_failed or not getattr(args, "no_ai", False):
        from core import local_model_gate as _lmg
        try:
            _lm = _lmg.preflight(args.model)
        except _lmg.NonLocalInference as _e:
            log(f"ERROR: {_e}")
            return 2
        log(f"  Local model verified on the local Ollama daemon: {_lm['model']} "
            f"({_lm.get('parameter_size') or 'size not reported'}, {_lm['size'] / 1e9:.1f} GB)")

    # ── --retry-failed: shortcut path that only re-runs the AI for previously
    # failed categories and patches them into the existing report.html.
    if args.retry_failed:
        log("=" * 60)
        log("DNA Analysis Tool — Retry Failed Categories")
        log("=" * 60)
        override = Path(args.output) if args.output else None
        sys.exit(retry_failed_categories(model=args.model, override_report=override))

    if not args.dna_file:
        log("ERROR: dna_file is required unless --retry-failed is used.")
        return 2

    output_path = (
        Path(args.output) if args.output else SCRIPT_DIR / "report.html"
    )

    # THE FILE THE USER SUPPLIED, kept for provenance (2026-10-21): a multi-sample VCF is analyzed through a one-sample copy
    # (below), and that copy is not what the report's file label, file hash and payload metadata should name
    args.original_dna_file = args.dna_file

    # ── VCF preflight: one person's genotypes, or an explicit refusal ──────
    from core import genome_input as _gi_pre
    from core import vcf_preflight as _pre
    try:
        if _gi_pre.looks_like_vcf(args.dna_file):
            _shape = _pre.check(args.dna_file, getattr(args, "sample", None))
            if _shape.n_samples > 1:
                _view_dir = output_path.parent / ".single_sample_view"
                args.dna_file = _pre.single_sample_view(
                    args.dna_file, args.sample, str(_view_dir))
                log(f"  Multi-sample VCF: analyzing sample {args.sample!r} only "
                    f"(one-sample copy in the output directory)")
    except _pre.VcfPreflightError as _e:
        log(f"ERROR: {_e}")
        return 2

    log("=" * 60)
    ctx.save(locals(), ("output_path",))
