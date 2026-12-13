# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 10 of 29: wellness predictions, HLA imputation, runs of homozygosity, local ancestry, PheWAS, Mendelian randomization, longevity, quantitative PGx, reproductive simulator, bloodwork, exercise, nutrition.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import TYPE_CHECKING

from pipeline.common import (
    ArtifactKind, REPORT_VERSION, analyze_exercise, analyze_genetic_age, analyze_hla, analyze_local_ancestry,
    analyze_mr, analyze_nutrition, analyze_phewas, analyze_reproductive, analyze_wellness, bloodwork_meta,
    compare_bloodwork, datetime, detect_roh, emit_json, log, simulate_pgx,
)
from pipeline.context import RunContext

if TYPE_CHECKING:
    from pgx.contracts import HlaResult, PgxResult
    from risk.contracts import PhewasResult, PrsResult
    from wellness.contracts import BloodworkResult


#: The genes whose booked value depends on WHICH variant is carried, so their summary names the carried alleles. Every other gene's summary is what it was.
_CARRIED_RSIDS_GENES = frozenset({"DPYD"})


def _prs_summary(prs_result: PrsResult | None) -> dict:
    """The polygenic part of the saved tier-1 summary: each panel's tier and percentile, and `percentile_normal_curve`, the value the percentile had before the exact
    rank replaced the normal curve (E-103). The normal-curve value is kept beside the exact one so a saved run can say whether the exact rank moved a panel's tier (the batch
    integrator's ask of 2026-11-26). It also carries `percentile_basis`, the engine's own statement of what its percentile is a percentile OF (E-103), which
    `econ.totals.health_economics._prs_findings` reads for each row's label: without it every row said "European-centered normal curve", false since E-103 made the percentile the
    exact rank (E-165, label only: no number moves, because the only readers of the label are wording and the instrument scenario, which looks at the label only for a
    within-ancestry group). It carries `z_score` too (E-165, second half; its own change): `econ.totals.health_economics._prs_findings` reads it to place the score within the
    person's own ancestry group (A19 for the CAD panel, A34 for the other six), which it could never do from the dict this function saved before, so the within-ancestry percentile and
    tier were dead code in a real run. With it, a genome with an OBSERVED ancestry call that names one of the five 1000 Genomes groups gets its economics rows from the within-ancestry
    percentile (and the row's `prs_percentile_basis` says so); a genome without one (the portability default, a suppressed or ambiguous call) gets exactly what it got before.
    `None` for a panel that was not scored."""
    if not prs_result:
        return {}
    return {name: {"tier": p["result"].get("tier"),
                   "percentile": p["result"].get("percentile"),
                   "percentile_normal_curve": p["result"].get("percentile_normal_curve"),
                   "percentile_basis": p["result"].get("percentile_basis"),
                   "z_score": p["result"].get("z_score"),
                   # THE PERCENTILE IS ALREADY WITHIN THE PERSON'S ANCESTRY when the ancestry calibration was applied (X1): `econ.totals.health_economics._prs_findings` then does not place the z in a group's table a second time
                   "calibrated": bool((p["result"].get("calibration") or {}).get("applied"))}
            for name, p in (prs_result.get("panels") or {}).items()}


def _carried_rsids(gene: str, r: dict) -> dict:
    """The rsIDs of the variant alleles a gene call found in this person, as `{"carried_rsids": [...]}`, for a gene in `_CARRIED_RSIDS_GENES` that carries any, else `{}`.

    DPYD is the case: a genotype resting on HapB3 alone books nothing (`econ.pathways.pgx.pgx_pathways.dpyd_value_basis`). The key is absent, not empty, when nothing is
    carried, so a run that carries nothing writes what it wrote before; and it is written for no other gene, so no other gene's summary moves."""
    if gene not in _CARRIED_RSIDS_GENES:
        return {}
    carried = [c["rsid"] for c in (r.get("variant_calls") or []) if (c.get("dosage") or 0) > 0]
    return {"carried_rsids": carried} if carried else {}


#: The keys of the estimate printed beside a call CPIC will not translate (E-455), which the economics needs (E-274).
_TAG_ESTIMATE_KEYS = ("phenotype_code", "estimated_phenotype_code", "estimated_phenotype")


def _tag_estimate(r: dict) -> dict:
    """The phenotype code and the estimate beside it, for a call that carries one (a UGT1A1 *80 carrier), else `{}`.

    E-274 WAS THIS PROJECTION, AGAIN. The economics emits an UNVALUED row for a tag-only call, with its reason, so the
    exclusion can say why it is not priced -- and it decides that from `phenotype_code` and `estimated_phenotype_code`.
    Neither key survived this dict, so on every real genome the economics saw a bare "Indeterminate", emitted nothing,
    and NA12877 and NA12878 carried no UGT1A1 row and no EXCL_UGT1A1_TAG_ONLY, batch after batch. The test that passed
    fed `per_gene` to the economics directly and never crossed this dict. Written only when the call carries an
    estimate, as `_carried_rsids` is, so a run without one writes what it wrote before and no other gene's summary moves."""
    if not r.get("estimated_phenotype_code"):
        return {}
    return {k: r.get(k) for k in _TAG_ESTIMATE_KEYS}


def _pair_estimate(r: dict) -> dict:
    """What the economics needs to label a phenotype that rests on an estimated pair or on sites read as reference: `phenotype_estimated`, and the named pair with its probability when there is one, else `{}`.

    Written only when the call is an estimate, as `_carried_rsids` and `_tag_estimate` are, so a run without one writes what it wrote before and no other gene's summary moves."""
    est = r.get("estimated_pair") or {}
    if not (r.get("phenotype_estimated") or (est.get("pair") and r.get("diplotype_estimated"))):
        return {}
    return {"phenotype_estimated": True, "estimated_pair": est.get("pair"), "estimated_pair_share": est.get("share"),
            "estimate_line": r.get("reference_estimate_line")}


def _pgx_summary(pgx_result: PgxResult | None) -> dict:
    """The PGx part of the saved tier-1 summary, which is also what the economics reads (`findings["pgx_summary"]`).

    A named function so a test can drive the same projection the pipeline does, rather than a copy of it."""
    if not pgx_result:
        return {}
    return {
        g: {"phenotype": r["phenotype"],
            "activity_score": r.get("activity_score"),
            "confidence": r.get("confidence"),
            "confidence_note": r.get("confidence_note"),
            "indeterminate": r.get("indeterminate"),
            "callability_pct": r.get("callability_pct"),
            "callable_variants": r.get("callable_variants"),
            "total_variants": r.get("total_variants"),
            **_carried_rsids(g, r),
            **_tag_estimate(r),
            **_pair_estimate(r)}
        for g, r in (pgx_result.get("per_gene") or {}).items()
    }


def _supplied_direct_hla_typing(path: str | None) -> dict | None:
    """The person's own `--hla-typing` file as a DIRECT typing for `analyze_hla`, or None (2026-11-25, lane B, phase 3).

    The flag was read by the allergy section alone (stage 20, `risk/allergy_genetics.load_typing_inputs`); `analyze_hla` never saw it, so a clinical result such as HLA-B*58:01
    positive reached the allergy page and never the HLA section, the emergency card or the HLA economics row (B*58:01 has no valid tag outside East Asian ancestry, so a direct
    typing is the only way that row is ever reached). A file that says `"method": "direct"` is the same kind of evidence as the T1K typing from the reads, and answers the same
    alleles, present or absent, where it lists both alleles of a locus at the resolution the allele needs. An `imputed` typing is not direct and is left to the allergy section,
    which labels it. A file that cannot be used is dropped here without a word: stage 20 reports why, once.
    """
    if not path:
        return None
    from risk.allergy_genetics import load_typing_inputs
    typing, _cn, _problems = load_typing_inputs(path, None)
    return typing if typing and str(typing.get("method", "")).lower() == "direct" else None


def _bloodwork_declaration_notes(bw) -> list[str]:
    """What a labs file's declarations did that the run says aloud (E-951): one line for each top-level key that changed nothing (a key starting with an underscore that nothing reads, or a
    declaration in a form not read), and one for a file declared synthetic as a whole. Empty for a file with neither, so a run whose labs say nothing about their origin writes the log it always wrote."""
    lines = [f"  WARNING: the bloodwork file has {entry}, which this program does not read; it changed nothing" for entry in (bw.diagnostics.get("unread_keys") or ())]
    if bw.diagnostics.get("whole_file_declaration"):
        lines.append(f"  The bloodwork file is declared synthetic as a whole ({bw.diagnostics['whole_file_declaration']}): none of its values is read as measured")
    return lines


def _bloodwork_declaration_result(bw) -> dict:
    """The same two facts for the saved result, which the report's "What this report read" table prints: `unread_keys` and `declared_synthetic`, each present only when there is something to say."""
    return {**({"unread_keys": list(bw.diagnostics["unread_keys"])} if bw.diagnostics.get("unread_keys") else {}),
            **({"declared_synthetic": bw.diagnostics["whole_file_declaration"]} if bw.diagnostics.get("whole_file_declaration") else {})}


def _sequence_roh(args, build, snps_df, log):
    """A SEQUENCE CALLSET'S ROH (RC7 R-10, 2026-12-02; risk/roh_hmm.py): its genotypes at the marker backbone, from its records, its
    reference blocks or (variants-only) its callable-regions mask, read by the pinned bcftools roh. The array detector refused every
    such input. None for an array or a file this path does not read, which the array detector then answers."""
    try:
        from core import assay as _assay
        from core import genome_input as _gi
        if _assay.assay_of(snps_df) != _assay.WGS or not _gi.looks_like_vcf(args.dna_file):
            return None
        from core.callable_regions import active_mask
        from risk.roh_hmm import detect_roh_hmm
        return detect_roh_hmm(args.dna_file, build, mask=active_mask())
    except Exception as e:
        log(f"  WARNING: ROH from the callset's markers failed ({type(e).__name__}: {e}); the array scan answers")
        return None


def run(ctx: RunContext):
    """Stage 10 of 29: wellness predictions, HLA imputation, runs of homozygosity, local ancestry, PheWAS, Mendelian randomization, longevity, quantitative PGx, reproductive simulator, bloodwork, exercise, nutrition.

    Reads: ancestry_result, apoe_genotype, carrier_result, detected_build, hla_from_reads, mt_result, output_path, pgx_result, prs_result, qc_result, snps_df, tier1_results, wellness_result, y_result.
    Writes: bloodwork_result, exercise_result, genetic_age_result, hla_result, local_ancestry_result, mr_result, nutrition_result, pgx_sim_result, phewas_result, reproductive_result, roh_result, supplement_result, tier1_path, tier1_summary, wellness_result.
    """
    args = ctx.args
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "prs_result" in ctx:
        prs_result = ctx.prs_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    detected_build = ctx.detected_build if "detected_build" in ctx else None
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if "wellness_result" in ctx:
        wellness_result = ctx.wellness_result
    if "y_result" in ctx:
        y_result = ctx.y_result
    if analyze_wellness is not None:
        try:
            log("Generating wellness predictions ...")
            wellness_result = analyze_wellness(snps_df)
            log(f"  Wellness: {wellness_result['n_predictions']} predictions across "
                f"{len(wellness_result['categories'])} categories")
        except Exception as e:
            log(f"  WARNING: Wellness module failed: {e}")

    # ── V5: premium statistical genetics ──
    hla_result: HlaResult | None = None
    roh_result: dict | None = None
    local_ancestry_result: dict | None = None
    phewas_result: PhewasResult | None = None
    mr_result: dict | None = None
    genetic_age_result: dict | None = None
    pgx_sim_result: dict | None = None
    reproductive_result: dict | None = None

    if analyze_hla is not None:
        try:
            _direct_hla = ctx.hla_from_reads if "hla_from_reads" in ctx else None
            # a typing the person supplied outranks one computed from the reads (stage 3 does not run T1K when a file is given, so both exist only in a test)
            _supplied = _supplied_direct_hla_typing(getattr(args, "hla_typing", None))
            _direct_hla = _supplied or _direct_hla
            log("HLA imputation (tag-SNP method"
                + (", with the typing you supplied)" if _supplied else ", with class I typed from the reads)" if _direct_hla else ")") + " ...")
            hla_result = analyze_hla(snps_df, direct_typing=_direct_hla)
            log(f"  HLA: {hla_result['n_alleles_called']}/{hla_result['n_alleles_tested']} alleles called, "
                f"{hla_result['n_carrier_alleles']} carrier")
        except Exception as e:
            log(f"  WARNING: HLA module failed: {e}")
    if detect_roh is not None:
        try:
            log("Runs of Homozygosity scan ...")
            roh_result = _sequence_roh(args, detected_build, snps_df, log) or detect_roh(snps_df)
            # A REFUSAL IS NOT A MEASUREMENT OF ZERO. The refusal path still
            # carries n_runs/total_roh_mb/f_roh because consumers index them,
            # so printing them unconditionally reported three numbers nothing
            # computed. Both report renderers already gated on this; this line
            # did not, and it is the line a person actually reads in the log.
            from risk.roh import was_assessed as _roh_was_assessed
            if not _roh_was_assessed(roh_result):
                log("  ROH: not assessed for this input — "
                    "F_ROH unavailable, not zero. This is not a statement "
                    "that no runs of homozygosity exist.")
            else:
                log(f"  ROH: {roh_result['n_runs']} runs, total {roh_result['total_roh_mb']} Mb, "
                    f"F_ROH = {roh_result['f_roh']} ({roh_result['context_tier']})")
        except Exception as e:
            log(f"  WARNING: ROH module failed: {e}")
    if analyze_local_ancestry is not None:
        try:
            log("Local-ancestry chromosome painting ...")
            global_props = (ancestry_result or {}).get("proportions", {})
            local_ancestry_result = analyze_local_ancestry(
                snps_df, global_proportions=global_props,
            )
            if local_ancestry_result.get("available"):
                log(f"  Local ancestry: {local_ancestry_result['n_windows_called']}/{local_ancestry_result['n_windows_total']} "
                    f"windows called, {local_ancestry_result['n_deviant']} deviant segments")
            else:
                log(f"  Local ancestry: {local_ancestry_result.get('reason','unavailable')}")
        except Exception as e:
            log(f"  WARNING: Local ancestry module failed: {e}")
    if analyze_phewas is not None:
        try:
            log("Phenome-wide trait/biomarker prediction ...")
            phewas_result = analyze_phewas(snps_df,
                                            sex=(qc_result or {}).get("inferred_sex"))
            log(f"  PheWAS: {phewas_result['n_scored']}/{phewas_result['n_traits']} traits scored, "
                f"{len(phewas_result['headline'])} extreme")
        except Exception as e:
            log(f"  WARNING: PheWAS module failed: {e}")
    if analyze_mr is not None:
        try:
            log("Mendelian randomization causal projections ...")
            mr_result = analyze_mr(snps_df, sex=(qc_result or {}).get("inferred_sex"))
            log(f"  MR: {mr_result['n_computed']}/{mr_result['n_total']} exposure-outcome pairs computed")
        except Exception as e:
            log(f"  WARNING: MR module failed: {e}")
    if analyze_genetic_age is not None:
        try:
            log("Genetic longevity / biological age proxy ...")
            genetic_age_result = analyze_genetic_age(snps_df)
            if genetic_age_result.get("available"):
                log(f"  Genetic longevity: {genetic_age_result['longevity']['percentile']}th percentile, "
                    f"{genetic_age_result['longevity_years_offset']:+.1f}y vs European mean")
        except Exception as e:
            log(f"  WARNING: Genetic age module failed: {e}")
    if simulate_pgx is not None:
        try:
            log("Quantitative PGx simulation ...")
            pgx_sim_result = simulate_pgx(pgx_result)
            n_drugs = len(pgx_sim_result.get("drugs", []))
            log(f"  PGx simulation: {n_drugs} drug models applied")
        except Exception as e:
            log(f"  WARNING: PGx simulation failed: {e}")
    if analyze_reproductive is not None:
        try:
            log("Reproductive inheritance simulator ...")
            reproductive_result = analyze_reproductive(carrier_result, roh_result)
            log(f"  Reproductive: {reproductive_result.get('n_scenarios', 0)} scenarios modeled")
        except Exception as e:
            log(f"  WARNING: Reproductive module failed: {e}")

    # ── V6: bloodwork comparison, supplements, exercise, nutrition ────────────
    bloodwork_result: BloodworkResult | None = None
    if args.bloodwork:
        if compare_bloodwork is None:
            log("  Bloodwork comparison skipped: module not available")
        else:
            try:
                # PARSE ONCE, AT ONE BOUNDARY. The old line called this file
                # "bloodwork JSON" whatever it was, then handed the PATH to a
                # consumer that reopened it with `json.loads(read_text())` --
                # which is why a PDF produced "'utf-8' codec can't decode byte
                # 0xe2". The file is now ingested here, once, and every
                # consumer receives the normalized object.
                from wellness.bloodwork_ingest import ingest_bloodwork
                _bw = ingest_bloodwork(args.bloodwork)
                log(f"Bloodwork ingested from {_bw.source_format} "
                    f"({args.bloodwork}): {_bw.state.value}, "
                    f"{len(_bw.markers)} markers "
                    f"({_bw.n_measured} measured, {_bw.n_synthetic} synthetic)")
                for _note in _bloodwork_declaration_notes(_bw):
                    log(_note)
                if not _bw.state.usable:
                    raise ValueError(
                        f"{_bw.state.value}: {_bw.diagnostics}")
                log("Comparing normalized bloodwork to PheWAS predictions ...")
                _bw_meta = bloodwork_meta(args, qc_result)
                bloodwork_result = compare_bloodwork(
                    _bw, phewas_result, snps_df=snps_df, meta=_bw_meta)
                bloodwork_result["ingestion_state"] = _bw.state.value
                bloodwork_result["normalized_bloodwork"] = _bw
                _declared = _bloodwork_declaration_result(_bw)
                if "unread_keys" in _declared:
                    bloodwork_result["unread_keys"] = _declared["unread_keys"]
                if "declared_synthetic" in _declared:
                    bloodwork_result["declared_synthetic"] = _declared["declared_synthetic"]
                log(f"  Bloodwork: {bloodwork_result['n_matched']}/{bloodwork_result['n_labs_supplied']} "
                    f"labs compared, accuracy {bloodwork_result.get('accuracy_pct', 0)}% "
                    f"({bloodwork_result['n_confirmed']} confirmed, "
                    f"{bloodwork_result['n_partial']} partial, "
                    f"{bloodwork_result['n_diverged']} diverged)")
                _used = (bloodwork_result.get("clinical") or {}).get("used_elsewhere") or {}
                if _used:                                     # E-797: names the biomarker table lacks that another calculation reads
                    log("  Bloodwork: used by another calculation: " + ", ".join(f"{k} ({v})" for k, v in sorted(_used.items())))
                _unrec = (bloodwork_result.get("clinical") or {}).get("unrecognized") or []
                if _unrec:                                    # names only, never values: which of your labs no biomarker matched
                    log(f"  Bloodwork: {len(_unrec)} lab name(s) matched no biomarker and were not used: " + ", ".join(sorted(map(str, _unrec))))
            except FileNotFoundError as e:
                log(f"  ERROR: {e}")
            except Exception as e:
                # A SUBSYSTEM FAILURE IS NOT A BLOODWORK FAILURE. The old
                # wording implied the whole integration was dead when only the
                # PheWAS comparison had failed, so a reader could not tell
                # whether PhenoAge and the clinical panels had data.
                log(f"  PHEWAS_BLOODWORK_FAILED: {e}")
                log("  (bloodwork ingestion is reported separately above; "
                    "other bloodwork consumers are unaffected)")

    # The supplement stack is built after the gene-detection screen below: its whole-gene safety layer reads that screen.
    supplement_result: dict | None = None

    exercise_result: dict | None = None
    if analyze_exercise is not None:
        try:
            log("Generating personalized exercise programming ...")
            exercise_result = analyze_exercise(snps_df)
            if exercise_result.get("status") == "ok":
                log(f"  Exercise: {exercise_result['power_endurance']['bias']}; "
                    f"recovery {exercise_result['recovery']['speed'].lower()}; "
                    f"chronotype {exercise_result['chronotype']['chronotype'].lower()}")
        except Exception as e:
            log(f"  WARNING: Exercise module failed: {e}")

    nutrition_result: dict | None = None
    if analyze_nutrition is not None:
        try:
            log("Generating personalized nutrition plan ...")
            nutrition_result = analyze_nutrition(snps_df)
            if nutrition_result.get("status") == "ok":
                m = nutrition_result["macros"]
                log(f"  Nutrition: {m['pct_carbs']}C / {m['pct_fat']}F / {m['pct_protein']}P; "
                    f"caffeine {nutrition_result['caffeine']['metabolism'].lower()}")
        except Exception as e:
            log(f"  WARNING: Nutrition module failed: {e}")

    # Save Tier 1 JSON for reference / downstream use. The dict is hoisted
    # into a variable so the same structured findings feed both the on-disk
    # JSON and the health-economics module below (single source of truth).
    tier1_summary = {
        "report_version": REPORT_VERSION,
        "generated": datetime.datetime.now().isoformat(),
        "file_hash": (qc_result or {}).get("file_hash", "n/a"),
        "apoe_genotype": apoe_genotype,
        "y_haplogroup": y_result.get("haplogroup_path"),
        "y_haplogroup_status": y_result.get("status"),
        "mt_haplogroup": mt_result.get("haplogroup") if mt_result else None,
        "qc_grade": (qc_result or {}).get("grade"),
        "total_matched": len(tier1_results),
        "prs_summary": _prs_summary(prs_result),
        # THE PROJECTION WAS THE DEFECT. This kept two keys out of the
        # nineteen `_analyze_gene` returns, and the economics consumer then
        # substituted an optimistic constant for one of the discarded ones:
        # `_pgx_findings` hardcoded `confidence="high"`.
        #
        # Measured on a frame carrying rs4244285 alone: CYP2C19 resolved
        # Poor Metabolizer from 1 of 2 callable variants -- callability 50%,
        # the producer's own confidence "moderate" -- and the economics row
        # was booked at full conditional value, labeled high confidence,
        # and placed in the report's "Top high-confidence interventions"
        # list. The producer knew; nothing it knew survived this dict.
        "pgx_summary": _pgx_summary(pgx_result),
        "vo2max_tier": ((exercise_result or {}).get("vo2max") or {}).get("tier"),
        "longevity_percentile": (((genetic_age_result or {}).get("longevity") or {}).get("percentile")),
        "variants": tier1_results,
    }
    # BESIDE THE REPORT, NOT BESIDE THE CODE (2026-10-01): this file holds
    # genotype-derived results and used to be written into the repository
    # directory whatever --output said. With no --output the report is in
    # SCRIPT_DIR too, so the default is unchanged.
    # A genotype of a registered site that the file wrote on the other strand was flipped to the plus strand when the file was parsed
    # (core/genotype_strand.py, E-173); the file says which, and only when there was one, so a run with none is unchanged.
    _strand_flips = snps_df.attrs.get("genomelens_strand_flips")
    if _strand_flips:
        tier1_summary["strand_flips"] = _strand_flips
    tier1_path = output_path.parent / "tier1_results.json"
    from core.use_statement import add_to_json as _ruo
    _ruo(tier1_summary)                  # E-983: the research-use statement as a top-level field; no existing key changes
    # DRUG-HIDE-01: the file carries the curated rows as the report prints them (core/pgx_display_policy.py): a medicine category's
    # "what to do" and a cross-reference into one go through the one display policy. Only the written copy changes: tier1_summary
    # itself, which the economics read below, keeps the curated text.
    from core.pgx_display_policy import displayable_variants as _displayable_variants
    emit_json(tier1_path, {**tier1_summary, "variants": _displayable_variants(tier1_results)}, indent=2,
              writer_id="pipeline.tier1_results",
              artifact_kind=ArtifactKind.JSON_PAYLOAD)
    ctx.save(locals(), ("bloodwork_result", "exercise_result", "genetic_age_result", "hla_result", "local_ancestry_result", "mr_result", "nutrition_result", "pgx_sim_result", "phewas_result", "reproductive_result", "roh_result", "supplement_result", "tier1_path", "tier1_summary", "wellness_result",))
