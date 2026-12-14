#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
One-Time Setup for DNA Analysis Tool v3
=======================================

Downloads and caches external dependencies needed for advanced features:

  --check       Run dependency checks only (Java, Python packages, disk space)
  --beagle      Download Beagle 5.4 JAR + 1000 Genomes reference panels (~3 GB)
  --pgs         Download the GRCh37 PGS Catalog scoring file for each condition (~200 MB), plus research-only scores
  --ancestry    Write the ancestry marker list and a README into reference/ancestry (downloads nothing; the PCA panel itself is built with tools/builders/build_kgp_pca_panel.py)
  --genome      Download + index the GRCh38 primary assembly (~0.9 GB, 3.1 GB on disk)
  --genome37    Download + index the pinned GRCh37 hs37d5 assembly (~0.9 GB, 3.2 GB on disk), for an alignment of that build
  --evidence-packs  Download the public evidence tables (ClinGen dosage sensitivity and clinical actionability, Gene2Phenotype, MANE, GenCC, CIViC germline
                evidence, regional missense constraint; about 35 MB, 26 MB of it GenCC's export, about 2.3 MB kept on disk) and switch on the ClinGen gene-disease
                validity display; gene-level and variant-level context beside findings, nothing else changes. Optional; see core/evidence_packs.py. A host that refuses a
                download is named with the file's address: save it in a browser and use --evidence-packs-from
  --evidence-packs-refresh  Download them again even if they are installed
  --evidence-packs-from FOLDER  Install them from files you saved yourself (each under the name the refusal message gives), checked exactly as a download is; fetches nothing
  --archaic     Optional: build the archaic-segment table (GRCh37) from the published Sprime calls, which you download yourself
                from their dataset page (49.5 MB, CC BY 4.0); point --archaic-from at the folder or the zip
  --mavedb      Optional: download experimental functional-assay scores from MaveDB for the genes the program reports on (CC0 and CC BY 4.0
                score sets only; about 33 MB, gzip-encoded, capped at 150 MB) and show each beside a variant the report already lists; nothing else
                changes. Not part of --all. See core/mave_scores.py
  --mavedb-refresh  Download them again even if they are installed
  --all         Run --beagle, --pgs, --pgs-af, --ancestry, --clinvar and --evidence-packs, and --archaic when its files are in reference/archaic/source/

All downloads go to reference/ beside this script and are idempotent (skip if
already present). Files are cached and re-used across runs. Every run except
--check ends by writing reference/setup_manifest.json, the inventory of what
this machine has installed and where it lives (see write_manifest).

The analyze.py tool gracefully degrades when these aren't downloaded — the
core report works without them. Run this script when you want to enable:
  * Imputation (--impute)            requires --beagle
  * Expanded PGS panels              requires --pgs
  * PCA-based ancestry estimation    requires --ancestry
  * Indel normalization, CFTR poly-T,
    structural-variant review, FASTQ requires --genome

`--check` lists every reference asset and whether it is present.
"""

import argparse
import contextlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

SCRIPT_DIR = Path(__file__).parent
# Downloads go to reference/ under GENOMELENS_HOME when it is set (core/paths.py), else beside this script, as before.
REF_DIR = (Path(os.environ["GENOMELENS_HOME"].strip()).expanduser()
           if os.environ.get("GENOMELENS_HOME", "").strip() else SCRIPT_DIR) / "reference"
BEAGLE_DIR = REF_DIR / "beagle"
PGS_DIR = REF_DIR / "pgs_scores"
ANCESTRY_DIR = REF_DIR / "ancestry"
ARCHAIC_DIR = REF_DIR / "archaic"                  # the optional archaic-segment table (--archaic); its downloaded source files go in ARCHAIC_DIR / "source"

# ── Beagle ────────────────────────────────────────────────────────────────────
# Use the August 2024 release (current at time of writing). Version updates can
# be picked up by changing the JAR_URL.
BEAGLE_JAR_URL = "https://faculty.washington.edu/browning/beagle/beagle.06Aug24.a91.jar"
BEAGLE_JAR_NAME = "beagle.06Aug24.a91.jar"

# Beagle pre-built 1000G phase 3 reference panels (bref3 format, GRCh37).
# Per-chromosome files at:
BEAGLE_REF_BASE = "http://bochet.gcc.biostat.washington.edu/beagle/1000_Genomes_phase3_v5a/b37.bref3/"

# Genetic maps used by Beagle for phasing/imputation
BEAGLE_MAP_BASE = "http://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/"
BEAGLE_MAP_ZIP = "plink.GRCh37.map.zip"

# ── PGS Catalog scoring files (one per condition) ─────────────────────────────
# Map condition → published PGS Catalog ID. These are well-validated scores for
# each trait. Files downloaded from https://www.pgscatalog.org/
PGS_CONDITIONS: dict[str, dict[str, str]] = {
    "coronary_artery_disease": {
        "pgs_id": "PGS000018",
        "description": "Coronary Artery Disease (Inouye 2018, 1.7M variants)",
    },
    "type_2_diabetes": {
        "pgs_id": "PGS000014",
        "description": "Type 2 Diabetes (Khera 2018)",
    },
    "breast_cancer": {
        "pgs_id": "PGS000004",
        "description": "Breast Cancer (Mavaddat 2018, 313 variants)",
    },
    "prostate_cancer": {
        "pgs_id": "PGS000662",
        "description": "Prostate Cancer (Conti 2021)",
    },
    "alzheimers_disease": {
        "pgs_id": "PGS000334",
        "description": "Alzheimer's Disease (Zhang 2020)",
    },
    "atrial_fibrillation": {
        "pgs_id": "PGS000016",
        "description": "Atrial Fibrillation (Khera 2018)",
    },
    "bmi": {
        "pgs_id": "PGS000027",
        "description": "Body Mass Index (Khera 2019)",
    },
    "major_depressive_disorder": {
        "pgs_id": "PGS000145",
        "description": "Major Depressive Disorder (Cai 2020)",
    },
    "hypertension": {
        "pgs_id": "PGS000301",
        "description": "Hypertension / systolic BP (Xie 2020)",
    },
    "stroke": {
        "pgs_id": "PGS000039",
        "description": "Ischemic Stroke (Abraham 2019)",
    },
    "c_reactive_protein": {
        "pgs_id": "PGS000314",
        "description": "C-reactive protein (Xie 2020)",
    },
    "asthma": {
        "pgs_id": "PGS000037",
        "description": "Asthma (Belsky 2013)",
    },
    "stroke_any": {
        "pgs_id": "PGS000038",
        "description": "Stroke (Rutten-Jacobs 2018)",
    },
    "keratoconus": {
        "pgs_id": "PGS002292",
        "description": "Keratoconus (He 2022, 36 variants; European AUROC 0.705)",
    },
    "colorectal_cancer": {
        "pgs_id": "PGS000074",
        "description": "Colorectal Cancer (Graff 2021, 103 variants; RC8 batch 2)",
    },
    "melanoma": {
        "pgs_id": "PGS000079",
        "description": "Melanoma of the Skin (Graff 2021, 24 variants; RC8 batch 2)",
    },
    "basal_cell_carcinoma": {
        "pgs_id": "PGS003417",
        "description": "Basal Cell Carcinoma (Seviiri 2022, 273 variants; RC8 batch 2)",
    },
    "squamous_cell_skin_cancer": {
        "pgs_id": "PGS005209",
        "description": "Cutaneous Squamous Cell Carcinoma (Gibson 2024, 20 variants; RC8 batch 2)",
    },
    "lung_cancer": {
        "pgs_id": "PGS000078",
        "description": "Lung Cancer (Graff 2021, 109 variants; RC8 batch 2)",
    },
    "pancreatic_cancer": {
        "pgs_id": "PGS000083",
        "description": "Pancreatic Cancer (Graff 2021, 22 variants; RC8 batch 2)",
    },
    "endometrial_cancer": {
        "pgs_id": "PGS000075",
        "description": "Endometrial (Uterine) Cancer (Graff 2021, 9 variants; RC8 batch 2)",
    },
    "thyroid_cancer": {
        "pgs_id": "PGS000087",
        "description": "Thyroid Cancer (Graff 2021, 12 variants; RC8 batch 2)",
    },
    "testicular_cancer": {
        "pgs_id": "PGS000086",
        "description": "Testicular Cancer (Graff 2021, 52 variants; RC8 batch 2)",
    },
    "chronic_lymphocytic_leukemia": {
        "pgs_id": "PGS000077",
        "description": "Chronic Lymphocytic Leukemia (Graff 2021, 75 variants; RC8 batch 2)",
    },
    "multiple_myeloma": {
        "pgs_id": "PGS002281",
        "description": "Multiple Myeloma (Canzian 2021, 23 variants; RC8 batch 2)",
    },
    "glioma": {
        "pgs_id": "PGS000155",
        "description": "Glioma (Shi 2019, 19 variants; RC8 batch 2)",
    },
    "polycythemia_vera": {
        "pgs_id": "PGS001810",
        "description": "Polycythemia Vera (a myeloproliferative neoplasm) (Privé 2022, 67 variants; RC8 batch 2)",
    },
    "oral_cavity_cancer": {
        "pgs_id": "PGS000081",
        "description": "Oral Cavity and Pharynx Cancer (Graff 2021, 14 variants; RC8 batch 2)",
    },
    "neuroblastoma": {
        "pgs_id": "PGS002261",
        "description": "Neuroblastoma (Testori 2022, 22 variants; RC8 batch 2)",
    },
    "colon_polyps": {
        "pgs_id": "PGS005151",
        "description": "Colon Polyps (Jung 2025, 496,139 variants; RC8 batch 2)",
    },
    "actinic_keratosis": {
        "pgs_id": "PGS020001",
        "description": "Actinic Keratosis (Parasuraman 2026, 6,794,567 variants; RC8 batch 2)",
    },
    "hyperlipidemia": {
        "pgs_id": "PGS002764",
        "description": "Hypercholesterolemia (Mars 2022, 1,091,280 variants; RC8 batch 1)",
    },
    "myocardial_infarction": {
        "pgs_id": "PGS000710",
        "description": "Myocardial Infarction (Sinnott-Armstrong 2021, 183,566 variants; RC8 batch 1)",
    },
    "peripheral_artery_disease": {
        "pgs_id": "PGS005217",
        "description": "Peripheral Artery Disease (Flores 2025, 1,296,292 variants; RC8 batch 1)",
    },
    "abdominal_aortic_aneurysm": {
        "pgs_id": "PGS000753",
        "description": "Abdominal Aortic Aneurysm (Klarin 2020, 29 variants; RC8 batch 1)",
    },
    "heart_failure": {
        "pgs_id": "PGS005085",
        "description": "Congestive Heart Failure (Gunn 2024, 1,256,161 variants; RC8 batch 1)",
    },
    "venous_thromboembolism": {
        "pgs_id": "PGS000043",
        "description": "Venous Thromboembolism (Klarin 2019, 297 variants; RC8 batch 1)",
    },
    "type_1_diabetes": {
        "pgs_id": "PGS004874",
        "description": "Type 1 Diabetes (Jermy 2024, 56,916 variants; RC8 batch 1)",
    },
    "fatty_liver": {
        "pgs_id": "PGS000656",
        "description": "Non-Alcoholic Fatty Liver Disease (Namjou 2019, 11 variants; RC8 batch 1)",
    },
    "gallstones": {
        "pgs_id": "PGS000705",
        "description": "Gallstones (Sinnott-Armstrong 2021, 183,458 variants; RC8 batch 1)",
    },
    "gout": {
        "pgs_id": "PGS004871",
        "description": "Gout (Jermy 2024, 762,621 variants; RC8 batch 1)",
    },
    "hypothyroidism": {
        "pgs_id": "PGS000820",
        "description": "Hypothyroidism (Luo 2021, 890,908 variants; RC8 batch 1)",
    },
    "osteoporosis": {
        "pgs_id": "PGS002768",
        "description": "Osteoporosis (Mars 2022, 1,091,549 variants; RC8 batch 1)",
    },
}

PGS_CATALOG_DOWNLOAD_BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/scores"

# Research-only scores (risk/pgs_catalog.py RESEARCH_PANELS): fetched on both builds, never added to the condition
# manifest, never scored as a condition panel. PGS001919 is the cognitive-test score in the "Biological intelligence
# markers" section (project, 2026-11-12); its licence row is in data/provenance/pgs_licenses.json.
RESEARCH_PGS: dict[str, dict[str, str]] = {
    "cognitive_ability": {
        "pgs_id": "PGS001919",
        "description": "Fluid intelligence score, research only (Privé 2022, 26,145 variants)",
    },
}

# ── 1000 Genomes AIMs reference for ancestry PCA ──────────────────────────────
# We use a curated set of ancestry-informative markers from the 1000 Genomes
# Project Phase 3, formatted as plink BED/BIM/FAM or VCF. To keep the download
# small, we package a pre-pruned set of ~5000 AIMs distinguishing the 5
# superpopulations.
# Since there's no single canonical "AIMs only" download, we point at the
# 1000G Phase 3 chr-merged VCF and let the user filter, OR they can provide
# their own AIM set. See README in reference/ancestry/ after running this.

KGP_AIMS_URL = (
    "https://ftp.ensemblgenomes.org/pub/release-48/plants/variation/vcf/"
    # Placeholder — see README; the user can swap in any AIMs file they prefer.
)


# ── Utility functions ────────────────────────────────────────────────────────

def log(msg: str) -> None:
    print(f"[setup] {msg}", flush=True)


def check_java() -> bool:
    """Verify Java is installed and accessible."""
    try:
        result = subprocess.run(
            ["java", "-version"],
            capture_output=True, text=True, timeout=5,
        )
        # `java -version` writes to stderr
        version_text = (result.stderr or result.stdout).strip().splitlines()
        first_line = version_text[0] if version_text else ""
        log(f"  Java: {first_line}")
        return True
    except FileNotFoundError:
        log("  Java NOT FOUND. Install via:")
        log("    macOS:   brew install openjdk")
        log("    Linux:   sudo apt install default-jre   (or yum install java-17-openjdk)")
        return False
    except Exception as e:
        log(f"  Java check failed: {e}")
        return False


def check_python_packages() -> dict[str, bool]:
    """Verify Python packages used by v3 modules."""
    required = {
        "snps": "raw DNA file parsing",
        "pandas": "data frames",
        "numpy": "numerical math",
        "requests": "Ollama HTTP",
    }
    optional = {
        "weasyprint": "PDF export (--pdf)",
        "sklearn": "PCA ancestry (--ancestry)",
        "matplotlib": "ancestry PCA plot",
        "pyarrow": "compressed imputation cache",
    }
    def _probe(pkg: str, desc: str) -> bool:
        """Import one package. A CHECK MUST NOT BE ABLE TO KILL THE RUN.

        This caught only ImportError. `weasyprint` imports a system library
        through cffi and raises OSError when libpango is absent -- which is
        not an ImportError, so it propagated out of a DEPENDENCY CHECK and
        terminated setup.py before it reached any of the work. A scheduled
        `--clinvar` refresh therefore could not run at all on a machine
        missing a system library for OPTIONAL PDF export, which the refresh
        does not use. That is how the GRCh38 table went stale while a
        weekly job sat there apparently installed and healthy.

        Broken-but-installed is reported distinctly from absent, because
        `pip install` is the wrong advice for the first one.
        """
        try:
            __import__(pkg)
            log(f"    OK     {pkg:14s}  ({desc})")
            return True
        except ImportError:
            log(f"    MISS   {pkg:14s}  ({desc})  -- pip install {pkg}")
            return False
        except Exception as e:
            log(f"    BROKEN {pkg:14s}  ({desc})  -- installed but will not "
                f"import: {type(e).__name__}: {str(e).splitlines()[0][:110]}")
            return False

    results: dict[str, bool] = {}
    log("  Required packages:")
    for pkg, desc in required.items():
        results[pkg] = _probe(pkg, desc)
    log("  Optional packages:")
    for pkg, desc in optional.items():
        results[pkg] = _probe(pkg, desc)
    return results


def check_disk_space(path: Path, gb_needed: float) -> bool:
    try:
        stat = shutil.disk_usage(path)
        free_gb = stat.free / 1e9
        ok = free_gb >= gb_needed
        log(f"  Disk free at {path}: {free_gb:.1f} GB ({'OK' if ok else 'INSUFFICIENT — need ' + str(gb_needed) + ' GB'})")
        return ok
    except Exception as e:
        log(f"  Disk check failed: {e}")
        return False


class _TooBig(OSError):
    """A download whose size is over the limit its caller set; asking again will not make it smaller."""


def download_to(url: str, dest: Path, label: str = "",
                attempts: int = 4, headers_out: dict | None = None, *,
                user_agent: str | None = None, error_out: dict | None = None,
                max_bytes: int | None = None, fail_fast: bool = False) -> bool:
    """Download a URL to dest, RESUMING a partial file and retrying.

    WHY THIS IS NOT A PLAIN urlopen. The scheduled ClinVar refresh died at
    143.7 of 193.4 MB with "[Errno 54] Connection reset by peer", and the
    old code then DELETED the 143 MB it already had and gave up for the
    month. One transient TCP reset cost a whole refresh cycle, and GRCh38
    sat 50 days stale as a result.

    So the .part file is kept and continued with an HTTP Range request.
    NCBI's FTP-over-HTTP honors Range; a server that does not is detected
    by the absence of a 206 response and the file restarts once, cleanly,
    rather than being silently appended to -- appending to a full-body
    response after a partial one is how you build a corrupt archive that
    only fails at decompression.

    `headers_out`, when given, is filled with the response headers (names in lower case) of the last request, so a caller can record a file's own Last-Modified without
    a second request. It stays empty when the file was already there.

    The four keyword-only arguments are for a caller that wants a refusal to be plain, and each leaves every other caller's behavior as it was when it is not given:
    `user_agent` names the program in the request (the default is urllib's own); `error_out`, when given, is filled on a failure with `error` (the text), `status` (the HTTP
    status, or None), `timeout` and `too_big` (booleans); `max_bytes` refuses a body that declares or reaches more than that many bytes; `fail_fast` makes a refusal
    (an HTTP 4xx answer, or a body over `max_bytes`) final at once instead of asking again, so a host that blocks automated downloads is not asked four times.
    """
    if dest.exists() and dest.stat().st_size > 0:
        log(f"    [skip] {label or dest.name} already present")
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    log(f"    [download] {label or dest.name} <- {url}")
    tmp = dest.with_suffix(dest.suffix + ".part")
    _isatty = sys.stdout.isatty()

    for attempt in range(1, attempts + 1):
        have = tmp.stat().st_size if tmp.exists() else 0
        req = urllib.request.Request(url)
        if user_agent:
            req.add_header("User-Agent", user_agent)
        if have:
            req.add_header("Range", f"bytes={have}-")
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                if headers_out is not None:
                    headers_out.update({k.lower(): v for k, v in r.headers.items()})
                resuming = r.status == 206
                if have and not resuming:
                    # Server ignored Range. Start over rather than append.
                    log(f"      (server sent the whole file; restarting)")
                    have = 0
                total = int(r.headers.get("Content-Length", 0)) + (have if resuming else 0)
                if max_bytes and total > max_bytes:
                    raise _TooBig(f"the file is {total:,} bytes, over the {max_bytes:,}-byte limit for it")
                seen = have if resuming else 0
                mode = "ab" if (have and resuming) else "wb"
                if have and resuming:
                    log(f"      resuming at {have/1e6:.1f} MB")
                chunk = 1 << 20
                with open(tmp, mode) as f:
                    while True:
                        data = r.read(chunk)
                        if not data:
                            break
                        f.write(data)
                        seen += len(data)
                        if max_bytes and seen > max_bytes:
                            raise _TooBig(f"the file is over the {max_bytes:,}-byte limit for it")
                        # Only draw the bar on a terminal. Under launchd
                        # stdout is a FILE, and \r writes no newline -- which
                        # is why one scheduled run left a single 143 MB-wide
                        # line in clinvar_update.log that had to be scrolled
                        # past to find the error at the end of it.
                        if total and _isatty:
                            print(f"\r      {seen/1e6:6.1f}/{total/1e6:.1f} MB  "
                                  f"({100 * seen / total:5.1f}%)", end="", flush=True)
                if _isatty:
                    print()
                elif total:
                    log(f"      {seen/1e6:.1f}/{total/1e6:.1f} MB")
            # VERIFY THE LENGTH BEFORE PROMOTING THE FILE. A server that
            # closes mid-body does not raise -- read() simply returns b''
            # -- so the old code renamed a truncated archive into place and
            # returned True. That is worse than the reset that started this:
            # a short ClinVar VCF distills into a plausible-looking table
            # with records missing, and nothing downstream can tell.
            if total and seen != total:
                raise OSError(f"truncated: got {seen:,} of {total:,} bytes")
            tmp.rename(dest)
            return True
        except Exception as e:
            kept = tmp.stat().st_size if tmp.exists() else 0
            log(f"    FAIL (attempt {attempt}/{attempts}): {e}"
                + (f" -- keeping {kept/1e6:.1f} MB to resume" if kept else ""))
            if error_out is not None:
                code = e.code if isinstance(e, urllib.error.HTTPError) else None
                reason = getattr(e, "reason", None)
                error_out.update({"error": str(e), "status": code, "too_big": isinstance(e, _TooBig),
                                  "timeout": isinstance(e, TimeoutError) or isinstance(reason, TimeoutError) or "timed out" in str(e).lower()})
            if fail_fast and (isinstance(e, _TooBig) or (isinstance(e, urllib.error.HTTPError) and 400 <= e.code < 500)):
                if isinstance(e, _TooBig):
                    tmp.unlink(missing_ok=True)
                log("    (refused; not asked again)")
                return False
            if attempt < attempts:
                # Backoff, because an immediate retry usually meets the same
                # condition that caused the reset.
                time.sleep(min(30, 2 ** attempt))
    # Every attempt failed. The .part stays: the NEXT scheduled run resumes
    # from it instead of starting at zero.
    return False


# ── Setup commands ────────────────────────────────────────────────────────────

def setup_beagle() -> None:
    """Download Beagle JAR + 1000G reference panels."""
    log("Beagle setup ...")
    BEAGLE_DIR.mkdir(parents=True, exist_ok=True)
    if not check_java():
        log("  Beagle requires Java. Install it first, then re-run.")
        return

    jar = BEAGLE_DIR / BEAGLE_JAR_NAME
    download_to(BEAGLE_JAR_URL, jar, label="Beagle JAR")

    # Genetic maps
    maps_zip = BEAGLE_DIR / BEAGLE_MAP_ZIP
    if download_to(BEAGLE_MAP_BASE + BEAGLE_MAP_ZIP, maps_zip, label="Beagle genetic maps"):
        # Unzip
        try:
            import zipfile
            with zipfile.ZipFile(maps_zip) as z:
                z.extractall(BEAGLE_DIR)
            log(f"    extracted maps to {BEAGLE_DIR}")
        except Exception as e:
            log(f"    unzip failed: {e}")

    # Reference panels per chromosome (b37 bref3 format)
    log("  Downloading 1000G reference panels (~3 GB total) ...")
    chroms = [str(i) for i in range(1, 23)] + ["X"]
    for c in chroms:
        fname = f"chr{c}.1kg.phase3.v5a.b37.bref3"
        download_to(BEAGLE_REF_BASE + fname, BEAGLE_DIR / fname,
                    label=f"chr{c} reference")

    log("Beagle setup complete.")


KG_PHASE3_SITES_URL = ("https://1000genomes.s3.amazonaws.com/release/20130502/"
                       "ALL.wgs.phase3_shapeit2_mvncall_integrated_v5b.20130502.sites.vcf.gz")
KG_PHASE3_SITES_BYTES = 1_980_074_620


def setup_pgs_af() -> None:
    """Effect-allele frequencies for the PGS Catalog scores whose files publish none (RC7 D-A-401): download the public 1000 Genomes phase 3
    sites VCF (about 2 GB, GRCh37, per-superpopulation frequencies) and build reference/pgs_af/ from it
    (tools/builders/build_pgs_af_reference.py). Without them those scores leave out every variant with no frequency."""
    log("PGS reference allele frequencies (1000 Genomes phase 3 EUR) ...")
    sites = REF_DIR / "kg_phase3_sites" / "sites.vcf.gz"
    sites.parent.mkdir(parents=True, exist_ok=True)
    if not sites.exists() or sites.stat().st_size != KG_PHASE3_SITES_BYTES:
        download_to(KG_PHASE3_SITES_URL, sites, label="1000 Genomes phase 3 sites")
    from tools.builders.build_pgs_af_reference import build
    build(sites, "EUR", log=log)


def setup_pgs_catalog() -> None:
    """Download the GRCh37 PGS Catalog scoring file for every condition in PGS_CONDITIONS, and both builds of each RESEARCH_PGS score."""
    log("PGS Catalog scoring file setup ...")
    PGS_DIR.mkdir(parents=True, exist_ok=True)

    for condition, info in PGS_CONDITIONS.items():
        pgs_id = info["pgs_id"]
        # PGS Catalog harmonized scoring files in GRCh37 (Hmpos_GRCh37):
        # /scores/<PGS_ID>/ScoringFiles/Harmonized/<PGS_ID>_hmPOS_GRCh37.txt.gz
        url = (
            f"{PGS_CATALOG_DOWNLOAD_BASE}/{pgs_id}/ScoringFiles/Harmonized/"
            f"{pgs_id}_hmPOS_GRCh37.txt.gz"
        )
        dest = PGS_DIR / f"{pgs_id}_hmPOS_GRCh37.txt.gz"
        log(f"  {condition} -> {pgs_id} ({info['description']})")
        download_to(url, dest, label=f"{pgs_id}")
    for key, info in RESEARCH_PGS.items():
        for build in ("GRCh37", "GRCh38"):
            name = f"{info['pgs_id']}_hmPOS_{build}.txt.gz"
            log(f"  research only: {key} -> {name} ({info['description']})")
            download_to(f"{PGS_CATALOG_DOWNLOAD_BASE}/{info['pgs_id']}/ScoringFiles/Harmonized/{name}",
                        PGS_DIR / name, label=name)

    # Write a manifest mapping condition -> file
    manifest = {
        cond: {**info, "file": f"{info['pgs_id']}_hmPOS_GRCh37.txt.gz"}
        for cond, info in PGS_CONDITIONS.items()
    }
    with open(PGS_DIR / "manifest.json", "w") as f:
        json.dump(manifest, f, indent=2)
    log(f"  manifest written: {PGS_DIR / 'manifest.json'}")
    log("PGS Catalog setup complete.")


def _remote_last_modified(url: str) -> str | None:
    """HEAD the URL and return its Last-Modified header (or None if unreachable).
    Used to detect when NCBI has published a newer ClinVar than we hold."""
    import urllib.request
    try:
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=30) as r:
            return r.headers.get("Last-Modified")
    except Exception:
        return None


def setup_clinvar(force: bool = False) -> bool:
    """Download ClinVar (GRCh37 + GRCh38) and distill each to a compact
    pathogenic/likely-pathogenic table for the Phase-2 clinical-variants screen.

    **Auto-updating:** ClinVar is republished ~weekly. Rather than blindly skip
    an existing table, this checks NCBI's ``Last-Modified`` against the value
    stored when we last distilled (in a ``.meta.json`` sidecar) and re-downloads
    only when a newer ClinVar is actually available. ``force=True``
    (``--clinvar-refresh``) rebuilds unconditionally. Offline with a table
    already present → keep the existing one.

    ~920 MB fetched when refreshing (the two VCFs, ~190 MB each, and ClinVar's HGVS expressions file, ~540 MB, which says which gene a variant is ON where ClinVar
    lists several: ledger E-409); the raw files are deleted after distilling, leaving only the small tables in reference/clinvar/."""
    import datetime as _dt
    import json
    log("ClinVar clinical-variant database setup (auto-updating) ...")
    clinvar_dir = REF_DIR / "clinvar"
    clinvar_dir.mkdir(parents=True, exist_ok=True)
    try:
        from risk.clinical_variants import distill_clinvar_vcf
        from risk.clinvar_gene_attribution import HgvsFormatError, check_header
    except Exception as e:
        log(f"  ERROR: cannot import distiller: {e}")
        # `return` here yielded None, which is falsy but not False -- and in
        # a function whose whole job is now to report success or failure,
        # returning the wrong type on the one path that cannot proceed is
        # how the silent-success defect gets rebuilt.
        return False

    builds = {
        "grch37": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh37/clinvar.vcf.gz",
        "grch38": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz",
    }
    hgvs_url = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/hgvs4variation.txt.gz"
    hgvs_file = clinvar_dir / "hgvs4variation.txt.gz"
    hgvs: dict = {"tried": False, "path": None, "last_modified": None}      # fetched once, on the first build that needs a refresh, and used for both
    failed: list[str] = []
    import zlib
    for build, url in builds.items():
        distilled = clinvar_dir / f"clinvar_plp_{build}.tsv.gz"
        meta_path = clinvar_dir / f"clinvar_plp_{build}.meta.json"
        remote_lm = _remote_last_modified(url)
        stored: dict = {}
        if meta_path.exists():
            try:
                stored = json.loads(meta_path.read_text())
            except Exception:
                stored = {}
        attributed = distilled.exists() and stored.get("gene_attribution") == "hgvs"      # last week's table has each variant on the gene its transcript names say

        if distilled.exists() and not force:
            if remote_lm is None:
                log(f"  {build}: NCBI unreachable — keeping existing table "
                    f"(distilled {stored.get('distilled','?')}).")
                continue
            if stored.get("source_last_modified") == remote_lm and stored.get("watch_rows") is not None \
                    and (clinvar_dir / f"clinvar_watch_{build}.tsv.gz").exists() and stored.get("gene_attribution") == "hgvs":
                log(f"  {build}: up to date (ClinVar {remote_lm}) — skipping.")
                continue
            if stored.get("source_last_modified") == remote_lm and stored.get("gene_attribution") != "hgvs":
                # E-409: a table built before the gene of a multi-gene variant was read from its transcript names (or without the expression file) is rebuilt even at the same release
                log(f"  {build}: the table keeps the first listed gene of each variant; rebuilding it from the current ClinVar release so each variant "
                    f"is on the gene its transcript names say (ledger E-409).")
            elif stored.get("source_last_modified") == remote_lm:
                log(f"  {build}: the watch table (uncertain and conflicting variants, every gene) is missing; rebuilding it from the "
                    f"current ClinVar release (one download).")
            if stored.get("source_last_modified") != remote_lm:      # E-418: only when there IS a newer release (a rebuild at the same one said "have X -> X")
                log(f"  {build}: newer ClinVar available "
                    f"(have {stored.get('source_last_modified','none')} → {remote_lm}); refreshing.")

        # E-416, and the coordinator's ruling (d) of 26 November: the expression file comes FIRST, before anything is archived, downloaded or replaced, and its column header is checked at once (a changed
        # format is found before the two VCFs are downloaded). A week whose file cannot be fetched or read keeps last week's ATTRIBUTED table and the job reports INCOMPLETE: a first-listed table is never
        # built over an attributed one. A table that is not attributed (the first-listed one every earlier run built, or none at all) is still refreshed with the first listed gene, flagged in its meta file and
        # in every finding, as the job always did: no ClinVar release is skipped for want of the file. `download_to` skips a file that is already there and RESUMES a `.part` file by Range, and either
        # would be an OLD release read against this week's VCF (or two releases spliced into one archive whose length still checks), so both are removed first: the file is fetched once per run and nothing
        # of it is kept between runs.
        if not hgvs["tried"]:
            hgvs["tried"] = True
            log("  downloading ClinVar's HGVS expressions (~540 MB): they say which gene a variant is ON where ClinVar lists several ...")
            for stale in (hgvs_file, hgvs_file.with_suffix(hgvs_file.suffix + ".part")):
                with contextlib.suppress(Exception):
                    stale.unlink()
            if download_to(hgvs_url, hgvs_file, label="ClinVar HGVS expressions"):
                try:
                    check_header(str(hgvs_file))
                    hgvs["path"], hgvs["last_modified"] = str(hgvs_file), _remote_last_modified(hgvs_url)
                except (OSError, EOFError, ValueError, zlib.error) as e:
                    log(f"  WARNING: the HGVS expressions cannot be used ({type(e).__name__}: {e}); the refresh is incomplete.")
                    failed.append("ClinVar HGVS expressions (unreadable)")
            else:
                log("  WARNING: the HGVS expressions could not be downloaded; the refresh is incomplete.")
                failed.append("ClinVar HGVS expressions")
        if hgvs["path"] is None and attributed:
            log(f"  {build}: not refreshed: its table has each variant on the gene its transcript names say, and stays as it is until the expression file can be fetched and read (the next run tries again).")
            continue
        if hgvs["path"] is None:
            log(f"  {build}: the expression file is not available, so this table is built with the first listed gene of each variant (flagged in its meta file and in every finding) and rebuilt on the next run.")

        # keep the release being replaced, so a later --compare can tell ClinVar's reclassifications from this program's own changes
        try:
            from risk.variant_watch import archive_table
            archive_table(build, log=log, directory=clinvar_dir)
        except Exception as e:
            log(f"  {build}: could not archive the current release ({e}); reanalysis diffs will be unattributed")
        raw = clinvar_dir / f"clinvar_{build}.vcf.gz"
        with contextlib.suppress(Exception):
            raw.with_suffix(raw.suffix + ".part").unlink()      # an unfinished download of an earlier run is an older release (see above)
        log(f"  {build}: downloading ClinVar VCF (~190 MB) ...")
        if not download_to(url, raw, label=f"ClinVar {build}"):
            # RECORDED, NOT JUST LOGGED. This used to `continue` and the
            # function still returned success, so the scheduled job exited 0
            # on a build that never refreshed. launchd saw a green run; the
            # GRCh38 table sat 50 days stale; nothing anywhere said so.
            log(f"  {build}: download failed — the table is kept and the next run fetches it again from the start.")
            failed.append(build)
            continue
        log(f"  {build}: distilling to P/LP table ...")
        _watch = clinvar_dir / f"clinvar_watch_{build}.tsv.gz"
        # Written beside the live files and moved into place only when the whole pass has succeeded: a file that cannot be read (a damaged archive, a changed column header) must leave last week's
        # tables exactly as they were, never a half-written one, and must not leave the raw VCF behind for the next run's `download_to` to skip and distill under a newer release's date (E-416). An
        # ATTRIBUTED table is then kept; a table that is not attributed is built again without the expression file (flagged), as a failed fetch does.
        new_table, new_watch = distilled.with_name(distilled.name + ".new"), _watch.with_name(_watch.name + ".new")
        n = None
        _stats: dict = {}
        for hp in ([hgvs["path"]] if (hgvs["path"] is None or attributed) else [hgvs["path"], None]):
            _stats = {}
            try:
                n = distill_clinvar_vcf(str(raw), str(new_table), log=log, watch_path=str(new_watch), stats=_stats, hgvs_path=hp)
                break
            except (OSError, EOFError, ValueError, zlib.error) as e:
                log(f"  WARNING: {build}: ClinVar's {'HGVS expressions' if hp else 'files'} could not be read ({type(e).__name__}: {e}); the refresh is incomplete.")
                failed.append(f"{build} ({'expression file' if hp else 'files'} unreadable)")
                for partial in (new_table, new_watch):
                    with contextlib.suppress(Exception):
                        partial.unlink()
                if isinstance(e, HgvsFormatError):
                    hgvs["path"] = None          # the file itself is wrong: no later build reads it either
        if n is None:
            log(f"  {build}: the table is kept as it was; the next run tries again.")
            with contextlib.suppress(Exception):
                raw.unlink()
            continue
        os.replace(new_table, distilled)
        os.replace(new_watch, _watch)
        log(f"  {build}: wrote {n:,} clinically-significant records -> {distilled.name}; "
            f"{_stats.get('watch_rows', 0):,} uncertain/conflicting records -> {_watch.name}")
        if _stats.get("multi_gene_records"):
            log(f"  {build}: {_stats['multi_gene_records']:,} records of every classification list more than one gene (the tables hold the pathogenic and uncertain ones): "
                f"{_stats['gene_changed_records']:,} are on another gene than the first listed, {_stats.get('gene_acmg_uncertain_records', 0):,} uncertain ones stay on their ACMG gene, "
                f"{_stats.get('gene_only_coding_records', 0):,} stay on the first listed because it is the only listed gene with a coding transcript, "
                f"{_stats['gene_unresolved_records']:,} could not be decided and keep the first listed ({_stats.get('gene_attribution')}).")
        meta_path.write_text(json.dumps({
            "source_last_modified": remote_lm,
            "distilled": _dt.datetime.now().isoformat(timespec="seconds"),
            "rows": n, "watch_rows": _stats.get("watch_rows", 0), "source_url": url,
            "gene_attribution": _stats.get("gene_attribution"), "hgvs_source_last_modified": hgvs["last_modified"] if _stats.get("gene_attribution") == "hgvs" else None,
            "multi_gene_records": _stats.get("multi_gene_records"), "gene_changed_records": _stats.get("gene_changed_records"),
            "gene_unresolved_records": _stats.get("gene_unresolved_records"), "gene_acmg_uncertain_records": _stats.get("gene_acmg_uncertain_records"), "gene_only_coding_records": _stats.get("gene_only_coding_records"),
        }, indent=2))
        with contextlib.suppress(Exception):
            raw.unlink()   # reclaim ~190 MB; keep only the compact table
    for leftover in (hgvs_file, hgvs_file.with_suffix(hgvs_file.suffix + ".part")):
        with contextlib.suppress(Exception):
            leftover.unlink()   # reclaim ~540 MB
    if failed:
        log(f"ClinVar setup INCOMPLETE — failed: {', '.join(failed)}")
        return False
    log("ClinVar setup complete.")
    return True


#: What the evidence-pack downloads call themselves: a plain description of this setup step, with no name or address of anyone's in it. It is not a browser's string and nothing
#: here works around a host that blocks automated downloads: such a host is reported, and the file can be saved in a browser and installed with --evidence-packs-from.
EVIDENCE_PACK_USER_AGENT = ("reference-data-downloader/1.0 (command-line setup step of a local analysis program; fetches public reference files only; "
                            "sends no personal data)")


def _browser_steps(spec) -> str:
    """The sentence a refused download ends with: where the file is, what to name it, and the command that installs it."""
    return (f"Try again later, or open {spec.url} in a browser, save the file as {spec.filename} in a folder, and run: "
            "python setup.py --evidence-packs-from FOLDER")


def _download_refusal(spec, err: dict) -> str:
    """A plain message for a download that did not complete: the reason in words, that nothing was installed, and `_browser_steps`."""
    code = err.get("status")
    if err.get("too_big"):
        why = f"the file is over the {spec.max_bytes:,}-byte limit for it"
    elif code in (401, 403, 429):
        why = f"the host refused the download (HTTP {code}); it may block automated downloads"
    elif code in (404, 410):
        why = f"the host has no file at that address (HTTP {code})"
    elif code:
        why = f"the host answered HTTP {code}"
    elif err.get("timeout"):
        why = "the host did not answer in time"
    else:
        why = f"the connection failed ({err.get('error') or 'no reason given'})"
    return f"{spec.name}: could not be downloaded ({why}). Nothing was installed and any installed copy is kept. {_browser_steps(spec)}"


def _download_pack(EP, pack: str, spec) -> tuple[bool, str]:
    """Download one pack's file into a staging folder and install it. The staging folder is removed whatever happens, and a pack folder that holds nothing (the first
    download failed) is removed with it, so a failed first install leaves no folder behind and a failed refresh leaves the installed copy untouched."""
    stage = EP.pack_dir(pack) / ".incoming"
    shutil.rmtree(stage, ignore_errors=True)          # a staged file or a `.part` of an earlier run is an older copy; fetch afresh
    stage.mkdir(parents=True, exist_ok=True)
    staged = stage / spec.filename
    headers: dict = {}
    err: dict = {}
    try:
        if not download_to(spec.url, staged, label=spec.name, headers_out=headers, user_agent=EVIDENCE_PACK_USER_AGENT, error_out=err,
                           max_bytes=spec.max_bytes, fail_fast=True):
            return False, _download_refusal(spec, err)
        if EP.is_web_page(staged):
            return False, (f"{spec.name}: the host sent a web page instead of the file (a bot challenge or an error page looks like this). "
                           f"Nothing was installed and any installed copy is kept. {_browser_steps(spec)}")
        return EP.install_downloaded(pack, staged, last_modified=headers.get("last-modified"))
    finally:
        shutil.rmtree(stage, ignore_errors=True)
        with contextlib.suppress(OSError):
            EP.pack_dir(pack).rmdir()                 # only an empty folder goes: an installed pack's files stay


def _install_saved_pack(EP, pack: str, spec, folder: Path) -> tuple[bool, str]:
    """Install one pack from the file a person saved in `folder` under the pack's expected name, checked exactly as a download is (its pinned SHA-256, or its columns for a
    file the source rewrites in place). Nothing is fetched; the saved file is only read."""
    saved = folder / spec.filename
    if not saved.is_file():
        return False, (f"{spec.name}: {spec.filename} is not in {folder}. Save the file from {spec.url} under that name there. "
                       "Nothing was installed and any installed copy is kept.")
    return EP.install_downloaded(pack, saved)


def setup_evidence_packs(force: bool = False, source: Path | str | None = None) -> bool:
    """Install the optional evidence packs (`core/evidence_packs.py`): small public tables that add gene-level and variant-level context beside findings the program already reports.

    ClinGen dosage sensitivity (CC0), Gene2Phenotype (EMBL-EBI terms; the OMIM and MIM columns are dropped as it is read in), the MANE transcript set (NCBI), GenCC (CC0;
    its OMIM columns are dropped as it is read in, and its raw 26 MB export is not kept), ClinGen clinical actionability (CC0; the adult and the pediatric export, each read in
    for the overall score and ClinGen's record address only), CIViC (CC0; the germline evidence only, matched exactly or by class) and the regional missense constraint table (the gnomAD
    v2.1.1 release's CC0 terms; amino-acid spans and counts only) are each downloaded once, from the one official URL pinned in `core/evidence_packs.PACKS`; every one but
    GenCC's is under 5 MB. ClinGen gene-disease validity downloads nothing: its record
    switches on the display of the extract that ships in `data/clingen/`. A file that does not match its pin (a release-named file) or whose columns are not the expected
    ones is refused and an installed copy is kept; the download goes to a staging folder first. An installed pack is skipped unless `force`.

    A host that refuses the download (an HTTP 403 bot challenge, a timeout, a web page in place of the file) is reported in plain words with the file's address and the way to
    install it from a copy saved in a browser: with `source`, a folder, the saved file is looked for there under the pack's expected name and checked exactly as a download is;
    nothing is fetched then. The requests carry `EVIDENCE_PACK_USER_AGENT`. Returns False when any pack that was asked for could not be installed."""
    from core import evidence_packs as EP
    log("Optional evidence packs (gene-level and variant-level context only; nothing here changes a finding or a value) ...")
    folder = Path(source).expanduser() if source else None
    if folder is not None and not folder.is_dir():
        log(f"  WARNING: {folder} is not a folder; nothing was installed. Put the files you saved from each pack's address in one folder and name it.")
        return False
    failed: list[str] = []
    for pack in EP.PACK_ORDER:
        spec = EP.PACKS[pack]
        if not force and EP.installed(pack):
            log(f"  [skip] {spec.name} is already installed")
            continue
        if spec.url is None:
            ok, msg = EP.install_bundled(pack)
        elif folder is not None:
            ok, msg = _install_saved_pack(EP, pack, spec, folder)
        else:
            ok, msg = _download_pack(EP, pack, spec)
        log(f"  {msg}" if ok else f"  WARNING: {msg}")
        if not ok:
            failed.append(spec.name)
    if failed:
        log(f"Evidence packs INCOMPLETE -- not installed: {', '.join(failed)}")
        return False
    log("Evidence packs complete.")
    return True


def setup_ancestry() -> None:
    """Set up 1000 Genomes AIMs reference for PCA-based ancestry."""
    log("Ancestry reference setup ...")
    ANCESTRY_DIR.mkdir(parents=True, exist_ok=True)

    # We need 1000G genotypes at a set of ancestry-informative markers (AIMs).
    # The cleanest source is the 1000G Phase 3 chr-merged plink dataset filtered
    # to a curated AIMs panel. To keep this script self-contained we ship a list
    # of well-established AIMs that the ancestry module looks up against any
    # 1000G genotype data the user provides.

    aims_list = ANCESTRY_DIR / "aims_panel.tsv"
    if not aims_list.exists():
        # Embed a small curated AIMs set as a starter. Real PCA needs many more,
        # but this gets the framework working.
        aims = [
            ("rs3827760", "EDAR",     "EAS/AMR-informative"),
            ("rs1426654", "SLC24A5",  "EUR/SAS pigmentation"),
            ("rs16891982", "SLC45A2", "EUR pigmentation"),
            ("rs12913832", "HERC2",   "EUR eye color"),
            ("rs1805007",  "MC1R",    "EUR red hair"),
            ("rs1042602",  "TYR",     "EUR pigmentation"),
            ("rs17822931", "ABCC11",  "EAS/AMR earwax"),
            ("rs1129038",  "HERC2",   "EUR blue eye tag"),
            ("rs2402130",  "EDAR",    "EAS hair thickness"),
            ("rs671",      "ALDH2",   "EAS alcohol flush"),
            ("rs1229984",  "ADH1B",   "EAS ADH1B fast"),
            ("rs2814778",  "DARC",    "AFR Duffy null"),
            ("rs4988235",  "LCT",     "EUR lactase persistence"),
            ("rs182549",   "MCM6",    "EUR lactase tag"),
        ]
        with open(aims_list, "w") as f:
            f.write("rsid\tgene\tnote\n")
            for r in aims:
                f.write("\t".join(r) + "\n")
        log(f"  curated AIMs panel written: {aims_list}")

    readme = ANCESTRY_DIR / "README.txt"
    readme.write_text(
        "Ancestry reference data\n"
        "=======================\n\n"
        "The PCA-based ancestry module needs 1000 Genomes Phase 3 genotypes at\n"
        "ancestry-informative markers. Options for obtaining this:\n\n"
        "1. Use 23andMe/AncestryDNA's pre-computed ancestry — usually more\n"
        "   accurate than chip-based PCA against 1000G.\n\n"
        "2. Run `plink2 --vcf ALL.chr<N>.phase3.vcf.gz --extract aims_panel.tsv\n"
        "    --make-bed --out kgp_aims_chr<N>` for each chromosome, then merge.\n\n"
        "3. Download the curated AIMs panel from the 23andMe lab\n"
        "   public datasets or HGDP+1000G merged data.\n\n"
        "The module gracefully degrades to a small-AIMs heuristic when full\n"
        "1000G genotype data is not present.\n"
    )
    log(f"  README written: {readme}")
    log("Ancestry setup complete (curated AIMs only; see README for full PCA).")


# ── Archaic-segment table (optional; Sprime calls, Browning et al. 2018, CC BY 4.0, GRCh37) ──
# The twenty per-population archives sit on Mendeley Data behind the host's bot challenge (an HTTP 403 with cf-mitigated: challenge), which an installer must not
# try to get past: so this installer downloads nothing. A person downloads the files in a browser from ARCHAIC_PAGE (its "Download All" gives one zip) and names the
# folder or the zip with --archaic-from, or puts the archives in reference/archaic/source/. The build (tools/builders/build_sprime_archaic.py) checks each file against
# the size and SHA-256 the dataset's listing records, merges the populations and writes reference/archaic/sprime_grch37.npz. Nothing is sent anywhere.
ARCHAIC_PAGE = "https://data.mendeley.com/datasets/y7hyt83vxr/1"
ARCHAIC_TABLE_NAME = "sprime_grch37.npz"


def setup_archaic(source: Path | str | None = None, force: bool = False) -> bool:
    """Build the optional archaic-segment table from the Sprime archives the person downloaded (49.5 MB, CC BY 4.0, GRCh37). True when the table is in place.
    False, with what to do, when the archives are not there or are not the pinned files: nothing is written then. A table already present is left alone unless `force`."""
    log("Archaic-segment table (optional; Sprime calls, Browning et al. 2018, CC BY 4.0) ...")
    dest = ARCHAIC_DIR / ARCHAIC_TABLE_NAME
    if dest.exists() and not force:
        log(f"    [skip] {dest.name} already present")
        return True
    src = Path(source).expanduser() if source else ARCHAIC_DIR / "source"
    from tools.builders import build_sprime_archaic as B
    if not src.exists() or not B.find_archives(src):
        log("    The Sprime archives are not downloaded by this installer (the host's bot challenge refuses a program). To install this optional table:")
        log(f"      1. In a browser, open {ARCHAIC_PAGE} and use \"Download All\" (49.5 MB; the twenty *_sprime_results.tar.gz files).")
        log(f"      2. Run `python setup.py --archaic --archaic-from <the downloaded folder or zip>`, or put the files in {ARCHAIC_DIR / 'source'} and run `python setup.py --archaic`.")
        log("    Nothing else in the program needs it; without it the report is unchanged.")
        return False
    return B.build(src, ARCHAIC_DIR, log=log) is not None


def setup_mavedb(force: bool = False) -> bool:
    """Install the optional MaveDB pack (`core/mave_scores.py`): experimental functional-assay scores for the genes the program reports on, from CC0 and
    CC BY 4.0 score sets only, matched exactly to variants the report already lists and shown beside them as research evidence. The download is
    `tools/builders/build_mavedb_pack.py` (MaveDB's public API, about 33 MB gzip-encoded, capped at 150 MB; the MANE v1.5 summary is read from the
    installed MANE evidence pack or fetched from its pinned NCBI address). An installed pack is skipped unless `force`. True when the pack is in place.
    Asked for by name only: it is not part of --all."""
    from core import mave_scores as MV
    log("MaveDB experimental functional-assay scores (optional; CC0 and CC BY 4.0 score sets only; shown beside variants already reported, nothing else changes) ...")
    if not force and MV.installed():
        log(f"  [skip] already installed ({MV.status()[1]}); --mavedb-refresh downloads it again")
        return True
    from tools.builders import build_mavedb_pack as B
    ok, msg = B.build(log=log)
    log(f"  {msg}" if ok else f"  WARNING: {msg}")
    return ok


# ── GRCh38 reference genome ──────────────────────────────────────────────────
# Indel normalization, the CFTR poly-T read, structural-variant review and the
# FASTQ path read reference/genome/GRCh38.fa. The layout the code and tests
# expect is Ensembl's primary assembly: 194 sequences named 1..22, X, Y, MT
# plus unplaced scaffolds (KI270392.1 ...), chromosome 1 = 248,956,422 bp.
GENOME_DIR = REF_DIR / "genome"
GENOME_FASTA = GENOME_DIR / "GRCh38.fa"
GENOME_URL = ("https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/dna/"
              "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz")
GENOME_EXPECT = {"n_sequences": 194, "chr1_length": 248956422}


def _genome_layout(fai: Path) -> dict:
    rows = [ln.split("\t") for ln in fai.read_text().splitlines() if ln]
    lengths = {r[0]: int(r[1]) for r in rows}
    return {"n_sequences": len(rows), "chr1_length": lengths.get("1")}


def setup_genome(force: bool = False) -> bool:
    """Download, decompress and index the GRCh38 primary assembly (~0.9 GB
    download, ~3.1 GB on disk). Idempotent: an indexed FASTA with the expected
    layout is left alone."""
    import gzip as _gz
    import shutil
    fai = GENOME_FASTA.with_suffix(".fa.fai")
    if GENOME_FASTA.exists() and fai.exists() and not force:
        lay = _genome_layout(fai)
        if lay == GENOME_EXPECT:
            log(f"  genome: present ({lay['n_sequences']} sequences)")
            return True
        log(f"  genome: present but layout {lay} != expected {GENOME_EXPECT}; "
            "not overwriting. Pass --genome-refresh to replace it.")
        return False
    if not check_disk_space(GENOME_DIR.parent, 4.5):
        return False
    GENOME_DIR.mkdir(parents=True, exist_ok=True)
    gz = GENOME_DIR / "GRCh38.fa.gz"
    if not download_to(GENOME_URL, gz, label="GRCh38 primary assembly (Ensembl 112)"):
        return False
    log("  decompressing ...")
    tmp = GENOME_FASTA.with_suffix(".fa.part")
    with _gz.open(gz, "rb") as fi, open(tmp, "wb") as fo:
        shutil.copyfileobj(fi, fo, length=1 << 22)
    tmp.replace(GENOME_FASTA)
    try:
        import pysam
    except Exception:
        log("    ERROR: pysam not installed - run `pip install pysam`, then rerun --genome.")
        return False
    log("  indexing ...")
    pysam.faidx(str(GENOME_FASTA))
    lay = _genome_layout(fai)
    if lay != GENOME_EXPECT:
        log(f"    ERROR: downloaded genome layout {lay} != expected {GENOME_EXPECT}")
        return False
    log(f"  genome: ready ({lay['n_sequences']} sequences)")
    return True


# ── GRCh37 reference genome (RC9 step 2, 2026-12-04, ledger E-713) ───────────
# ExpansionHunter and the CHIP caller read flanks and bases from a FASTA of the alignment's own build. For a GRCh37 alignment that is the 1000 Genomes
# hs37d5 (GRCh37 plus the decoy sequence; bare contig names 1..22, X, Y, MT, the GL scaffolds and hs37d5), pinned here by size and SHA-256 so a different
# or damaged file is refused. The source is the project's public mirror; the file's gzip stream carries a few trailing bytes after its last member, which the
# decompressor below ignores (`gzip -t` reports "trailing garbage ignored"; the decoded FASTA is complete and is checked by its layout and SHA-256).
GENOME37_FASTA = GENOME_DIR / "hs37d5.fa"
GENOME37_URL = "https://1000genomes.s3.amazonaws.com/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz"
GENOME37_GZ_BYTES = 901_788_727
GENOME37_GZ_SHA256 = "2555eae3e0dda43c50b70741883d6cd28346cc8286c23e0fa37fb3788c5e6e37"
GENOME37_SHA256 = "65add55817fc9a5de8221caf36e84bf8670f94bef9cff7889093692b271a765d"
GENOME37_EXPECT = {"n_sequences": 86, "chr1_length": 249250621}


def _sha256_of(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


def _gunzip_ignoring_trailing_bytes(gz: Path, out: Path) -> None:
    """Decode a gzip file member by member and stop at bytes that are not a member (the pinned hs37d5.fa.gz ends with a few)."""
    import zlib
    with open(gz, "rb") as fi, open(out, "wb") as fo:
        d = zlib.decompressobj(31)
        while True:
            block = fi.read(1 << 22)
            if not block:
                break
            data = block
            while data:
                try:
                    fo.write(d.decompress(data))
                except zlib.error:
                    return                                   # not a gzip member: the trailing bytes
                data = d.unused_data
                if data or d.eof:
                    d = zlib.decompressobj(31)


def setup_genome37(force: bool = False) -> bool:
    """Download, verify, decompress and index the pinned GRCh37 hs37d5 assembly (~0.9 GB download, ~3.2 GB on disk). Idempotent: an indexed FASTA with the pinned layout and SHA-256 is left alone."""
    fai = GENOME37_FASTA.with_suffix(".fa.fai")
    if GENOME37_FASTA.exists() and fai.exists() and not force:
        if _genome_layout(fai) == GENOME37_EXPECT:
            log("  genome37: present (86 sequences)")
            return True
        log("  genome37: present but its layout is not the pinned one; not overwriting. Pass --genome-refresh to replace it.")
        return False
    if not check_disk_space(GENOME_DIR.parent, 4.5):
        return False
    GENOME_DIR.mkdir(parents=True, exist_ok=True)
    gz = GENOME_DIR / "hs37d5.fa.gz"
    if not download_to(GENOME37_URL, gz, label="GRCh37 hs37d5 (1000 Genomes)"):
        return False
    if gz.stat().st_size != GENOME37_GZ_BYTES or _sha256_of(gz) != GENOME37_GZ_SHA256:
        log("    ERROR: the downloaded hs37d5.fa.gz is not the pinned file (size or SHA-256); not used")
        return False
    log("  decompressing ...")
    tmp = GENOME37_FASTA.with_suffix(".fa.part")
    _gunzip_ignoring_trailing_bytes(gz, tmp)
    if _sha256_of(tmp) != GENOME37_SHA256:
        log("    ERROR: the decompressed hs37d5.fa does not match its pinned SHA-256; not used")
        tmp.unlink(missing_ok=True)
        return False
    tmp.replace(GENOME37_FASTA)
    try:
        import pysam
    except Exception:
        log("    ERROR: pysam not installed - run `pip install pysam`, then rerun --genome37.")
        return False
    log("  indexing ...")
    pysam.faidx(str(GENOME37_FASTA))
    lay = _genome_layout(fai)
    if lay != GENOME37_EXPECT:
        log(f"    ERROR: downloaded genome layout {lay} != expected {GENOME37_EXPECT}")
        return False
    log(f"  genome37: ready ({lay['n_sequences']} sequences)")
    return True


def check_reference_assets() -> dict[str, bool]:
    """Report every reference asset the features and tests read, without
    downloading anything. A missing asset is a skipped feature or a failing
    test on a fresh checkout, so it is named here rather than discovered."""
    fai = GENOME_FASTA.with_suffix(".fa.fai")
    cv = REF_DIR / "clinvar" / "clinvar_plp_grch38.tsv.gz"
    status = {
        "genome GRCh38.fa + .fai (setup.py --genome)":
            GENOME_FASTA.exists() and fai.exists() and _genome_layout(fai) == GENOME_EXPECT,
        "ClinVar GRCh38 table (setup.py --clinvar)": cv.exists(),
        "ClinVar table carries the consequence (mc) column": _clinvar_has_mc(cv),
        "AlphaMissense hg38 (setup.py --alphamissense)":
            (REF_DIR / "alphamissense" / "AlphaMissense_hg38.tsv.gz.tbi").exists(),
        "gnomAD allele frequencies (setup.py --gnomad)":
            (REF_DIR / "gnomad" / "gnomad.af_only.hg38.vcf.gz.tbi").exists(),
        "PGS Catalog scores (setup.py --pgs)": any(PGS_DIR.glob("*.txt.gz")),
    }
    log("Reference assets:")
    for name, ok in status.items():
        log(f"  [{'ok' if ok else 'MISSING'}] {name}")
    _log_evidence_packs()
    return status


def _log_evidence_packs() -> None:
    """The optional evidence packs, one line each. They are optional, so a pack that is not installed is not a missing asset and is not in the returned status."""
    from core import evidence_packs as EP
    log("Optional evidence packs (setup.py --evidence-packs):")
    for pack in EP.PACK_ORDER:
        state, detail = EP.status(pack)
        log(f"  [{'ok' if state == 'installed' else state}] {EP.PACKS[pack].name}" + (f" ({detail})" if detail else ""))


def _log_mavedb() -> None:
    """The optional MaveDB pack, one line. Optional, so a pack that is not installed is not a missing asset."""
    from core import mave_scores as MV
    state, detail = MV.status()
    log(f"  [{'ok' if state == 'installed' else state}] MaveDB functional-assay scores (setup.py --mavedb)" + (f" ({detail})" if detail else ""))


def _clinvar_has_mc(table: Path) -> bool:
    """Whether a distilled ClinVar table carries the consequence (mc) column,
    which the loss-of-function gate reads."""
    import gzip as _gz
    try:
        with _gz.open(table, "rt") as fh:
            head = fh.readline().lower().lstrip("#").split("\t")
    except (OSError, EOFError):
        return False
    return "mc" in [h.strip() for h in head]


# ── Setup manifest: what this machine has ────────────────────────────────────
# reference/setup_manifest.json is the one record of what is installed and
# where it lives: every reference asset the program reads, the pinned external
# tools and Java. Every install or refresh run rewrites it at the end, the
# weekly ClinVar refresh included; nothing in the program reads it. Until
# 2026-10-30 it held four fields (the Beagle files, a GRCh37 PGS count, an
# ancestry marker list that no code reads, and whether the genome was indexed),
# so the ClinVar release, the predictor tables, the GRCh38 PGS files, the BWA
# index, the pinned tools and Java were recorded nowhere. Each section reads
# the paths the pipeline itself reads; tests/unit/test_setup_inventory.py holds
# the two together. 2026-12-13: the ancestry section now names the principal-component
# panel the pipeline reads (`kgp_pca_panel.npz`, with the older `kgp_aims.npz` beside it),
# and the optional archaic-segment table, the GRCh37 genome, the PGS allele frequencies
# and the research-only scores, each installed by a flag above, are recorded too.

MANIFEST_NAME = "setup_manifest.json"
#: The modules that run a pinned external tool; each names its tool in TOOL_KEY (a module that runs several, such as the mitochondrial scan, names them in TOOL_KEYS).
#: A tool two modules run (GATK: CHIP and the germline GVCF) is recorded once, under the first module that names it.
TOOL_ADAPTERS = ("core.chip_reads", "core.cyp2d6_cyrius", "core.germline_calls", "core.hla_t1k", "core.mito_reads", "core.pharmcat_calls", "core.repeat_eh", "core.smn_calls")
_MANIFEST_ABOUT = (
    "What setup.py found installed the last time it ran: every reference asset the program reads, the pinned "
    "external tools and Java. setup.py rewrites this file at the end of every install or refresh run, the weekly "
    "ClinVar refresh included (not --check); nothing in the program reads it. Sizes and modification times (UTC) "
    "describe this machine; ~ is the home directory.")


def _home(text: str) -> str:
    """`text` with the home directory written as ~, so the record names no user."""
    return text.replace(str(Path.home()), "~")


def _scrub(obj):
    """A nested record with the home directory written as ~ in every string, error messages included."""
    if isinstance(obj, dict):
        return {k: _scrub(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_scrub(v) for v in obj]
    return _home(obj) if isinstance(obj, str) else obj


def _facts(p: Path) -> dict:
    """Whether a file is there (through any link) and, if it is, its size and modification time in UTC."""
    try:
        st = p.stat()
    except OSError:
        return {"present": False}
    return {"present": True, "bytes": st.st_size,
            "modified": time.strftime("%Y-%m-%dT%H:%MZ", time.gmtime(st.st_mtime))}


def _rel(p: Path) -> str:
    """A path inside reference/ as the program names it, so the record reads the same in every checkout."""
    try:
        return "reference/" + p.relative_to(REF_DIR).as_posix()
    except ValueError:
        return _home(str(p))


def _locations() -> dict:
    """Where each folder in reference/ really is. The large assets are links into one shared store, so a
    folder that is a real directory here may be the only copy, and a broken link is a missing asset."""
    out: dict = {}
    if REF_DIR.is_dir():
        for d in sorted(REF_DIR.iterdir()):
            if d.is_symlink():
                out[d.name] = "link to " + _home(os.path.realpath(d)) + ("" if d.exists() else " (broken)")
            elif d.is_dir():
                out[d.name] = "folder in this checkout"
    return out


def _beagle_record(absent: list[str]) -> dict:
    rec = {
        "jar": (BEAGLE_DIR / BEAGLE_JAR_NAME).exists(),
        "ref_panels_present": sum(
            1 for c in [str(i) for i in range(1, 23)] + ["X"]
            if (BEAGLE_DIR / f"chr{c}.1kg.phase3.v5a.b37.bref3").exists()
        ),
        "maps_present": any(BEAGLE_DIR.glob("plink.chr*.GRCh37.map")),
    }
    if not (rec["jar"] and rec["ref_panels_present"] == 23 and rec["maps_present"]):
        absent.append("Beagle jar, panels or maps (imputation with --impute; setup.py --beagle)")
    return rec


def _pgs_record(absent: list[str]) -> dict:
    ids = [info["pgs_id"] for info in PGS_CONDITIONS.values()]
    have = {b: [i for i in ids if (PGS_DIR / f"{i}_hmPOS_{b}.txt.gz").exists()] for b in ("GRCh37", "GRCh38")}
    missing = {b.lower(): [i for i in ids if i not in have[b]] for b in have}
    rec = {
        "files_present": len(have["GRCh37"]), "expected": len(ids),
        "grch38_files_present": len(have["GRCh38"]),
        "bytes": sum(_facts(PGS_DIR / f"{i}_hmPOS_{b}.txt.gz").get("bytes", 0) for b in have for i in have[b]),
        "missing": missing,
        "note": ("setup.py --pgs downloads only the GRCh37 files. The GRCh38 files, which score a GRCh38 genome "
                 "by position, are added by hand; without one, that score falls back to matching by rsID."),
    }
    if missing["grch37"]:
        absent.append(f"PGS GRCh37 files {', '.join(missing['grch37'])} (setup.py --pgs)")
    if missing["grch38"]:
        absent.append(f"PGS GRCh38 files {', '.join(missing['grch38'])} (added by hand)")
    research = [info["pgs_id"] for info in RESEARCH_PGS.values()]            # the research-only scores `--pgs` also fetches, on both builds
    rec["research_only"] = {b.lower(): {i: (PGS_DIR / f"{i}_hmPOS_{b}.txt.gz").exists() for i in research} for b in ("GRCh37", "GRCh38")}
    for b in ("GRCh37", "GRCh38"):
        gone = [i for i in research if not (PGS_DIR / f"{i}_hmPOS_{b}.txt.gz").exists()]
        if gone:
            absent.append(f"research-only PGS {b} files {', '.join(gone)} (setup.py --pgs)")
    return rec


def _ancestry_record(absent: list[str]) -> dict:
    """The ancestry reference the pipeline reads first, the 1000 Genomes principal-component panel (`ancestry/pc_panel.py`), and the older matrix it falls back to.
    Until 2026-12-13 this named only `kgp_aims.npz`, which nothing builds, so an installed panel was reported absent."""
    from ancestry.pc_panel import PANEL_NAME
    panel = ANCESTRY_DIR / PANEL_NAME
    older = ANCESTRY_DIR / "kgp_aims.npz"
    rec: dict = {"pca_matrix": {
        "file": _rel(panel), **_facts(panel),
        "note": ("Individual-level 1000 Genomes genotypes at ancestry markers: the principal-component panel the ancestry call and the polygenic percentile calibration read. "
                 "setup.py --ancestry does not build it; it is built once with tools/builders/build_kgp_pca_panel.py. Without it the ancestry module falls back to the older matrix, "
                 "then to a small marker panel that makes no superpopulation call."),
    }, "older_matrix": {
        "file": _rel(older), **_facts(older),
        "note": "The older full-PCA matrix (ancestry/pca.py reads it only when the panel above is not usable); nothing in this repository builds it.",
    }, "aims_list": {
        "file": _rel(ANCESTRY_DIR / "aims_panel.tsv"), **_facts(ANCESTRY_DIR / "aims_panel.tsv"),
        "note": "The 14-marker list that setup.py --ancestry writes (with a README); no code reads it, so its absence is not a gap.",
    }}
    if not rec["pca_matrix"]["present"]:
        absent.append(f"ancestry PCA panel {_rel(panel)} (tools/builders/build_kgp_pca_panel.py; setup.py --ancestry does not build it)")
    return rec


def _archaic_record(absent: list[str]) -> dict:
    """The optional archaic-segment table (`setup.py --archaic`): present or not, and, when present, what the table says it was built from."""
    from ancestry.archaic_pack import PACK_NAME
    table = ARCHAIC_DIR / PACK_NAME
    rec: dict = {"sprime_table": {
        "file": _rel(table), **_facts(table),
        "note": ("Optional, GRCh37 only: the Sprime archaic-segment calls (Browning et al. 2018, CC BY 4.0) merged into one table, for the Deep Ancestry section's count of "
                 "archaic-matching alleles. Built from files you download yourself; without it the report is unchanged."),
    }}
    if rec["sprime_table"]["present"]:
        try:
            import numpy as np
            with np.load(table, allow_pickle=False) as z:
                meta = json.loads(str(z["meta"]))
            rec["sprime_table"].update({"built": meta.get("built"), "sites": meta.get("counts", {}).get("sites"), "regions": meta.get("counts", {}).get("regions"),
                                        "populations": len(meta.get("populations", [])), "source": meta.get("source", {}).get("doi"), "license": meta.get("source", {}).get("license")})
        except (OSError, ValueError, KeyError):
            rec["sprime_table"]["readable"] = False
            absent.append(f"archaic-segment table {_rel(table)} is present but cannot be read (rebuild: setup.py --archaic --archaic-from <the downloaded files>)")
    else:
        absent.append(f"archaic-segment table {_rel(table)} (optional; setup.py --archaic)")
    return rec


def _genome37_record(absent: list[str]) -> dict:
    """The pinned GRCh37 hs37d5 assembly (`--genome37`), read for an alignment of that build."""
    fai = GENOME37_FASTA.with_suffix(".fa.fai")
    rec: dict = {"fasta_indexed": GENOME37_FASTA.exists() and fai.exists(), "source": GENOME37_URL, "fasta": _facts(GENOME37_FASTA), "index": _facts(fai),
                 "download_kept": _facts(GENOME37_FASTA.with_suffix(".fa.gz"))}
    if fai.exists():
        lay = _genome_layout(fai)
        rec["layout"] = {**lay, "matches_expected": lay == GENOME37_EXPECT}
    if not rec["fasta_indexed"]:
        absent.append("GRCh37 hs37d5 genome FASTA or its index (optional, for a GRCh37 alignment; setup.py --genome37)")
    elif not rec.get("layout", {}).get("matches_expected"):
        absent.append("GRCh37 hs37d5 genome with the pinned layout (setup.py --genome37 --genome-refresh)")
    return rec


def _pgs_af_record(absent: list[str]) -> dict:
    """The effect-allele frequencies built from the 1000 Genomes phase 3 sites (`--pgs-af`) for the scores whose files publish none."""
    d = REF_DIR / "pgs_af"
    files = sorted(d.glob("*.tsv.gz")) if d.is_dir() else []
    rec: dict = {"files_present": len(files), "bytes": sum(_facts(f).get("bytes", 0) for f in files),
                 "sites_download_kept": _facts(REF_DIR / "kg_phase3_sites" / "sites.vcf.gz")}
    if not files:
        absent.append("PGS allele frequencies reference/pgs_af (setup.py --pgs-af)")
    return rec


def _genome_record(absent: list[str]) -> dict:
    from tools.run.fastq_to_bam import BWA_INDEX_SUFFIXES
    fai = GENOME_FASTA.with_suffix(".fa.fai")
    rec: dict = {
        "fasta_indexed": GENOME_FASTA.exists() and fai.exists(), "source": GENOME_URL,
        "fasta": _facts(GENOME_FASTA), "index": _facts(fai),
        "download_kept": _facts(GENOME_FASTA.with_suffix(".fa.gz")),
    }
    if fai.exists():
        lay = _genome_layout(fai)
        rec["layout"] = {**lay, "matches_expected": lay == GENOME_EXPECT}
    parts = {s: _facts(Path(str(GENOME_FASTA) + s)) for s in BWA_INDEX_SUFFIXES}
    rec["bwa_index"] = {"present": all(f["present"] for f in parts.values()),
                        "bytes": sum(f.get("bytes", 0) for f in parts.values()),
                        "missing": [s for s, f in parts.items() if not f["present"]]}
    if not rec["fasta_indexed"]:
        absent.append("GRCh38 genome FASTA or its index (setup.py --genome)")
    elif not rec.get("layout", {}).get("matches_expected"):
        absent.append("GRCh38 genome with the expected layout (setup.py --genome-refresh)")
    if not rec["bwa_index"]["present"]:
        absent.append("BWA index of the GRCh38 genome (FASTQ input only; the first FASTQ run builds it)")
    return rec


def _clinvar_record(absent: list[str]) -> dict:
    d = REF_DIR / "clinvar"
    rec: dict = {}
    for build in ("grch38", "grch37"):
        table = d / f"clinvar_plp_{build}.tsv.gz"
        meta: dict = {}
        with contextlib.suppress(OSError, ValueError):
            loaded = json.loads((d / f"clinvar_plp_{build}.meta.json").read_text())
            meta = loaded if isinstance(loaded, dict) else {}
        rec[build] = {
            "table": _facts(table), "release": meta.get("source_last_modified"),
            "distilled": meta.get("distilled"), "rows": meta.get("rows"), "watch_rows": meta.get("watch_rows"),
            "consequence_column": _clinvar_has_mc(table),
            "watch_table": _facts(d / f"clinvar_watch_{build}.tsv.gz"),
        }
        if not rec[build]["table"]["present"]:
            absent.append(f"ClinVar {build} table (setup.py --clinvar)")
            continue
        if not rec[build]["consequence_column"]:
            absent.append(f"ClinVar {build} consequence (mc) column (setup.py --clinvar-refresh)")
        if not rec[build]["watch_table"]["present"]:
            absent.append(f"ClinVar {build} watch table (setup.py --clinvar)")
    archived: dict = {}
    for p in (d / "archive").glob("clinvar_plp_*.meta.json"):
        m = re.fullmatch(r"clinvar_plp_(grch3[78])_(\d{8})\.meta\.json", p.name)
        if m:
            archived.setdefault(m.group(1), []).append(m.group(2))
    rec["archive"] = {b: {"releases": len(v), "oldest": min(v), "newest": max(v)}
                      for b, v in sorted(archived.items())}
    return rec


def _predictors_record(absent: list[str]) -> dict:
    from risk.novel_variants import _registry, table_build
    rec: dict = {}
    for p in _registry():
        hits = sorted((REF_DIR / p.subdir).glob(p.glob)) if p.glob else []
        rec[p.name] = {"license": p.license, "present": bool(hits), "files": [
            {"file": _rel(h), **_facts(h), "build": table_build(str(h)),
             "indexed": Path(str(h) + ".tbi").exists()} for h in hits]}
        if not hits:
            absent.append(f"{p.name} table (setup.py --{p.name.lower()})")
    return rec


def _tools_record(absent: list[str]) -> dict:
    import importlib

    from core.caller_licensing import DEPENDENCIES
    from core.external_callers import TOOLS_ROOT, ToolRefused, resolve_tool
    rec: dict = {"location": _home(str(TOOLS_ROOT))}
    for module in TOOL_ADAPTERS:
        adapter = importlib.import_module(module)
        for key in getattr(adapter, "TOOL_KEYS", None) or (adapter.TOOL_KEY,):
            if key in rec:                                     # already recorded under an earlier module
                continue
            dep = DEPENDENCIES[key]
            entry: dict = {"name": dep.name, "pinned": dep.pinned_version, "used_by": module}
            try:
                tool = resolve_tool(key)
            except ToolRefused as e:
                entry.update(status="not usable", reason=str(e))
                absent.append(f"{dep.name} {dep.pinned_version} (pinned tool, used by {module})")
            else:
                entry["status"] = "ready"
                index = getattr(adapter, "INDEX", None)      # a tool that needs a built index names it (T1K's HLA reference)
                if index:
                    idx = tool.root.joinpath(*index)
                    entry["index"] = {"file": _home(str(idx)), **_facts(idx)}
                    if not entry["index"]["present"]:
                        absent.append(f"{dep.name} index {'/'.join(index)} (built with the tool; see {module})")
            rec[key] = entry
    return rec


def _evidence_packs_record(absent: list[str]) -> dict:
    """The optional evidence packs: whether each is installed, its version and retrieval date, and its files. Optional, so a pack that is not installed is not listed
    under `absent`."""
    from core import evidence_packs as EP
    rec: dict = {}
    for pack in EP.PACK_ORDER:
        state, detail = EP.status(pack)
        entry: dict = {"name": EP.PACKS[pack].name, "state": state}
        info = EP.record(pack)
        if info is not None:
            entry.update(version=info.get("version"), retrieved=info.get("retrieved"), installed=info.get("installed"), matches_pinned_copy=info.get("matches_pinned_copy"),
                         files=[{"file": _rel(EP.pack_dir(pack) / f["name"]), "bytes": f["bytes"], "sha256": f["sha256"]} for f in info["files"]])
        elif state == "damaged":
            entry["why"] = detail
        rec[pack] = entry
    return rec


def _mavedb_record(absent: list[str]) -> dict:
    """The optional MaveDB pack: whether it is installed, when its score sets were read, how many, and its file. Optional, so a pack that is not
    installed is not listed under `absent`."""
    from core import mave_scores as MV
    state, detail = MV.status()
    entry: dict = {"name": "MaveDB experimental functional-assay scores", "state": state}
    rec = MV.record()
    if rec is not None:
        entry.update(retrieved=rec.get("retrieved"), installed=rec.get("installed"), score_sets=len(rec["sets"]), scores=rec.get("rows"),
                     licenses=sorted({(s.get("license") or {}).get("short") or "" for s in rec["sets"].values()}),
                     files=[{"file": _rel(MV.pack_dir() / f["name"]), "bytes": f["bytes"], "sha256": f["sha256"]} for f in rec["files"]])
    elif state in ("damaged", "refused"):
        entry["why"] = detail
    return entry


def _java_runs() -> bool:
    """Whether `java -version` succeeds from the PATH. macOS ships /usr/bin/java as a stub that only reports that
    no runtime is installed, so finding `java` on the PATH proves nothing."""
    try:
        return subprocess.run(["java", "-version"], capture_output=True, timeout=10).returncode == 0
    except (OSError, subprocess.SubprocessError):
        return False


def _java_record(absent: list[str]) -> dict:
    """The two ways the program finds Java: Beagle runs `java` from the PATH, and the pinned Java callers look
    for a Java 17 home (core.external_callers.java_home). A Homebrew OpenJDK is not on the PATH unless linked,
    so one can be found while the other is not."""
    from core.external_callers import java_home
    rec = {"on_path_runs": _java_runs(), "java17_home": java_home()}
    if not rec["on_path_runs"]:
        absent.append("Java on the PATH (Beagle imputation runs `java`"
                      + ("; a Java 17 home is installed but is not on the PATH)" if rec["java17_home"] else ")"))
    return rec


def inventory() -> dict:
    """Every reference asset the program reads, the pinned tools and Java, as found now. Each section is built on
    its own: one that fails (a module that will not import on a fresh machine, say) is recorded as an error, and
    the rest are still written."""
    absent: list[str] = []
    inv: dict = {"_about": _MANIFEST_ABOUT, "absent": absent}
    try:
        inv["locations"] = _locations()
    except Exception as e:
        inv["locations"] = {"error": f"{type(e).__name__}: {e}"}
    for key, section in (("beagle", _beagle_record), ("pgs_catalog", _pgs_record), ("pgs_af", _pgs_af_record), ("ancestry", _ancestry_record),
                         ("archaic", _archaic_record), ("genome", _genome_record), ("genome37", _genome37_record), ("clinvar", _clinvar_record),
                         ("predictors", _predictors_record), ("evidence_packs", _evidence_packs_record), ("mavedb", _mavedb_record), ("tools", _tools_record),
                         ("java", _java_record)):
        try:
            inv[key] = section(absent)
        except Exception as e:
            inv[key] = {"error": f"{type(e).__name__}: {e}"}
            absent.append(f"{key}: not inventoried ({type(e).__name__})")
    return inv


def write_manifest(path: Path | None = None) -> None:
    """Write the inventory to reference/setup_manifest.json, or to `path`. It is built in full and then moved
    into place, so a failure partway never leaves a truncated file where the last good one was."""
    dest = Path(path) if path is not None else REF_DIR / MANIFEST_NAME
    text = json.dumps(_scrub(inventory()), indent=2) + "\n"
    tmp = dest.with_name(dest.name + ".part")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, dest)
    log(f"  manifest written: {dest}")


# ── Phase-3 predictor tables ─────────────────────────────────────────────────
# Offline pathogenicity predictors for the novel-variant screen. Each is
# download -> (transform) -> tabix-index. Licenses are surfaced so a commercial
# evaluation can drop the non-commercial ones (--commercial-safe).

_AM_URLS = {
    "hg38": "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz",
    "hg19": "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg19.tsv.gz",
}
_REVEL_URL = "https://rothsj06.dmz.hpc.mssm.edu/revel-v1.3_all_chromosomes.zip"
_GNOMAD_AF_HG38 = ("https://storage.googleapis.com/gatk-best-practices/"
                   "somatic-hg38/af-only-gnomad.hg38.vcf.gz")
# GATK's Mutect2 allele-frequency-only gnomAD sites for the b37 (GRCh37) reference. Unlike GRCh38's it is published as a plain VCF only: 14,062,778,952 bytes
# by a HEAD request on 2026-12-06, with no .gz and no tabix index at the bucket, so setup_gnomad_b37 bgzips and indexes it here. The installed name carries
# `b37` because risk.novel_variants.table_build reads a table's build from its file name, and the GRCh38 table is refused for a GRCh37 genome.
_GNOMAD_AF_B37 = ("https://storage.googleapis.com/gatk-best-practices/"
                  "somatic-b37/af-only-gnomad.raw.sites.vcf")
_GNOMAD_B37_NAME = "gnomad.af_only.b37.vcf.gz"
_GNOMAD_B37_DISK_GB = 18.0              # the plain VCF (14.1 GB) and its bgzipped copy (about 3.2 GB) exist together while it is compressed
_GRCH37_NAMES = ("hg19", "grch37", "b37")
# REVEL's zip (667,102,707 bytes by a HEAD request on 2026-12-06; one CSV of about 6.5 GB inside) lists every variant at BOTH its hg19 and its GRCh38 position, so the GRCh37 table is made from
# the same download as the GRCh38 one, by reading the hg19 column. The installed name carries `grch37` for the reason the gnomAD one carries `b37`: risk.novel_variants.table_build reads a table's
# build from its file name, and the registry glob `revel*.tsv.gz` picks the table whose name declares the input's build. REVEL's terms are NON-COMMERCIAL, as for the GRCh38 table.
_REVEL_B37_NAME = "revel_grch37.tsv.gz"
_REVEL_B37_DISK_GB = 10.0               # the zip (0.7 GB), the unsorted and the sorted slim TSV (about 2.5 GB each) and the bgzipped table (0.4 GB) exist together while it is built


def _ensure_bgzip_tabix(gz_path: Path, seq_col: int, start_col: int,
                        end_col: int, meta_char: str = "#") -> bool:
    """Guarantee gz_path is bgzipped + tabix-indexed. Recompresses plain gzip if
    needed (a large decompress/recompress cycle). Returns True on success."""
    import gzip as _gz
    import shutil
    try:
        import pysam
    except Exception:
        log("    ERROR: pysam not installed — run `pip install pysam`.")
        return False
    if Path(str(gz_path) + ".tbi").exists():
        log(f"    [skip] index present: {gz_path.name}.tbi")
        return True
    try:
        pysam.tabix_index(str(gz_path), seq_col=seq_col, start_col=start_col,
                          end_col=end_col, meta_char=meta_char, force=True)
        log(f"    indexed {gz_path.name}")
        return True
    except Exception as e:
        log(f"    {gz_path.name} not bgzipped ({e}); recompressing (several min) ...")
    raw = gz_path.with_suffix("")
    try:
        with _gz.open(gz_path, "rb") as fin, open(raw, "wb") as fout:
            shutil.copyfileobj(fin, fout, length=1 << 22)
        gz_path.unlink()
        pysam.tabix_compress(str(raw), str(gz_path), force=True)
        raw.unlink()
        pysam.tabix_index(str(gz_path), seq_col=seq_col, start_col=start_col,
                          end_col=end_col, meta_char=meta_char, force=True)
        log(f"    re-bgzipped + indexed {gz_path.name}")
        return True
    except Exception as e:
        log(f"    ERROR indexing {gz_path.name}: {e}")
        return False


def setup_alphamissense(force: bool = False, build: str = "hg38") -> None:
    """AlphaMissense precomputed missense scores (CC BY 4.0 — commercial-OK).

    THE DOWNLOADED FILES CONTRADICT THEIR OWN LICENSE, AND THE FILES ARE WRONG.
    Every AlphaMissense TSV still carries an in-file header reading
    "# Licensed under CC BY-NC-SA 4.0 license". That header is stale. Google
    DeepMind relicensed the PREDICTIONS from CC BY-NC-SA 4.0 to CC BY 4.0 on
    2024-03-13 in commit fe2dc845f93310abd6c1b0e8955d7a96c2144d66 of
    github.com/google-deepmind/alphamissense ("Update AlphaMissense
    predictions database license.", PiperOrigin-RevId 615366287) and never
    refreshed the file headers or the older Zenodo record.

    Recorded here because an auditor who opens the shipped data and reads its
    header will conclude the opposite of the truth, and because a reviewer
    who checks the original 2023 Zenodo record will too. Both are looking at
    superseded statements. The repository license claim is the current one.

    Note the MODEL/code and the PREDICTIONS carry different terms; this
    concerns the predictions only.
    """
    log("AlphaMissense (CC BY 4.0, commercial use OK) ...")
    d = REF_DIR / "alphamissense"
    d.mkdir(parents=True, exist_ok=True)
    url = _AM_URLS.get(build, _AM_URLS["hg38"])
    dest = d / Path(url).name
    if force and dest.exists():
        dest.unlink()
        Path(str(dest) + ".tbi").unlink(missing_ok=True)
    if not download_to(url, dest, label=dest.name):
        return
    _ensure_bgzip_tabix(dest, seq_col=0, start_col=1, end_col=1)


def setup_gnomad(force: bool = False, build: str = "hg38") -> bool | None:
    """gnomAD allele frequencies (open license). Uses GATK's compact AF-only
    GRCh38 sites VCF (already bgzipped + tabix-indexed remotely). For a GRCh37
    genome (``build`` hg19, grch37 or b37) it installs the b37 table instead."""
    if str(build).lower() in _GRCH37_NAMES:
        return setup_gnomad_b37(force=force)
    log("gnomAD AF (open license, commercial OK) — GATK af-only GRCh38 ...")
    d = REF_DIR / "gnomad"
    d.mkdir(parents=True, exist_ok=True)
    gz = d / "gnomad.af_only.hg38.vcf.gz"
    tbi = Path(str(gz) + ".tbi")
    if force:
        gz.unlink(missing_ok=True)
        tbi.unlink(missing_ok=True)
    ok = download_to(_GNOMAD_AF_HG38, gz, label=gz.name)
    ok = download_to(_GNOMAD_AF_HG38 + ".tbi", tbi, label=tbi.name) and ok
    if ok and not tbi.exists():
        _ensure_bgzip_tabix(gz, seq_col=0, start_col=1, end_col=1)


def setup_gnomad_b37(force: bool = False) -> bool:
    """gnomAD allele frequencies for GRCh37: the table a GRCh37 genome's rarity screen needs, since the GRCh38 table is refused for it.

    The compact source is GATK's Mutect2 resource for the b37 reference, a plain VCF of about 14 GB with no bgzipped copy and no tabix index at the
    source. This downloads it (resumable and length-checked, `download_to`), bgzips it into a `.part` file that the table registry's glob does not
    match, moves that into place, indexes it with the VCF preset (the GRCh38 table's own index is a VCF-preset one, so a lookup behaves the same on
    both) and removes the plain VCF. About 3.2 GB remain; about 18 GB of free disk is needed while it runs. Every step can be repeated: a run that
    stops anywhere is finished by the next, and a finished table is never downloaded again. Check gnomAD's current terms
    (https://gnomad.broadinstitute.org/policies) before the first download. True when the table and its index are in place."""
    d = REF_DIR / "gnomad"
    gz = d / _GNOMAD_B37_NAME
    tbi = Path(str(gz) + ".tbi")
    plain = d / _GNOMAD_B37_NAME[:-len(".gz")]
    part = Path(str(gz) + ".part")
    log("gnomAD AF GRCh37 (b37) — GATK Mutect2 af-only resource: a plain VCF, bgzipped and indexed here ...")
    log("  gnomAD's terms: https://gnomad.broadinstitute.org/policies (check before the first download)")
    d.mkdir(parents=True, exist_ok=True)
    if force:
        for f in (gz, tbi, plain, part, Path(str(plain) + ".part")):
            f.unlink(missing_ok=True)
    if gz.exists() and tbi.exists():
        plain.unlink(missing_ok=True)                  # left behind only by a run that stopped between indexing and cleanup
        log(f"    [skip] {gz.name} and its index are already present")
        return True
    try:
        import pysam
    except Exception:
        log("    ERROR: pysam not installed — run `pip install pysam`.")
        return False
    if not gz.exists():
        if not plain.exists():
            if not check_disk_space(d, _GNOMAD_B37_DISK_GB):
                log(f"    ERROR: about {_GNOMAD_B37_DISK_GB:.0f} GB of free disk is needed while the table is built; nothing was downloaded.")
                return False
            if not download_to(_GNOMAD_AF_B37, plain, label=plain.name):
                log("    ERROR: the download did not finish; the partial file is kept and the next run resumes it.")
                return False
        try:
            part.unlink(missing_ok=True)
            log(f"    bgzip {plain.name} (several minutes) ...")
            pysam.tabix_compress(str(plain), str(part), force=True)
            os.replace(part, gz)
        except Exception as e:
            part.unlink(missing_ok=True)
            log(f"    ERROR compressing {plain.name}: {e}")
            return False
    try:
        pysam.tabix_index(str(gz), preset="vcf", force=True)
        tbx = pysam.TabixFile(str(gz))
        contigs = set(tbx.contigs)
        tbx.close()
    except Exception as e:
        log(f"    ERROR indexing {gz.name}: {e}")
        return False
    if "1" not in contigs:
        # a file that is not the b37 table must not stay under a name that vouches for the build: take it out of the table folder, keep the plain VCF to look at
        gz.unlink(missing_ok=True)
        tbi.unlink(missing_ok=True)
        log(f"    ERROR: the indexed file has no chromosome 1 (found {sorted(contigs)[:6]}), so it is not the b37 table; it was removed. "
            f"The plain VCF {plain.name} is kept to look at (delete it, or use --predictors-refresh, to download again).")
        return False
    plain.unlink(missing_ok=True)
    log(f"    indexed {gz.name} ({len(contigs)} contigs); the plain VCF was removed")
    return True


def _revel_member(names: list[str], sizes: dict[str, int]) -> str | None:
    """The scores file inside REVEL's zip: a `.csv` if there is one, else the largest member (v1.3 ships it without an extension)."""
    csvs = [n for n in names if n.lower().endswith(".csv")]
    if csvs:
        return csvs[0]
    files = [n for n in names if not n.endswith("/")]
    return max(files, key=lambda n: sizes.get(n, 0)) if files else None


def _revel_rows(lines, pos_col: int = 2):
    """(chrom, position, ref, alt, REVEL) for each usable row of REVEL's CSV, one row at a time.

    The CSV's columns are chr, hg19_pos, grch38_pos, ref, alt, aaref, aaalt, REVEL, Ensembl_transcriptid. `pos_col` says which position to key
    the row on: 2 (the default, the GRCh38 table as before) or 1 (hg19, the GRCh37 table). REVEL writes "." where a variant has no position in
    that build; that row is skipped, not parsed. The header row is skipped, a short row is skipped, and nothing is held in memory."""
    import csv
    rdr = csv.reader(lines)
    next(rdr, None)                                            # header
    for r in rdr:
        if len(r) < 8:
            continue
        pos = r[pos_col].strip()
        if not pos.isdigit():                                  # "." or empty: no position in this build
            continue
        yield r[0], int(pos), r[3], r[4], r[7]


def _slim_revel(zpath: Path, raw: Path, pos_col: int = 2) -> int:
    """Stream the scores out of the zip into a position-sorted TSV (chrom, pos, ref, alt, REVEL). Constant memory: the rows go to
    a temporary file and the system `sort` orders them on disk. Returns the number of rows written. `pos_col` as for `_revel_rows`."""
    import io
    import os
    import zipfile
    tmp = Path(str(raw) + ".unsorted")
    n = 0
    with zipfile.ZipFile(zpath) as z:
        member = _revel_member(z.namelist(), {i.filename: i.file_size for i in z.infolist()})
        if member is None:
            raise RuntimeError("the REVEL zip holds no scores file")
        with z.open(member) as fh, open(tmp, "w", encoding="utf-8") as f:
            for c, p, ref, alt, rev in _revel_rows(io.TextIOWrapper(fh, encoding="utf-8", newline=""), pos_col):
                f.write(f"{c}\t{p}\t{ref}\t{alt}\t{rev}\n")
                n += 1
    subprocess.run(["sort", "-t", "\t", "-k1,1", "-k2,2n", "-S", "1G", "-o", str(raw), str(tmp)], check=True,
                   env={**os.environ, "LC_ALL": "C"})
    tmp.unlink(missing_ok=True)
    return n


def setup_revel(force: bool = False, build: str = "hg38") -> bool | None:
    """REVEL (NON-COMMERCIAL). Download zip → stream-slim to chr/pos/ref/alt/REVEL
    (GRCh38) → sort on disk → bgzip → tabix. Constant memory (the file has ~82 million rows). For a GRCh37
    genome (``build`` hg19, grch37 or b37) it installs the GRCh37 table beside the GRCh38 one instead
    (`setup_revel_b37`); the GRCh38 files are never touched by that path, whatever ``force`` says."""
    if str(build).lower() in _GRCH37_NAMES:
        return setup_revel_b37(force=force)
    log("REVEL (NON-COMMERCIAL license — see PREDICTOR_LICENSES.md) ...")
    d = REF_DIR / "revel"
    d.mkdir(parents=True, exist_ok=True)
    out = d / "revel_grch38.tsv.gz"
    if out.exists() and not force:
        log("    [skip] revel_grch38.tsv.gz present")
        return
    zpath = d / "revel_all.zip"
    if not download_to(_REVEL_URL, zpath, label="revel zip (~0.5 GB)"):
        return
    try:
        import pysam
        raw = d / "revel_grch38.tsv"
        n = _slim_revel(zpath, raw)
        pysam.tabix_compress(str(raw), str(out), force=True)
        pysam.tabix_index(str(out), seq_col=0, start_col=1, end_col=1, force=True)
        raw.unlink()
        zpath.unlink()
        log(f"    REVEL slim table built + indexed ({n:,} rows)")
    except Exception as e:
        log(f"    ERROR building REVEL table: {e}")


def setup_revel_b37(force: bool = False) -> bool:
    """REVEL for GRCh37 (NON-COMMERCIAL): the table a GRCh37 genome's missense screen needs, since the GRCh38 table is refused for it.

    The source is the same zip as the GRCh38 table's. It lists every variant at both its hg19 and its GRCh38 position, so this reads the hg19 column, sorts on disk, bgzips into a `.part`
    file that the table registry's glob (`revel*.tsv.gz`) does not match, moves that into place, and indexes it the way the GRCh38 table is indexed (a generic index: sequence in column 1,
    position in columns 2 and 2, which the predictor-coverage sidecar requires). The table is `revel_grch37.tsv.gz`, named so the build check reads GRCh37 from it. About 10 GB of free disk is
    needed while it runs and about 0.4 GB remains. Every step can be repeated: a run that stops anywhere is finished by the next, and a finished table is never built again.

    NOTHING OF THE GRCh38 TABLE IS TOUCHED, `force` included: `force` removes only this build's own files (the table, its index and sidecar, and what a stopped build leaves).
    REVEL's terms are non-commercial, as for the GRCh38 table; `--commercial-safe` leaves this out as it leaves that out. True when the table and its index are in place."""
    log("REVEL GRCh37 (NON-COMMERCIAL license — see PREDICTOR_LICENSES.md): the hg19 column of the same zip ...")
    d = REF_DIR / "revel"
    d.mkdir(parents=True, exist_ok=True)
    gz = d / _REVEL_B37_NAME
    tbi = Path(str(gz) + ".tbi")
    part = Path(str(gz) + ".part")
    raw = d / "revel_grch37.tsv"
    zpath = d / "revel_all.zip"
    if force:
        for f in (gz, tbi, part, raw, Path(str(raw) + ".unsorted"), Path(str(gz) + ".coverage.json")):
            f.unlink(missing_ok=True)
    if gz.exists() and tbi.exists():
        log(f"    [skip] {gz.name} and its index are already present")
        return True
    try:
        import pysam
    except Exception:
        log("    ERROR: pysam not installed — run `pip install pysam`.")
        return False
    n = None                                            # rows written, known only when this run builds the table
    if not gz.exists():
        if not zpath.exists():
            if not check_disk_space(d, _REVEL_B37_DISK_GB):
                log(f"    ERROR: about {_REVEL_B37_DISK_GB:.0f} GB of free disk is needed while the table is built; nothing was downloaded.")
                return False
            if not download_to(_REVEL_URL, zpath, label="revel zip (667 MB)"):
                log("    ERROR: the download did not finish; the partial file is kept and the next run resumes it.")
                return False
        try:
            part.unlink(missing_ok=True)
            n = _slim_revel(zpath, raw, pos_col=1)
            if n == 0:
                raw.unlink(missing_ok=True)
                log("    ERROR: no row of the zip has an hg19 position, so it is not REVEL's table; no table was made. The zip is kept to look at.")
                return False
            log(f"    bgzip {raw.name} ({n:,} rows) ...")
            pysam.tabix_compress(str(raw), str(part), force=True)
            os.replace(part, gz)                         # the table appears under its name only when it is whole
        except Exception as e:
            part.unlink(missing_ok=True)
            log(f"    ERROR building the GRCh37 REVEL table: {e}")
            return False
    try:                                                 # a table whose run stopped before the index is only indexed
        pysam.tabix_index(str(gz), seq_col=0, start_col=1, end_col=1, force=True)
        tbx = pysam.TabixFile(str(gz))
        contigs = set(tbx.contigs)
        tbx.close()
    except Exception as e:
        log(f"    ERROR indexing {gz.name}: {e}")
        return False
    if "1" not in contigs:
        # a file that is not the GRCh37 table must not stay under a name that vouches for the build: take it out of the table folder, keep the slim TSV to look at
        gz.unlink(missing_ok=True)
        tbi.unlink(missing_ok=True)
        log(f"    ERROR: the indexed file has no chromosome 1 (found {sorted(contigs)[:6]}), so it is not the GRCh37 table; it was removed. "
            f"The slim TSV {raw.name} is kept to look at (delete it, or use --predictors-refresh, to build again).")
        return False
    raw.unlink(missing_ok=True)
    zpath.unlink(missing_ok=True)
    log(f"    REVEL GRCh37 table indexed ({len(contigs)} contigs{'' if n is None else f', {n:,} rows'}); the slim TSV and the zip were removed")
    return True


def setup_spliceai(force: bool = False) -> None:
    """SpliceAI (NON-COMMERCIAL, gated behind an Illumina BaseSpace login) — cannot
    be auto-downloaded. Print guided instructions + detect a dropped-in file."""
    d = REF_DIR / "spliceai"
    d.mkdir(parents=True, exist_ok=True)
    hit = list(d.glob("spliceai*.vcf.*gz"))
    if hit:
        log(f"SpliceAI table detected: {hit[0].name}")
        if not Path(str(hit[0]) + ".tbi").exists():
            _ensure_bgzip_tabix(hit[0], seq_col=0, start_col=1, end_col=1)
        return
    log("SpliceAI (NON-COMMERCIAL) requires a manual download:")
    log("  1. Log in to Illumina BaseSpace: https://basespace.illumina.com/s/5u6ThOblecrh")
    log("  2. Download spliceai_scores.masked.snv.hg38.vcf.gz  (+ .tbi)")
    log(f"  3. Drop both files into: {d}")
    log("  4. Re-run `python setup.py --spliceai` to index/verify.")


def setup_cadd(force: bool = False) -> None:
    """CADD (NON-COMMERCIAL, ~81 GB). Not auto-downloaded — the analysis can query
    CADD's public tabix file REMOTELY for a demo, or you can host it locally."""
    log("CADD (NON-COMMERCIAL, ~81 GB) — not downloaded automatically.")
    log("  Local (fully offline) option — download once (~81 GB):")
    log("    https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/"
        "whole_genome_SNVs.tsv.gz  (+ .tbi)")
    log(f"    → place both in {REF_DIR / 'cadd'}/")
    log("  Demo option: the analyzer can query CADD remotely on PUBLIC data "
        "(allow_remote=True) — no bulk download.")


def setup_predictors(commercial_safe: bool = False, force: bool = False,
                     build: str = "hg38") -> None:
    """Run the auto-downloadable predictor set. Commercial-safe = AlphaMissense +
    gnomAD only; otherwise also REVEL (SpliceAI/CADD stay manual).

    ``build`` selects which AlphaMissense table to fetch. It was unreachable
    before: ``_AM_URLS`` has held an hg19 entry all along and
    ``setup_alphamissense`` has always taken a ``build`` argument, but nothing
    passed one — so only the hg38 table could be downloaded, and the predictor
    screen now refuses to run on a GRCh37 genome for want of a table that was
    one argument away.

    The same ``build`` picks the REVEL table: for a GRCh37 build (hg19, grch37 or b37) the GRCh37 table is built from REVEL's zip beside the GRCh38 one (E-877). The gnomAD table
    is still the GRCh38 one here: the GRCh37 gnomAD table is a 14 GB download and has its own command (``--gnomad --build grch37``, E-876).
    """
    setup_alphamissense(force=force, build=build)
    setup_gnomad(force=force)
    if not commercial_safe:
        setup_revel(force=force, build=build)           # a GRCh37 build adds the GRCh37 table beside the GRCh38 one (setup_revel_b37); --commercial-safe leaves REVEL out
        setup_spliceai(force=force)
        setup_cadd(force=force)
    write_predictor_licenses()


def write_predictor_licenses() -> None:
    """Emit reference/PREDICTOR_LICENSES.md — the attribution/notice manifest."""
    txt = """# Predictor licenses & attribution

GenomeLens' Phase-3 novel-variant screen uses these third-party resources. Their
licenses differ — the non-commercial ones are disabled by `--commercial-safe`.

| Predictor | License | Commercial use | Source |
|---|---|---|---|
| AlphaMissense | CC BY 4.0 | **Yes** (attribution) | Cheng et al., Science 2023 |
| gnomAD | Open / no restrictions | **Yes** | Broad Institute |
| REVEL | Non-commercial | No (contact authors) | Ioannidis et al., AJHG 2016 |
| SpliceAI | CC BY-NC 4.0 | No (Illumina license) | Jaganathan et al., Cell 2019 |
| CADD | Non-commercial | No (UW license) | Rentzsch et al., NAR 2019 |

Predictions are computational estimates, not clinical determinations.
"""
    (REF_DIR / "PREDICTOR_LICENSES.md").write_text(txt)
    log(f"  wrote {REF_DIR / 'PREDICTOR_LICENSES.md'}")


def main() -> int:
    _exit_code = 0
    ap = argparse.ArgumentParser(
        description="One-time setup for DNA Analysis Tool v3",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    ap.add_argument("--check", action="store_true",
                    help="Check dependencies only — no downloads")
    ap.add_argument("--beagle", action="store_true",
                    help="Download Beagle JAR + 1000G reference (~3 GB)")
    ap.add_argument("--pgs", action="store_true",
                    help="Download PGS Catalog scoring files (~200 MB)")
    ap.add_argument("--pgs-af", action="store_true",
                    help="Build PGS reference allele frequencies from 1000 Genomes phase 3 (~2 GB download)")
    ap.add_argument("--ancestry", action="store_true",
                    help="Write the ancestry marker list and a README into reference/ancestry. Downloads nothing; the PCA panel is built with tools/builders/build_kgp_pca_panel.py.")
    ap.add_argument("--clinvar", action="store_true",
                    help="Download + distill ClinVar for the Phase-2 clinical-"
                         "variants screen. Auto-updating: re-downloads only when "
                         "NCBI has a newer release (~380 MB when it refreshes).")
    ap.add_argument("--clinvar-refresh", action="store_true",
                    help="Force a ClinVar rebuild even if the local table looks "
                         "current (ignores the Last-Modified check).")
    ap.add_argument("--alphamissense", action="store_true",
                    help="Download + index AlphaMissense (CC BY 4.0, ~0.6 GB).")
    ap.add_argument("--revel", action="store_true",
                    help="Download + index REVEL (non-commercial, ~0.5 GB). "
                         "With --build grch37: the GRCh37 table, built from the "
                         "same 667 MB zip (about 10 GB of free disk while it is "
                         "built, 0.4 GB kept) and added beside the GRCh38 one.")
    ap.add_argument("--gnomad", action="store_true",
                    help="Download gnomAD allele-frequency sites (open license). "
                         "With --build grch37: the GRCh37 (b37) table, a 14 GB "
                         "download that is bgzipped and indexed here (3.2 GB kept).")
    ap.add_argument("--spliceai", action="store_true",
                    help="Guide/verify SpliceAI (manual BaseSpace download).")
    ap.add_argument("--cadd", action="store_true",
                    help="Guidance for CADD (~81 GB, non-commercial).")
    ap.add_argument("--predictors", action="store_true",
                    help="Auto-download the Phase-3 predictor set "
                         "(AlphaMissense + gnomAD + REVEL).")
    ap.add_argument("--commercial-safe", action="store_true",
                    help="With --predictors, restrict to commercially-licensed "
                         "predictors only (AlphaMissense + gnomAD).")
    ap.add_argument("--predictors-refresh", action="store_true",
                    help="Force a re-download/rebuild of predictor tables.")
    ap.add_argument("--build", choices=("hg38", "hg19", "grch38", "grch37"),
                    default="hg38",
                    help="Reference build for the AlphaMissense table. The "
                         "predictor screen refuses to score a genome against a "
                         "table keyed on the other build, so a GRCh37 genome "
                         "needs --build hg19.")
    ap.add_argument("--genome", action="store_true",
                    help="Download + index the GRCh38 primary assembly "
                         "(Ensembl 112, ~0.9 GB download, ~3.1 GB on disk).")
    ap.add_argument("--genome-refresh", action="store_true",
                    help="Replace an existing reference/genome/GRCh38.fa (and, with --genome37, hs37d5.fa).")
    ap.add_argument("--genome37", action="store_true",
                    help="Download + index the pinned GRCh37 hs37d5 assembly (1000 Genomes, ~0.9 GB download, ~3.2 GB on disk), the FASTA a GRCh37 alignment's "
                         "repeat and clonal-hematopoiesis callers read.")
    ap.add_argument("--evidence-packs", action="store_true",
                    help="Download the optional evidence packs (ClinGen dosage sensitivity and clinical actionability, Gene2Phenotype, MANE, GenCC, CIViC germline "
                         "evidence and regional missense constraint; about 35 MB in all, 26 MB of it GenCC's export, which like most of the others is read in and not kept; "
                         "about 2.3 MB stays on disk) and switch on the ClinGen gene-disease validity display. They add gene-level and variant-level "
                         "context beside findings; nothing else changes. Skipped when installed. If a host refuses a download (an HTTP 403 bot challenge, a timeout), the "
                         "message names the file's address: open it in a browser, save the file under the name given, and install it with --evidence-packs-from.")
    ap.add_argument("--evidence-packs-refresh", action="store_true",
                    help="Download the evidence packs again even if they are installed.")
    ap.add_argument("--evidence-packs-from", metavar="FOLDER", default=None,
                    help="Install the evidence packs from files you saved yourself, for a host that refuses automated downloads: FOLDER holds each pack's file under the "
                         "name the refusal message gives (for example gencc-submissions.tsv). Each file is checked exactly as a download is (its pinned SHA-256, or its columns "
                         "for a file the source rewrites in place) before anything is installed; a wrong file is refused. Fetches nothing. Implies --evidence-packs.")
    ap.add_argument("--archaic", action="store_true",
                    help="Optional: build the archaic-segment table (GRCh37) from the published Sprime calls (Browning et al. 2018, CC BY 4.0, 49.5 MB). "
                         "The files are downloaded by you in a browser from their dataset page (nothing is fetched here); name them with --archaic-from.")
    ap.add_argument("--archaic-from", metavar="PATH", default=None,
                    help="With --archaic: the folder holding the twenty *_sprime_results.tar.gz files, or the dataset's \"Download All\" zip "
                         "(default: reference/archaic/source/). Giving it rebuilds a table that is already there.")
    ap.add_argument("--mavedb", action="store_true",
                    help="Optional: download experimental functional-assay scores from MaveDB (CC0 and CC BY 4.0 score sets only) for the genes the program "
                         "reports on, about 33 MB gzip-encoded, and show each beside a variant the report already lists. Research evidence only; nothing "
                         "else changes. Not part of --all. Skipped when installed.")
    ap.add_argument("--mavedb-refresh", action="store_true",
                    help="Download the MaveDB scores again even if they are installed.")
    ap.add_argument("--all", action="store_true",
                    help="Run --beagle, --pgs, --pgs-af, --ancestry, --clinvar and --evidence-packs, and --archaic when its files are in reference/archaic/source/")
    args = ap.parse_args()

    _predictor_flags = [args.alphamissense, args.revel, args.gnomad,
                        args.spliceai, args.cadd, args.predictors,
                        args.predictors_refresh]
    if not any([args.check, args.beagle, args.pgs, args.pgs_af, args.ancestry, args.clinvar, args.clinvar_refresh,
                args.genome, args.genome37, args.genome_refresh, args.evidence_packs, args.evidence_packs_refresh, args.archaic, args.all, args.evidence_packs_from,
                args.mavedb, args.mavedb_refresh, *_predictor_flags]):
        ap.print_help()
        return

    REF_DIR.mkdir(parents=True, exist_ok=True)
    log(f"Reference root: {REF_DIR}")

    log("Dependency check ...")
    check_java()
    check_python_packages()
    check_disk_space(REF_DIR, 5.0)

    if args.check:
        check_reference_assets()
        log("Optional (the report is unchanged without it):")
        log(f"  [{'ok' if (ARCHAIC_DIR / ARCHAIC_TABLE_NAME).exists() else 'not installed'}] archaic-segment table (setup.py --archaic)")
        _log_mavedb()
        log("Check-only mode — exiting without downloads.")
        return

    if args.beagle or args.all:
        setup_beagle()
    if args.pgs or args.all:
        setup_pgs_catalog()
    if args.pgs_af or args.all:
        setup_pgs_af()
    if args.ancestry or args.all:
        setup_ancestry()
    if args.clinvar or args.clinvar_refresh or args.all:
        if not setup_clinvar(force=args.clinvar_refresh):
            _exit_code = 1
    # optional, like --archaic: a failure under --all alone (a host that refuses, a file that is not the pinned one) never changes the exit status; asked for by name, it does
    _packs_named = bool(args.evidence_packs or args.evidence_packs_refresh or args.evidence_packs_from)
    if ((_packs_named or args.all)
            and not setup_evidence_packs(force=args.evidence_packs_refresh, **({"source": args.evidence_packs_from} if args.evidence_packs_from else {}))
            and _packs_named):
        _exit_code = 1
    if args.genome or args.genome_refresh:
        if not setup_genome(force=args.genome_refresh):
            _exit_code = 1
    if args.genome37 and not setup_genome37(force=args.genome_refresh):
        _exit_code = 1
    if args.all and not args.archaic and not (ARCHAIC_DIR / "source").is_dir():
        log("Archaic-segment table (optional): not installed; `python setup.py --archaic` says how.")
    # optional: a failure under --all alone (its files not there, or not the pinned ones) never changes the exit status; asked for by name, it does
    _archaic_ran = args.archaic or (args.all and (ARCHAIC_DIR / "source").is_dir())
    if _archaic_ran and not setup_archaic(args.archaic_from, force=bool(args.archaic_from)) and args.archaic:
        _exit_code = 1
    # optional and asked for by name only (not part of --all): a failure is a failure of what was asked for
    if (args.mavedb or args.mavedb_refresh) and not setup_mavedb(force=args.mavedb_refresh):
        _exit_code = 1

    _pf = args.predictors_refresh
    # grch37/grch38 accepted as aliases so the same spelling works here as in
    # --assume-build, where the pipeline names builds grch37/grch38.
    _am_build = {"grch38": "hg38", "grch37": "hg19"}.get(args.build, args.build)
    if args.predictors:
        setup_predictors(commercial_safe=args.commercial_safe, force=_pf,
                         build=_am_build)
    if args.alphamissense:
        setup_alphamissense(force=_pf, build=_am_build)
    if args.revel and setup_revel(force=_pf, build=_am_build) is False:
        _exit_code = 1
    if args.gnomad and setup_gnomad(force=_pf, build=_am_build) is False:
        _exit_code = 1
    if args.spliceai:
        setup_spliceai(force=_pf)
    if args.cadd:
        setup_cadd(force=_pf)
    if any(_predictor_flags):
        write_predictor_licenses()

    try:
        write_manifest()
    except Exception as e:
        # The manifest records the run; it is not part of it. A failure here
        # must not change the exit status the scheduler acts on.
        log(f"  manifest NOT written: {type(e).__name__}: {e}")
    if _exit_code:
        # A NON-ZERO EXIT IS THE WHOLE POINT. The scheduled refresh failed
        # one build and still exited 0, so launchd recorded a successful run
        # and the stale table went unnoticed for seven weeks. A scheduler
        # can only act on the status it is given.
        log("Setup finished WITH FAILURES — see the log above.")
    else:
        log("Setup complete.")
    return _exit_code


if __name__ == "__main__":
    sys.exit(main())
