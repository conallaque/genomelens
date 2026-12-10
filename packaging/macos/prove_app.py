# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Prove that a built GenomeLens.app runs the synthetic genome end to end, by its own entry points (milestone C16, 2026-11-23).

Layer: outside the product (distribution tooling). It RUNS the app, so it is a separate step from `build_app.py`, and it uses only the
repository's committed synthetic genome (`data/test_genome.txt`, not a person), `--no-ai`, and a work folder of its own, never the
reader's own folder.

    python packaging/macos/prove_app.py --app ~/genomelens-build/GenomeLens.app --work ~/genomelens-proof

FOUR PROOFS, each recorded in `proof.json` in the work folder (outside a macOS bundle, `--launcher <the app's start script>` replaces the bundle's executable and the seal is skipped:
`packaging/linux/prove_in_container.sh` runs it that way inside a Linux container):
1. THE SEAL. `codesign --verify --deep --strict` before and after the two runs: running the app must not change a byte of it
   (Python would write its bytecode into the app if the launcher did not point it at a cache folder outside).
2. THE WORKER, the entry point the page and the API start an analysis by: `GenomeLens worker <genome> --no-ai --output ...` exits 0,
   its log says "Stage 29 of 29", and it wrote the report files into the work folder.
3. THE API AND THE CLIENT, version 2: `GenomeLens serve` is started, `serve/client.py` submits the genome as a job, the job runs
   in a worker the server starts from the app's own Python, reaches stage 29 of 29, and its version 2.0 partner record is read
   back and passes the contract.
4. THE PAGE, which is what opening the app starts: `GenomeLens web --no-browser` answers at 127.0.0.1 with the page, which holds the first-run
   reference data card, and `GET /api/setup` (a read-only check that downloads nothing) says what is missing in the empty home folder.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
_STAGE = re.compile(r"Stage (\d+) of (\d+): ")


class ProofFailed(RuntimeError):
    """A proof did not hold."""


def launcher(app: Path, override: Path | None = None) -> str:
    """The executable that starts the app: the one the macOS bundle holds, or `override` (the Linux build's `genomelens` script, for example)."""
    return str(override or app / "Contents" / "MacOS" / "GenomeLens")


def _env(work: Path) -> dict[str, str]:
    env = {k: v for k, v in os.environ.items() if not k.startswith(("PYTHON", "GENOMELENS"))}
    env.update(GENOMELENS_HOME=str(work / "home"), PYTHONPYCACHEPREFIX=str(work / "pycache"))
    return env


def seal(app: Path) -> bool:
    done = subprocess.run(["codesign", "--verify", "--deep", "--strict", str(app)], capture_output=True, text=True)
    return done.returncode == 0


def prove_worker(app: Path, genome: Path, work: Path, start: Path | None = None) -> dict:
    out = work / "worker"
    out.mkdir(parents=True, exist_ok=True)
    log = work / "worker.log"
    started = time.monotonic()
    with log.open("wb") as fh:
        done = subprocess.run([launcher(app, start), "worker", str(genome), "--no-ai", "--output",
                               str(out / "report.html")], stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=_env(work))
    text = log.read_text(errors="replace")
    stages = _STAGE.findall(text)
    last = (int(stages[-1][0]), int(stages[-1][1])) if stages else (0, 0)
    files = sorted(p.name for p in out.iterdir() if p.is_file())
    result = {"exit_code": done.returncode, "last_stage": list(last), "seconds": round(time.monotonic() - started, 1), "outputs": len(files),
              "log": str(log)}
    if done.returncode != 0 or last != (29, 29) or "report.html" not in files:
        raise ProofFailed(f"the worker did not finish: {result}\n{text[-1500:]}")
    return result


def prove_api(app: Path, genome: Path, work: Path, start: Path | None = None) -> dict:
    sys.path.insert(0, str(ROOT))
    from econ.partner import partner_export as px
    from serve.client import Client
    runs = work / "runs"
    log = work / "serve.log"
    with log.open("wb") as fh:
        server = subprocess.Popen([launcher(app, start), "serve", "--port", "0", "--runs-dir", str(runs)],
                                  stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=_env(work))
        try:
            port = None
            for _ in range(240):
                m = re.search(r"http://127\.0\.0\.1:(\d+)/v1", log.read_text(errors="replace"))
                if m:
                    port = int(m[1])
                    break
                if server.poll() is not None:
                    break
                time.sleep(0.5)
            if port is None:
                raise ProofFailed(f"the server did not start: {log.read_text(errors='replace')[-1500:]}")
            client = Client.from_runs_folder(runs, port)
            started = time.monotonic()
            job = client.submit(genome, label="bundle proof", key="bundle-proof")
            done = client.wait(job["id"], timeout=1800)
            progress = done["progress"] or {}
            if done["state"] != "succeeded" or not (progress.get("stage") == progress.get("of") == 29):
                raise ProofFailed(f"the job did not reach stage 29 of 29: {done}")
            record = client.analysis(job["id"])["record"]
            px.validate(record)
            return {"job_state": done["state"], "stage": [done["progress"]["stage"], done["progress"]["of"]],
                    "seconds": round(time.monotonic() - started, 1), "schema_version": record["schema_version"],
                    "pathways": len(record["pathways"]), "clinical_decisions": len(record["clinical_decisions"]),
                    "carrier_decisions": len(record["carrier_decisions"])}
        finally:
            server.terminate()
            try:
                server.wait(timeout=30)
            except subprocess.TimeoutExpired:
                server.kill()


def prove_web(app: Path, work: Path, start: Path | None = None) -> dict:
    import urllib.request
    log = work / "web.log"
    with log.open("wb") as fh:
        server = subprocess.Popen([launcher(app, start), "web", "--no-browser", "--port", "0", "--runs-dir", str(work / "web-runs")],
                                  stdout=fh, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, env=_env(work))
        try:
            url = None
            for _ in range(240):
                m = re.search(r"(http://127\.0\.0\.1:\d+/\?t=[\w-]+)", log.read_text(errors="replace"))
                if m:
                    url = m[1]
                    break
                if server.poll() is not None:
                    break
                time.sleep(0.5)
            if url is None:
                raise ProofFailed(f"the page did not start: {log.read_text(errors='replace')[-1500:]}")
            opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
            page = opener.open(url, timeout=60).read().decode()
            token = url.rsplit("=", 1)[1]
            request = urllib.request.Request(url.split("/?")[0] + "/api/setup", headers={"X-GenomeLens-Token": token})
            status = json.loads(opener.open(request, timeout=60).read())
            ok = ('id="data-card"' in page and "Reference data" in page and status["job"]["state"] == "idle"
                  and status["complete"] is False and status["missing"] and str(work / "home") in status["reference_dir"])
            result = {"page_bytes": len(page), "reference_data_card": 'id="data-card"' in page, "reference_dir": status["reference_dir"],
                      "missing": status["missing"], "job": status["job"]["state"]}
            if not ok:
                raise ProofFailed(f"the page or its data status is not as expected: {result}")
            return result
        finally:
            server.terminate()
            try:
                server.wait(timeout=30)
            except subprocess.TimeoutExpired:
                server.kill()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--app", type=Path, required=True)
    ap.add_argument("--genome", type=Path, default=ROOT / "data" / "test_genome.txt")
    ap.add_argument("--work", type=Path, required=True, help="a new or empty folder: the app's home, its caches and its outputs go here")
    ap.add_argument("--skip-api", action="store_true")
    ap.add_argument("--launcher", type=Path, help="the executable that starts the app, when it is not the macOS bundle's (the Linux build's `genomelens` script); it implies --no-seal")
    ap.add_argument("--no-seal", action="store_true", help="skip the code-signature check (there is none outside a macOS bundle)")
    args = ap.parse_args(argv)
    args.work.mkdir(parents=True, exist_ok=True)
    proof: dict = {"app": str(args.app), "genome": args.genome.name}
    try:
        sealed = not (args.no_seal or args.launcher)
        proof["seal_before"] = seal(args.app) if sealed else None
        proof["worker"] = prove_worker(args.app, args.genome, args.work, args.launcher)
        if not args.skip_api:
            proof["api"] = prove_api(args.app, args.genome, args.work, args.launcher)
            proof["web"] = prove_web(args.app, args.work, args.launcher)
        proof["seal_after"] = seal(args.app) if sealed else None
        if sealed and not (proof["seal_before"] and proof["seal_after"]):
            raise ProofFailed(f"the app's seal did not verify (before {proof['seal_before']}, after {proof['seal_after']})")
    except ProofFailed as e:
        proof["failed"] = str(e)[:3000]
        print(f"proof failed: {e}", file=sys.stderr)
        return 1
    finally:
        (args.work / "proof.json").write_text(json.dumps(proof, indent=2) + "\n")
    print(json.dumps(proof, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
