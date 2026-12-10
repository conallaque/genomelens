#!/bin/sh
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
# Prove the Linux recipe in a container (milestone C20, 2026-11-25): build the app folder from the pinned Python archive and the locked wheels INSIDE a Linux container, then run the same proofs
# as packaging/macos/prove_app.py (the worker on the committed synthetic genome reaches stage 29 of 29; a job through the typed client gives a version 2.0 partner record; the page answers).
# Needs Docker on the host. The container is thrown away; the repository is mounted read-only and the work folder is the only place anything is written.
#
#   prove_in_container.sh --source <checkout of this repository> --python <the Linux Python archive> --wheel <the product wheel> --work <a new empty folder> [--image debian:bookworm-slim] [--cpus 4] [--memory 6g]
set -eu
SOURCE=; PYTHON_ARCHIVE=; WHEEL=; WORK=; IMAGE=debian:bookworm-slim; CPUS=4; MEMORY=6g
while [ $# -gt 0 ]; do
  case "$1" in
    --source) SOURCE=$2 ;; --python) PYTHON_ARCHIVE=$2 ;; --wheel) WHEEL=$2 ;; --work) WORK=$2 ;; --image) IMAGE=$2 ;; --cpus) CPUS=$2 ;; --memory) MEMORY=$2 ;;
    *) echo "unknown argument $1" >&2; exit 2 ;;
  esac
  shift 2
done
for v in SOURCE PYTHON_ARCHIVE WHEEL WORK; do eval "[ -n \"\${$v}\" ]" || { echo "missing --$(echo "$v" | tr 'A-Z_' 'a-z-')" >&2; exit 2; }; done
# pip reads a wheel's name, version and tags from its FILE NAME, so the wheel is mounted under its own name. (The first real run, 2026-11-26, mounted it as /in/product.whl and pip stopped:
# "Invalid wheel filename (wrong number of parts)".)
WHEEL_NAME=$(basename "$WHEEL")
case "$WHEEL_NAME" in *-*-*-*-*.whl) ;; *) echo "--wheel must be a wheel under the name pip gave it (name-version-pythontag-abitag-platformtag.whl); $WHEEL_NAME is not one" >&2; exit 2 ;; esac
mkdir -p "$WORK"
[ -z "$(ls -A "$WORK")" ] || { echo "$WORK is not empty" >&2; exit 2; }
set +e                                                       # the container's exit code is the proof's, so it must not be hidden by a pipe to tee
docker run --rm --platform linux/arm64 --cpus "$CPUS" --memory "$MEMORY" \
  -e WHEEL_NAME="$WHEEL_NAME" -v "$SOURCE":/src:ro -v "$PYTHON_ARCHIVE":/in/python.tar.gz:ro -v "$WHEEL":"/in/$WHEEL_NAME":ro -v "$WORK":/work "$IMAGE" sh -ec '
    cat /etc/os-release | head -2; uname -m
    sh /src/packaging/linux/build_linux.sh --python /in/python.tar.gz --wheel "/in/$WHEEL_NAME" --lock /src/requirements.lock --wheelhouse /work/wheelhouse --out /work/app
    /work/app/python/bin/python3.13 -I /src/packaging/macos/prove_app.py --app /work/app --launcher /work/app/genomelens --genome /src/data/test_genome.txt --work /work/proof
  ' > "$WORK/prove_in_container.log" 2>&1
code=$?
cat "$WORK/prove_in_container.log"
exit $code
