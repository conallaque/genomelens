#!/bin/sh
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
# Build the unsigned Linux app folder from the pinned pieces (milestone C20, 2026-11-25): the same steps as packaging/macos/build_app.py, with a shell script for a launcher.
# Run it on a Linux machine of the target architecture, or in the container `prove_in_container.sh` starts. It downloads nothing but the wheels of requirements.lock, each checked against
# the hash the lock holds (`pip --require-hashes`), and never writes outside --out and --wheelhouse.
#
#   build_linux.sh --python <cpython-3.13.x+DATE-<arch>-unknown-linux-gnu-install_only_stripped.tar.gz> --wheel <the product wheel, built once with `pip wheel .`> \
#                  --lock <requirements.lock> --wheelhouse <a folder for the downloaded wheels> --out <the app folder to create>
set -eu
PYTHON_ARCHIVE=; WHEEL=; LOCK=; WHEELHOUSE=; OUT=
while [ $# -gt 0 ]; do
  case "$1" in
    --python) PYTHON_ARCHIVE=$2 ;; --wheel) WHEEL=$2 ;; --lock) LOCK=$2 ;; --wheelhouse) WHEELHOUSE=$2 ;; --out) OUT=$2 ;;
    *) echo "unknown argument $1" >&2; exit 2 ;;
  esac
  shift 2
done
for v in PYTHON_ARCHIVE WHEEL LOCK WHEELHOUSE OUT; do eval "[ -n \"\${$v}\" ]" || { echo "missing --$(echo "$v" | tr 'A-Z_' 'a-z-')" >&2; exit 2; }; done
# pip takes the name, version and tags of a wheel from its file name and refuses any other, so this is checked before the long download, not after it
case "$(basename "$WHEEL")" in *-*-*-*-*.whl) ;; *) echo "--wheel must be a wheel under the name pip gave it (name-version-pythontag-abitag-platformtag.whl); $(basename "$WHEEL") is not one" >&2; exit 2 ;; esac
[ ! -e "$OUT" ] || { echo "$OUT exists already; pick a new folder" >&2; exit 2; }
mkdir -p "$OUT" "$WHEELHOUSE"
tar -xzf "$PYTHON_ARCHIVE" -C "$OUT"                                   # python-build-standalone unpacks to <out>/python/
PY="$OUT/python/bin/python3.13"
SITE="$OUT/python/lib/python3.13/site-packages"
"$PY" --version
"$PY" -m pip download --require-hashes --only-binary :all: -r "$LOCK" -d "$WHEELHOUSE" -q
"$PY" -m pip install --no-index --find-links "$WHEELHOUSE" --no-deps --only-binary :all: --require-hashes -r "$LOCK" --target "$SITE" -q
"$PY" -m pip install --no-index --no-deps --target "$SITE" "$WHEEL" -q
cat > "$OUT/genomelens" <<'LAUNCHER'
#!/bin/sh
# Start GenomeLens from this folder: its own Python, its own packages, its data and caches outside the folder (so running it changes nothing in it).
here="$(cd "$(dirname "$0")" && pwd)"
GENOMELENS_HOME="${GENOMELENS_HOME:-${XDG_DATA_HOME:-$HOME/.local/share}/genomelens}"
PYTHONPYCACHEPREFIX="${PYTHONPYCACHEPREFIX:-${XDG_CACHE_HOME:-$HOME/.cache}/genomelens/pycache}"
export GENOMELENS_HOME PYTHONPYCACHEPREFIX
unset PYTHONHOME PYTHONPATH
[ $# -gt 0 ] || set -- web
exec "$here/python/bin/python3.13" -m genomelens "$@"
LAUNCHER
chmod +x "$OUT/genomelens"
echo "built $OUT ($(du -sh "$OUT" | cut -f1))"
