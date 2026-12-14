#!/usr/bin/env bash
# Build the Mars case from its workbooks and optical reference data.
set -euo pipefail
CASE_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd -- "$CASE_DIR/../.." && pwd)"
BUILD_DIR="${PATMO_MARS_BUILD_DIR:-$ROOT_DIR/build}"
PYTHON_BIN="${PATMO_PYTHON:-python3}"
FORTRAN_BIN="${FC:-gfortran}"
MODE="${1:-build}"
if [[ $# -gt 1 || ( "$MODE" != build && "$MODE" != --inputs-only && "$MODE" != --generate-only && "$MODE" != --help && "$MODE" != -h ) ]]; then
  printf 'Usage: %s [build | --inputs-only | --generate-only | --help]\n' "$(basename -- "$0")" >&2
  exit 2
fi
if [[ "$MODE" == --help || "$MODE" == -h ]]; then
  printf '%s\n' 'Build the executable Mars model from the four case workbooks and optical data.' \
    'The default action generates sources, runs make, and checks initial rates.' \
    'Use --inputs-only to validate the workbooks and export text to the inputs/ subdirectory of the model directory.' \
    'Use --generate-only for sources, runtime inputs, xsecs review tables and a Makefile.' \
    'Python packages: numpy, matplotlib, openpyxl. Compilation uses GNU Fortran and make.' \
    'Optional environment: PATMO_PYTHON=/path/to/python3 FC=/path/to/gfortran PATMO_MARS_BUILD_DIR=/path/to/build'
  printf 'Model directory: %s\n' "$BUILD_DIR"
  exit 0
fi
command -v "$PYTHON_BIN" >/dev/null || { printf 'Python not found: %s\n' "$PYTHON_BIN" >&2; exit 1; }
export PYTHONDONTWRITEBYTECODE=1
if [[ "$MODE" == --inputs-only ]]; then
  exec "$PYTHON_BIN" "$CASE_DIR/tools/prepare.py" --build-dir "$BUILD_DIR" --inputs-only
fi
export MPLBACKEND=Agg
"$PYTHON_BIN" -c 'import importlib.util, sys
sys.exit(any(importlib.util.find_spec(name) is None for name in ("numpy", "matplotlib", "openpyxl")))' || {
  printf '%s\n' 'Missing Python dependencies. Select an existing environment using PATMO_PYTHON; no installation attempted.' >&2
  exit 1
}
if [[ "$MODE" == build ]]; then
  command -v "$FORTRAN_BIN" >/dev/null || { printf 'Fortran compiler not found: %s\n' "$FORTRAN_BIN" >&2; exit 1; }
  command -v make >/dev/null || { printf '%s\n' 'make not found' >&2; exit 1; }
fi
printf 'Generating Mars chemistry, atmospheric profiles and optical data in %s\n' "$BUILD_DIR"
"$PYTHON_BIN" "$CASE_DIR/tools/prepare.py" --build-dir "$BUILD_DIR"
BUILD_DIR="$(cd -- "$BUILD_DIR" && pwd)"
if [[ "$MODE" == --generate-only ]]; then
  printf 'Compile the generated model with: make -C %q\n' "$BUILD_DIR"
  exit 0
fi
# A synced build may contain solver objects from a different platform.
# Rebuild everything on regeneration. Plain make in build/ stays incremental.
make -B -C "$BUILD_DIR" FC="$FORTRAN_BIN" all
check_log="$(mktemp "${TMPDIR:-/tmp}/patmo-mars-check.XXXXXX")"
trap 'rm -f -- "$check_log"' EXIT
if ! make -C "$BUILD_DIR" FC="$FORTRAN_BIN" check > "$check_log" 2>&1; then
  cat "$check_log" >&2
  exit 1
fi
cat "$check_log"
mv -f -- "$check_log" "$BUILD_DIR/input_check.log"
"$PYTHON_BIN" -c '
import sys,json,hashlib,subprocess,datetime
from pathlib import Path
p=Path(sys.argv[1]); m=p/"build_manifest.json"; d=json.loads(m.read_text())
d["status"]="compiled and non-integrating input/RHS checks passed"
d["verification"]={"time_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"model_integrated":False,
"compiler":subprocess.check_output([sys.argv[2],"--version"],text=True).splitlines()[0],
"executable_sha256":hashlib.sha256((p/"modern_mars").read_bytes()).hexdigest(),"check_log":"input_check.log"}
m.write_text(json.dumps(d,indent=2)+"\n")
' "$BUILD_DIR" "$FORTRAN_BIN"
printf 'Compiled: %s/modern_mars\n' "$BUILD_DIR"
printf 'To start the calculation: (cd %q && ./test)\n' "$BUILD_DIR"
