#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
case "${1:-}" in
  --checksums|--fast|--full|--v2|'') ;;
  *) echo 'Usage: bash verify_all.sh [--checksums|--fast|--v2|--full]' >&2; exit 2 ;;
esac
if command -v sha256sum >/dev/null; then
    sha256sum -c SHA256SUMS >/dev/null
else
    shasum -a 256 -c SHA256SUMS >/dev/null
fi
echo 'Release manifest passed'
if [[ ${1:-} == --checksums ]]; then exit 0; fi
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export PYTHON="${PYTHON:-python3}"
export CXX="${CXX:-c++}"
"$PYTHON" -c 'import sys; assert sys.version_info >= (3,10) and __debug__'
export PATH="$(dirname "$(command -v "$PYTHON")"):$PATH"
if [[ ${1:-} != --v2 ]]; then "$PYTHON" verifiers/run.py "$@"; fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cp -R verifiers "$tmp/checks"
cd "$tmp/checks"
"$PYTHON" verify_wk4_infinite_family.py
"$PYTHON" check_noadjhex.py
"$PYTHON" doubled_cycles.py
"$PYTHON" polygons/mixed.py
"$PYTHON" orientation/layers.py
if [[ ${1:-} != --fast ]]; then
    "$PYTHON" ex6.py
    (cd orientation && "$PYTHON" verify.py && "$PYTHON" check_c2_laws.py)
    (cd census17 && bash replay/quick.sh)
fi
if [[ ${1:-} == --full ]]; then
    (cd orientation && "$PYTHON" replay.py 15)
fi
echo 'Selected checks passed'
