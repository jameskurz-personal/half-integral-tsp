#!/usr/bin/env bash
# Bash 3.2 and later. Keep all build products outside the checkout.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export PYTHON="${PYTHON:-python3}"
export CXX="${CXX:-c++}"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
case "${1:-}" in
    --fast|--full|--checksums|'') ;;
    -h|--help) echo "Usage: bash verify_all.sh [--fast | --full | --checksums]"; exit 0 ;;
    *) echo "Usage: bash verify_all.sh [--fast | --full | --checksums]" >&2; exit 2 ;;
esac
if (( $# > 1 )); then exit 2; fi
if command -v sha256sum >/dev/null; then
    hash=(sha256sum)
elif command -v shasum >/dev/null; then
    hash=(shasum -a 256)
else
    echo "Install sha256sum or shasum." >&2
    exit 1
fi
"${hash[@]}" -c SHA256SUMS >/dev/null || { echo 'Manifest check failed.' >&2; exit 1; }
echo "SHA256SUMS passed"
if [[ ${1:-} == --checksums ]]; then exit 0; fi
exec "$PYTHON" -B -E -s verifiers/run.py "$@"
