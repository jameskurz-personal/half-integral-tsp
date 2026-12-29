#!/usr/bin/env bash
# Runs every short check of the paper, several at a time.  Needs Python 3.9 or later
# and a C++17 compiler (CXX, default c++).  The full census for 10 <= n <= 16 is
# separate, see run_census_full.sh.
set -uo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1
T=$(mktemp -d) || { echo "no scratch directory" >&2; exit 1; }
[[ -d $T ]] || exit 1
trap 'rm -r "$T"' EXIT
export PYTHON="${PYTHON:-python3}"
# Standalone runs use the root sha256sum / shasum -a 256 detection.
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd) || exit 1
if [[ -f "$root/verify_all.sh" && ${1:-} != --piece ]]; then
  bash "$root/verify_all.sh" --checksums || exit 1
fi
CHECKS=(verify_cycle_reduction verify_tours verify_line_graphs verify_nine verify_cayley
        verify_census_small verify_fractional_laws verify_beta verify_barriers verify_spare
        verify_planar_obstructions verify_antiprism_beta verify_pooled_obstruction verify_degree_cut_star
        test_census_driver optional_lambda/verify_lambda)
for f in "${CHECKS[@]}"; do
  n=$(basename "$f")
  ( "$PYTHON" -B -W error "$f.py" > "$T/$n.log" 2>&1; echo $? > "$T/$n.code" ) &
done
wait
bad=0
for f in "${CHECKS[@]}"; do
  n=$(basename "$f")
  code=$(cat "$T/$n.code" 2>/dev/null || echo missing)
  echo "== $n (exit $code)"
  cat "$T/$n.log" 2>/dev/null || { echo "no log"; bad=1; }
  [[ $code == 0 ]] || bad=1
  grep -q "ALL CHECKS PASSED\|RESULT: P\*_O holds" "$T/$n.log" 2>/dev/null || bad=1
done
if (( bad )); then echo "SOME SCRIPT FAILED"; else echo "ALL ${#CHECKS[@]} SCRIPTS PASSED"; fi
exit $bad
