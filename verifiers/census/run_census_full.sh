#!/usr/bin/env bash
# Rebuild the exhaustive census for one order n, 10 <= n <= 16.
#
#   bash run_census_full.sh /path/to/geng n [pieces]
#   bash run_census_full.sh /path/to/geng n archived      (n = 14, 15, 16)
#
# The first form searches for certificates for the four triangle and three thirds
# laws.  The second one repeats the archived runs with their original input order,
# seeds and root laws and compares the SHA-256 value of every certificate stream.
# JOBS=k runs k pieces at the same time (default 1).
#
# For each piece: geng (nauty) lists the connected quartic graphs, filter_atoms
# keeps the atoms by brute force over all cuts, generate_certificates searches
# (NOT trusted), check_certificates verifies every certificate from the definition
# of a node law and lists the cases that are not covered.  The driver compares the
# graphs in the certificate stream with the list of atoms.  For odd n the cases left
# open are searched again with two lifted vertices.  A case counts as closed only if
# the checker names it as covered; everything else is written to a residual list.
#
# The run succeeds only if every program succeeded, all counts agree with the paper,
# and the residual list is empty (n <= 14) or consists of exactly the 90 (n = 15) or
# 8 (n = 16) cases that are closed by the verified fractional laws in data/.
set -euo pipefail
export LC_ALL=C

fail() { echo "CENSUS FAILED: $*" >&2; exit 1; }

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export PYTHON="${PYTHON:-python3}"
# Standalone runs use the root sha256sum / shasum -a 256 detection.
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd) || exit 1
if [[ -f "$root/verify_all.sh" && ${1:-} != --piece ]]; then
  bash "$root/verify_all.sh" --checksums || exit 1
fi

run_piece() {                      # work directory, piece number
  local B=$1 k=$2 GENG N P MODE LAWS SEED BRUTE Q
  # shellcheck disable=SC1091
  . "$B/config"
  Q="$B/piece$k"
  mkdir "$Q"
  if [[ $MODE == archived && $N -le 15 ]]; then
    awk -v k="$k" -v P="$P" 'NR % P == k' "$B/atoms.all" > "$Q/atoms"
    : > "$Q/filter.log"
  else
    "$GENG" -c -q -d4 -D4 "$N" "$((2*N)):$((2*N))" "$k/$P" > "$Q/graphs"
    "$B/filter_atoms" "$N" < "$Q/graphs" > "$Q/atoms" 2> "$Q/filter.log" || { cat "$Q/filter.log" >&2; exit 1; }
    rm "$Q/graphs"
  fi
  "$B/generate_certificates" "$((SEED+k))" "$LAWS" "$Q/search-fail" < "$Q/atoms" 2> "$Q/search.log" \
    | "$PYTHON" -I "$HERE/stream_tap.py" "$Q/headers" "$Q/sha256" \
    | "$B/check_certificates" ZT "$Q/uncovered" "$BRUTE" > "$Q/check.log" \
    || { cat "$Q/search.log" "$Q/check.log" >&2; exit 1; }
  cmp "$Q/atoms" "$Q/headers" >&2 || { echo "piece $k: graphs missing from the certificate stream" >&2; exit 1; }

  sort "$Q/uncovered" > "$Q/requested"
  [[ -z $(uniq -d "$Q/requested") ]] || { echo "piece $k: repeated case" >&2; exit 1; }
  : > "$Q/accepted"
  if (( N % 2 == 1 )) && [[ -s $Q/requested ]]; then
    "$B/generate_two_lift" 1 "$Q/retry-fail" < "$Q/requested" > "$Q/retry.cert" 2> "$Q/retry.log" \
      || { cat "$Q/retry.log" >&2; exit 1; }
    # The checker reads one block per case and reports the other cases of that graph as
    # uncovered; only the list of accepted cases is used here.
    "$B/check_certificates" ZT "$Q/retry-other" 1 "$Q/accepted" < "$Q/retry.cert" > "$Q/retry-check.log" \
      || { cat "$Q/retry-check.log" >&2; exit 1; }
  fi
  sort -u "$Q/accepted" > "$Q/proved"
  comm -13 "$Q/requested" "$Q/proved" > "$Q/unexpected"
  [[ ! -s $Q/unexpected ]] || { echo "piece $k: retry closed a case that was not requested" >&2; exit 1; }
  comm -23 "$Q/requested" "$Q/proved" > "$Q/residual"
  touch "$Q/done"
}

if [[ ${1:-} == --piece ]]; then run_piece "$2" "$3"; exit 0; fi

[[ $# -eq 2 || $# -eq 3 ]] || fail "usage: bash run_census_full.sh /path/to/geng n [pieces | archived]"
GENG=$1 N=$2 P=${3:-} MODE=fresh LAWS=ZT BRUTE=1000003 JOBS=${JOBS:-1}
[[ $N =~ ^1[0-6]$ ]] || fail "n must be between 10 and 16"
[[ $JOBS =~ ^[1-9][0-9]*$ ]] || fail "JOBS must be positive"
SEED=$((N*10000))
if [[ $P == archived ]]; then
  MODE=archived
  case $N in
    14) P=3; SEED=14000; LAWS=ZOT; BRUTE=50021;;
    15) P=3; SEED=15000; LAWS=ZOT; BRUTE=500009;;
    16) P=240;;
    *) fail "there are archived streams for n = 14, 15, 16 only";;
  esac
elif [[ -z $P ]]; then
  case $N in 14) P=4;; 15) P=40;; 16) P=240;; *) P=1;; esac
fi
[[ $P =~ ^[1-9][0-9]*$ ]] || fail "the number of pieces must be positive"
command -v "$GENG" > /dev/null || fail "cannot run $GENG"

B=$(mktemp -d) || fail "no scratch directory"
[[ -d $B ]] || fail "no scratch directory"
trap 'st=$?; if (( st == 0 )); then rm -r "$B"; else echo "scratch files kept in $B" >&2; fi' EXIT

for f in filter_atoms generate_certificates generate_two_lift check_certificates; do
  "${CXX:-c++}" -O3 -std=c++17 -o "$B/$f" "$HERE/$f.cpp" || fail "cannot compile $f"
done
printf 'GENG=%q N=%q P=%q MODE=%q LAWS=%q SEED=%q BRUTE=%q\n' \
  "$GENG" "$N" "$P" "$MODE" "$LAWS" "$SEED" "$BRUTE" > "$B/config"

if [[ $MODE == archived && $N -le 15 ]]; then
  "$GENG" -c -q -d4 -D4 "$N" "$((2*N)):$((2*N))" > "$B/graphs.all" || fail "geng"
  "$B/filter_atoms" "$N" < "$B/graphs.all" > "$B/atoms.all" 2> "$B/filter.all" || fail "filter_atoms"
fi

seq 0 $((P-1)) | xargs -n 1 -P "$JOBS" bash "${BASH_SOURCE[0]}" --piece "$B" || fail "a piece did not finish"
for (( k = 0; k < P; k++ )); do
  [[ -e $B/piece$k/done ]] || fail "piece $k did not finish"
done
"$PYTHON" -B -W error "$HERE/check_census_run.py" "$B" "$N" "$P" "$MODE" || fail "final accounting"
echo "CENSUS n = $N COMPLETE"
