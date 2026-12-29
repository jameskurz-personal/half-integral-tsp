#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
if command -v sha256sum >/dev/null; then sha256sum -c SHA256SUMS >/dev/null; else shasum -a 256 -c SHA256SUMS >/dev/null; fi
"${PYTHON:-python3}" replay/audit_totals.py
"${PYTHON:-python3}" replay/verify_zero.py zero/farkas.json zero/failed_keys.txt
"${PYTHON:-python3}" replay/verify_chain.py zero/farkas.json
"${PYTHON:-python3}" replay/verify17.py fractional/residual17.txt fractional/laws_n17_exceptions.json
"${PYTHON:-python3}" replay/recurrence.py|cmp - counts/labelled.txt
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -std=c++17 -DNMAX=18 replay/census_full/check_certificates.cpp -o "$tmp/check"
"$tmp/check" ZT "$tmp/u" 0 <zero/ordinary.cert|cmp - zero/ordinary.check
test ! -s "$tmp/u"
gzip -dc manifests/two_lift17.cert.gz | "$tmp/check" ZT /dev/null 0 "$tmp/accepted"
gzip -dc counts/two_lift_accepted.txt.gz | cmp "$tmp/accepted" -
cat "$tmp/accepted" fractional/residual17.txt | LC_ALL=C sort >"$tmp/all"
gzip -dc counts/one_lift_uncovered.txt.gz | LC_ALL=C sort |cmp - "$tmp/all"
echo 'Quick checks passed'
