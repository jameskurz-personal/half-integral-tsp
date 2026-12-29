#!/bin/bash
set -eo pipefail
p=${1%.atoms}
awk 'NR%50==1' "$1" >$p.spaced
{ time bin/generate_fast 1 ZT $p.fastfail <$p.spaced 2>$p.fastgen|python3 src/tap.py $p.fasthead $p.fastsha |bin/check_certificates ZT $p.fastunc 0 >$p.fastcheck; } 2>$p.fasttime
cmp $p.fasthead $p.spaced
cmp $p.fastfail $p.fastunc
touch $p.fastok
