#!/bin/bash
set -eo pipefail
k=$1
p=more18/$k
/usr/bin/time -o $p.tg -f '%e %U %S' /usr/bin/nauty-geng -c -q -d4 -D4 18 36:36 $k/10000 >$p.g6
/usr/bin/time -o $p.tf -f '%e %U %S' bin/filter_fast 18 <$p.g6 >$p.atoms 2>$p.count
if test -f bench/18.$k.atoms;then head -n $(wc -l <bench/18.$k.atoms) $p.atoms|cmp - bench/18.$k.atoms;fi
head -n 500 $p.atoms >$p.sample
{ time bin/generate_certificates 1 ZT $p.fail <$p.sample 2>$p.gen | python3 src/tap.py $p.h $p.sha |bin/check_certificates ZT $p.unc 0 >$p.check; } 2>$p.time
cmp $p.h $p.sample
cmp $p.fail $p.unc
touch $p.ok
