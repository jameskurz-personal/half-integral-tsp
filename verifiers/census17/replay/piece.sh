#!/bin/bash
set -eo pipefail
k=$1
p=run17/$k
a=f17/$k.atoms
test -f f17/$k.ok
test ! -f $p.ok || exit 0
export LC_ALL=C
{ time bin/generate_fast 1 ZT $p.fail <$a 2>$p.gen | python3 src/tap.py $p.headers $p.sha | bin/check_certificates ZT $p.unc 0 >$p.check; } 2>$p.time
cmp $a $p.headers
cmp $p.fail $p.unc
bin/generate_two_lift 1 $p.res <$p.unc >$p.two 2>$p.g2
bin/check_certificates ZT /dev/null 0 $p.accepted <$p.two >$p.c2
cat $p.res $p.accepted | sort >$p.all
sort $p.unc | cmp - $p.all
cut -d' ' -f1 $p.accepted >$p.a2
sed -n 's/^G //p' $p.two | cmp - $p.a2
sha256sum raw17/$k.g6 $a $p.two $p.unc $p.res >$p.digests
touch $p.ok
