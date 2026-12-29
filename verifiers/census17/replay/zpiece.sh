#!/bin/bash
set -eo pipefail
p=${1%.atoms}
bin/zd $p.fail 7 <$p.atoms 2>$p.gen | tee $p.tmp | python3 src/tap.py $p.headers $p.sha | bin/zdcheck ZT $p.unc 0 >$p.check
cmp $p.atoms $p.headers
cmp $p.unc $p.fail
bin/zdstock ZT $p.again 0 <$p.tmp >$p.stock
cmp $p.check $p.stock
cmp $p.again $p.unc
sha256sum $p.tmp|cut -d' ' -f1|cmp - $p.sha
gzip -1 <$p.tmp >$p.gz
rm $p.tmp
touch $p.ok
