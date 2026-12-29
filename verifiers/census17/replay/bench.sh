#!/bin/bash
set -eo pipefail
n=$1 k=$2
if ((n==17)); then t=10; m=1200; else t=20; m=10000; fi
p=bench/$n.$k
timed(){
  set +e
  timeout "$t" /usr/bin/nauty-geng -c -q -d4 -D4 $n $((2*n)):$((2*n)) $k/$m
  rc=$?
  echo $rc >$p.status
  [[ $rc == 0 || $rc == 124 ]]
}
check(){
 if ((n==17)); then
 bin/generate_certificates 1 ZT $p.fail 2>$p.gen | python3 census_full/stream_tap.py $p.headers $p.sha | bin/check_certificates ZT $p.unc 0 >$p.check
 else cat >/dev/null; fi
}
{ time timed | perl -ne 'print if /\n$/' | bin/filter_atoms $n 2>$p.count | tee $p.atoms | check; } 2>$p.time
if ((n==17));then cmp $p.atoms $p.headers; cmp $p.fail $p.unc; fi
touch $p.ok
