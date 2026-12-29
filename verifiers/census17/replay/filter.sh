#!/bin/bash
set -e
n=$1 k=$2 p=f$1/$2
/usr/bin/time -f '%e %U %S' -o $p.time bin/filter_fast $n <raw$n/$k.g6 >$p.atoms 2>$p.count
if ((n<17));then
 bin/filter_atoms $n <raw$n/$k.g6 >$p.base 2>$p.ref
 cmp $p.base $p.atoms
 cmp $p.ref $p.count
fi
touch $p.ok
