#!/bin/bash
set -e
n=$1 m=$2 k=$3
p=raw$n/$k
/usr/bin/time -f '%e %U %S' -o $p.time /usr/bin/nauty-geng -c -q -d4 -D4 $n $((2*n)):$((2*n)) $k/$m >$p.tmp
mv $p.tmp $p.g6
