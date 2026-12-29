#!/bin/bash
set -e
date -u
(for n in 14 15;do for k in {0..29};do echo $n 30 $k;done;done
for k in {0..1199}; do echo 17 1200 $k;done) | xargs -n3 -P "${JOBS:-60}" ./geng.sh
date -u
