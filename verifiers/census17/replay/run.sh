#!/bin/bash
set -eo pipefail
while [[ $(find f17 -name '*.ok'|wc -l) -lt 1200 ]]; do sleep 1; done
date -u
find f17 -name '*.atoms' -printf '%s %f\n'|sort -rn|cut -d' ' -f2|cut -d. -f1|xargs -P 34 -n1 ./piece.sh
date -u
