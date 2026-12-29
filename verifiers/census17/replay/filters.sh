set -eo pipefail
date -u
for n in 14 15; do seq 0 29|xargs -P "$JOBS" -n1 ./filter.sh $n; done
date -u
while ! test -e raw17/1199.g6 || [[ $(ls raw17/*.g6|wc -l) -ne 1200 ]];do sleep 2;done
seq 0 1199|xargs -P "$JOBS" -n1 ./filter.sh 17
date -u
