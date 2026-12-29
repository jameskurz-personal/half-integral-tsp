set -eo pipefail
date -u
for n in {8..14};do split -l 500 -d -a3 --additional-suffix=.atoms zd/$n.atoms zrun/$n.;done
ls zrun/*.atoms|sort -V | xargs -n1 -P 4 ./zpiece.sh
date -u
