#!/bin/bash
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
mkdir -p zd zrun f14 raw14
for n in {8..13};do
 /usr/bin/nauty-geng -cq -d4 -D4 "$n" "$((2*n)):$((2*n))" | bin/filter_atoms "$n" >zd/$n.atoms
 if ((n>=12)); then gzip -dc ../zero/atoms/$n.atoms.gz | cmp zd/$n.atoms -; else cmp zd/$n.atoms ../zero/atoms/$n.atoms; fi
done
seq 0 29|xargs -n1 -P "${JOBS:-4}" ./geng.sh 14 30
seq 0 29|xargs -n1 -P "${JOBS:-4}" ./filter.sh 14
LC_ALL=C cat f14/*.atoms >zd/14.atoms
gzip -dc ../zero/atoms/14.atoms.gz | cmp zd/14.atoms -
bash zall.sh
python3 - <<'PY'
from pathlib import Path
import csv,hashlib
fails=[]
for d in csv.DictReader(open('../manifests/zero_pieces.csv')):
    p='zrun/%s.%03d'%(d['n'],int(d['k']))
    if Path(p+'.sha').read_text().strip()!=d['stream_sha256'] or hashlib.sha256(Path(p+'.atoms').read_bytes()).hexdigest()!=d['atom_sha256']:raise ValueError(p)
    fails.extend(Path(p+'.unc').read_text().splitlines())
if sorted(fails)!=sorted(Path('../zero/failed_keys.txt').read_text().splitlines()):raise ValueError('zero keys')
print('All zero-doubling streams and uncovered keys agree')
PY
