#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
k=${1:?supply a piece from 0 through 1199}
[[ $k =~ ^[0-9]+$ && $k -lt 1200 ]]
mkdir -p raw17 f17 run17
if ! test -f run17/$k.ok; then
 ./geng.sh 17 1200 "$k"
 ./filter.sh 17 "$k"
 ./piece.sh "$k"
fi
python3 - "$k" <<'PY'
import sys,csv,hashlib
from pathlib import Path
k=sys.argv[1]
d=next(x for x in csv.DictReader(open('../manifests/census17.csv')) if x['k']==k)
for key,p in [('g6','raw17/'+k+'.g6'),('atoms','f17/'+k+'.atoms'),('unc','run17/'+k+'.unc'),('res','run17/'+k+'.res'),('two','run17/'+k+'.two')]:
    if hashlib.sha256(Path(p).read_bytes()).hexdigest()!=d[key+'_sha256']:raise ValueError(p)
if Path('run17/'+k+'.sha').read_text().strip()!=d['first_sha256']:raise ValueError('first stream')
print(k,'all six SHA-256 digests match')
PY
