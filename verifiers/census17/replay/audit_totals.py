"""Cross-check the delivered counts, lists and per-piece digests in a quick replay."""
import csv,hashlib,json,gzip
from pathlib import Path as P
from tsp43lib import need
from recurrence import count
def read(f):return P(f).read_text()
def rows(f):return list(csv.DictReader(open(f)))
def total(A,k):return sum(int(x[k]) for x in A)
def sha(a):return hashlib.sha256(a).hexdigest()
A=rows('manifests/census17.csv')
D=json.loads(read('counts/census17.json'))
F=rows('counts/filter_pieces.csv')
need([int(x['k']) for x in A]==list(range(1200)),'pieces')
for k in ['quartic','atoms','cases','covered1','covered2','certs1','certs2','unc1','residual']:
    need(total(A,k)==D[k],k)
for n in [8,9,10,11,12,13,14,15,17]:
    need(total([x for x in F if int(x['n'])==n],'labelled_quartic')==count()[n],'labelled count')
U=gzip.open('counts/one_lift_uncovered.txt.gz','rb')
R=open('fractional/residual17.txt','rb')
with gzip.open('manifests/two_lift17.cert.gz') as C:
    for d in A:
        i=lambda k:int(d[k])
        need(i('cases')==119*i('atoms')==i('covered1')+i('unc1'),'population')
        need(i('unc1')==i('covered2')+i('residual'),'partition')
        for f,key,n in [(U,'unc',i('unc1')),(R,'res',i('residual')),(C,'two',i('covered2')+i('certs2'))]:
            need(sha(b''.join(f.readline() for _ in range(n)))==d[key+'_sha256'],'piece digest')
    need(not any(f.read() for f in [C,U,R]),'trailing data')
for n in range(8,15):
    Z=[r for r in rows('manifests/zero_pieces.csv') if int(r['n'])==n]
    with (gzip.open(f'zero/atoms/{n}.atoms.gz','rb') if n >= 12 else open(f'zero/atoms/{n}.atoms','rb')) as f:
        for i,r in enumerate(Z):
            need(int(r['k'])==i and int(r['cases_covered'])+int(r['uncovered'])==7*n*int(r['graphs']),'ZD count')
            need(sha(b''.join(f.readline() for _ in range(int(r['graphs']))))==r['atom_sha256'],'ZD atom digest')
        need(not f.read(),'trailing atoms')
print('PASS. Piece counts, key files, two-lift digests, zero-doubling atom lists and labelled totals agree.')
