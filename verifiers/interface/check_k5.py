#!/usr/bin/env python3
"""K5 has property P: for all 81 markings and all 7 demands there is a node law on (K5, r).
make:  python3 check_k5.py make k5_laws.json   (needs scipy; floating point only proposes the laws)
check: python3 -I check_k5.py check k5_laws.json   (standard library, exact rationals)"""
import sys,json
from fractions import Fraction as F
from itertools import product,combinations
IN=list(combinations(range(1,5),2)); PORT=[(0,v) for v in range(1,5)]; ALL=PORT+IN
def star(v): return [i for i,e in enumerate(ALL) if v in e]
def pairings(S): a,b,c,d=S; return [((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]
ST=[star(v) for v in range(5)]; PA=[pairings(S) for S in ST]
def conn(E):
    S={1}
    while True:
        T=S|{x for e in E for x in e if set(e)&S}
        if T==S: return len(S)==4
        S=T
OUT=[]
for m in range(1<<10):
    X=[i for i in range(10) if m>>i&1]
    if any(len(set(X)&set(S))%2 or not set(X)&set(S) for S in ST): continue
    J=[i for i in X if i>=4]; free=[i for i in range(4,10) if i not in J]
    for k in range(4):
        for D in combinations(free,k):
            if conn([ALL[i] for i in J+list(D)]): OUT.append((m,sum(1<<i for i in D)))
def stat(o,v):   # pairing index of the state at v, or 3 if full
    s=frozenset(i for i in ST[v] if o[0]>>i&1)
    if len(s)==4: return 3
    return next(p for p in range(3) if s in map(frozenset,PA[v][p]))
S=[[stat(o,v) for v in range(5)] for o in OUT]
def root(o): return frozenset(i for i in range(4) if o[0]>>i&1)
full=frozenset(range(4))
def verify(mu,dem,law):
    P=[(OUT[j],S[j],F(a,b)) for j,a,b in law]
    assert all(p>0 for *_,p in P) and sum(p for *_,p in P)==1
    for e in range(4,10): assert sum(p*((o[0]>>e&1)+2*(o[1]>>e&1)) for o,_,p in P)<=F(2,3)
    for v in range(1,5):
        q=[sum(p for _,s,p in P if s[v]==k) for k in range(4)]; m=mu[v-1]; b,c=[k for k in range(3) if k!=m]
        assert q[b]+q[c]==F(2,3) and q[m]<=min(q[b],q[c])
    R={}
    for o,_,p in P: R[root(o)]=R.get(root(o),0)+p
    if dem[0]=='T': assert R=={frozenset(c):F(1,3) for c in combinations([i for i in range(4) if i!=dem[1]],2)}
    else:
        assert R.pop(full)==F(1,3)
        w=[[R.pop(frozenset(b),0) for b in PA[0][p]] for p in range(3)]
        assert not R and w[dem[1]]==[0,0] and all(x[0]==x[1] for x in w)
DEM=[('T',t) for t in range(4)]+[('S',p) for p in range(3)]
if sys.argv[1]=='make':
    import numpy as np; from scipy.optimize import linprog
    res=[]
    for mu in product(range(3),repeat=4):
        for dem in DEM:
            Ae,be,Au,bu=[[1.]*len(OUT)],[1.],[],[]
            for e in range(4,10): Au.append([(o[0]>>e&1)+2*(o[1]>>e&1) for o in OUT]);bu.append(2/3)
            for v in range(1,5):
                m=mu[v-1];b,c=[k for k in range(3) if k!=m]
                Ae.append([float(s[v] in(b,c)) for s in S]);be.append(2/3)
                for k in(b,c):Au.append([float(s[v]==m)-float(s[v]==k) for s in S]);bu.append(0)
            RT=[root(o) for o in OUT]
            if dem[0]=='T':
                for c in combinations([i for i in range(4) if i!=dem[1]],2):Ae.append([float(x==frozenset(c)) for x in RT]);be.append(1/3)
            else:
                Ae.append([float(x==full) for x in RT]);be.append(1/3)
                for p in range(3):
                    B=[frozenset(b) for b in PA[0][p]]
                    if p==dem[1]:Ae.append([float(x in B) for x in RT]);be.append(0)
                    else:Ae.append([float(x==B[0])-float(x==B[1]) for x in RT]);be.append(0)
            r=linprog([len(bin(o[1]))for o in OUT],A_ub=Au,b_ub=bu,A_eq=Ae,b_eq=be,method='highs-ds'); assert r.status==0,(mu,dem)
            law=[(j,*F(x).limit_denominator(2000).as_integer_ratio()) if hasattr(F,'as_integer_ratio') else (j,F(x).limit_denominator(2000).numerator,F(x).limit_denominator(2000).denominator) for j,x in enumerate(r.x) if x>1e-9]
            verify(mu,dem,law); res.append([mu,dem,law])
    json.dump(res,open(sys.argv[2],'w'),separators=(',',':'))
R=json.load(open(sys.argv[2])); seen=set()
for mu,dem,law in R: verify(tuple(mu),tuple(dem),law); seen.add((tuple(mu),tuple(dem)))
assert len(seen)==81*7==len(R)
print("ok   K5: %d exact node laws, all 81 markings and 7 demands; max support %d"%(len(R),max(len(l) for *_,l in R)))
