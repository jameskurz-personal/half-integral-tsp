"""Run in this directory, without -O. Plain Python checks the stored witnesses.
--full also replays all exhaustive searches and cut and Hamilton checks.
"""
import sys,json,gzip,subprocess,glob
from itertools import combinations,permutations
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from small import base,expand
from resolve import decode
from every import verify as every
from lift import check as lift
from factors import analyze
import profiles,hamdp
assert __debug__
def read(name):
    with open(name) as f:return json.load(f)
def graph(D):
    n=len(D)//2;E={tuple(sorted(e)) for e in D}
    assert len(E)==len(D)==2*n and all(0<=x<y<n for x,y in E)
    assert all(Counter(e[j] for e in D)==Counter({v:2 for v in range(n)}) for j in (0,1))
    return E
def conn(n,D,R,root=None):
    V=set(range(n))-{root};adj={x:[] for x in V}
    for i,(u,v) in enumerate(D):
        if i not in R and root not in (u,v):adj[u].append(v);adj[v].append(u)
    unprocessed=[min(V)];V.remove(unprocessed[0])
    for x in unprocessed:
        for y in adj[x]:
            if y in V:V.remove(y);unprocessed.append(y)
    return not V
def row(D,R):
    n=len(D)//2
    assert len(R)==len(set(R)) and all(0<=i<2*n for i in R)
    assert len({D[i][0] for i in R})==len(R) and {D[i][0] for i in R}=={D[i][1] for i in R}
    assert conn(n,D,set(R))
def law(D,L,t=F(1,3)):
    load=[F(0)]*len(D);q=0
    for p,R in L:
        p=F(p);assert p>0;q+=p;row(D,R)
        for i in R:load[i]+=p
    assert q==1 and min(load)>=t,(min(load),t)
    return min(load)
def witness():
    d=read('witness.json');D=list(map(tuple,d['arcs']));graph(D)
    assert D==expand(base(),[1,3,6])
    assert all(conn(16,D,S) for S in map(set,combinations(range(32),2)))
    U={1,7,8,9};assert sum((a in U)!=(b in U) for a,b in D)==4
    w=list(map(F,d['w']));assert len(w)==32 and min(w)>=0 and sum(w)==F(16,5)
    assert law(D,d['law'],F(5,16))==F(5,16)
    for R in (set(d['ham']),set(range(32))-set(d['ham'])):
        assert conn(16,D,R) and all(sum(x in D[i] for i in R)==2 for x in range(16))
    # Independent enumeration by extending disjoint directed cycles, least vertex first.
    def enum(A):
        n=len(A)//2
        def go(V,R):
            if not V:
                if conn(n,A,R):yield R
                return
            x=min(V)
            yield from go(V-{x},R)
            def extendpath(v,U,B):
                for i,(a,b) in enumerate(A):
                    if a!=v:continue
                    if b==x:yield from go(U,B|{i})
                    if b in U:yield from extendpath(b,U-{b},B|{i})
            yield from extendpath(x,V-{x},R)
        return list(go(set(range(n)),set()))
    for A,k in [(base(),16),(D,394)]:
        L=enum(A);assert len(L)==k and max(sum(w[i] for i in R) for R in L)==1
    print('Order 16: 394 rows, exact directed 5/16 and undirected 1/2')
def pentagon():
    src=read('inputs.json');E=src['graphs']['C2'];n=300;d=read('property.json')
    assert len(E)==600
    G={tuple(sorted(e)) for e in E}
    star=[[i for i,e in enumerate(E) if v in e] for v in range(n)]
    assert len(G)==600 and all(len(I)==4 for I in star)
    for h in src['ham']:assert sorted(h)==list(range(n))
    assert {tuple(sorted((v,h[i-1]))) for h in src['ham'] for i,v in enumerate(h)}==G
    N={sum(E[i]) for i in star[0]};frames=set();images=set()
    for a in d['autos']:
        assert sorted(a)==list(range(n)) and all(tuple(sorted((a[x],a[y]))) in G for x,y in E)
        images.add(a[0])
        if a[0]==0:frames.add(tuple(a[x] for x in sorted(N)))
    assert images==set(range(n)) and frames==set(permutations(N))
    def audit(l):
        col,ds=l
        assert len(col)==len(ds)==600 and set(col)<=set('0123') and set(ds)<=set('012-')
        loads=[F(0)]*600;states=[[] for s in star]
        for k in '012':
            X={i for i,c in enumerate(col) if c not in (k,'3')}
            B={i for i,c in enumerate(ds) if c==k}
            assert not (B&X) and not B.intersection(star[0]) and conn(n,E,set(range(600))-X-B,0)
            for i in X:loads[i]+=F(1,3)
            for i in B:loads[i]+=F(2,3)
            for s,I in zip(states,star):
                S=frozenset(i for i in range(4) if I[i] in X)
                assert len(S) in [2,4];s.append(S)
        assert max(loads)<=F(2,3)
        def classify(s):
            U=frozenset(range(4))
            if U in s:
                r=[x for x in s if x!=U]
                assert len(r)==2 and r[0]^r[1]==U
                return 'Z',next(iter(next(x for x in r if 0 in x)-{0}))
            t=U-set.union(*map(set,s))
            assert len(t)==1 and len(set(s))==3
            return 'T',next(iter(t))
        return list(map(classify,states))
    T=audit(d['T']);assert all(t=='T' for t,_ in T)
    y=d['y'];A,B=map(audit,d['Z'])
    for L in [A,B]:assert [i for i,(t,_) in enumerate(L) if t=='Z']==[0,y]
    assert A[0]==B[0] and A[y]!=B[y]
    print('C2 Property P: all 300 roots and all markings via 324 verified permutations',T[0],A[0],y,A[y],B[y])
def stress():
    summary=[];src=read('inputs.json');graphs={};modes=set();hist=Counter();triples=0
    for name,mode,D,L in map(json.loads,open('stress.jsonl')):
        E=graph(D)
        assert graphs.setdefault(name,E)==E and (name,mode) not in modes
        if name in src['graphs']:assert E=={tuple(sorted(e)) for e in src['graphs'][name]}
        if name=='C2':
            z=analyze(D);assert z[3]==0 and len(L)==3
            summary.append(' '.join(map(str,(mode,*z))))
        if mode.startswith('factor'):
            m=src['factors'][int(mode[6:])]
            U={tuple(sorted(e)) for i,e in enumerate(src['graphs']['C2']) if m>>i&1}
            assert name=='C2' and len(U)==300
            for C in (U,E-U):
                assert sorted(a for a,b in D if tuple(sorted((a,b))) in C)==list(range(300))
                assert sorted(b for a,b in D if tuple(sorted((a,b))) in C)==list(range(300))
        modes.add((name,mode));hist[name]+=1
        law(D,L)
        if len(L)==3:triples+=1
    assert all(v==(20 if k=='C2' else 8) for k,v in hist.items())
    assert summary==Path('factors.log').read_text().splitlines()
    assert len(graphs)==46 and len(modes)==380 and triples==365
    print(len(graphs),'hosts,',len(modes),'exact laws,',triples,'triples')
def finite():
    keys=[];cnt=Counter()
    for key,L in map(json.loads,gzip.open('finite.jsonl.gz','rt')):
        keys.append(key);D=decode(*key.split());graph(D)
        assert all(0<=x<1<<len(D) for p,x in L)
        law(D,[(p,[i for i in range(len(D)) if x>>i&1]) for p,x in L]);cnt[len(D)//2]+=1
    assert keys==sorted(set(keys))
    assert keys==gzip.open('hard.txt.gz','rt').read().splitlines()
    print('LP completions:',cnt)
if __name__=='__main__':
    witness();pentagon();stress();every();lift();finite()
    assert profiles.run()==Path('profiles.log').read_text()
    assert hamdp.run()==Path('hamdp.log').read_text()
    print('Profiles and four non-Hamiltonicity proofs checked')
    if '--full' in sys.argv:subprocess.run([sys.executable,'replay.py'],check=True)
