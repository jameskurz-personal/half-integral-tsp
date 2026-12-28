#!/usr/bin/env python3
"""For each atom (bundled graph6): does every vertex have two Hamilton decompositions with different divisions there?
This is the hypothesis of the nested theorem of Roberts (tsp-lean, RootDivisions.md). Exhaustive, standard library only.
Run: python3 -I check_divisions.py"""
import sys
from multiprocessing import Pool
def dec(g):
    n=ord(g[0])-63; bits=''.join(format(ord(c)-63,'06b') for c in g[1:]); E=[];k=0
    for j in range(1,n):
        for i in range(j):
            if bits[k]=='1':E.append((i,j))
            k+=1
    return n,E
def atom(n,A):
    full=(1<<n)-1
    for S in range(1,1<<(n-1)):
        s=bin(S).count('1')
        if s<2 or n-s<2: continue
        c=0
        for v in range(n):
            if S>>v&1: c+=bin(A[v]&~S&full).count('1')
        if c<6: return False
    return True
def run(g):
    n,E=dec(g); A=[0]*n
    for a,b in E:A[a]|=1<<b;A[b]|=1<<a
    if not atom(n,A): return None
    N=[[w for w in range(n) if A[v]>>w&1] for v in range(n)]
    div=[set() for _ in range(n)]
    path=[0]; used=[False]*n; used[0]=True
    def comp(cyc):
        C=set()
        for i in range(n): C.add((cyc[i],cyc[(i+1)%n])); C.add((cyc[(i+1)%n],cyc[i]))
        prev,cur,k=None,0,0
        while True:
            nx=[w for w in N[cur] if (cur,w) not in C and w!=prev]
            prev,cur=cur,nx[0]; k+=1
            if cur==0: break
        if k!=n: return
        for i in range(n):
            v=cyc[i]; p=frozenset((cyc[i-1],cyc[(i+1)%n])); div[v].add(frozenset((p,frozenset(set(N[v])-p))))
    def rec(v):
        if len(path)==n:
            if A[v]&1 and path[1]<path[-1]: comp(path)
            return
        for w in N[v]:
            if not used[w]:
                used[w]=True; path.append(w); rec(w); path.pop(); used[w]=False
    rec(0)
    return n,g,[len(d) for d in div]
if __name__=='__main__':
    import json
    with open('data/all.jsonl') as source:
        gs=[json.loads(line)['g6'] for line in source]
    with open('../census/extra.cert') as source:
        gs.append(next(line.split()[1] for line in source if line.startswith('G ')))
    assert len(set(gs))==len(gs)==1654

    with Pool(8) as p: R=[r for r in p.map(run,gs,chunksize=4) if r]
    from collections import Counter
    c=Counter()
    for n,g,d in R:
        c[(n,'atoms')]+=1; c[(n,'all roots >=2')]+=min(d)>=2; c['total']+=1; c['ok']+=min(d)>=2
        if min(d)<2: print('short',n,g,d)
    assert len(R)==len(gs)>0 and c["ok"]==len(gs)
    print(sorted((k if isinstance(k,tuple) else (99,k),v) for k,v in c.items()))
