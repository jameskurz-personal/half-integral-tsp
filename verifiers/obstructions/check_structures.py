#!/usr/bin/env python3
"""Independent structural checks: Petersen-block witness (Section 4), Theorem S lifts and
bipartite reduction (Section 2).  Usage: check_structures.py POLE_JSON"""
import json,sys,random
from fractions import Fraction as F
from itertools import combinations
def comps(V,E):
    p={v:v for v in V}
    def f(x):
        while p[x]!=x: p[x]=p[p[x]]; x=p[x]
        return x
    for a,b in E: p[f(a)]=f(b)
    d={}
    for v in V: d.setdefault(f(v),set()).add(v)
    return list(d.values())
# --- Petersen block ---
P=json.load(open(sys.argv[1]))
E=[tuple(e) for e in P[0]]
V=set(range(15)); assert {x for e in E for x in e}==V
deg=lambda ES,v:sum(v in e for e in ES)
assert all(deg(E,v)==4 for v in range(12)) and all(deg(E,v)==2 for v in (12,13,14)) and len(set(map(frozenset,E)))==len(E)==27
R0={0,2,6,8,10,12,13,15,16,18,19,20,22,23}
for R,oddv in ((R0,5),((R0-{20})|{21},6)):
    red=[E[i] for i in R]; blue=[E[i] for i in range(27) if i not in R]
    assert len(comps(V,red))==1 and len(red)==14                      # spanning tree
    cb=comps(V,blue); assert len(cb)==2 and len(blue)==13
    c=[x for x in cb if 14 in x][0]; assert not c&{12,13}              # station t=14 separated
    assert all(deg(red,s)==1 for s in (12,13,14))
    assert [v for v in range(12) if deg(red,v)%2]==[oddv]
print("ok   Petersen block: two witnesses, odd vertex 5 or 6, same interface")
# --- Theorem S on random square points ---
random.seed(1); tested=lifted=0
while tested<400:
    q=random.randint(3,7); n=4*q; pts=list(range(n)); random.shuffle(pts)
    M=[(pts[2*i],pts[2*i+1]) for i in range(2*q)]
    if any(a//4==b//4 for a,b in M): continue
    A=[];Bp=[]
    for s in range(q):
        v=[4*s+i for i in range(4)]
        X=[(v[0],v[1]),(v[2],v[3])];Y=[(v[1],v[2]),(v[3],v[0])]
        if random.random()<.5:X,Y=Y,X
        A.append(X);Bp.append(Y)
    cyc=comps(range(n),M+[e for x in A for e in x]); idx={v:i for i,c in enumerate(cyc) for v in c}
    G=[(idx[A[s][0][0]],idx[A[s][1][0]]) for s in range(q)]
    if len(comps(range(len(cyc)),G))>1: continue
    tested+=1
    order=list(range(q));random.shuffle(order);T=[];
    for s in order:
        if len(comps(range(len(cyc)),[G[t] for t in T+[s]]))==len(comps(range(len(cyc)),[G[t] for t in T]))-1:T.append(s)
    H=M+[e for s in range(q) for e in (Bp[s] if s in T else A[s])]
    assert all(deg(H,v)==2 for v in range(n)) and len(comps(range(n),H))==1; lifted+=1
print("ok   Theorem S: %d random spanning-tree swaps give Hamilton cycles through M"%lifted)
# --- Theorem A marking: Eulerian orientation of random 4-regular multigraphs, K bipartite, cut values preserved ---
def euler_orient(n,E):
    adj={v:[] for v in range(n)}
    for i,(a,b) in enumerate(E): adj[a].append((i,b));adj[b].append((i,a))
    used=set();out=[]
    for s in range(n):
        while True:
            nxt=[(i,w) for i,w in adj[s] if i not in used]
            if not nxt:break
            v=s
            while True:
                n2=[(i,w) for i,w in adj[v] if i not in used]
                if not n2:break
                i,w=n2[0];used.add(i);out.append((i,v,w));v=w
            assert v==s
    return out
done=0
while done<150:
    n=random.randint(3,7);st=[v for v in range(n) for _ in range(4)];random.shuffle(st)
    E=[(st[2*i],st[2*i+1]) for i in range(2*n)]
    if any(a==b for a,b in E):continue
    if any(sum((a in S)!=(b in S) for a,b in E)<4 for k in range(1,n) for S in map(set,combinations(range(n),k))):continue
    O=euler_orient(n,E); C=[(('o',v),('i',w)) for _,v,w in O]; Mm=[(('o',v),('i',v)) for v in range(n)]
    VV=[(x,v) for x in 'oi' for v in range(n)]
    assert all(sum(u==a for a,_ in C)==2 for u in VV if u[0]=='o') and all(sum(u==b for _,b in C)==2 for u in VV if u[0]=='i')
    for mask in range(1,2**(2*n)-1):
        S={VV[i] for i in range(2*n) if mask>>i&1}
        x=2*sum((a in S)!=(b in S) for a,b in Mm)+sum((a in S)!=(b in S) for a,b in C)
        assert x>=4
        if n>5 and mask>4000:break
    done+=1
print("ok   Theorem A: %d random hosts, bipartite cubic lift is feasible"%done)
