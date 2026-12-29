"""Standalone proof of six zero-doubling obstructions. Only standard Python.
Enumerate even subgraphs via free chords of a spanning tree, force tree
edges by parity. No floating point, solver, or search output trusted.
"""
import json,sys
from itertools import combinations
from pathlib import Path
from tsp43lib import graph6,is_atom,stars,pairings,need,Z_law,is_connected
def even(n,E):
    visited={0};tree=[]
    while len(visited)<n:
        for j,(a,b) in enumerate(E):
            if (a in visited) != (b in visited):
                v=b if a in visited else a
                tree.append((v,j));visited.add(v);break
        else:raise ValueError("disconnected")
    chords=sorted(set(range(2*n))-{j for v,j in tree})
    star=list(map(set,stars(n,E)))
    need(len(chords)==n+1,'cycle dimension')
    for m in range(1<<len(chords)):
        X={j for i,j in enumerate(chords) if m>>i&1}
        for v,j in reversed(tree):
            if len(X&star[v])%2:X.add(j)
        need(all(len(X&a)%2==0 for a in star),'parity')
        yield X
def check(d):
    g,r,q,mu=d['g6'],d['r'],d['q'],d['mu']
    n,E=graph6(g);need(is_atom(n,E),'atom')
    V=set(range(n))-{r};star=list(map(set,stars(n,E)))
    need(len(mu)==n and all(mu[v] in (0,1,2) for v in V),'marking')
    need(q in ('Z0','Z1','Z2'),'Z law')
    target=list(Z_law(pairings(star[r])[int(q[1])]))
    y=d['y'];rows=d['rows']
    need(len(y)==len(rows) and all(type(w)==int for w in y),'integer dual')
    marks=set();cap=[0]*3
    for row,w in zip(rows,y):
        if not w:continue
        if row[0]=='root':
            need(row[1] in range(3),'root state');cap[row[1]]+=w
        else:
            need(row[0]=='odd' and row[1] in V and row[2]==mu[row[1]] and w==-1 and row[1] not in marks,'dual')
            marks.add(row[1])
    upper=[-1]*3;count=[0]*3
    blocks=[set(pairings(star[v])[mu[v]][0]) for v in sorted(marks)]
    for X in even(n,E):
        state=X&star[r]
        if state not in target:continue
        J=X-star[r]
        if not is_connected(V,[E[e] for e in J]):continue
        i=target.index(state)
        count[i]+=1
        score=sum(len(X&B)%2 for B in blocks)
        upper[i]=max(upper[i],score)
        need(score<=cap[i],'dual violates a column')
    need(sum(count)==d['columns'] and min(count)>0,'column count')
    need(sum(cap)<2*len(marks),'no contradiction')
    print(g,'root',r,q,'vertices',sorted(marks),'mu',mu,'columns',count,'max',upper,'required',2*len(marks),'/3','bound',sum(cap),'/3')
    return g,r,q
if __name__=='__main__':
    keys={check(d) for d in json.load(open(sys.argv[1]))}
    actual={(g,int(r),q) for g,r,q in (s.split() for s in open(sys.argv[2]))}
    need(keys==actual and len(keys)==6,'keys')
    print('PASS. All uncovered zero-doubling keys have exact obstructions.')
