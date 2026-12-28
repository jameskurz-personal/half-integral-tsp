"""Alternate verifier for saved first-seed outputs, independent of the companion."""
import networkx as nx
import json, itertools as it
from pathlib import Path
from collections import defaultdict, Counter
assert __debug__
D=Path(__file__).resolve().parent
def named(G):
    n=len(G)
    assert nx.is_connected(G) and set(dict(G.degree()).values())=={4}
    if n==19:
        E=json.loads((D/'Robertson19.json').read_text())['E']
        assert nx.is_isomorphic(G,nx.Graph(E))
    else:
        assert n==26
        points=[x for x in it.product(range(3),repeat=3) if any(x) and next(i for i in x if i)==1]
        plane=nx.Graph([(i,13+j) for i,p in enumerate(points) for j,q in enumerate(points)
                        if sum(a*b for a,b in zip(p,q))%3==0])
        assert nx.is_isomorphic(G,plane)
    for u,v in list(G.edges()):
        G.remove_edge(u,v)
        assert nx.shortest_path_length(G,u,v)>=(4 if n==19 else 5)
        G.add_edge(u,v)
    for k in range(2,n//2+1):
        if k<4:assert 4*k-k*(k-1)>=6
        else:assert (4*k-4)**2>k*k*(k-1)
    if n==26:
        for k in range(6,14):
            for a in range(3,k//2+1):
                b=k-a
                t,r=divmod(2*k-5,b)
                assert b*t*(t-1)+2*r*t>a*(a-1)
        assert min(map(len,nx.cycle_basis(G)))==6
def check(lines):
    G=nx.from_graph6_bytes(lines[0].encode())
    named(G)
    n=len(G)
    E=sorted([tuple(sorted(e)) for e in G.edges()],key=lambda e:e[::-1])
    st=[{i for i,e in enumerate(E) if v in e} for v in G]
    def Z(s):
        a,*rest=sorted(s)
        return [frozenset((a,b)) for b in rest]
    targets={}
    for r in G:
        s=st[r]
        for i,b in enumerate(Z(s)):targets[r,i]=frozenset((b,frozenset(s-b),frozenset(s)))
        for i,t in enumerate(sorted(s)):targets[r,9+i]=frozenset(frozenset(p) for p in it.combinations(s-{t},2))
    accepted=defaultdict(list)
    for line in lines[1:]:
        r,q,_,_,c,d=line.split()
        r,q=int(r),int(q)
        assert len(c)==len(d)==2*n
        states=[[] for v in G]
        load=Counter()
        for j,p in enumerate(['01','02','12']):
            X={i for i,x in enumerate(c) if x in p}
            T={i for i,x in enumerate(d) if x==str(j)}
            assert not T&(X|st[r])
            K=nx.Graph()
            K.add_nodes_from(set(G)-{r})
            K.add_edges_from(E[i] for i in (X|T)-st[r])
            assert nx.is_connected(K)
            load.update(X)
            load.update(T)
            load.update(T)
            for v in G:
                s=frozenset(st[v]&X)
                assert len(s) in (2,4)
                states[v].append(s)
        assert max(load.values())<=2 and frozenset(states[r])==targets[r,q]
        good={}
        for v in set(G)-{r}:
            h=[sum(x==b or x==st[v]-b for x in states[v]) for b in Z(st[v])]
            good[v]={i for i,x in enumerate(h) if x==min(h) and sum(h)-x==2}
        accepted[r,q].append(good)
    assert set(targets)==set(accepted)
    for laws in accepted.values():
        special={v for law in laws for v,x in law.items() if len(x)<3}
        for marking in it.product(range(3),repeat=len(special)):
            assert any(all(m in law[v] for v,m in zip(special,marking)) for law in laws)
    print(n,len(lines)-1,'certificates',len(accepted),'cases passed')
for block in (D/'extra.cert').read_text().split('G ')[1:]:check(block.splitlines())
