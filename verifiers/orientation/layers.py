"""Base cases for the three-vertex layers, including twist (0 1)."""
import networkx as nx
from itertools import product, permutations, combinations

def check(n):
    A = (0,1,2)
    twist = (1,0,2)
    def arcs(i, x, y):
        return ((i,x),((i+1)%n,y if i+1<n else twist[y]))
    g = nx.Graph(arcs(i,x,y) for i in range(n) for x,y in permutations(A,2))
    assert nx.edge_connectivity(g)==4
    bounds = []
    for k in range(2,3*n//2+1):
        for u in combinations(g,k):
            v = set(g)-set(u)
            b = nx.cut_size(g,u)
            assert b>=6
            if not nx.is_forest(g.subgraph(u)) and not nx.is_forest(g.subgraph(v)):
                bounds.append(b)
    assert min(bounds)==(6 if n==3 else 8)
    def packing(s):
        r = set()
        for i,p in enumerate(s):
            q = s[i+1] if i<n-1 else twist[s[0]]
            if p==q:
                x,y = sorted(set(A)-{p})
                pairs = [(x,y),(y,x)]
            else:
                z = 3-p-q
                pairs = [(q,z),(z,p)]
            r.update(arcs(i,x,y) for x,y in pairs)
        assert sorted(x for x,y in r)==sorted(y for x,y in r)
        return r
    def good(r,root=None):
        h=g.copy()
        h.remove_edges_from(r)
        if root is not None: h.remove_node(root)
        return nx.is_connected(h)
    om = [A]*n
    if n%2==0: om[-2]=(0,2,1)
    rows = [packing(s) for s in zip(*om)]
    assert all(map(good,rows)) and len(set.union(*rows))==6*n
    if n==3:
        for v in g:
            possible=[r for s in product(A, repeat=n) if good((r:=packing(s)),v)]
            assert any(len(set.union(*rs))==6*n for rs in combinations(possible,3))
    print(n,'levels: cut and coloring checks passed')
for n in [3,4]:
    check(n)
