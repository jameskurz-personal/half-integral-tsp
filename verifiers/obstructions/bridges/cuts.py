import itertools as it,json,networkx as nx
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType

def shores(H):
    # Nonempty proper, min internal degree two on both sides.
    n=len(H)
    with Solver(name='cadical195') as s:
        s.add_clause([1]);s.add_clause([-v-1 for v in H])
        for v in H:
            for a in it.combinations(H[v],3):
                for b in (1,-1):s.add_clause([-b*(v+1)]+[b*(w+1) for w in a])
        for i,(u,v) in enumerate(H.edges()):
            for b in (1,-1):s.add_clause([b*(u+1),-b*(v+1),n+i+1])
        s.append_formula(CardEnc.atmost(list(range(n+1,3*n+1)),12,encoding=EncType.totalizer))
        while s.solve():
            m=set(s.get_model());Q={x for x in H if x+1 in m}
            s.add_clause([(-1 if i in Q else 1)*(1+i) for i in H])
            yield Q
def graphs():
    yield 62,6,nx.Graph(json.load(open('badround.json'))[0])
if __name__=='__main__':
    for n,g,H in graphs():
        assert set(H)==set(range(n)) and all(d==4 for v,d in H.degree()) and nx.girth(H)==g
        A=list(shores(H))
        assert min(nx.cut_size(H,S) for S in A)==2*g
        print(n,g,sorted((nx.cut_size(H,S),min(len(S),n-len(S))) for S in A),flush=True)
