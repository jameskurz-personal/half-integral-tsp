"""Check the mixed-module and Petersen certificates directly, using integer rows."""
import json
from pathlib import Path
from fractions import Fraction
from collections import Counter, defaultdict

here = Path(__file__).resolve().parent

def cycles(sizes):
    a = 0
    for n in sizes:
        for i in range(n):
            yield a + i, a + (i + 1) % n
        a += n

def row(n, edges, demands, loose=None):
    degree = [demands.get(i,0) for i in range(n)]
    adj = [set() for i in range(n)]
    for (u,v), w in edges:
        assert w in (0,1,2)
        if w:
            degree[u] += w
            degree[v] += w
            adj[u].add(v)
            adj[v].add(u)
    assert all(d > 0 and d % 2 == 0 for d in degree)
    def reach(x):
        seen = {x}
        frontier = [x]
        while frontier:
            for y in adj[frontier.pop()] - seen:
                seen.add(y)
                frontier.append(y)
        return seen
    if loose is None:
        assert len(reach(0)) == n
    else:
        others = set(demands) - {loose}
        part = reach(min(others))
        assert others <= part and len(part | reach(loose)) == n

def modules():
    configs = defaultdict(set)
    data = json.loads((here/'hex_4term_modules_cert.json').read_text())
    assert len(data) == 528
    for d in data:
        sizes = tuple(d['poly_sizes'])
        n = sum(sizes)
        T = tuple(d['terminals'])
        C = tuple(map(tuple,d['internal_corners']))
        assert sorted(list(T)+[x for e in C for x in e]) == list(range(n))
        colors = {u:i for i in (0,1) for u in d['c'+str(i)]}
        assert set(colors) == set(T) and sorted(colors.values()) == [0,0,1,1]
        a = d['desig']
        assert a in colors and all(c in (0,1,2) for c in d['ic_cols'])
        pair = tuple(sorted(u for u in T if colors[u] == colors[T[0]]))
        configs[sizes,T,C].add((pair,a))
        assert len(d['rows']) == 3 and all(sum(x)<=2 for x in zip(*d['rows']))
        for j, mult in enumerate(d['rows']):
            edges = list(zip(cycles(sizes),mult,strict=True))
            edges += [(e,1+int(c==j)) for e,c in zip(C,d['ic_cols'],strict=True)]
            row(n,edges,{v:1+int(colors[v]==j) for v in T},a if colors[a]==j else None)
    hist = Counter()
    for (sizes,T,C), fillings in configs.items():
        if sizes == (6,):
            assert T == (1,2,4,5) and C == ((0,3),)
            mates = {4,5}
        elif T == (0,4,6,8):
            mates = {4,6,8}
        elif T == (0,4,5,7):
            mates = {4,5}
        else:
            assert sizes == (4,6) and T[:1]==(0,) and T[1] in (1,2) and T[2]==4 and T[3] in (5,6,7)
            mates = set(T[2:])
            if len(fillings)==12:
                assert T[1]==2 and T[3]!=5
                mates.add(T[1])
        assert fillings == {((T[0],v),a) for v in mates for a in T}
        hist[T,len(mates)] += 1
    assert len(configs) == 57 and sum(map(len,configs.values())) == 528
    assert sum(h for (t,k),h in hist.items() if k==3) == 18
    print('Mixed modules and opposite chords:',len(configs),'configurations,',len(data),'triples')

def petersen():
    edges = [(i,(i+1)%5) for i in range(5)]
    edges += [(5+i,5+(i+2)%5) for i in (0,2,4,1,3)]
    edges += [(i,5+i) for i in range(5)]
    start = [6*i for i in range(10)]
    corners = []
    for u,v in edges:
        a,b = start[u],start[v]
        corners.extend([(a,b+1),(a+1,b)])
        start[u]+=2
        start[v]+=2
    graph = corners + list(cycles([6]*10))
    mean = [0]*90
    tours = json.loads((here/'petersen_C6_exact_cert.json').read_text())['tours']
    assert len(tours) == 62 and sum(Fraction(t['weight']) for t in tours)==1
    for t in tours:
        w = Fraction(t['weight'])
        assert w>0
        m = [1+x for x in t['doubled_corners']] + t['hex_mults']
        assert min(m[:30])>=1
        row(60,zip(graph,m,strict=True),{})
        for i,x in enumerate(m):
            mean[i]+=w*x
    assert set(mean[:30])=={Fraction(4,3)} and max(mean[30:])<=Fraction(2,3)
    print('Petersen network: 62 exact tours')

if __name__=='__main__':
    modules()
    petersen()
