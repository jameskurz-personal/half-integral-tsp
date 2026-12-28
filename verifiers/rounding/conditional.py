"""Enumerate joint output laws. Floating LP is ONLY a proposal. All identities over Q."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
from pathlib import Path
import json, random
import numpy as np
import networkx as nx
from scipy.optimize import linprog
assert __debug__
N=Path(__file__).resolve().parents[1]
tables=json.loads((N/'rounding/cycles.json').read_text())
rng=random.Random(270501)
theta=F(37671959,101671959)
U,C,Y=1-theta,3*theta/13,10*theta/13
def rotations(k):
    words=tables[str(k)]['skip3']['mix'] if k!=5 else {'11111':'1'}
    P=Counter()
    for s,w in words.items():
        for i in range(k):
            P[s[i:]+s[:i]]+=F(w)/k
    assert sum(P.values())==1
    return P
def bits(s): return bin(s).count('1')
def check(name,red,blue):
    cycles=red+blue
    n=sum(map(len,red))
    E=[(a,b) for c in cycles for a,b in zip(c,c[1:]+c[:1])]
    G=nx.Graph(E)
    assert G.number_of_edges()==2*n and all(G.degree(v)==4 for v in range(n))
    assert min(sum((s>>i^s>>j)&1 for i,j in E) for s in range(1,1<<(n-1)) if 2<=bits(s)<=n-2)>=6
    assert all(sorted(sum(color,[]))==list(range(n)) for color in (red,blue))
    owners=[[i for i,c in enumerate(cycles) if v in c] for v in range(n)]
    assert min(sum((s>>i^s>>j)&1 for i,j in owners) for s in range(1,1<<(len(cycles)-1)))>=4
    pos={frozenset(e):1<<i for i,e in enumerate(E)}
    def mask(c):return sum(pos[frozenset(e)] for e in zip(c,c[1:]+c[:1]))
    basis=[mask(c) for c in nx.cycle_basis(G)]
    def span(b):
        out=[0]
        for i in b:out+= [s^i for s in out]
        return out
    space=span(basis)
    assert len(set(space))==len(space)==2**(n+1)
    R=(1<<n)-1
    B=R<<n
    star=[sum(1<<i for i,e in enumerate(E) if v in e) for v in range(n)]
    link=lambda x,v:bits(x&star[v]&R)%2
    assert all(link(x,v)==bits(x&star[v]&B)%2 for x in space for v in range(n))
    A=np.array([[1]+[(x>>i)&1 for i in range(2*n)]+[link(x,v) for v in range(n)] for x in space]).T
    cm=list(map(mask,cycles))
    flips=span(cm)
    distributions=list(map(lambda c:rotations(len(c)),cycles))
    words=list(product(*[list(d.items()) for d in distributions]))
    for sign in (-1,1):
        unconditional=Counter({x:U/len(space) for x in space})
        unconditional[R]+=C/2
        unconditional[B]+=C/2
        histories=[]
        asym=0
        for ws in words:
            mass=F(1)
            for w,t in ws:mass*=t
            target=[10]+[3+2*int(d) for w,_ in ws for d in w]+[8]*n
            # Adversarial preference for or against a particular mixed pre-flip state.
            objective=[sign*int((x&star[0])==((star[0]&R)&-(star[0]&R)) + ((star[0]&B)&-(star[0]&B)))+rng.random()/100 for x in space]
            opt=linprog(objective,A_eq=A,b_eq=np.array(target)/10,method='highs-ds')
            assert opt.success
            weights={i:F(float(p)).limit_denominator(10**6) for i,p in enumerate(opt.x) if p>1e-9}
            assert min(weights.values())>0 and len(weights)<=3*n+1
            assert all(sum(p*int(row[i]) for i,p in weights.items())==F(t,10) for row,t in zip(A,target))
            mu={space[i]:p for i,p in weights.items()}
            asym+=int(any(mu.get(x^R^B,0)!=p for x,p in mu.items()))
            histories.append((mass,mu))
            for x,p in mu.items():
                for f in flips:unconditional[x^f]+=Y*mass*p/len(flips)
        assert sum(unconditional.values())==1 and (n==5 or asym)
        for v,st in enumerate(star):
            ri,bi=owners[v]
            other=span([m for m in cm if m not in [cm[ri],cm[bi]]])
            states={x&st for x in space}
            assert len(states)==8
            for s in states:
                truth={x:p for x,p in unconditional.items() if x&st==s}
                ps=sum(truth.values())
                truth={x:p/ps for x,p in truth.items()}
                hit=link(s,v)
                lprob=F(4 if hit else 1,5)
                mono=s in (R&st,B&st)
                pu,pc,py=U/8,C*int(mono)/2,Y*lprob/4
                assert pu+pc+py==ps
                z=F(1,2)+theta*F(3,26)
                assert ps==(z/4 if bits(s)==2 else F(1,2)-3*z/4)
                us=[x for x in space if x&st==s]
                assert 8*len(us)==len(space)
                got=Counter({x:pu/ps/len(us) for x in us})
                if mono:got[R if s&R else B]+=pc/ps
                for mass,mu in histories:
                    cond={x:p/lprob for x,p in mu.items() if link(x,v)==hit}
                    assert sum(cond.values())==1
                    for x,p in cond.items():
                        y=x
                        for i in [ri,bi]:
                            bit=(cm[i]&st)&-(cm[i]&st)
                            if (y^s)&bit:y^=cm[i]
                        for f in other:got[y^f]+=py/ps*mass*p/len(other)
                assert dict(got)==truth
        print(name,'direction',sign,'words',len(words),'asymmetric',asym,'states',8*n,'all exact')
for n in (5,7,8,9):
    check('C%d(1,2)'%n,[list(range(n))],[[2*i%n for i in range(n)]] if n%2 else [list(range(j,n,2)) for j in (0,1)])
check('octahedron',[[0,1,3,2,4,5]],[[0,2,1,5,3,4]])
check('K44',[[0,4,1,5],[2,6,3,7]],[[0,6,1,7],[2,4,3,5]])
