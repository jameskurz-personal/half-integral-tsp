'''Exact rank-correction certificate. Run python3 -B star.py. Adapted from Phase 24 strong.py.'''
from fractions import Fraction
from math import isqrt
from itertools import combinations,permutations
from collections import defaultdict
links=list(combinations(range(4),2))
def idx(p):
    return tuple(links.index(tuple(sorted((p[i],p[j])))) for i,j in links)
group=[idx(p) for p in permutations(range(4))]
def orderings():
    for o in permutations(range(6)):
        if all(o<=tuple(p[i] for i in o) for p in group): yield o
def add(*ps):
    r=defaultdict(int)
    for p in ps:
        for i,c in p.items():r[i]+=c
    return {i:c for i,c in r.items() if c}
def mul(*ps):
    p={0:1}
    for q in ps:
        if type(q)==int:q={0:q}
        r=defaultdict(int)
        for i,c in p.items():
            for j,d in q.items():r[i+j]+=c*d
        p=r
    return p
def split(p,i,j):
    # expand x_i -> x_i+x_j
    from math import comb
    q=defaultdict(int)
    for a,c in p.items():
        n=(a//32**i)%32
        for k in range(n+1): q[a+k*(32**j-32**i)]+=comb(n,k)*c
    return q
def rowpoly(w):
    d=[add(*(w[i] for i,e in enumerate(links) if v in e)) for v in range(4)]
    D=mul(*d)
    U=[mul(a,a,*(d[i] for i in range(4) if i not in e)) for a,e in zip(w,links)]
    A=[add(*(U[i] for i,e in enumerate(links) if v in e)) for v in range(4)]
    adj=add(*(mul(U[i],U[j]) for i,j in combinations(range(6),2) if set(links[i])&set(links[j])))
    cycles=add(*(mul(*(w[i] for i in range(6) if i not in (j,5-j))) for j in range(3)))
    L=add(mul(2,adj,D),mul(-8,cycles,D,D))
    def link(i,j):return w[links.index(tuple(sorted((i,j))))]
    def numerator(h):
        i,j=links[h]
        k,l=sorted(set(range(4))-{i,j})
        detour=mul(d[i],d[j],link(k,l),add(mul(link(i,k),link(j,l)),mul(link(i,l),link(j,k))))
        g=add(mul(w[h],add(D,mul(-1,U[h]))),mul(-1,detour))
        return g
    G=[numerator(h) for h in range(6)]
    def bonus(h):
        i,j=links[h]
        k,l=sorted(set(range(4))-{i,j})
        return mul(d[k],d[l],G[h],G[h])
    def g(i,j):return G[links.index(tuple(sorted((i,j))))]
    def block(i,j):
        k,l=sorted(set(range(4))-{i,j})
        diff=add(mul(link(i,k),g(k,j),d[l]),mul(-1,link(i,l),g(l,j),d[k]))
        return mul(144*b,D,d[i],d[j],diff,diff)
    base=add(mul(2*b,L),mul(-4*a,D,D,D),*(mul(x,add(mul(4*b+2*a,D,D),mul(-8*b,D,x),mul(4*b,x,x))) for x in A))
    def J(x):
        q=mul(x,add(D,mul(-1,x)))
        return mul(q,add(mul(47640*b//10000,q),mul(-180*b//1000,D,D)),add(D,mul(-2,x)))
    def factor(x):
        return add(mul(528,D,D),mul(-144,D,x))
    return add(mul(800,add(mul(base,D,D),*(J(x) for x in A))),*(mul(b,bonus(h),add(factor(A[i]),factor(A[j]))) for h,(i,j) in enumerate(links)),*(block(i,j) for i,j in permutations(range(4),2)))
def costs(p,k):
    I=[32**i for i in range(6) for _ in range(min(2,(k//32**i)%32))]
    P=sorted({a+b for a,b in combinations(I,2)})
    for i,j in combinations(P,2):
        m=k+i-j;n=k-i+j
        a=p.get(m,0);b=p.get(n,0)
        if a>0 and b>0:yield (isqrt(a*b),m,n)
    I=[32**i for i in range(6) if (k//32**i)%32]
    for i,j in combinations(I,2):
        for h in range(1,min(k//i%32,k//j%32)+1):
            m=k+h*(i-j);n=k-h*(i-j)
            a=p.get(m,0);b=p.get(n,0)
            if a>0 and b>0:yield (isqrt(a*b),m,n)
def cover(p,depth=0):
    bad=[k for k in p if p[k]<0]
    q=p.copy()
    used=0
    for k in sorted(bad,key=lambda k:Fraction(max(costs(p,k),default=(0,))[0],-p[k])):
        for s,m,n in sorted(costs(q,k),reverse=True):
            if q[m]<=0 or q[n]<=0:continue
            s=isqrt(q[m]*q[n])
            t=min(2*s,-q[k])
            u=(t*q[m]+2*s-1)//(2*s);v=(t*q[n]+2*s-1)//(2*s)
            assert 4*u*v>=t*t and 0<u<=q[m] and 0<v<=q[n]
            assert all(((m>>i)&31)+((n>>i)&31)==2*((k>>i)&31) for i in range(0,30,5))
            used+=1
            q[m]-=u;q[n]-=v;q[k]+=t
            if not q[k]:break
    if min(q.values())>=0:return 1,used
    assert depth<50
    k=min(p,key=p.get)
    I=[i for i in range(6) if (k//32**i)%32]
    i,j=max(combinations(I,2),key=lambda z: min(p.get(k+s*(32**z[0]-32**z[1]),0) for s in [1,-1]))
    u,v=cover(split(p,i,j),depth+1)
    w,x=cover(split(p,j,i),depth+1)
    return u+w,v+x
def cones():
    p=rowpoly([{32**i:1} for i in range(6)])
    for ii,o in enumerate(orderings()):
        if len(sys.argv)>1 and ii%4!=int(sys.argv[1]):continue
        q={sum((k//32**i%32)*32**o.index(i) for i in range(6)):v for k,v in p.items()}
        for j in range(5,0,-1):q=split(q,j,j-1)
        yield o,{k:c*16**(k//32**5) for k,c in q.items()}

if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    a,b=2239500,1000000
    assert b%10000==0 and b>0 and a>0
    perms=[tuple(g[i] for i in o) for g in group for o in orderings()]
    assert sorted(perms)==list(permutations(range(6)))
    total=0
    for o,p in cones():
        l,n=cover(p)
        print('CERTIFIED',o,'negative',sum(c<0 for c in p.values()),'leaves',l,'AM-GM steps',n,flush=True)
        total+=n
    print('CERTIFIED',a,b,'AM-GM steps in this run',total)
