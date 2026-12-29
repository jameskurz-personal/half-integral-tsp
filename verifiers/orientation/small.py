import json
from fractions import Fraction as F
from itertools import combinations
def base():
    return [(0,6),(0,3),(1,5),(1,4),(2,6),(2,4),(3,2),(3,5),(4,0),(4,1),(5,3),(5,1),(6,0),(6,2)]
def expand(D,S):
    m=len(D)//2
    D=list(D)
    for v in S:
        a,b,c,d=v,m,m+1,m+2
        m+=3
        out=iter((a,b)); inn=iter((c,d))
        D=[(next(out) if x==v else x,next(inn) if y==v else y) for x,y in D]
        D.extend([(a,b),(b,c),(c,d),(d,a),(c,a),(d,b)])
    return D
def connected(D,R):
    n=len(D)//2
    p=list(range(n))
    def root(x):
        while x!=p[x]: x=p[x]
        return x
    for i,(u,v) in enumerate(D):
        if i not in R:p[root(u)]=root(v)
    return sum(x==i for i,x in enumerate(p))==1
def rows(D):
    n=len(D)//2
    opts=[[(i,v) for i,(x,v) in enumerate(D) if x==u]+[(None,u)] for u in range(n)]
    def go(j,used,R):
        if j==n:
            if connected(D,R):yield sorted(R)
            return
        for k,v in opts[j]:
            if v not in used:yield from go(j+1,used|{v},R if k==None else R|{k})
    return list(go(0,set(),set()))
def solve(D):
    import numpy as np
    from scipy.optimize import linprog
    C=rows(D);A=np.zeros((len(D),len(C)))
    for i,R in enumerate(C): A[R,i]=1
    res=linprog(np.ones(len(C)),A_ub=-A,b_ub=-np.ones(len(D)))
    print(len(C),res.fun)
    w=[F(-float(x)).limit_denominator(10000) for x in res.ineqlin.marginals]
    law=[(str(F(float(x/res.fun)).limit_denominator(100000)),R) for x,R in zip(res.x,C) if x>1e-9]
    print(list(map(str,w)),law[:2])
    return law,w
def ham(D):
    n=len(D)//2
    def go(x,S,R):
        for i,e in enumerate(D):
            if x in e:
                y=sum(e)-x
                if y==0 and len(S)==n and connected(D,R+[i]):return R+[i]
                if y not in S:
                    t=go(y,S|{y},R+[i])
                    if t:return t
    return go(0,{0},[])
if __name__=='__main__':
    B=base(); _,w=solve(B)
    D=expand(B,[1,3,6]);law,_=solve(D);h=ham(D);print(h)
    json.dump(dict(arcs=D,w=list(map(str,w+[F(0)]*18)),law=law,ham=h),open('witness.json','w'),indent=1)
