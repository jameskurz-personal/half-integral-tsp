"""Independent reduced-cost verification of the S14-A Y(5) upper bounds.
Mask the cubic skeleton, price optional broken doubled paths by Kruskal.
"""
from collections import Counter
from fractions import Fraction as F
import json,sys
from itertools import product
def orientations(E):
    items=sorted(Counter(tuple(sorted(e)) for e in E).items())
    n=len(E)//2
    def rec(i,D,o,a):
        if i==len(items):
            yield sorted(D);return
        (x,y),m=items[i]
        for t in range(m+1):
            L=[(x,y)]*t+[(y,x)]*(m-t)
            u=o.copy();v=a.copy()
            for p,q in L:u[p]+=1;v[q]+=1
            if max(u+v)<=2:yield from rec(i+1,D+L,u,v)
    return list(rec(0,[],[0]*n,[0]*n))
def verify():
    E,W=json.load(open('every.json'))
    C=list(map(tuple,E[:18]));M=[tuple(sorted(e)) for e in E[18::2]]
    assert all(E[i]==E[i+1] for i in range(18,36,2))
    assert sorted(sum(map(list,M),[]))==list(range(18))
    assert Counter(v for e in C for v in e)==Counter({x:2 for x in range(18)})
    bits=[(1<<u)|(1<<v) for u,v in E]
    assert min(sum((x&e) not in (0,e) for e in bits) for x in range(1,1<<17))==4
    # The through paths together with selected C form an even subgraph.
    z=[0];masks=[]
    for x in range(1<<18):
        if x:z.append(z[x&(x-1)]^bits[(x&-x).bit_length()-1])
        if all((z[x]>>u^z[x]>>v)&1==0 for u,v in M):
            masks.append([i for i in range(18) if x>>i&1])
    assert len(masks)==1024
    A=orientations(E);assert len(A)==194 and len(W)==97
    assert all((str(i) in W)^(str(A.index(sorted((b,a) for a,b in D))) in W) for i,D in enumerate(A))
    ans=[]
    for j,w in W.items():
        D=A[int(j)];assert min(w)>=0 and sum(w)>0
        c=Counter(D);it=iter(w);price={}
        for e in sorted(c):
            if e[::-1] in c:
                price[e]=[6*next(it),2*next(it),6*next(it)]
            else:price[e]=[6*next(it)//c[e]]
        assert next(it,None)==None
        CC=[(u,v) if (u,v) in c else (v,u) for u,v in C]
        best=0
        for L in masks:
            out=[0]*18;inn=[0]*18;value=0
            for i in L:
                u,v=CC[i];out[u]+=1;inn[v]+=1
                value+=price[u,v][0]
            if max(out+inn)>1:continue
            fixed=[e for i,e in enumerate(C) if i not in L]
            opts=[]
            for u,v in M:
                k=inn[u]-out[u]
                if k!=out[v]-inn[v]:break
                if k:
                    e=(u,v) if k==1 else (v,u)
                    if e not in c:break
                    P=price[e]
                    value+=P[0] if len(P)==1 else P[0]+3*P[1]+P[2]
                    fixed.append((u,v))
                elif (u,v) in c and (v,u) in c:
                    P=[a+b for a,b in zip(price[u,v],price[v,u])]
                    gain=max(P[1],P[0]*(1-out[u]),P[2]*(1-out[v]))
                    opts.append((gain,u,v))
                else:fixed.append((u,v))
            else:
                p=list(range(18))
                def find(v):
                    while p[v]!=v:v=p[v]
                    return v
                for u,v in fixed:p[find(u)]=find(v)
                for gain,u,v in sorted(opts):
                    if find(u)==find(v):value+=gain
                    else:p[find(u)]=find(v)
                if all(find(x)==find(0) for x in range(18)):best=max(best,value)
        ans.append(F(best,6*sum(w)))
    assert max(ans)==F(78,235)
    print('Y(5) all orientations, largest certified upper bound',max(ans))
if __name__=='__main__':
    verify()
