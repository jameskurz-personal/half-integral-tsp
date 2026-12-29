"""Identify the failing atoms with the chain construction and replay its score bound."""
from verify_zero import even
from tsp43lib import *
import json,sys
orders={9:[(0,3),(7,8),(1,2),(4,5)],11:[(5,7),(1,2),(9,10),(3,4),(6,8)],
        13:[(0,4),(8,9),(2,3),(6,7),(11,12),(1,5)]}
for d in json.load(open(sys.argv[1])):
    n,E=graph6(d['g6']);r=d['r'];st=stars(n,E);k=n//2;L=orders[n]
    ends=L[0]+L[-1]
    edges=[L[0],L[-1]]+[(r,x) for x in ends]+[(x,y) for a,b in zip(L,L[1:]) for x in a for y in b]
    need({frozenset(e) for e in E}=={frozenset(e) for e in edges} and is_atom(n,E),'chain')
    blocks={};mu=[]
    for i,layer in enumerate(L):
        for v in layer:
            neighbors=set(L[i-1]) if i else set(layer)|{r}
            blocks[v]={j for j in st[v] if sum(E[j])-v in neighbors}
    for v in range(n):
        mu.append(None if v==r else next(p for p,t in enumerate(pairings(st[v])) if blocks[v] in t))
    target=list(Z_law(pairings(st[r])[int(d['q'][1])]))
    for B in target[:2]:need(len({sum(E[e])-r for e in B}&set(L[0]))==1,'cross pairing')
    hi=[-1]*3;ct=[0]*3
    for X in even(n,E):
        state=X.intersection(st[r])
        if state not in target:continue
        if not is_connected(set(range(n))-{r},[E[j] for j in X-set(st[r])]):continue
        i=target.index(state)
        val=sum(len(X&B)%2 for B in blocks.values())
        need(val==k if i<2 else val<=2*k-2,'chain bound')
        hi[i]=max(hi[i],val);ct[i]+=1
    need(sum(ct)==d['columns'],'columns')
    print(n,d['q'],L,'mu',mu,'scores',hi,'required',4*k,'/3','bound',(4*k-2),'/3')
