"""Make the orientation-independent simple example and a three-cover of it."""
from itertools import permutations
from small import connected
import json
def build():
    Y,W=json.load(open('every.json'));C=Y[:18];M=Y[18::2]
    tr=[15231252,131947081,121031842] # S14-A/undirected.json
    assert all(sum(x>>i&1 for x in tr)>=1+(i>=18) for i in range(27))
    E=C.copy();S=[];cols=[{i for i in range(18) if x>>i&1} for x in tr]
    for j,(a,b) in enumerate(M):
        path=[a]+list(range(18+4*j,22+4*j))+[b]
        S+=path[0:5:2]
        through=[k for k,x in enumerate(tr) if x>>(18+j)&1]
        for u,v in zip(path,path[1:]):
            for l,k in enumerate(through):cols[k].add(len(E)+l%2)
            E.extend([(u,v),(u,v)])
    assert len(S)==27 and len(E)==108
    # At each block extend the chosen two external ports by the path joining them,
    # or take an internal triangle when there are none. Find a simultaneous cover.
    for x in S:
        n=len(E)//2;V=[x,n,n+1,n+2]
        I=[i for i,e in enumerate(E) if x in e];assert len(I)==4
        for j,i in enumerate(I):E[i]=(V[j],sum(E[i])-x)
        B=[(u,v) for u in V for v in V if u<v];m=len(E)
        E+=B
        opts=[]
        for R in cols:
            P=[V[j] for j,i in enumerate(I) if i in R];assert len(P) in (0,2)
            if not P:opts.append([{m+i for i,e in enumerate(B) if z not in e} for z in V])
            else:
                a,b=P;c,d=sorted(set(V)-set(P))
                opts.append([{m+B.index(tuple(sorted(e))) for e in zip(p,p[1:])} for p in [[a,b],[a,c,d,b],[a,d,c,b]]])
        from itertools import product
        choice=next(q for q in product(*opts) if len(set.union(*q))==6)
        for R,r in zip(cols,choice):R.update(r)
    return dict(E=E,cover=list(map(sorted,cols)))
def check():
    data=json.load(open('lift.json'))
    assert json.loads(json.dumps(build()))==data
    E=data['E'];L=list(map(set,data['cover']))
    assert len(E)==len({tuple(sorted(e)) for e in E})==270 and set.union(*L)==set(range(270))
    for x in range(135):
        I={i for i,e in enumerate(E) if x in e}
        assert len(I)==4 and all(len(I&R) in (0,2) for R in L)
    assert all(connected(E,R) for R in L)
    print('Order 135 simple host, verified undirected three-cover')
if __name__=='__main__':
    json.dump(build(),open('lift.json','w'));check()
