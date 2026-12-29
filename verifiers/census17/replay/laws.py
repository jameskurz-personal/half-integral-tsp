from tsp43lib import *
from verify_fractional_laws import cases
from itertools import combinations,product
import numpy as np, sys,json
from scipy.optimize import linprog
from fractions import Fraction
def cycles(n,E):
    tree=[];basis=[];d=[0]*n;d[0]=1
    for _ in range(n):
        for i,(u,v) in enumerate(E):
            if d[u] != d[v]:
                tree.append((i,v if d[u] else u));d[u]=d[v]=1
    star=stars(n,E)
    for j in range(len(E)):
        if j in dict(tree):continue
        a=[0]*len(E);a[j]=1
        for i,v in reversed(tree):a[i]=sum(a[k] for k in star[v])%2
        basis.append(a)
    B=np.array(basis,dtype=np.uint8)
    return np.array([B[i] for i in range(0)],dtype=np.uint8) if not len(B) else ((np.arange(1<<len(B))[:,None]>>np.arange(len(B)))&1).astype(np.uint8)@B%2
def get(g,r,qn,K=3):
    n,E=graph6(g);star=stars(n,E); V=[i for i in range(n) if i!=r]
    root=Z_law(pairings(star[r])[int(qn[1])]) if qn.startswith("Z") else T_law(star[r],star[r][['T111','T100','T010','T001'].index(qn)])
    C=cycles(n,E)
    st=C[:,star]@np.array([1,2,4,8],np.uint8)
    target=[sum(1<<star[r].index(e) for e in L) for L in root]
    keep=np.isin(st[:,r],target)&(st!=0).all(axis=1)&((st[:,V]==15).sum(axis=1)<=K)
    C=C[keep];st=st[keep]
    J=[[int(j) for j in np.where(a)[0] if j not in star[r]] for a in C]
    import os
    doubles=bool(os.getenv('ALLOW_D'))
    keep=[];D=[]
    for i,l in enumerate(J):
        comp=components(V,[E[j] for j in l])
        num=len(set(comp.values()))
        if num==1:keep.append(i);D.append([])
        elif doubles and num==2:
            for j,(a,b) in enumerate(E):
                if r not in (a,b) and comp[a]!=comp[b]:keep.append(i);D.append([j])
        elif doubles and num==3:
            links=[j for j,(a,b) in enumerate(E) if r not in (a,b) and comp[a]!=comp[b]]
            for a,b in combinations(links,2):
                if len({comp[x] for e in [a,b] for x in E[e]})==3:keep.append(i);D.append([a,b])
    J=[J[i] for i in keep]; C=C[keep].astype(float);st=st[keep]
    for i,d in enumerate(D):C[i,d]=2
    print(g,r,qn,'columns',len(J),flush=True)
    odd=np.array([[(st[:,v]!=15)&(st[:,v]!=p)&(st[:,v]!=15-p) for p in (3,5,9)] for v in V],dtype=float)
    rt=np.array([st[:,r]==t for t in target],dtype=float)
    def solve(exc):
        mask=(st[:,[v for v in V if v not in exc]]!=15).all(axis=1)
        idx=np.flatnonzero(mask)
        if len(idx)<3:return
        eq=[*rt];rhs=[1]*3
        ub=[*C.T];up=[2]*len(E)
        for i,v in enumerate(V):
            for p in range(3):
                if exc.get(v,0)>>p&1:ub.append(odd[i,p]);up.append(2)
                else:eq.append(odd[i,p]);rhs.append(2)
        res=linprog((st[idx][:,V]==15).sum(axis=1),np.array(ub)[:,idx],up,np.array(eq)[:,idx],rhs,method='highs-ds',options={'threads':1})
        if not res.success:return
        law=[[str(Fraction(float(x)).limit_denominator(10000000)/3),J[j],D[j]] for j,x in zip(idx,res.x) if x>1.e-8]
        q,acc=check_node_law(n,E,r,law);assert q==root
        return law,acc
    def missing(accs):
        if not accs:return {}
        def f(i,d):
            if i==len(accs):return d
            a=accs[i]
            if any(x not in a[v] for v,x in d.items()):return f(i+1,d)
            for v in V:
                if v not in d:
                    for x in set(range(3))-a[v]:
                        ans=f(i+1,{**d,v:x})
                        if ans is not None:return ans
        return f(0,{})
    accs=[];laws=[];mu={};cnt=0
    def add(ans):
        nonlocal mu
        law,acc=ans
        assert all(m in acc[v] for v,m in mu.items())
        accs.append(acc);laws.append(dict(root=r,law=law))
        mu=missing(accs)
    def finish():
        for i in reversed(range(len(accs))):
            if missing(accs[:i]+accs[i+1:]) is None:
                del accs[i],laws[i]
        print('PASS',len(laws),'laws',cnt,'attempts',flush=True)
        data=dict(n=n,E=E,laws=laws,g6=g)
        cases(data);return data
    for k in range(min(2,K)+1):
        for vs in combinations(V,k):
            for ex in product([1,2,4],repeat=k):
                if any(v in mu and e>>mu[v]&1 for v,e in zip(vs,ex)):continue
                cnt+=1
                ans=solve(dict(zip(vs,ex)))
                if not ans:continue
                add(ans)
                if mu is None:return finish()
        print('level',k,cnt,'miss',mu,flush=True)
    while mu is not None:
        # Find a law accepted on the current uncovered marking.
        exc={v:7^(1<<mu.get(v,0)) for v in V}
        ans=solve(exc);cnt+=1
        if not ans:raise RuntimeError(('LP infeasible in pool',mu))
        # Relax the restrictions on marking coverage one by one.
        for v in sorted(V,key=lambda w:w in mu):
            for mask in [0,1,2,4]:
                if mask&~exc[v]:continue
                cand=solve({**exc,v:mask});cnt+=1
                if cand:
                    exc[v]=mask;ans=cand;break
        add(ans)
        print(cnt,len(laws),mu,flush=True)
    return finish()
if __name__=='__main__':
    import warnings
    warnings.filterwarnings('ignore',message='Unrecognized options')
    g,r,q=sys.argv[1:4]
    rec=get(g,int(r),q,int(sys.argv[5]) if len(sys.argv)>5 else 3)
    with open(sys.argv[4],'w') as f:json.dump([rec],f)
