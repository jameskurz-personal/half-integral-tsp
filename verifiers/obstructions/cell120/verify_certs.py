"""Standalone exact verifier (standard library only). Checks each certificate from the definitions of A4 and prints E[c_P(J)-1] vs |U cap dP|/12."""
import json,sys,glob
from fractions import Fraction as F
def check(fn):
    D=json.load(open(fn)); E=[tuple(e) for e in D['E']]; n=len(E)//2; r=D['root']; dem=D['dem']; mark=D['mark']; law=[(int(x),F(q)) for x,q in D['law']]
    lab=D.get('partition') or list(range(n)); star=[[i for i,e in enumerate(E) if v in e] for v in range(n)]
    assert len(set(E))==2*n==len(E) and all(0<=a<b<n for a,b in E) and all(len(s)==4 for s in star)
    assert sum(q for _,q in law)==1 and min(q for _,q in law)>0
    t=dem[1] if dem[0]=='T' else None; u=None if t is None else sum(E[t])-r; assert t is None or r in E[t]
    U=[i for i,e in enumerate(E) if r not in e and u not in e]; a=[F(0)]*len(E)
    for i in U: a[i]=F(1,4)
    if t is not None: a[t]=F(1)
    rate=[F(0)]*len(E); st=[{} for _ in range(n)]; ec=F(0)
    for X,q in law:
        on=[X>>i&1 for i in range(len(E))]
        for i,o in enumerate(on): rate[i]+=q*o
        for v in range(n):
            s=tuple(on[i] for i in star[v]); assert sum(s) in (2,4); st[v][s]=st[v].get(s,F(0))+q
        p={lab[v]:lab[v] for v in range(n) if v!=r}
        def f(x):
            while p[x]!=x: x=p[x]
            return x
        for i,(x,y) in enumerate(E):
            if on[i] and r not in (x,y): p[f(lab[x])]=f(lab[y])
        ec+=q*(sum(p[x]==x for x in p)-1)
    assert all(rate[i]==F(2,3)*(1-a[i]) for i in range(len(E)))
    for v in range(n):
        P=[sum((z for s,z in st[v].items() if sum(s)==2 and s[0]==s[j+1]),F(0)) for j in range(3)]; full=st[v].get((1,1,1,1),F(0))
        if v==r and t is None: assert P[dem[1]]==0 and full==F(1,3)
        elif v in (r,u): assert full==0 and P==[F(1,3)]*3 and all(s[star[v].index(t)]==0 for s in st[v])
        else:
            m=mark[v]; b,c=[j for j in range(3) if j!=m]; assert P[b]+P[c]==F(2,3) and P[m]<=min(P[b],P[c]) and full==(1-sum(a[i] for i in star[v]))/3
    bud=F(sum(lab[E[i][0]]!=lab[E[i][1]] for i in U),12); assert str(ec)==D['Ec'] and str(bud)==D['budget']
    print(fn.split('/')[-1],'n',n,dem,'sets',len(law),'E =',ec if len(str(ec))<20 else float(ec),'budget =',bud,'VIOLATION' if ec>bud else 'ok')
    assert n==300 and ec>bud and [list(e) for e in E]==json.load(open('cell120_quotients.json'))['C2']
for fn in ('cert_C2_S.json','cert_C2_T.json'): check(fn)
