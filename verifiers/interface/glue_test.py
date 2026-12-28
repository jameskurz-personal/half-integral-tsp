"""End-to-end exact gluing: r - D0(K5): children c1=cycle cut{vertex, D1(K5)}, c4=cycle cut of 3 vertices, c2,c3 vertices.
Uses certified laws + JKW chain, composes top-down, checks the final law on the actual 11-vertex 4-regular multigraph."""
import sys,json,gzip,itertools;from fractions import Fraction as F
from chain_check import ylaw,xlaw
PM=[(3,12),(5,10),(9,6)];T=F(1,3)
C={}
for i in range(9):
    for l in gzip.open(f'certs/T_5_10.{i}.gz','rt'):
        g,r,nm,L=json.loads(l)
        if g=='D~{':C[nm]=L
K5=[(i,j) for i in range(5) for j in range(i+1,5)]
def k5law(w,lab):
    """mixture over U,V0..V2 with weights w; lab=list of j or None for children 1..4 ; returns [(q,mult vector)]"""
    out=[]
    for nm,a in w.items():
        if a==0:continue
        leaf=next(law for lf,law in C[nm] if all(j is None or c in('U',str(j)) for c,j in zip(lf,lab)))
        for q,m,D in leaf:
            x=[m>>i&1 for i in range(10)]
            for d in D:x[d]=2
            out.append((a*F(q),tuple(x)))
    return out
def hull(m,s):
    """weights of (m0,m1,m2;s) in R' = conv(U,V0,V1,V2)"""
    a=[F(3,2)*(x+s-T) for x in m];w={'U':1-3*s,'V0':a[0],'V1':a[1],'V2':a[2]};assert min(w.values())>=0 and sum(w.values())==1;return w
# ---- graph
E=[];name={}
def e(u,v,k):name[k]=len(E);E.append((u,v))
# vertices: r=0,c2=1,c3=2, c1={3; D1=4,5,6,7}, c4={8,9,10}
# D0 as K5 vertices: 0=r,1=c1,2=c2,3=c3,4=c4. c1's K5-edge order: (0,1),(1,2),(1,3),(1,4). choose M3(c1)=pairing 1 -> ends {01,13} at vertex 3, {12,14} at D1
# D1 = K5 with root z; its root edges order: 1,2 = left pair (from vertex 3), 3,4 = right pair. So cycle c1: a1=3, a2=D1
e(0,3,'01');e(0,1,'02');e(0,2,'03');e(0,8,'04');e(4+2,1,'12');e(3,2,'13');e(4+3,10,'14');e(1,2,'23');e(1,8,'24');e(2,10,'34')
e(3,4,'L0');e(3,5,'L1')
for i in range(4):
    for j in range(i+1,4):e(4+i,4+j,('d',i,j))
e(8,9,'q0');e(8,9,'q1');e(9,10,'q2');e(9,10,'q3')
# c4 edges order (0,4),(1,4),(2,4),(3,4): '04','24' at 8 ; '34','14' at 10 -> (1,4)='14',(2,4)='24' : ends {04,24}=pairing1, {14,34}
deg=[0]*11
for u,v in E:deg[u]+=1;deg[v]+=1
assert deg==[4]*11
# The top uses U. A mixed input tests a subtree, where the root is external.
assert sys.argv[1:] in ([], ['mixed'])
mixed = bool(sys.argv[1:])
D0=k5law(hull([T,T,T],F(0)) if not mixed else hull([F(1,2),F(1,6),F(1,6)],F(1,6)),[1,None,None,1])
# law at a K5 child -> (pattern probs)
def pat(law,edges):
    d={}
    for q,x in law:c=sum((x[i]&1)<<k for k,i in enumerate(edges));d[c]=d.get(c,F(0))+q
    return d
def zs(d):s=d.get(0,F(0))+d.get(15,F(0));return [d.get(a,F(0))+d.get(b,F(0)) for a,b in PM],s
idx={k:i for i,k in enumerate(K5)}
c1e=[idx[0,1],idx[1,2],idx[1,3],idx[1,4]];c4e=[idx[0,4],idx[1,4],idx[2,4],idx[3,4]]
def cyc(law,edges,T0,B0,Tk,Bk,k):
    """chain kernel: for the law of the 4 boundary singles (T0,B0 | Tk,Bk are positions in edges) -> dict (pattern)->[(prob,string kind)]"""
    d=pat(law,edges);g=lambda *S:d.get(sum(1<<i for i in S),F(0))
    p1=g(T0,Bk)+g(B0,Tk);p2=g(T0,Tk)+g(B0,Bk);p3=g(T0,B0)+g(Tk,Bk);p4=g()+g(0,1,2,3)
    assert p1+p2==2*T and p2+p4>=T and g(T0,Bk)==g(B0,Tk) and g(T0,Tk)==g(B0,Bk) and g(T0,B0)==g(Tk,Bk)
    par=dict(w=F(1),z=(2*T-p4-(p1+p3)/2)/p2 if p2 else F(0)) if k%2==0 else dict(x=2*T,y=2*T,z=2*T,w=2*T)
    Y=ylaw(k,p1,p2,par);X=xlaw(k,p3,p4,par);K={}
    for kind,L in(('y',Y),('x',X)):
        for s,q in L.items():
            if kind=='y':S={T0 if s[0]==0 else B0,Tk if s[-1]==0 else Bk}
            else:S=({T0,B0} if s[0] else set())|({Tk,Bk} if s[-1] else set())
            c=sum(1<<i for i in S)
            if d.get(c,0)==0:continue
            for coins in itertools.product((0,1),repeat=k-1) if kind=='x' else [None]:
                mult=[]
                for i in range(1,k):
                    if kind=='y':mult+=[1,0] if s[i]==0 else [0,1]
                    elif s[i]:mult+=[1,1]
                    else:mult+=[2,0] if coins[i-1]==0 else [0,2]
                if kind=='x' and any(s[i] and coins[i-1] for i in range(1,k)):continue
                w=q/d[c]
                if kind=='x':w/=2**sum(1 for i in range(1,k) if not s[i])
                K.setdefault(c,[]).append((w,mult))
    for c in K:assert sum(w for w,_ in K[c])==1
    return K
# c1: ends {pos0,pos2} at vertex3 (left), {pos1,pos3} at D1 (right). inner pair L0,L1
K1=cyc(D0,c1e,0,2,1,3,2);K4=cyc(D0,c4e,0,2,1,3,3)
full=[]
for q,x in D0:
    c=sum((x[i]&1)<<k for k,i in enumerate(c1e));c4=sum((x[i]&1)<<k for k,i in enumerate(c4e))
    for w,m in K1[c]:
        for w4,m4 in K4[c4]:
            y=[0]*len(E)
            for k,i in idx.items():y[name['%d%d'%k]]=x[i]
            y[name['L0']],y[name['L1']]=m
            for t in range(4):y[name['q%d'%t]]=m4[t]
            full.append((q*w*w4,y))
# D1 root edges order: L0->vertex4, L1->vertex5, '12'->vertex6, '14'->vertex7
r1=[name['L0'],name['L1'],name['12'],name['14']]
d1=pat(full,r1);m,s=zs(d1);assert all(d1.get(c,0)==d1.get(15-c,0) for c in range(16));print("law entering inner degree cut (m0,m1,m2;s) =",*m,';',s)
D1=k5law(hull(m,s),[None]*4);dd=pat(D1,[0,1,2,3]);assert dd=={k:v for k,v in d1.items() if v}
cond={}
for q,x in D1:cond.setdefault(sum((x[i]&1)<<i for i in range(4)),[]).append((q,x))
final={}
for q,y in full:
    c=sum((y[i]&1)<<k for k,i in enumerate(r1))
    for w,x in cond[c]:
        z=list(y)
        for i in range(4):
            for j in range(i+1,4):z[name['d',i,j]]=x[idx[i+1,j+1]]
        final[tuple(z)]=final.get(tuple(z),F(0))+q*w/dd[c]
assert sum(final.values())==1;load=[F(0)]*len(E)
for z,q in final.items():
    dg=[0]*11;par=list(range(11))
    def f(a):
        while par[a]!=a:a=par[a]
        return a
    for i,(u,v) in enumerate(E):
        dg[u]+=z[i];dg[v]+=z[i];load[i]+=q*z[i]
        if z[i] and u and v:par[f(u)]=f(v)
    assert all(d%2==0 for d in dg)
    assert len({f(a) for a in range(1,11)})==1
    if not mixed:
        assert dg[0]==2  # the external root is joined to the connected interior
print('subtree outcomes' if mixed else 'tours in support',len(final),'max load all edges',max(load),'(<= 2/3:',max(load)<=2*T,')');assert max(load)<=2*T
