"""Direct link games. Edge order is the line order. A row consists of a factor mask and a link mask."""
import itertools as it,json,sys
from fractions import Fraction as F
from math import lcm
from multiprocessing import Pool
def data(line):
    name,n,*e=line.split()
    n=int(n);E=[tuple(sorted(map(int,t))) for t in zip(e[::2],e[1::2])]
    assert len(E)==len(set(E))==2*n and all(0<=i<j<n for i,j in E)
    V=range(n);I=range(2*n)
    stars=[[i for i in I if v in E[i]] for v in V]
    assert all(len(t)==4 for t in stars)
    for m in range(1,2**n-1):
        assert sum((m>>i^m>>j)&1 for i,j in E)>=(4 if bin(m).count("1") in (1,n-1) else 6)
    pairs=[(i,j) for i,j in it.combinations(I,2) if set(E[i]).isdisjoint(E[j])]
    rows=[];fac=[]
    for s in it.combinations(range(2*n-1,0,-1) if name=="g15" else range(1,2*n),n):
        R=set(s)
        if any(len(R.intersection(t))!=2 for t in stars):continue
        # Components of the two factors.
        lab=[-1]*len(I);k=0
        for i in I:
            if lab[i]>=0:continue
            stack=[i]
            while stack:
                j=stack.pop()
                if lab[j]>=0:continue
                lab[j]=k
                stack.extend(h for v in E[j] for h in stars[v] if (h in R)==(i in R))
            k+=1
        ends=[sorted(set(lab[i] for i in t)) for t in stars]
        assert all(len(t)==2 for t in ends)
        if min(sum((m>>i^m>>j)&1 for i,j in ends) for m in range(1,2**k-1))<4:continue
        masks=[sum(1<<v for v,t in enumerate(ends) if c in t) for c in range(k)]
        idx=len(fac);fac.append(sum(1<<i for i in s))
        types=[next(h for h,i in enumerate(t[1:]) if (i in R)==(t[0] in R)) for t in stars]
        for z in range(1<<n):
            if any(bin(z&m).count("1")%2 for m in masks):continue
            bits=[None]*len(I)
            for i in I:
                if bits[i]!=None:continue
                bits[i]=0;stack=[i]
                while stack:
                    j=stack.pop()
                    for v in E[j]:
                        h=next(h for h in stars[v] if h!=j and lab[h]==lab[j])
                        a=bits[j]^(z>>v&1)
                        if bits[h]==None:bits[h]=a;stack.append(h)
                        assert bits[h]==a
            A=[8 if (i in R)!=(j in R) else 5 if lab[i]!=lab[j] else 10*(bits[i]^bits[j]) for i,j in pairs]
            rows.append((idx,z,A,types))
    if name=='g5':assert len(fac)==17 and all((r>>E.index((0,3))^r>>E.index((4,7)))&1==0 for r in fac)
    return name,n,rows,fac
def matrix(n,rows,mode):
    for f,z,A,t in rows:
        if mode=='fixed' and f:continue
        yield A,{(3*v+t[v] if mode=='pool' else n*f+v):5*(z>>v&1)-4 for v in range(n)}
def check(n,rows,mode,cert):
    p,u,v=[{int(i):F(x) for i,x in z.items()} for z in cert]
    assert min(p.values())>=0 and min(u.values())>=0 and sum(p.values())==sum(u.values())
    den=lcm(*(q.denominator for x in [p,u,v] for q in x.values()))
    P,U,V=[{i:int(z*den) for i,z in x.items()} for x in (p,u,v)]
    L=[0]*len(rows[0][2]);H={}
    assert set(U)<=set(range(len(L)))
    for i,(A,B) in enumerate(matrix(n,rows,mode)):
        assert sum(A[j]*x for j,x in U.items())+sum(V.get(j,0)*x for j,x in B.items())<=den
        if i in P:
            for j,x in enumerate(A):L[j]+=P[i]*x
            for j,x in B.items():H[j]=H.get(j,0)+x*P[i]
    assert min(L)>=den and not any(H.values()) and min(P)>=0 and max(P)<=i
    return 1-2/(13*sum(p.values()))
def go(line):
    name,n,rows,fac=data(line)
    file='game_'+name+'.json'
    modes=['fixed','mix','pool']
    C=json.load(open(file))
    a,b,c=[check(n,rows,m,C[m]) for m in modes]
    assert a>=b>=c
    if name=='g15':
        assert fac[0]==((1<<18)-(1<<9)) and a==1-F(20,13)*F(4,15)
    return (name,len(fac),len(rows),a,b,c)
if __name__=='__main__':
    with Pool(4) as pool:
        z=pool.map(go,list(open('atoms.in')))
    assert z==[('g5',17,1824,F(33,65),F(11,91),F(11,91))]
    for row in z:print('CERTIFIED',*row)
    for j in [3,4,5]:
        h=max(r[j] for r in z)
        g=F(222911,100000);a=F(3,13)
        t=min(F(1,7),g*a/(4*(a+h)+g))
        print('CERTIFIED max b, rho',h,(3-t)/2)
