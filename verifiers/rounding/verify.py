"""Exact LP verification. All rational inequalities are checked directly or after clearing denominators."""
from fractions import Fraction as F
from math import lcm
from subprocess import check_output
from itertools import product
from multiprocessing import Pool
import json
assert __debug__
half=F(1,2)
S=json.load(open("cycles.json"))
def features(w,n,binary):
    assert len(w)==n and set(w)<=set("01" if binary else "012")
    x=list(map(int,w))
    if not binary:assert all(abs(x[i]+x[i-1]-2)<=1 for i in range(n))
    out=[]
    for d in range(1,n//2+1):
        z=[abs(x[i]-x[i-d]) for i in range(n)]
        out.append(sum(z))
        if d==3:out.append(z.count(0))
    return tuple(out)
def enumerate_rows(n,q):
    lines=check_output(["./words",str(n),str(q)],text=True).splitlines()
    count=0
    for first in range(q):
        v=[int(i==first) for i in range(q)]
        for _ in range(n):
            v=[sum(v[j] for j in range(q) if q==2 or abs(i+j-2)<=1) for i in range(q)]
        count+=v[first]
    assert lines.pop()=="total "+str(count)
    rows=[]
    for line in lines:
        w,*a=line.split()
        a=tuple(map(int,a))
        # Independently test all emitted representatives.
        assert features(w,n,q==2)==a
        rows.append(a)
    return rows
def score(row,n,skip):
    out=list(row)
    if n>=6:
        del out[3]
        if skip:out[2]=2*n
    return out
def verify(n,rows,obj,r=None,skip=False):
    v=F(obj['v'])
    y={int(d):F(x) for d,x in obj['y'].items()}
    assert all(2<=d<=n//2 for d in y) and sum(y.values())==1 and min(y.values())>=0
    e=list(map(F,obj['e']))
    assert len(e)==1+(r!=None)
    slope=e[1] if r!=None else F(0)
    assert v*n==e[0]+slope*n*(r or 0)
    mix={w:F(x) for w,x in obj['mix'].items()}
    assert min(mix.values())>=0 and sum(mix.values())==1
    avg=[F(0)]*(n//2)
    for w,x in mix.items():
        for i,a in enumerate(score(features(w,n,r!=None),n,skip)):
            avg[i]+=a*x
    if r!=None:assert avg[0]==n*r
    assert min(avg[1:])==n*v
    den=lcm(*(x.denominator for x in e+list(y.values())))
    coef=[int(den*z) for z in [-slope]+[y.get(i,0) for i in range(2,n//2+1)]]
    assert max(sum(t*a for t,a in zip(coef,score(row,n,skip))) for row in rows)==den*e[0]
    return v
def one(n):
    z=S[str(n)]
    W=enumerate_rows(n,3)
    raw=verify(n,W,z['raw'])
    skip=verify(n,W,z['skip3'],skip=True)
    B=enumerate_rows(n,2)
    L=z['local']
    R=sorted(map(F,L))
    assert R[0]==F(2,3) and R[-1]==F(4,5)
    V=[verify(n,B,L[str(r)],r) for r in R]
    for i in range(len(R)-1):
        assert any(all(F(e[0])/n+F(e[1])*R[j]==V[j] for j in [i,i+1]) for e in [L[str(r)]['e'] for r in R])
    assert V[-1]==F(2,5) and max(V)==V[0]
    assert skip>=F(12,13) or n==5
    best=skip/4
    p=skip/5
    if n==5:
        best=p=F(2,5)
        # r<=3/4 cannot beat 2s<=1/2 by that alone. On this range h<=s.
        assert all(sum(max(1,abs(int(w[i])-int(w[i-2]))) for i in range(n))<=8
                   for w in product('012',repeat=5) if all(abs(int(w[i])+int(w[i-1])-2)<=1 for i in range(5)))
    elif n==7:
        assert features("0112012",7,False)[1:]==(8,4,4) and skip==F(8,7)
    elif n in (6,9):
        best=F(4,13)
        assert skip==F(4,3)
        for row in W:
            c=row[2]+row[3]-n
            # (2-h)D_2 + D_3(h) <= (2-h)4n/3 + nh
            for h in [F(1),F(4,3)]:
                assert (2-h)*row[1]+(n-c)*h+2*c<=(2-h)*4*n/3+n*h
    else:assert skip<=1
    return f'CERTIFIED {n:2d}  {raw}  {skip}  {p}  {best}  '+', '.join(f'{r} -> {v}' for r,v in zip(R,V))
if __name__=='__main__':
    print('CERTIFIED n  raw  skip3  robust(4/5)  max_robust  isolated envelope')
    with Pool(4) as pool:
        for v in pool.map(one,range(4,21)):print(v)
    B=json.load(open('bridge.json'))
    for n in range(21,55):
        mix=B[str(n)]
        assert all(type(x)==int and x>0 for x in mix.values())
        vals=[score(features(w,n,False),n,True)[1:] for w in mix]
        p=F(min(sum(x*y for x,y in zip(row,mix.values())) for row in zip(*vals)),5*n*sum(mix.values()))
        assert p>=F(12,65)
        print('CERTIFIED bridge',n,p)
