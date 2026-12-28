"""Exact check of the JKW cycle-cut chain in physical coordinates.
Physical pattern on a 4-edge boundary = subset of singles (others 0 or 2).
Cycle cut C, k children a_1..a_k; boundary edges a_1:{T0,B0}, a_k:{Tk,Bk}; pair i joins a_i,a_{i+1}.
States 1,2: exactly one single per pair -> string y in {T,B}.  States 3,4: per pair 'both single'(1) or
'one doubled, fair coin'(0) -> string x.   Verifies loads, child laws, picture balance, Thm 2 output."""
from fractions import Fraction as F
from itertools import product
import random
# JKW rules as laws on strings of length k+1 (ends fixed by the parent picture)
def flip(s): return tuple(1-a for a in s)
def alt(k,a0): return tuple((a0+i)%2 for i in range(k+1))
def add(d,s,p):
    if p: d[s]=d.get(s,0)+p
def ylaw(k,p1,p2,par):
    d={}
    for a in (0,1):
        # state1: ends differ ; state2: ends equal
        if k%2==0:
            for mid in product((0,1),repeat=k-1): add(d,(a,)+mid+(1-a,),p1/2/F(2)**(k-1))
            z=par['z']; add(d,alt(k,a),p2/2*z); add(d,(a,)*(k+1),p2/2*(1-z))
        else:
            x=par['x']; al=(x-F(1,k))/(1-F(1,k)); add(d,alt(k,a),p1/2*al)
            for i in range(1,k+1): add(d,(a,)*i+(1-a,)*(k+1-i),p1/2*(1-al)/k)   # one change at child i
            z=par['z']; al=z/F(k-1,k); add(d,(a,)*(k+1),p2/2*(1-al))
            for i in range(1,k+1):  # child i keeps, all others change
                s=[a]
                for j in range(1,k+1): s.append(s[-1] if j==i else 1-s[-1])
                add(d,tuple(s),p2/2*al/k)
    return d
def xlaw(k,p3,p4,par):
    d={}
    for a in (0,1):
        if k%2==0:
            for mid in product((0,1),repeat=k-1): add(d,(a,)+mid+(1-a,),p3/2/F(2)**(k-1))
            w=par['w']; add(d,alt(k,a),p4/2*w); add(d,(a,)*(k+1),p4/2*(1-w))
        else:
            y=par['y']; al=(y-F(1,k))/(1-F(1,k)); add(d,alt(k,a),p3/2*al)
            for i in range(1,k+1): add(d,(a,)*i+(1-a,)*(k+1-i),p3/2*(1-al)/k)
            w=par['w']; al=w/F(k-1,k); add(d,(a,)*(k+1),p4/2*(1-al))
            for i in range(1,k+1):
                s=[a]
                for j in range(1,k+1): s.append(s[-1] if j==i else 1-s[-1])
                add(d,tuple(s),p4/2*al/k)
    return d
def run(k,p):
    p1,p2,p3,p4=p; T=F(1,3)
    if k%2==0: par=dict(w=F(1),z=((2*T-p4-(p1+p3)/2)/p2 if p2 else F(0)))
    else: par=dict(x=2*T,y=2*T,z=2*T,w=2*T)
    for v in par.values(): assert 0<=v<=1,(k,p,par)
    Y=ylaw(k,p1,p2,par); X=xlaw(k,p3,p4,par)
    assert sum(Y.values())==p1+p2 and sum(X.values())==p3+p4
    # loads on the inner pairs
    for i in range(1,k):
        top=sum(q for s,q in Y.items() if s[i]==0)+sum(X.values()); bot=sum(q for s,q in Y.items() if s[i]==1)+sum(X.values())
        assert top==bot==2*T
    out=[]
    for i in range(1,k+1):
        pat={}
        for s,q in Y.items(): add(pat,('y',s[i-1],s[i]),q)
        for s,q in X.items(): add(pat,('x',s[i-1],s[i]),q)
        g=lambda *a: pat.get(a,F(0))
        assert g('y',0,1)==g('y',1,0) and g('y',0,0)==g('y',1,1) and g('x',0,1)==g('x',1,0) and g('x',0,0)==g('x',1,1)
        out.append((2*g('y',0,1),2*g('x',0,1),2*g('y',0,0),2*g('x',0,0)))  # straight child's (q1,q2,q3,q4)
    assert len(set(out))==1
    return out[0]
def inR(q): return min(q)>=0 and sum(q)==1 and q[0]+q[1]==F(2,3) and q[1]+q[3]>=F(1,3)
if __name__=='__main__':
    T=F(1,3)
    V=[(F(0),2*T,T,F(0)),(F(0),2*T,F(0),T),(2*T,F(0),F(0),T),(T,T,T,F(0))]
    rng=random.Random(1); pts=list(V)
    for _ in range(200):
        w=[F(rng.randint(0,9)) for _ in V];
        if sum(w): pts.append(tuple(sum(a*v[i] for a,v in zip(w,V))/sum(w) for i in range(4)))
    for k in range(2,9):
        for p in pts:
            q=run(k,p); assert inR(q) and inR((q[1],q[0],q[2],q[3]))
            t=p[3] if k%2==0 else F(1,9)
            assert q==(F(1,2)-t/2,F(1,6)+t/2,F(1,6)+t/2,F(1,6)-t/2),(k,p,q)
    # intersection of R over all 6 labelings of the three pairings: maximise/minimise each coordinate exactly
    # R(l): m_{l3}+s=1/3, m_{l2}+s>=1/3 for all l  => all m equal => m=1/3,s=0
    print('chain OK: k=2..8,',len(pts),'inputs in R; child law always (1/2-t/2,1/6+t/2,1/6+t/2,1/6-t/2), t=p4 (even), 1/9 (odd)')
