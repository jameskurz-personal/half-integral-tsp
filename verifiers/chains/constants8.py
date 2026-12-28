"""Exact (Fraction) check of the bounds in the bicyclic-cut appendix (kappa >= 20, B = 20, L = 9).  usage: constants8.py [KAPPA]"""
from fractions import Fraction as F
import itertools as it, sys
K=int(sys.argv[1]) if len(sys.argv)>1 else 20
B=K; L=B//2-1; half=K//2                      # a connected set with cycle rank c in {2,3,4} has >= half+c-1 vertices
g=lambda j: F(1,2*j)-F(1,B)                   # charge per boundary edge
ok=True
def ck(nm,x,op='<=',y=1):
    global ok
    r=x<=y; ok&=r; print(('ok   ' if r else 'FAIL ')+nm,f'{float(x):.5f} <= {float(y):.5f}')
for dem in 'TS':
    ell=K-3 if dem=='T' else K-2; eps=F(2,ell); a=(1-eps)/4; Lam=(1+2*a)/3; pb=(1-2*a)/3; sig=a/3-2*Lam/B
    print(f'--- {dem}: eps={eps} a={a} Lambda={Lam} pbar={pb} sigma={sig}={float(sig):.6f}')
    p3=F(1,12)+eps/4                          # triangle avoiding r,u
    p5=max(F(1,8)+F(5,24)*eps, F(1,6)+F(7,48)*eps) if dem=='T' else pb
    p5=min(p5,pb)
    p0=F(1,6)+eps/4 if dem=='T' else (1-a)/3  # special triangle (contains r or u)
    nxt=lambda j: max(j,half+3-j)             # length of another cycle at v through a different pair (they share an edge)
    H={}
    H[3]=p3*g(3)
    for j in range(4,L+1):
        p=p5 if j==5 else pb
        o=max(j+0,half+3-j)                   # other pairs at (v,e)
        same=max(j,half+4-j)                  # other cycles through the same pair
        q=min(o,same)
        if q>j: H[j]=p*g(j)+(Lam-p)*(g(q) if q<=L else 0)
        else: H[j]=Lam*g(j)
    print('   H/sigma:',{j:round(float(h/sig),4) for j,h in H.items()})
    tau=F(1,10)
    for i,j in it.combinations_with_replacement(range(3,L+1),2):
        if i+j<half+1: continue
        if i==4 and j==half-3:               # 4-cycle against (half-3): shift tau of the load at w to the other out-edge
            ck(f'edge ({i},{j}) with shift',(H[4]+(1-tau)*H[j])/sig)
            ck(f'edge ({i},{j}) with shift, w next to r or u',(H[4]+pb*g(j)+(1-tau)*(H[j]-pb*g(j)))/sig)
            m=max(H[x] for x in H if x>=5); sh=tau*F(1,3)*g(half-3)
            ck('receiving edge, one end shifting',(H[j]+sh+m)/sig); ck('receiving edge, both ends shifting',(2*H[j]+2*sh)/sig)
        else: ck(f'edge ({i},{j})',(H[i]+H[j])/sig)
    ck('special triangle: p0 + 4*Lambda*g(half-2) <= 4a/3',p0+4*Lam*g(half-2),'<=',4*a/3)
    # root excess: exc(port)=1/2j, exc(u-adjacent)=g, exc(r in Z)=1/j, exc(u in Z)=1/j-1/B.  outcome-wise maximum over simultaneously isolated cycles
    best=F(0); arg=None; R=[None]+list(range(3,L+1)); best0=F(0)
    if dem=='T':
        for jr,jx,ju,jy in it.product(R,repeat=4):
            c=lambda x,y,mid: x is None or y is None or x+y+mid>=half+1
            # midpoints: number of extra vertices of {r,u} needed to connect the two cycles
            rin=jr is not None; uin=ju is not None
            if not(c(jr,ju,0) and c(jr,jx,0) and c(ju,jy,0) and c(jx,ju,1) and c(jr,jy,1) and c(jx,jy,2)): continue
            e=(F(1,jr) if jr else 0)+(F(1,2*jx) if jx else 0)+(F(1,ju)-F(1,B) if ju else 0)+(g(jy) if jy else 0)
            if e>best: best,arg=e,(jr,jx,ju,jy)
        # special triangle present: others only
        for sp in 'ru':
            for a1,a2,a3 in it.product(R,repeat=3):   # sp='r': (u-cycle, x-cycle, y-cycle); sp='u': (r-cycle, y-cycle, x-cycle)
                if a1 and a1+3<half+1 or a2 and a2+3<half+1 or a3 and a3+4<half+1: continue
                e=((F(1,a1)-F(1,B) if a1 else 0)+(F(1,2*a2) if a2 else 0)+(g(a3) if a3 else 0)) if sp=='r' else ((F(1,a1) if a1 else 0)+(g(a2) if a2 else 0)+(F(1,2*a3) if a3 else 0))
                best0=max(best0,e)
        s2,s0a,s0b=1-F(6,B),1-F(10,B),1-F(14,B)
    else:
        for j1,j2 in it.product(R,repeat=2):
            for t1,t2 in (('r','r'),('r','x'),('x','x')):
                if j1 and j2 and j1+j2+(1 if t1==t2=='x' else -1 if t1==t2 else 0)<half+1: continue
                f=lambda j,t: 0 if j is None else F(1,j) if t=='r' else F(1,2*j)
                e=f(j1,t1)+f(j2,t2)+(max(f(j,'x') for j in range(max(3,half+1-(j1 or 99)),L+1)) if t1=='r' and t2=='x' and j1 else 0)
                if e>best: best,arg=e,(j1,t1,j2,t2)
        best0=F(1,half-1)+2*F(1,2*(half-2))
        s2,s0a,s0b=1-F(4,B),1-F(8,B),1-F(12,B)
    ck(f'beta>=2: total excess {arg}',best,'<=',s2); ck('beta=1 with an adjacent pair: excess <= (B-4)/B',best,'<=',F(B-4,B)); ck('beta=0',best,'<=',1-F(2,B))
    ck('special present, isolated, beta>=2',best0,'<=',s0a); ck('special present, not isolated, beta>=2',best0,'<=',s0b)
    ck('special present, beta=0',best0,'<=',1-F(10,B)); ck('special present, beta=1 adjacent pair',best0*B,'<=',B-2-2*4-2)
    ck('beta=1, one edge to each of r and u, j=9',B*(F(1,2*L)+g(L)),'<=',2*L-3)
    ck('all excess sums below 0.6 / 0.25',max(best/F(3,5),best0/F(1,4)))
    for j in range(3,L+1):
        ck(f'beta=1 port j={j}',B*F(1,2*j),'<=',2*j-1); ck(f'beta=1 u-adjacent j={j}',B*g(j),'<=',2*j-2)
        if j>=4: ck(f'beta=1 r in Z j={j}',F(B,j),'<=',2*j-2); ck(f'beta=1 u in Z j={j}',F(B,j)-1,'<=',2*j-3)
    for j in range(half-2,L+1): ck(f'special, cycle with i=j-{half-3} special edges j={j}',F(B,j),'<=',2*j-2-2*(j-(half-3))-2)
print('ALL',ok)
assert ok
