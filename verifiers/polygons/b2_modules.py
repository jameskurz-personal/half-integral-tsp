"""Four- and two-terminal local lemma: every RAW configuration (any terminal positions, any bijection), every allowed pattern,
every designated terminal, by transporting the stored canonical witness and checking it physically with own code."""
import json,itertools as it,sys
from collections import Counter
B=sys.argv[1]
def dec(v):
    assert v in (0,1,2,3,4,5,6,8,16,32);return [((v>>r)&1)+2*((v>>(r+3))&1) for r in range(3)]
raw=json.load(open(B+'/modules.json'));DB={}
for (a,b,m),L in raw:DB[a,b,tuple(m)]=L
class U:
    def __init__(s,n):s.p=list(range(n))
    def f(s,x):
        while s.p[x]!=x:x=s.p[x]
        return x
    def u(s,a,b):s.p[s.f(a)]=s.f(b)
def lookup(z,TL,TR,bij,pat,mark):
    """TL,TR terminal ports; bij: dict left port->right port; pat: dict terminal(0/1,port)->row in{0,1}; mark: terminal key.
    returns (corner row dict by left port, edges[side][i]=mult triple for polygon edge i,i+1) or None"""
    out=None
    def norm(T):
        for s in(1,-1):
            for t0,t1 in(T,T[::-1]):
                f={(t0+s*i)%z:i for i in range(z)}
                if 1<=f[t1]<=z//2:yield f,s,f[t1]
    fL,sL,a=next(norm(TL));fR,sR,b=next(norm(TR))
    h=[i for i in range(z) if i not in(0,a)];j=[i for i in range(z) if i not in(0,b)]
    inv={fR[y]:fL[x] for x,y in bij.items()};m=tuple(h.index(inv[q]) for q in j)
    c={(0,fL[t]) if s==0 else (1,fR[t]):r for (s,t),r in pat.items()}
    want=(c[0,0],c[0,a],c[1,0],c[1,b]);labs=[(0,0),(0,1)]+([(2,2)] if min(a,b)>1 else [])
    for l,(x,y) in enumerate(labs):
        have=(x,1-x,y,1-y) if x<2 else (0,0,1,1)
        for sw in(0,1):
            if tuple(v^sw for v in have)==want:
                mk=(mark[0],(fL if mark[0]==0 else fR)[mark[1]]);i=[(0,a),(0,0),(1,b),(1,0)].index(mk)
                d,w,q=DB[a,b,m][4*l+i];P=[1,0,2] if sw else [0,1,2]
                E=[[None]*z,[None]*z]
                for side,(f,s,W) in enumerate(((fL,sL,w),(fR,sR,q))):
                    for p in range(z):
                        n0,n1=f[p],f[(p+1)%z];k=n0 if (n0+1)%z==n1 else n1;t=dec(W[k]);E[side][p]=[t[P[r]] for r in range(3)]
                return {x:P[d[h.index(fL[x])]] for x in bij},E
    raise AssertionError('pattern missing')
def check(z,TL,TR,bij,pat,mark,C,E):
    cr={}
    for x,y in bij.items():cr[0,x]=cr[1,y]=C[x]
    cr.update(pat)
    for s in(0,1):
        for p in range(z):
            assert sum(E[s][p])<=2 and min(E[s][p])>=0
            for r in range(3):assert (1+(cr[s,p]==r)+E[s][p][r]+E[s][p-1][r])%2==0
    T=[(0,t) for t in TL]+[(1,t) for t in TR];split=0
    for r in range(3):
        u=U(2*z)
        for x,y in bij.items():u.u(x,z+y)
        for s in(0,1):
            for p in range(z):
                if E[s][p][r]:u.u(s*z+p,s*z+(p+1)%z)
        roots={u.f(i) for i in range(2*z)};tr={t:u.f(t[0]*z+t[1]) for t in T}
        if r==pat[mark]:
            assert len({tr[t] for t in T if t!=mark})==1 and roots==set(tr.values());split+=len(roots)>1
        else:assert len(roots)==1
    return split
if __name__=='__main__':
    ct=Counter();sp=0
    for z in(3,4,5,6):
        for TL in it.combinations(range(z),2):
            for TR in it.combinations(range(z),2):
                hl=[i for i in range(z) if i not in TL];hr=[i for i in range(z) if i not in TR]
                cons=lambda T:(T[1]-T[0])%z in(1,z-1)
                for q in it.permutations(hr):
                    bij=dict(zip(hl,q))
                    for bits in it.product((0,1),repeat=4):
                        if sum(bits)!=2:continue
                        if bits[0]==bits[1] and (cons(TL) or cons(TR)):continue
                        pat=dict(zip([(0,TL[0]),(0,TL[1]),(1,TR[0]),(1,TR[1])],bits))
                        for mark in pat:
                            C,E=lookup(z,TL,TR,bij,pat,mark);sp+=check(z,TL,TR,bij,pat,mark,C,E);ct[z]+=1
    print('four-terminal raw checks',dict(ct),'total',sum(ct.values()),'; rows using the allowed split',sp)
    n2=0
    for m,(d,w,q) in json.load(open(B+'/two.json')):
        z=len(m)+1;W=[list(map(dec,w)),list(map(dec,q))];cr={(0,0):2,(1,0):2};bij={}
        for k,t in enumerate(m):cr[0,t+1]=cr[1,k+1]=d[t];bij[t+1]=k+1
        for s in(0,1):
            for p in range(z):
                assert sum(W[s][p])<=2
                for r in range(3):assert (1+(cr[s,p]==r)+W[s][p][r]+W[s][p-1][r])%2==0
        for r in range(3):
            u=U(2*z)
            for x,y in bij.items():u.u(x,z+y)
            for s in(0,1):
                for p in range(z):
                    if W[s][p][r]:u.u(s*z+p,s*z+(p+1)%z)
            assert len({u.f(i) for i in range(2*z)})==1
        n2+=1
    assert n2==sum((2,6,24,120)) and len({tuple(m) for m,_ in json.load(open(B+'/two.json'))})==n2
    print('two-terminal',n2)
