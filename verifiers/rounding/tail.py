from fractions import Fraction as F
assert __debug__
Q=[[0,0,0,0,856,7962,1182,0],[0,0,2448,2124,984,3630,634,180],[0,0,0,5354,2668,1235,0,743]]
B=10000
states=[(i,j,b) for i in range(5) for j in range(min(3,5-i)) for b in (0,1)]
N=len(states)
X=[(1-2*b)*int(i>0) for i,j,b in states]
def transition(i,j,b):
    if i:
        yield (i-1,j,b^int(i>1)),B
    else:
        for L in range(1,5):
            for h in (0,1):
                yield (L,min(2,4-L),b^h),Q[j][2*L-2+h]
T=[[(states.index(t),w) for t,w in transition(*s) if w] for s in states]
for i,row in enumerate(T):
    assert sum(w for j,w in row)==B
    assert all(w>0 and abs(X[i]+X[j])<=1 for j,w in row)
def step(row):
    out=[0]*N
    for i,v in enumerate(row):
        for j,w in T[i]:out[j]+=v*w
    return out
# Scaled integer matrix powers avoid per-entry fraction reductions.
H=110
M=[[[int(i==j) for j in range(N)] for i in range(N)]]
for _ in range(2*H):M.append([step(row) for row in M[-1]])
pairs=[(i,j,abs(x-y)) for i,x in enumerate(X) for j,y in enumerate(X) if x!=y]
def ratio(n,d):
    den=sum(M[n][i][i] for i in range(N))
    assert den>0
    return F(sum(a*M[d][i][j]*M[n-d][j][i] for i,j,a in pairs),5*den)
def run():
    p,n,d=min((ratio(n,d),n,d) for n in range(55,2*H) for d in range(2,1+n//2) if d!=3)
    assert p>=F(12,65)
    print('CERTIFIED finite n,d,lower',n,d,p)
    lo=list(map(min,zip(*M[H])));hi=list(map(max,zip(*M[H])))
    assert sum(lo)>0
    def lower(d):
        return F(sum(a*(M[d][i][j] if d<H else lo[j])*lo[i] for i,j,a in pairs),5*B**d*sum(hi))
    p,d=min((lower(d),d) for d in range(2,H+1) if d!=3)
    assert p>=F(12,65)
    print('CERTIFIED infinite d,lower',d,p)
if __name__=='__main__':run()
