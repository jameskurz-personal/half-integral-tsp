"""Independent labelled connected quartic count by residual degree histogram."""
from functools import cache
from math import comb,prod
from itertools import product
@cache
def simple(h):
    if not any(h):return 1
    d=max(i+1 for i,x in enumerate(h) if x)
    if d>=sum(h):return 0
    a=list(h);a[d-1]-=1
    total=0
    for t in product(*(range(min(x,d)+1) for x in a)):
        if sum(t)!=d:continue
        b=[x-y for x,y in zip(a,t)]
        for i in range(1,4):b[i-1]+=t[i]
        total+=prod(comb(x,y) for x,y in zip(a,t))*simple(tuple(b))
    return total
def count():
    all_=[simple((0,0,0,n)) for n in range(19)]
    conn=[0]
    for n in range(1,19):
        conn.append(all_[n]-sum(comb(n-1,k-1)*conn[k]*all_[n-k] for k in range(1,n)))
    return conn
if __name__=='__main__':
    for n,c in enumerate(count()):
        if n>=5:print(n,c)
