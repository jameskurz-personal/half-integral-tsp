"""Enumerate the ring bases. Direct execution checks the saved triples."""
from itertools import product,permutations,combinations
def shapes(a,b):
 # normalize first incoming label to 0 at the start, outgoing by occurrence
 for x in combinations(range(1,a+b),a-1):
  if sum((i in (0,)+x)!=((i+1)%(a+b) in (0,)+x) for i in range(a+b))<=2:continue
  for p in permutations(range(1,a)):
   y=iter((0,)+p);z=iter(range(b))
   yield [(-1-next(y)) if i in (0,)+x else next(z) for i in range(a+b)]
def bases():
 for a in (3,4,5,6):
  for p in permutations(range(a)):yield str(a)*2, [v+a for v in p]+[p.index(v) for v in range(a)]
 for a,b,c in [(2,2,2),(2,2,3),(2,3,3),(3,3,3)]:
  for A,B,C in product(shapes(a,b),shapes(b,c),shapes(c,a)):
   W=[A,B,C];N=sum(map(len,W))
   for p in permutations(range(a)):
    m=[None]*N; i=0
    for j,u in enumerate(W):
     v=W[(j+1)%3]
     for h,d in enumerate(u):
      if d>=0:
       l=i+h;r=(i+len(u)+v.index(-1-(p[d] if j==2 else d)))%N
       m[l]=r;m[r]=l
     i+=len(u)
    yield ''.join(str(len(x)) for x in W),m

if __name__ == '__main__':
    from verify_ring import verifyshort
    verifyshort()
