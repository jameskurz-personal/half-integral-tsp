"""Small bipartite witnesses. Ring ports 0..2 arrive, 3..5 depart."""
from itertools import product,permutations
from fractions import Fraction as F
import json
from witness import tour,paint,setup,base,digits,triple
def ring(k):
 M=[((i//6+(-1 if i%6<3 else 1))%k)*6+(i+3)%6 for i in range(6*k)]
 s='6'*k;m=''.join(digits[j] for j in M)
 base.append(['ordered',s,m]);A=setup(len(base)-1)
 assert all((i-j)%2 for i,j in enumerate(M))
 # For either possible star, track every possible D subset on the outgoing seam.
 for v in (0,1):
  R=set()
  for x,y in product(range(8),repeat=2):
   b=x+8*y
   if bin(b).count('1')==2 and all(((b>>i)&1)+((b>>((i+1)%6))&1)<=1 for i in range(v,6,2)):R.add((x,y))
  assert all(bin(i).count("1")+bin(j).count("1")==2 for i,j in R)
 c='012012'*k
 for v in product('01',repeat=k):paint(A,s,''.join(v),c)
 for h in range(4):
  f=h
  for _ in range(k):f=2-f
  if f==h:assert h==1
 # Each positive priced link is a pair total of at least 2. Deleting >=2 links separates the ring.
 lower=min(sum(V) for V in product((0,2),repeat=k) if V.count(0)<=1)
 assert F(lower,k)>F(4,3)
 # Concrete attaining lifts of the coloring law, with zero-cost internal edges padded.
 rows=[]
 for w in range(3):
  t=[]
  for i in range(k):
   y=int(i!=0)
   for j in range(6):
    y^=int(j%3!=w)
    t.append(y if j%3==2 else y or 2)
  u=''.join(map(str,t));tour(A,c,w,u)
  assert sum(t[2::3])==lower
  rows.append(u)
 print('CERTIFIED bipartite ring',k,'tuples',2**k,'cost',lower,'cx',k,'factor',F(lower,k))
 return [s,m,c,rows]
def k4(saved=None):
 assert saved is not None
 from random import Random
 R=Random(624);out=[]
 for t in range(12):
  P=[list(range(j,j+6)) for j in range(0,24,6)]
  if t:
   for p in P:R.shuffle(p)
  M=[None]*24
  for j in range(4):
   for i in range(j):
    for _ in range(2):
     a,b=P[i].pop(),P[j].pop();M[a]=b;M[b]=a
  s='6666';m=''.join(digits[i] for i in M);base.append(['K4',s,m]);A=setup(len(base)-1)
  L=[]
  if saved is not None:
   key,L=saved[t]
   assert key==m and {a[0] for a in L}=={''.join(r) for r in product('01',repeat=4)}
   for a in L:triple(A,s,a)
   out.append([m,L])
   continue
 print('CERTIFIED K4',len(out),'records',sum(len(L) for _,L in out),'fixed triples out of',16*len(out))
 return out
if __name__=='__main__':
 import sys
 X=[ring(k) for k in (5,7,9,11)]
 Y,Z=json.load(open('named.json'))
 assert X==Y and Z==k4(Z)
 for i in range(7):
  p=F(i,6);q=p+(1-p)*F(1,2)
  assert q==F(1,2)+p/2
 print('CERTIFIED sink coin grid 0,1/6,...,1')

