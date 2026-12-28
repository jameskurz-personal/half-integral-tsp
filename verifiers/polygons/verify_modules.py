"""Independent direct checks including allowed component at a designated terminal."""
import json
from itertools import permutations,product
from verify_ring import reach,unit,parity,edge
def local(m,left,right,L,R,mark,T):
 d,w,z=T;N=len(w);n=len(m)
 assert len(z)==N and len(d)==n and N==n+len(left)==n+len(right)
 h=[i for i in range(N) if i not in left]
 j=[i for i in range(N) if i not in right]
 E=[(h[t],N+b) for b,t in zip(j,m)]
 c=[None]*(2*N)
 for (a,b) in E:c[a]=c[b]=d[h.index(a)]
 for b,x in zip(left,L):c[b]=x
 for b,x in zip(right,R):c[b+N]=x
 V=list(range(2*N))
 for i,q in enumerate(w+z):
  assert parity(c[i],(w+z)[i-1 if i%N else i+N-1],q)
 for r in range(3):
  F=E+[(i,i+1 if i%N<N-1 else i+1-N) for i,q in enumerate(w+z) if edge(q)[r]]
  if mark!=None and c[mark]==r:
   terms=list(left)+[x+N for x in right]
   other=[x for x in terms if x!=mark]
   comp=reach(V,F,other+[mark])
   assert comp and comp[:3]==(0,0,0)
  else:assert reach(V,F,[0])==(0,)
def check():
 S=set();ct=0
 for (a,b,m),L in json.load(open('modules.json')):
  m=tuple(m);S.add((a,b,m));N=len(m)+2
  labels=[(0,0),(0,1)]+([(2,2)] if min(a,b)>1 else [])
  assert len(L)==4*len(labels)
  for l,(x,y) in enumerate(labels):
   A,B=((x,1-x),(y,1-y)) if x<2 else ((0,0),(1,1))
   for i,mark in enumerate((a,0,N+b,N)):
    local(m,(0,a),(0,b),A,B,mark,L[4*l+i]);ct+=1
 assert S=={u for n in range(1,5) for u in product(range(1,n//2+2),range(1,n//2+2),permutations(range(n)))}
 print('CERTIFIED four terminals',len(S),'configurations',ct,'local triples')
 D=set()
 for m,T in json.load(open('two.json')):
  local(m,(0,),(0,),(2,),(2,),None,T);D.add(tuple(m))
 assert D=={m for n in range(2,6) for m in permutations(range(n))}
 print('CERTIFIED two terminals',len(D),'local triples')
if __name__=='__main__':check()
