"""Positive certificate verifier. Does not import search, transfer or SAT routines."""
import json
from itertools import product,permutations,zip_longest
from functools import lru_cache
from fractions import Fraction as F
from collections import Counter
from short import bases
assert __debug__
@lru_cache(None)
def mean(t):
 return sum(F(x,3) for x in t)
def edge(v):
 assert v in (0,1,2,3,4,5,6,8,16,32)
 t=tuple((v>>j&1)+2*(v>>(j+3)&1) for j in range(3))
 assert mean(t)<=F(2,3)
 return t
def unit(d):
 assert d in (0,1,2)
 t=tuple(1+int(d==j) for j in range(3))
 assert mean(t)==F(4,3)
 return t
def parity(d,x,y):
 return all((h+i+j)%2==0 for h,i,j in zip(unit(d),edge(x),edge(y)))
def reach(V,E,ports):
 # Connected components by BFS. No component may disappear from the interface.
 adj={v:set() for v in V}
 for x,y in E:adj[x].add(y);adj[y].add(x)
 seen={}; h=0
 for v in ports:
  if v in seen:continue
  Q=[v];seen[v]=h
  for x in Q:
   for y in adj[x]:
    if y not in seen:Q.append(y);seen[y]=h
  h+=1
 if len(seen)==len(adj):return tuple(seen[v] for v in ports)
def validtrans(v,S,T,W):
 a,b=len(S[0]),len(T[0]); V=list(range(-a,b))
 assert sorted(v)==V and len(W)==len(v)
 for i,j in enumerate(v):
  assert parity(S[0][-1-j] if j<0 else T[0][j],W[i-1],W[i])
 for r in range(3):
  E=[(v[i],v[(i+1)%len(v)]) for i,w in enumerate(W) if edge(w)[r]]
  P=S[1+r];E+=[(-1-i,-1-j) for i,j in product(range(a),repeat=2) if P[i]==P[j]]
  assert reach(V,E,list(range(b)))==T[r+1]
@lru_cache(None)
def ends(n,p,i,j):
 # brute force internal multiplicity columns, keeping exactly positive witnesses
 u=[0,0];u[i]+=1;u[j]+=2
 if i!=j:u=[x+4 for x in u]
 A=set()
 for w in product((0,1,2,3,4,5,6,8,16,32),repeat=n-1):
  z=(u[0],)+w+(u[1],)
  choices=[[d for d in range(3) if parity(d,x,y)] for x,y in zip(z,z[1:])]
  if not all(choices):continue
  for d in product(*choices):
   t=[tuple(d[p.index(h)] for h in range(n))]
   for r in range(3):
    E=[(l,h) for x,l,h in zip(w,p,p[1:]) if edge(x)[r]]
    t.append(reach(range(n),E,list(range(n))))
   A.add(tuple(t))
 return A
@lru_cache(None)
def join(x,y):
 n=len(x); E=[(i,j) for i in range(n) for j in range(i) if x[i]==x[j] or y[i]==y[j]]
 return reach(range(n),E,[0])==(0,)
def close(S,p,i,j):
 return any(x[0]==t[0] and all(join(a,b) for a,b in zip(x[1:],t[1:])) for x in S for t in ends(len(p),p,i,j))
@lru_cache(None)
def alphabet(n,mode):
 L=set()
 for m in ([3] if mode=='3' else [2,3]):
  # All cyclic words normalized by rotating to left port 0 and
  # numbering outgoing ports in encounter order.
  for v in permutations(range(-n,m)):
   if v[0]!=-1 or [x for x in v if x>=0]!=list(range(m)):continue
   if sum((v[i]<0)!=(v[i-1]<0) for i in range(n+m))>2:L.add(v)
 return L
def frozen(x):return tuple(map(frozen,x)) if type(x)==list else x
def verify():
 roots,nodes,trans=frozen(json.load(open('ring.json')))
 for t in trans:validtrans(*t)
 assert {t[:3] for t in roots}=={(n,i,j) for n in (1,2,3) for i,j in ((0,0),(0,1),(1,0))}|{(2,2,2),(3,2,2)}
 for n,i,j,k in roots:
  tag,S,_=nodes[k]
  if i==2:
   c=(0,2) if n==2 else (0,1,2)
   assert tag==(str(n),0,n) and set(S)=={(c,)+(tuple(range(n)),)*3}
  else:
   assert tag==('G' if i==j else 'N',0,n) and set(S)<=ends(n,tuple(range(n)),i,j)
 arcs=checks=0
 for (mode,h,n),S,L in nodes:
  assert S and {v for v,k,ids in L}==alphabet(n,mode)
  if mode in ('N','G'):
   for p in permutations(range(n)):
    assert close(S,p,0,1) or close(S,p,1,0)
    if mode=='N':
     assert close(S,p,0,0)
     if h:assert close(S,p,0,1)
    checks+=1
  else:
   assert mode in ('2','3')
   if h==4 and int(mode)==n:
    for p in permutations((0,2) if n==2 else (0,1,2)):
     assert (p,)+((0,)*n,)*3 in S
     checks+=1
  for v,k,ids in L:
   tag,T,_=nodes[k]
   assert tag==(mode,min(1 if mode in ('N','G') else 4,h+1),max(v)+1)
   assert len(ids)==len(T)
   for i,t in zip(ids,T):
    block,s,u,w=trans[i]
    assert block==v and s in S and u==t
   arcs+=1
 print('CERTIFIED',len(roots),'roots',len(nodes),'nodes',arcs,'arcs',len(trans),'local witnesses',checks,'closure tests')
def verifyshort():
 count=Counter()
 for (s,M),line in zip_longest(bases(),open('short.jsonl')):
  c,T=json.loads(line);n=len(M);count[s]+=1
  assert len(c)==n and len(T)==3 and all(len(t)==n for t in T)
  nx=[];i=0
  for z in map(int,s):nx+=list(range(i+1,i+z))+[i];i+=z
  assert n==i
  for j,h in enumerate(M):
   assert M[h]==j and h!=j and c[j]==c[h]
   assert set(t[j] for t in T)<=set('012') and mean(tuple(int(t[j]) for t in T))<=F(2,3)
   for r,f in enumerate(unit(int(c[j]))):
    assert (f+int(T[r][j])+int(T[r][nx.index(j)]))%2==0
  for t in T:
   assert reach(range(n),list(enumerate(M))+[(j,k) for j,k in enumerate(nx) if int(t[j])],[0])
 print('CERTIFIED',sum(count.values()),'base triples',count)
if __name__=='__main__':verify();verifyshort()
