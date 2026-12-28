"""Replay receipts without SAT, LP, or compiled code. Rational arithmetic."""
from itertools import product
from collections import Counter
import json
from fractions import Fraction as F
from multiprocessing import Pool
import networkx as nx
assert __debug__
digits='0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ!#$%&()*+,-./:;<=>?@[]^_{}~'
base=[]
def setup(k):
 name,s,m=base[k];n=len(m);M=list(map(digits.index,m))
 assert all(M[j]==i!=j for i,j in enumerate(M))
 B=[];h=[];nxv=[];p=0
 for j,z in enumerate(map(int,s)):
  b=list(range(p,p+z));p+=z;B.append(b);h.extend([j]*z);nxv+=b[1:]+b[:1]
 assert n==p
 G=nx.Graph((h[i],h[j]) for i,j in enumerate(M))
 assert len(G)==len(s) and nx.is_biconnected(G) and not nx.number_of_selfloops(G)
 return M,B,nxv
def colors(s,c):
 X=[];p=0
 for n in map(int,s):
  q=c[p:p+n];p+=n;L=[]
  for j in range({3:1,5:5,6:2}[n]):
   d=q[j:]+q[:j]
   for r in '012':
    if n==3:
     if d.count(r)!=1:break
    else:
     u=[d[i:i+2].count(r) for i in range(0,n-1,2)]
     if max(u)>1 or u.count(0)+int(n==5 and d[-1]==r)!=1:break
   else:L.append(j)
  X.append(L)
 return X
def paint(A,s,r,c):
 M,B,nxv=A
 assert len(c)==len(M) and set(c)<=set('012') and all(c[i]==c[j] for i,j in enumerate(M))
 if r[0]!='*':
  assert len(r)==len(s) and all(int(t) in L for t,L in zip(r,colors(s,c)))
def tour(A,c,w,t,r=None):
 M,B,nxv=A
 assert len(t)==len(M) and set(t)<=set('012')
 V=[[] for i in M]
 for i,j in enumerate(M):
  V[i].append(j)
  a=nxv[i]
  if t[i]!='0':V[i].append(a);V[a].append(i)
  if t[i]=='2' and r is not None:
   assert (i-int(r[i//6]))%2==0 and str(w) in (c[i],c[a])
  assert (int(t[i])+int(t[nxv.index(i)])+1+(c[i]==str(w)))%2==0
 Q=[0];S={0}
 for i in Q:
  for j in V[i]:
   if j not in S:Q.append(j);S.add(j)
 assert len(S)==len(M)
def triple(A,s,ans):
 r,c,T=ans;assert len(T)==3
 paint(A,s,r,c)
 for w,t in enumerate(T):tour(A,c,w,t)
 for v in zip(*T):assert F(sum(map(int,v)),3)<=F(2,3)
 for j in c:assert F(sum(1+(j==w) for w in '012'),3)==F(4,3)
