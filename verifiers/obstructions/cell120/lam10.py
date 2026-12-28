"""Independent proof that the 300-vertex quotient has lambda=10. Reason: an inclusion-minimal cyclic S with |dS|<=8 is not a cycle, has min inner degree 3, hence contains a face pentagon,
and so does the other side. So lambda>=10 follows if every pair of disjoint face pentagons is joined by >=10 edge-disjoint paths."""
import json,networkx as nx,numpy as np,sys; from scipy.sparse import csr_matrix; from scipy.sparse.csgraph import maximum_flow
def autos(E,n,cap=20000):
    """all automorphisms (list of perms) by BFS backtracking"""
    H=nx.Graph(E); N=[sorted(H[v]) for v in range(n)]; A=[set(x) for x in N]; order=list(nx.bfs_tree(H,0)); par={v:u for u,v in nx.bfs_tree(H,0).edges()}
    pos={v:i for i,v in enumerate(order)}; back=[[w for w in N[v] if pos[w]<pos[v]] for v in order]; out=[]
    sys.setrecursionlimit(10000)
    def go(i,f,used):
        if len(out)>=cap: return
        if i==n: out.append([f[v] for v in range(n)]); return
        v=order[i]; C=range(n) if i==0 else N[f[par[v]]]
        for c in C:
            if c in used: continue
            if all(f[w] in A[c] for w in back[i]): f[v]=c; used.add(c); go(i+1,f,used); used.discard(c); del f[v]
    go(0,{},set()); return out

E=json.load(open('cell120_quotients.json'))[sys.argv[1]]; n=len(E)//2; H=nx.Graph(E); assert nx.girth(H)==5 and all(d==4 for _,d in H.degree()) and nx.is_connected(H)
F=[tuple(c) for c in nx.simple_cycles(H,length_bound=5)]; cnt={}
for c in F:
    for i in range(5): cnt.setdefault((c[i],frozenset((c[i-1],c[(i+1)%5]))),[]).append(c)
assert len(cnt)==6*n and all(len(v)==1 for v in cnt.values()); print('pentagons',len(F),'each 2-path in exactly one: OK')
AU=autos([tuple(e) for e in E],n); FS=[frozenset(c) for c in F]; orb=[]; left=set(FS)
while left:
    c=min(left,key=sorted); orb.append(c); left-={frozenset(f[v] for v in c) for f in AU}
print('automorphisms',len(AU),'pentagon orbits',len(orb))
r=[];c=[];d=[]
for a,b in E: r+=[a,b];c+=[b,a];d+=[1,1]
mn=99;k=0
for Z in orb:
    for W in FS:
        if Z&W: continue
        rr=r+[n]*5+list(W); cc=c+list(Z)+[n+1]*5; dd=d+[99]*10
        mn=min(mn,maximum_flow(csr_matrix((dd,(rr,cc)),shape=(n+2,n+2),dtype=np.int32),n,n+1).flow_value); k+=1
print('pairs',k,'minimum max-flow',mn,'=> lambda',mn if mn==10 else '?')
assert n==300 and len(F)==360 and len(orb)==1 and k==344 and mn==10
