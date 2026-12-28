"""Exact integer dual certificate behind Theorem N, checked on every connected interior column of K5 (and n<=7 atoms), plus defect lemma check.
For a triangle z0,a,b let x_v=1 iff exactly one single edge in the pair of triangle edges at v. Certificate: x_a+x_b+x_z0 <= 2 for every tour."""
import sys,json;from jkwlp import *
nt=0;ncol=0;nd=0
for l in open('receipts/atoms5_10.jsonl'):
    rw=json.loads(l);G=nx.from_graph6_bytes(rw['g6'].encode());n=len(G)
    if n>9:continue
    E=sorted(tuple(sorted(e)) for e in G.edges());ix={e:i for i,e in enumerate(E)};ed=lambda a,b:ix[min(a,b),max(a,b)]
    for r in rw['roots']:
        R=Rooted(E,r,0);S=R.S.astype(int)
        for a in G[r]:
            for b in G[r]:
                if a<b and G.has_edge(a,b):
                    p,q,t=S[:,ed(r,a)],S[:,ed(r,b)],S[:,ed(a,b)];x0,xa,xb=(p+q)%2,(p+t)%2,(q+t)%2
                    assert ((x0+xa+xb)<=2).all() and ((x0+xa+xb)%2==0).all();nt+=1;ncol+=len(S)
        # defect lemma: in the bad case, for EVERY u in T\N(z0) the factor with f(u)=0 exists
        B=G.copy();B.remove_node(r)
        if nx.is_bipartite(B):
            col=nx.bipartite.color(B);deg={v:S[:,R.inc[v]].sum(1) for v in R.kids};nb=set(G[r])
            for p in (0,3,5,6,9,10,12):
                I={[x for x in E[R.rootE[k]] if x!=r][0] for k in range(4) if p>>k&1};O=nb-I
                sI={col[v] for v in I};sO={col[v] for v in O}
                if len(sO)==1 and len(sI)<=1 and sI!=sO:
                    for u in B:
                        if col[u] in sO and u not in nb:
                            ok=R.pat==p
                            for v in R.kids:ok=ok&(deg[v]==(0 if v==u else 2))
                            assert ok.any(),(rw,r,p,u);nd+=1
print('triangle certificate x0+xa+xb<=2 holds on',nt,'(root,triangle) pairs,',ncol,'columns; defect lemma verified in',nd,'(root,pattern,u) cases')
