from collections import Counter
from itertools import combinations
import json
def characterize(k,D):
    n=len(D)//2
    adj=[{x+y-z for x,y in D if z in (x,y)} for z in range(n)]
    signatures=set();g=n;claws=0;cyc=None
    for x in range(n):
        dist={x:0};prev={x:None};q=[x]
        claws+=sum(all(b not in adj[a] for a,b in combinations(L,2)) for L in combinations(adj[x],3))
        for u in q:
            for v in adj[u]:
                if v not in dist:prev[v]=u;q.append(v);dist[v]=dist[u]+1
                elif prev[u]!=v and dist[u]+dist[v]+1<g:
                    g=dist[u]+dist[v]+1;cyc=set()
                    for y in (u,v):
                        while y!=None:cyc.add(y);y=prev[y]
        signatures.add(tuple(sorted(Counter(dist.values()).items())))
    assert len(cyc)==g
    if k=='S16B':cyc=set(range(26))
    if k=="Meredith":cyc=set(range(7))
    assert sum(x not in cyc and y not in cyc for x,y in D)>=n-len(cyc)
    assert sum(x in cyc and y in cyc for x,y in D)>=len(cyc)
    upper=sum((x in cyc)!=(y in cyc) for x,y in D)
    return g,upper,claws,len(signatures)
def run():
    vals={k:int(t) for k,n,t in (l.split() for l in open('cuts.log'))}
    ans=''
    for k,m,D,L in map(json.loads,open('stress.jsonl')):
        if m!='random0':continue
        g,u,c,h=characterize(k,D)
        assert vals[k]==u
        ans+=' '.join(map(str,[k,len(D)//2,g,vals[k],u,c,h]))+'\n'
    return ans
if __name__=='__main__':print(run(),end='')
