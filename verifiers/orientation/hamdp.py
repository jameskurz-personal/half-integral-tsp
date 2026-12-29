"""Independent vertex-order Hamilton cycle exclusion by dynamic programming."""
import json,itertools,random
def check(D):
    n=len(D)//2
    N=[{u+v-x for u,v in D if x in (u,v)} for x in range(n)]
    rng=random.Random(846)
    def order():
        rem=set(range(n));O=[];peak=0
        while rem:
            def score(x):
                return (len(N[x]&rem)-sum(N[y]&rem=={x} for y in N[x]-rem),rng.random())
            x=min(rem,key=score);rem.remove(x);O.append(x)
            peak=max(peak,sum(bool(N[y]&rem) for y in O))
        return peak,O
    _,O=min(order() for _ in range(150))
    # State per vertex: -1 isolated, -2 saturated, otherwise the opposite
    # endpoint of its current open path. Edges processed at the earlier end.
    S={(-1,)*n};V=set(O);peak=0
    for x in O:
        V.remove(x);T=set()
        for s in S:
            k=2 if s[x]==-1 else 0 if s[x]==-2 else 1
            for R in itertools.combinations([y for y in N[x]&V if s[y]!=-2],k):
                a=list(s)
                for y in R:
                    if a[x]==y:
                        if a.count(-2)==n-2:return True,peak
                        break
                    b=x if a[x]==-1 else a[x];c=y if a[y]==-1 else a[y]
                    a[x]=a[y]=-2;a[b]=c;a[c]=b
                else:T.add(tuple(a))
        S=T;peak=max(peak,len(S))
    return False,peak
def run():
    ans=''
    for k,m,D,L in map(json.loads,open('stress.jsonl')):
        if m=='random0' and k in ('LTP','nonham30','st_nonham0','nhpole0'):
            ham,peak=check(D);assert not ham
            ans+=f'{k} {len(D)//2} {ham} {peak}\n'
    return ans
if __name__=='__main__':print(run(),end='')
