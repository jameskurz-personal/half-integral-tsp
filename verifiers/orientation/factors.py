from collections import Counter
from itertools import product
import json
def analyze(D):
    n=len(D)//2
    star=[[] for _ in range(2*n)]
    for i,(u,v) in enumerate(D):star[u].append(i);star[n+v].append(i)
    left=set(range(2*n));blocks=[]
    while left:
        u=D[min(left)][0];L=[[],[]]
        while True:
            i=next((x for x in star[u] if x in left),None)
            if i is None:break
            left.remove(i);L[int(u>=n)].append(i)
            u=sum(D[i])+n-u
        assert len(L[0])==len(L[1])>0;blocks.append(L)
    def count(row):
        perm={D[i][0]:D[i][1] for c in row for i in c}
        assert sorted(perm)==sorted(perm.values())==list(range(n))
        unseen=set(range(n));z=0
        while unseen:
            x=min(unseen);z+=1
            while x in unseen:unseen.remove(x);x=perm[x]
        return z
    a=Counter(count(row) for row in product(*blocks))
    return len(blocks),min(a),max(a),a[1]
def report():
    for name,mode,D,L in map(json.loads,open('stress.jsonl')):
        if name=='C2':print(mode,*analyze(D))
if __name__=='__main__':report()
