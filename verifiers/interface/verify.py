"""Stand-alone verification, Python standard library, assertions required."""
import sys, json,gzip,collections,itertools
from fractions import Fraction as F
assert __debug__
popcount = getattr(int, "bit_count", lambda m: bin(m).count("1"))
def graph(g):
    n=ord(g[0])-63
    it=iter(''.join(f'{ord(x)-63:06b}' for x in g[1:]))
    return sorted((a,b) for b in range(n) for a in range(b) if next(it)=='1')
def incidence(E):
    I=[[] for i in range(len(E)//2)]
    for i,(a,b) in enumerate(E):I[a].append(i);I[b].append(i)
    assert all(len(a)==4 for a in I)
    return I
def patterns(I,m):
    assert 0<=m<1<<(2*len(I))
    code=[]
    for a,b,c,d in I:
        x=m>>a&1;y=m>>b&1;z=m>>c&1;w=m>>d&1
        assert x^y^z^w==0
        code.append(3 if x==y==z else 0 if x==y else 1 if x==z else 2)
    return code
def valid(p,t):
    return p==t if t<4 else p<3 if t==4 else p in (3,t-5)
def enumerate_all(E,I,r):
    # Independent enumeration via chord subsets. Delete each leaf of a spanning tree by parity.
    parent={r};order=[];tree=set()
    while len(order)+1<len(I):
        i=next(i for i,(u,v) in enumerate(E) if (u in parent)^(v in parent))
        u,v=E[i];a=u if v in parent else v
        parent.add(a);order.append((a,i));tree.add(i)
    chords=list(set(range(len(E)))-tree)
    inc=[sum(1<<e for e in a) for a in I]
    masks=[0]
    for e in chords[1:]:masks.extend([m|(1<<e) for m in masks])
    result=[]
    for m in masks:
        for v,e in reversed(order):
            if popcount((inc[v]&m))%2:m|=1<<e
        if all(popcount((m&x))==2 for i,x in enumerate(inc) if i!=r):result.append(patterns(I,m))
    return result
def dual(allp,r,t,a):
    count=0
    if a!='empty':
        w=dict((j,F(x)) for j,x in a['dual']);assert len(w)==len(a['dual'])
        assert 6*w.get(0,0)+2*sum(z for j,z in w.items() if j)>0
    for P in allp:
        if not valid(P[r],t):continue
        count+=1;assert a!='empty'
        terms=[1]
        for v,p in enumerate(P):
            if v!=r or t==4:terms.extend([p==0,p==1])
            elif t>=5:terms.append(p==3)
        assert sum(z for j,z in w.items() if terms[j])<=0
    assert count or a=='empty'
def connected(E,r,m,D):
    for bit in [0,1]:
        adj=[[] for _ in range(len(E)//2)]
        for i,(a,b) in enumerate(E):
            if a!=r and b!=r and (i in D or m>>i&1==bit):
                adj[a].append(b);adj[b].append(a)
        queue=[int(r==0)];S=set(queue)
        for a in queue:
            for b in adj[a]:
                if b not in S:queue.append(b);S.add(b)
        assert len(S)==len(adj)-1
def check(E,I,r,t,L,leaf=None):
    n=len(I);tot=F();pat=[[F() for i in range(4)] for v in I];load=[F() for e in E];mx=0
    for m,q,*more in L:
        p=patterns(I,m);q=F(q);assert q>0;tot+=q
        for v,j in enumerate(p):pat[v][j]+=q
        mx=max(mx,p.count(3)-(p[r]==3))
        if leaf is not None:
            D,=more;assert len(set(D))==len(D)
            for i in D:
                assert 0<=i<len(E) and r not in E[i];load[i]+=q
            connected(E,r,m,set(D))
        else:assert not more
    assert tot==1 and max(load)<=F(1,6)
    for v,P in enumerate(pat):
        if v==r:
            assert all(valid(j,t) or x==0 for j,x in enumerate(P))
            if t<4:continue
            if t>4:assert P[3]==F(1,3);continue
        if v==r or leaf is None or leaf[v-(v>r)]=='U':
            assert P[:3]==[F(1,3)]*3
        else:
            assert P[3]<=F(1,3) and min(P[:3])+P[3]==F(1,3) and P[int(leaf[v-(v>r)])]+P[3]==F(1,3)
    return mx
def box(E,I,r,t,L):
    labels=[x for x,l in L];n=len(I)
    assert all(len(s)==n-1 and set(s)<=set('012U') for s in labels)
    assert sum(3**x.count('U') for x in labels)==3**(n-1)
    for a,b in itertools.combinations(labels,2):assert any('U' not in (x,y) and x!=y for x,y in zip(a,b))
    return max(check(E,I,r,t,l,x) for x,l in L)
def main(sh):
    fix={(g,r,t):(a,L) for g,r,t,a,L in map(json.loads,gzip.open('cert/fix%d.gz'%sh))}
    unprocessed={(d['g6'],r) for i,d in enumerate(map(json.loads,open('data/all.jsonl'))) if i%10==sh for r in d['roots']}
    C=collections.Counter()
    for g,r,P,L in map(json.loads,gzip.open('cert/base%d.gz'%sh)):
        unprocessed.remove((g,r));E=graph(g);I=incidence(E);n=len(I);allp=None
        assert len(P)==(8 if n<12 else 0) and len(L)==4
        def prove(t,a):
            nonlocal allp
            if type(a)==list:check(E,I,r,t,a);k='yes'
            else:
                if allp is None:allp=enumerate_all(E,I,r)
                dual(allp,r,t,a);k='empty' if a=='empty' else 'no'
            C[n,t,k]+=1
        for t,a in enumerate(P):prove(t,a)
        for t,z in enumerate(L,4):
            if not z:
                a,z=fix.pop((g,r,t))
                if P:assert a==P[t]
                else:prove(t,a)
                assert z
            elif n==12:C[n,t,'yes']+=1
            mx=box(E,I,r,t,z);C[n,t,'box'+str(len(z))+'d'+str(mx)]+=1
    assert not unprocessed and not fix
    assert sum(value for (n,t,key),value in C.items() if key.startswith("box")) > 0
    print(json.dumps([[*k,v] for k,v in sorted(C.items())]))
if __name__=='__main__':main(int(sys.argv[1]))
