"""Independent check of the exact census. Own graph6 parser, own atom filter, own rooted-orbit search, own law checker.
Shares only the certificate file format with the audited verifier. argv: package dir, shard."""
import sys,json,gzip,subprocess,itertools
from fractions import Fraction as F
from collections import Counter
popcount = getattr(int, "bit_count", lambda m: bin(m).count("1"))
pk,sh=sys.argv[1],int(sys.argv[2]); N=10
def parse(g):
    n=ord(g[0])-63; bits=[(ord(c)-63)>>k&1 for c in g[1:] for k in (5,4,3,2,1,0)]
    adj=[set() for _ in range(n)]; p=0
    for j in range(1,n):
        for i in range(j):
            if bits[p]: adj[i].add(j); adj[j].add(i)
            p+=1
    return n,adj
def atom(n,adj):
    if any(len(a)!=4 for a in adj): return False
    A=[sum(1<<u for u in a) for a in adj]; full=(1<<n)-1
    cut=[0]*(1<<(n-1))              # incremental: cut(S+v)=cut(S)+4-2|N(v)&S|
    for S in range(1,1<<(n-1)):
        v=S.bit_length()-1; R=S^(1<<v); cut[S]=cut[R]+4-2*popcount((A[v]&R))
        k=popcount(S)
        if 2<=k<=n-2 and cut[S]<6: return False
    return True
def rooted_iso(n,adj,a,b):
    """automorphism of G taking a to b? plain backtracking"""
    order=[a]; seen={a}
    for x in order:
        for y in sorted(adj[x]):
            if y not in seen: seen.add(y); order.append(y)
    if len(order)<n: return False
    m={a:b}; used={b}
    def rec(i):
        if i==n: return True
        x=order[i]; back=[y for y in order[:i] if y in adj[x]]; non=[y for y in order[:i] if y not in adj[x]]
        for c in set.intersection(*(adj[m[y]] for y in back))-used:
            if all(m[y] not in adj[c] for y in non):
                m[x]=c; used.add(c)
                if rec(i+1): return True
                del m[x]; used.discard(c)
        return False
    return rec(1)
PAIR=[({0,1},{2,3}),({0,2},{1,3}),({0,3},{1,2})]
def law_ok(n,E,inc,r,inp,leaf,L):
    """full direct semantics: 2 tours per column, check degree parity, connectivity on B, loads, root law, child laws"""
    tours=[]
    for mask,q,D in L:
        q=F(q);
        if q<=0 or len(set(D))!=len(D): return False
        for flip in (0,1):
            mult=[]
            for e in range(len(E)):
                s=(mask>>e&1)^flip; mult.append(1 if s else 2 if e in D else 0)
            tours.append((q/2,mult))
    if sum(q for q,m in tours)!=1: return False
    for e,(a,b) in enumerate(E):
        if r in (a,b):
            if any(m[e]==2 for q,m in tours): return False
        elif sum(q*m[e] for q,m in tours)>F(2,3): return False
    for q,m in tours:
        seen={(r+1)%n}; st=list(seen)
        while st:
            x=st.pop()
            for e in inc[x]:
                y=E[e][0]+E[e][1]-x
                if m[e] and y!=r and y not in seen: seen.add(y); st.append(y)
        if len(seen)!=n-1: return False
    for v in range(n):
        d=Counter()
        for q,m in tours:
            s=frozenset(i for i,e in enumerate(inc[v]) if m[e]==1)
            if len(s)%2: return False
            d[s]+=q
        for s in list(d):
            if d[s]!=d[frozenset(range(4))-s]: return False
        M=[d[frozenset(a)]+d[frozenset(b)] for a,b in PAIR]; z=d[frozenset()]+d[frozenset(range(4))]
        if v==r:
            want=([F(1,3)]*3,0) if inp==0 else ([F(2,3)*(j==inp-1) for j in range(3)],F(1,3))
            if (M,z)!=want: return False
        else:
            c=leaf[v-(v>r)]
            if z>F(1,3) or min(M)+z<F(1,3): return False
            if any(M[j]+z!=F(1,3) for j in (range(3) if c=='U' else [int(c)])): return False
    return True
def factors(n,E,inc,r):
    """all single sets with degree 2 off r (root even), by edge backtracking"""
    last=[max(x) for x in inc]; deg=[0]*n; out=[]; cur=[]
    def rec(e):
        if e==len(E): out.append(list(cur)); return
        a,b=E[e]
        for x in (0,1):
            deg[a]+=x; deg[b]+=x; ok=True
            for v in (a,b):
                if v!=r and (deg[v]>2 or deg[v]+4-sum(1 for f in inc[v] if f<=e)<2): ok=False
            if ok: cur.append(x); rec(e+1); cur.pop()
            deg[a]-=x; deg[b]-=x
    rec(0); return out
C=Counter()
rows=[json.loads(l) for l in open(pk+'/data/all.jsonl')]
key={}
for i,d in enumerate(rows):
    if i%N!=sh: continue
    n,adj=parse(d['g6']); assert atom(n,adj); R=d['roots']; C[n,'atoms']+=1; C[n,'roots']+=len(R)
    for v in range(n): assert sum(rooted_iso(n,adj,v,r) for r in R)==1     # exactly one representative per orbit
    for r in R: key[d['g6'],r]=0
fix={(g,r,t):(a,L) for g,r,t,a,L in map(json.loads,gzip.open(f'{pk}/cert/fix{sh}.gz'))}
for g,r,P,L in map(json.loads,gzip.open(f'{pk}/cert/base{sh}.gz')):
    key[g,r]+=1; n,adj=parse(g); E=sorted((i,j) for i in range(n) for j in adj[i] if i<j); inc=[[e for e,x in enumerate(E) if v in x] for v in range(n)]; fac=None
    for t,z in enumerate(L):
        if not z:
            a,z=fix.pop((g,r,t+4))
            # impossibility of all-U: exact dual against independently enumerated factors
            if fac is None: fac=factors(n,E,inc,r)
            w={int(k):F(q) for k,q in a['dual']} if a!='empty' else None; cnt=0
            for s in fac:
                pt=[]
                for v in range(n):
                    S={i for i,e in enumerate(inc[v]) if s[e]}
                    pt.append(3 if len(S)!=2 else next(j for j,p in enumerate(PAIR) if S in p))
                if not (pt[r]<3 if t==0 else pt[r] in (3,t-1)): continue
                cnt+=1; val=w.get(0,F(0)); k=1
                for v in range(n):
                    if v!=r or t==0: val+=w.get(k,0)*(pt[v]==0)+w.get(k+1,0)*(pt[v]==1); k+=2
                    else: val+=w.get(k,0)*(pt[v]==3); k+=1
                assert val<=0
            if w: assert w.get(0,F(0))+F(1,3)*sum(q for k,q in w.items() if k)>0
            else: assert cnt==0
            C[n,'allU-impossible']+=1
        else: C[n,'allU']+=1; assert len(z)==1 and set(z[0][0])=={'U'}
        lab=[x for x,_ in z]
        assert sum(3**x.count('U') for x in lab)==3**(n-1) and all(any(a!=b and 'U' not in a+b for a,b in zip(x,y)) for x,y in itertools.combinations(lab,2))
        for x,l in z: assert law_ok(n,E,inc,r,t,x,l); C[n,'laws']+=1
        C[n,'inputs']+=1
        if C[n,'inputs']%97==0:      # negative controls: corrupted certificates must be rejected
            x,l=z[0]; b=json.loads(json.dumps(l)); b[0][1]=str(F(b[0][1])+F(1,1000)); assert not law_ok(n,E,inc,r,t,x,b)
            b=json.loads(json.dumps(l)); b[0][0]^=1; assert not law_ok(n,E,inc,r,t,x,b); C[n,'mutants rejected']+=2
assert not fix and all(v==1 for v in key.values())
print(json.dumps([[*k,v] for k,v in sorted(C.items())]))
