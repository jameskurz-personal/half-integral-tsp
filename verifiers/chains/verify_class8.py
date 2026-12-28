"""Clean-room verifier (stdlib only; shares no code with the search) for the 80-code 6-sum class.
usage: python3 verify_class8.py NODES TYPES.json CLASS.txt SHARD NSH CERTFILES...
A code at a 6-valent blob: a triple P of N-edges (M uses each other edge alone, prob 1/3), or one N-edge f with the other five split 3+1+1 (M uses exactly one class, prob 1/3 each).
Checks (1) every law in integers; (2) every pole Q-z of a class node, for every filling of its other blob, contains a type image whose shared pairs really share an end vertex;
(3) every plain root, all 7 targets, against every tuple of type images that does not force a doubled edge (types are closed upwards, so this covers all fillings)."""
import sys,json,gzip,itertools
SP=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
S6=list(itertools.permutations(range(6)))
code=[]
for p in range(64):
    if bin(p).count('1')==3: code.append((p,frozenset(1<<i for i in range(6) if not p>>i&1)))
for f in range(6):
    o=[i for i in range(6) if i!=f]
    for a in itertools.combinations(o,3): code.append((1<<f,frozenset([sum(1<<i for i in a)]+[1<<i for i in o if i not in a])))
assert len(code)==80
num={c:i for i,c in enumerate(code)}
def mv(m,g): return sum(1<<g[i] for i in range(6) if m>>i&1)
CP=[[num[(mv(p,g),frozenset(mv(x,g) for x in c))] for p,c in code] for g in S6]
prs=list(itertools.combinations(range(6),2))
nodes={}
for l in open(sys.argv[1]):
    t=l.split(); x=list(map(int,t[5:])); nodes[t[0]]=(int(t[1]),int(t[2]),sorted(tuple(sorted(e)) for e in zip(x[::2],x[1::2])))
cls=open(sys.argv[3]).read().split(); sh,ns=int(sys.argv[4]),int(sys.argv[5]); mine=set(cls[sh::ns])
types=[(int(a),b) for a,b,nm,_ in json.load(open(sys.argv[2]))['hard'] if nm!='Q3']
IM=set()
for g,s in types:
    gs=[i for i in range(80) if g>>i&1]; ss=[prs[i] for i in range(15) if s>>i&1]
    for k,p in enumerate(S6): IM.add((frozenset(CP[k][i] for i in gs),frozenset(tuple(sorted((p[a],p[b]))) for a,b in ss)))
IM=list(IM)
have={}; nl=0
def share(nm,z):   # boundary positions of blob z that end at the same plain vertex
    n,nb,E=nodes[nm]; I=[i for i,e in enumerate(E) if z in e]
    return {(a,b) for a,b in prs if E[I[a]]==E[I[b]] and sum(E[I[a]])-z>=nb}
for fn in sys.argv[6:]:
    for line in (gzip.open(fn,'rt') if fn.endswith('gz') else open(fn)):
        c=json.loads(line)
        if c[0] not in mine: continue
        if len(c)==7: c=[c[0],0,2,c[1],c[2],c[3],[[0,c[1]]],c[4],c[5],c[6]]
        nm,r,kind,kv,L,mk,cd,N,den,law=c; n,nb,E=nodes[nm]; m=len(E); inc=[[i for i,e in enumerate(E) if v in e] for v in range(n)]; cd=dict((int(a),b) for a,b in cd)
        assert all(len(inc[v])==(6 if v<nb else 4) for v in range(n))
        sp=dict(zip(L,mk)); assert len(sp)==len(L)==len(mk) and all(nb<=v<n and v!=r for v in L)
        rn=[i for i in inc[r] if N>>i&1]
        if kind==0: assert r>=nb and rn==[] and kv in (0,1,2); sp[r]=kv
        elif kind==1: assert r>=nb and rn==[kv]
        else: assert kind==2 and r<nb and cd[r]==kv
        assert set(cd)==set(range(nb))
        for b in cd: assert sum(1<<i for i in range(6) if N>>inc[b][i]&1)==code[cd[b]][0]
        for v in range(nb,n):
            if v!=r: assert sum(N>>i&1 for i in inc[v])==(0 if v in sp else 1)
        assert N>>m==0; free=[i for i in range(m) if N>>i&1 and r not in E[i]]
        W=0; tm=[0]*m; td=[0]*m; ts={v:0 for v in sp}; tp={b:{x:0 for x in code[cd[b]][1]} for b in cd}
        for M,sps,D,w in law:
            assert w>0 and M&N==0 and M>>m==0 and D&~N==0 and all(D>>i&1==0 or i in free for i in range(m)); W+=w
            S=set(sps); assert S<=set(sp)
            for v in S: ts[v]+=w
            for i in range(m):
                if M>>i&1: tm[i]+=w
                if D>>i&1: td[i]+=w
            for v in range(nb,n):
                if v in sp:
                    for h in SP[sp[v]]: assert sum(M>>inc[v][x]&1 for x in h)+(v in S)==1
                else: assert sum(M>>i&1 for i in inc[v])==1
            for b in cd: tp[b][sum(1<<i for i in range(6) if M>>inc[b][i]&1)]+=w      # KeyError if the crossing is not one of the classes
            p=list(range(n))
            def fd(a):
                while p[a]!=a: a=p[a]
                return a
            for i in range(m):
                if r not in E[i] and ((not N>>i&1 and not M>>i&1) or D>>i&1): p[fd(E[i][0])]=fd(E[i][1])
            assert len({fd(v) for v in range(n) if v!=r})==1
        assert W==den and all(3*tm[i]==den for i in range(m) if not N>>i&1) and all(3*x==den for x in ts.values()) and all(3*td[i]<=den for i in free) and all(3*x==den for d in tp.values() for x in d.values())
        nl+=1; have.setdefault((nm,r,kind,kv),{}).setdefault(tuple(L),{}).setdefault(tuple(mk),set()).add(tuple(cd[b] for b in range(nb) if b!=r))
def missing(d,A):   # list of fillings (tuples of indices into the lists A) not served by d
    if len(A)==0: return [] if any(len(mk)==3**len(L) for L,mk in d.items()) else [()]
    A2=A[1] if len(A)==2 else None; full=(1<<len(A2))-1 if A2 else 1; tot=[0]*len(A[0])
    col={c:(sum(1<<j for j,g in enumerate(A2) if c in g) if A2 else 1) for c in range(80)}
    for L,mk in d.items():
        if len(mk)<3**len(L): continue
        for i,g in enumerate(A[0]):
            if tot[i]==full: continue
            a=full
            for vs in mk.values():
                o=0
                for v in vs:
                    if v[0] in g: o|=col[v[1]] if A2 else 1
                a&=o
                if not a: break
            tot[i]|=a
    return [i for i in range(len(tot)) if tot[i]!=full]
cond=0
for nm in cls[sh::ns]:
    n,nb,E=nodes[nm]; inc=[[i for i,e in enumerate(E) if v in e] for v in range(n)]; assert nb<=2
    adm=[]
    for b in range(nb):
        dbl=share(nm,b); A=sorted({g for g,s in IM if not s&dbl},key=len); K=[]
        for g in A:
            if not any(k<=g for k in K): K.append(g)
        adm.append(K)
    for z in range(nb):
        sz=share(nm,z); cand=[g for g,s in IM if s<=sz]; ch=[b for b in range(nb) if b!=z]; nf=len(adm[ch[0]]) if ch else 1; G=[set() for _ in range(nf)]
        for c in range(80):
            d=have.get((nm,z,2,c),{}); mis=missing(d,[adm[b] for b in ch]); mis=set(mis) if ch else ({0} if mis else set())
            for i in range(nf):
                if i not in mis: G[i].add(c)
        for i in range(nf): cond+=1; assert any(g<=G[i] for g in cand),('pole',nm,z,i)
    for r in range(nb,n):
        for k in range(7):
            d=have.get((nm,r,0,k) if k<3 else (nm,r,1,inc[r][k-3]),{}); cond+=1; assert not missing(d,adm),('root',nm,r,k)
print('OK shard',sh,'nodes',len(cls[sh::ns]),'laws verified',nl,'pole and root conditions, each against every admissible filling',cond)
