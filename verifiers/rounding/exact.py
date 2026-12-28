"""Run from anywhere under Python >=3.9. Only the standard library is used."""
import json, re
from itertools import permutations, product
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
assert __debug__
D=Path(__file__).resolve().parent
N=D.parent
S=D
H=N/'polygons'
C=N/'census'
W=C/'archive'
def read(p):return p.read_text().splitlines()
def check_engine(zet,h,target,limit):
    gamma=Q(222911,100000)
    # Equivalent Engine 3 scalar parametrization. In the bipartite case
    # p is an effective floor, not a within-cycle lower bound.
    r,p=(Q(4,5),Q(12,65)) if zet==Q(8,13) else (Q(1),Q(1,4))
    q=2/(1+2*r)
    assert q*r==q/2+1-q==zet and 0<=p<=Q(1,2)
    assert h==1-2*q*p and h>=1-q
    a=2*zet-1
    theta=gamma/(gamma+4*(a+h))
    t=theta*a
    assert t==gamma*(2*r-1)/((2*r+1)*gamma+16*(r-p))
    z=(1+t)/2
    g=(1-theta)*gamma/16
    beta=(1-z)/4
    A=z/4
    o=Q(1,2)-3*A
    rho=2-z
    assert 0<theta<1 and Q(1,2)<zet<1 and 0<=h<=1
    assert 0<t<=Q(1,7) and Q(1,2)<z<=Q(4,7) and 0<g<=beta
    assert 4*g==theta*(a+h) and 0<A<=2*o and o/2<=beta and A+o==2*beta
    assert 6*A+2*o==1 and (1+o)/2<=rho/2-Q(1,8) and rho==1+4*beta==target<Q(limit)
    print('theta t z g beta A o rho margin:',theta,t,z,g,beta,A,o,rho,Q(limit)-rho)
    d=Counter()
    for s in range(16):
        if bin(s).count('1')%2: continue
        x,y=s%4,s//4
        p=A if bin(s).count('1')==2 else o
        if x in (1,2): choices=[(1,False,Q(1,2)),(2,False,Q(1,2))]
        else:
            q=Q(1,2) if x!=y else A/(2*o) if x==0 else 1-A/(2*o)
            choices=[(3,False,q),(0,True,1-q)]
        for j,buy,prob in choices:
            for i,v in enumerate([x,y]):d[i,v+4*j]+=p*prob
            for e in range(2):d['inner',e]+=p*prob*((j>>e)&1)
            d['buy']+=p*prob*buy
    for i in range(2):
        for s in range(16):
            assert d[i,s]==(o if s in (0,15) else A if bin(s).count('1')==2 else 0)
        assert d['inner',i]==Q(1,2)
    assert d['buy']==2*beta
    print('triangle OK, beta-g',beta-g,'root saving per copy',rho/2-(1+o)/2)
check_engine(Q(8,13),1-2*Q(10,13)*Q(12,65),Q(49387058,33890653),'1.457248')
check_engine(Q(2,3),1-2*Q(1,4)*Q(2,3),Q(2691644,1868733),'1.440358')
def words():
    A=json.loads((S/'cycles.json').read_text())
    B=json.loads((S/'bridge.json').read_text())
    bounds=[]
    for n in range(4,55):
        T=({'1'*5:1} if n==5 else A[str(n)]['skip3']['mix'] if n<=20 else B[str(n)])
        tot=sum(map(Q,T.values()))
        for w,x in T.items():
            assert Q(x)>0 and len(w)==n and set(w)<=set('012')
            assert all(abs(int(w[i])+int(w[i-1])-2)<=1 for i in range(n))
        if n!=5:
            for d in range(2,n//2+1):
                if d==3: continue
                b=sum(Q(x)*sum(abs(int(w[i])-int(w[i-d])) for i in range(n)) for w,x in T.items())/(n*tot)
                assert b>=Q(12,13)
                bounds.append((b,n,d))
    print('finite word minimum',min(bounds))
    states=list((i,j,b) for i in range(5) for j in range(min(5-i,3)) for b in range(2))
    rows=[[0,0,0,0,856,7962,1182,0],[0,0,2448,2124,984,3630,634,180],[0,0,0,5354,2668,1235,0,743]]
    assert len(states)==24
    edges=[]
    for i,j,b in states:
        row=[((i-1,j,b^int(i>=2)),10000)] if i else [((k//2+1,min(2,3-k//2),b^(k%2)),w) for k,w in enumerate(rows[j]) if w]
        assert sum(v for _,v in row)==10000
        edges.append([(states.index(t),w) for t,w in row])
    val=[(-1)**b if i else 0 for i,j,b in states]
    I=range(24)
    assert all(abs(val[i]+val[j])<=1 for i in I for j,w in edges[i])
    P=[[[int(i==j) for j in I] for i in I]]
    for n in range(1,220):
        P.append([[sum(w*P[-1][k][j] for k,w in edges[i]) for j in I] for i in I])
    pairs=[(i,j,abs(val[i]-val[j])) for i in I for j in I if val[i]!=val[j]]
    count=0
    for n in range(55,220):
        tr=sum(P[n][i][i] for i in I)
        assert tr>0 and tr<=24*10000**n
        for d in range(2,n//2+1):
            if d==3:continue
            assert 13*sum(v*P[d][i][j]*P[n-d][j][i] for i,j,v in pairs)>12*tr
            count+=1
    lo=[min(col) for col in zip(*P[110])]
    hi=[max(col) for col in zip(*P[110])]
    assert sum(lo)>0
    for d in range(2,111):
        if d==3: continue
        assert 13*sum(v*(P[d][i][j] if d<110 else lo[j])*lo[i] for i,j,v in pairs)>12*10000**d*sum(hi)
    print('long words',count,'finite inequalities; 108 tail bounds; positive lower columns',sum(x>0 for x in lo))
def series():
    cases=set()
    for perm,(d,L,R) in json.loads((H/'two.json').read_text()):
        z=len(perm)+1
        assert sorted(perm)==list(range(z-1)) and tuple(perm) not in cases
        cases.add(tuple(perm))
        assert len(L)==len(R)==z and len(d)==z-1 and set(d)<={0,1,2}
        assert all(x in (0,1,2,3,4,5,6,8,16,32) for x in L+R)
        for r in range(3):
            degree=Counter({0:1+(r==2),z:1+(r==2)})
            neighbors=[set() for _ in range(2*z)]
            def add(i,j,k):
                if k:
                    degree[i]+=k
                    degree[j]+=k
                    neighbors[i].add(j)
                    neighbors[j].add(i)
            for j,i in enumerate(perm):add(i+1,z+j+1,1+(r==d[i]))
            for a,row in [(0,L),(z,R)]:
                for i,x in enumerate(row):add(a+i,a+(i+1)%z,((x>>r)&1)+2*((x>>(3+r))&1))
            seen={0}
            for _ in neighbors:seen|=set.union(*(neighbors[v] for v in seen))
            assert len(seen)==2*z and all(degree[v]%2==0 for v in seen)
    assert cases=={p for z in range(3,7) for p in permutations(range(z-1))}
    assert Q(1,3)==Q(2,3)/2 and Q(1,3)*2+Q(2,3)==Q(4,3)
    print('series pairs',len(cases),'all rows exact')
def archive():
    A=W/'W3_CEN/receipts'
    B=W/'W4_RCENSUS/receipts'
    for j,line in enumerate(read(C/'n14_n15_stream_sha256.txt')):
        n,k=14+j//3,j%3
        assert line.split()[0]==read(A/f'ec{n}_{k}.sha')[0].split()[0]==read(B/f'n{n}_{k}.sha')[0].split()[0]
    assert j==5
    assert read(C/'n16_stream_sha256.txt')==read(A/'n16_sha.txt')==read(B/'n16_sha_all.txt')
    assert [int(x.split()[0]) for x in read(C/'n16_stream_sha256.txt')]==list(range(240))
    assert sorted(read(C/'n16_exceptional_cases.txt'))==sorted(read(A/'n16_fail.txt'))==sorted(read(B/'unc16.all'))
    replayed=read(W/'replayed.tsv')[1:]
    assert len(replayed)==12
    order=sorted(range(240),key=str)
    records={}
    for line in replayed:
        piece,g,c,t,u=map(int,line.split())
        assert [g,c,t,u]==list(map(int,read(C/'n16_checker_output.txt')[order.index(piece)].split()[4:11:2]))
        records[piece]=(g,t+u,u)
    assert set(records)=={49,65,103,113,120,122,142,157,191,20,206,208}
    assert list(map(sum,zip(*records.values())))==[411224,46057088,8]
    totals=[0]*5
    rows=read(C/'n16_checker_output.txt')
    assert rows==read(B/'n16_ver_all.txt') and len(rows)==len(read(A/'n16_ver.txt'))==240
    for row,source in zip(rows,read(A/'n16_ver.txt')):
        g,c,t,u,l,b=map(int,row.split()[4:15:2])
        assert t+u==112*g and l==0
        assert [g,c,t,u]==[int(re.search(s+r' (\d+)',source)[1]) for s in ('graphs','certificates','every marking','uncovered')]
        totals=[x+y for x,y in zip(totals,[g,c,t,u,b])]
    print('16 both archives graphs certs covered uncovered brute',totals)
    assert totals[:4]==[7635677,1221708304,855195816,8]
    atoms=[1,1,2,5,14,49,227,1354,9722,81305,755643,7635677]
    assert sum(atoms)==8484000 and sum(n*a*7 for n,a in enumerate(atoms,5))==943526913
    print('246 matching recorded hashes, census arithmetic OK')
archive()
series()
words()
