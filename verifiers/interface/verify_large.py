from verify import *
import networkx as nx,os
def max_weight(E,I,r,t,z):
    # Integer-scaled exact frontier enumeration. Frontier key is the entire set of selected live edges.
    O=z['order'];assert sorted(O)==[v for v in range(len(I)) if v!=r]
    y={k:F(q) for k,q in z['dual']};assert 6*y.get(0,0)+2*sum(q for k,q in y.items() if k)>0
    import math
    den=math.lcm(*(q.denominator for q in y.values()));w=collections.defaultdict(int,{k:int(q*den) for k,q in y.items()})
    mask=[sum(1<<i for i in a) for a in I]
    frontier=mask[r];L={0 if t==3 else (1<<I[r][0])|(1<<I[r][t+1]):w[0]}
    for v in O:
        a,b,c,d=I[v];i=1+2*(v-(v>r));A=collections.defaultdict(list)
        for j,e in enumerate([b,c,d]):
            s=(1<<a)|(1<<e)
            for p in [s,mask[v]^s]:A[p&frontier].append((p&~frontier,w[i+j] if j<2 else 0))
        R={}
        for m,q in L.items():
            for p,cost in A[m&mask[v]]:
                x=(m&~mask[v])|p
                if x not in R or R[x]<q+cost:R[x]=q+cost
        frontier^=mask[v];L=R
    assert frontier==0 and set(L)=={0} and L[0]<=0
def verify(a,E,roots):
    I=incidence(E);n=len(I);G=nx.Graph(E)
    assert len(set(tuple(sorted(e)) for e in E))==2*n and not nx.number_of_selfloops(G)
    for r in roots:
        L=json.load(gzip.open(f'cert/large_{a}_{r}.gz'));B=f'cert/price_{a}_{r}.gz'
        if os.path.exists(B):
            P=json.load(gzip.open(B));assert len(P)==4
            for t,z in P.items():
                if type(z)==list:check(E,I,r,int(t),z)
                else:max_weight(E,I,r,int(t),z)
                L.setdefault(t,z)
        if a=='near':
            L['6' if r==80 else '4']=json.load(gzip.open('cert/special.gz'))[int(r==3)]
        msg=[]
        for t in range(8):
            z=L.get(str(t))
            if z=="parity":
                B=G.copy();B.remove_node(r);col=nx.bipartite.color(B);N=[sum(E[i])-r for i in I[r]]
                assert t in (1,3) and (len(set(col[x] for x in N))==1 if t==3 else col[N[0]]==col[N[2]]!=col[N[1]]==col[N[3]])
                msg.append('empty')
            elif not z:
                if a in ('LTP','nonham30','nhpole0') and t>=4:
                    nm=['U','V0','V1','V2'][t-4];old=json.load(open(f'certs/big_{a}_{r}_{nm}.json'))
                    assert E==old['edges'] and old['root']==r and old['inp']==nm
                    # Complement-pair marginals from a previously verified all-U law (discard connectors)
                    check(E,I,r,t,[[int(m),q] for q,m,D in old['law']])
                    msg.append('old')
                else:
                    assert a=='near' and r==3 and t<4
                    H=G.copy();H.remove_node(80);col=nx.bipartite.color(H)
                    assert sorted(collections.Counter(col.values()).values())==[40,40];msg.append('imbalance')
            elif type(z)==dict:max_weight(E,I,r,t,z);msg.append('dual')
            elif t<4:check(E,I,r,t,z);msg.append('yes')
            else:mx=box(E,I,r,t,z);msg.append(f'{len(z)}d{mx}')
        print(a,r,*msg,flush=True)
if __name__=='__main__':
    for a,(E,R) in json.load(open('data/large.json')).items():verify(a,E,R)
    print('PASS')
