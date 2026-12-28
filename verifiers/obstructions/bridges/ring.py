import networkx as nx,json
E,D=json.load(open("badround.json"));H=nx.Graph(E)
B=[[31,47],[32,49],[33,52],[34,55],[35,58],[40,46]]
def pattern(row):
    return [8*k+sum(1<<j for j in range(3) if E.index(B[3*k+j]) in row) for k in (0,1)]
def check(A):
    assert len(A)==16
    assert all(e[0]>=31 for e in B)
    assert H.subgraph([x for e in B for x in e]).size()==6 and len(set(x for e in B for x in e))==12
    for i,row in enumerate(A):
        assert len(row)==31 and sorted(x for e in row for x in E[e])==list(range(62))
        assert pattern(row)[i%2]==pattern(A[i-1])[i%2]
    for p in range(2):
        assert all(sum(e in row for row in A[p::2])==len(A)//8 for e in range(124))
    bad=[E.index(e) for e in D]
    assert sorted(bad) in A
    good=json.load(open("switch.json"))
    assert len(good)==31 and sorted(x for e in good for x in e)==list(range(62))
    assert all(e in E and e not in B for e in good)
    repaired=H.copy()
    repaired.remove_edges_from(good)
    assert nx.is_connected(repaired) and not nx.has_bridges(repaired)
    K=H.copy();K.remove_edges_from(D)
    assert list(nx.bridges(K))==[(30,61)] and list(nx.edge_boundary(K,range(31)))==[(30,61)]
    W=nx.Graph()
    for j in range(len(A)):
        for e in E:
            x,y=e
            if e in B:
                p=B.index(e)//3
                other=(j-1 if j%2==p else j+1)%len(A)
            else:other=j
            W.add_edge((j,x),(other,y))
    assert len(W)==62*len(A) and all(d==4 for x,d in W.degree())
    for shift in range(0,len(A),2):
        Z=W.copy()
        for j in range(len(A)):
            for idx in A[(j+shift)%len(A)]:
                e=E[idx];x,y=e;other=j
                if e in B:
                    p=B.index(e)//3
                    other=(j-1 if j%2==p else j+1)%len(A)
                Z.remove_edge((j,x),(other,y))
        assert all(d==3 for x,d in Z.degree()) and nx.has_bridges(Z)
    print('cells',len(A),'order',len(W),'quarter rows',len(A)//2,'all bad')
if __name__=='__main__':
    check(json.load(open('ring.json')))
