"""120-cell graph and its quotients by finite subgroups K of the binary icosahedral group acting by left multiplication."""
import itertools as it, numpy as np, networkx as nx, json, sys
p=(1+5**.5)/2
def qm(a,b):
    a0,a1,a2,a3=np.moveaxis(np.asarray(a),-1,0);b0,b1,b2,b3=np.moveaxis(np.asarray(b),-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
def icosians():
    S=set()
    for i in range(4):
        for s in(1,-1): v=[0]*4;v[i]=s;S.add(tuple(v))
    for s in it.product((.5,-.5),repeat=4): S.add(s)
    ev=[q for q in it.permutations(range(4)) if sum(q[i]>q[j] for i in range(4) for j in range(i+1,4))%2==0]
    for s in it.product((1,-1),repeat=3):
        b=(p/2*s[0],.5*s[1],1/p/2*s[2],0.)
        for q in ev: S.add(tuple(round(b[q[i]],12) for i in range(4)))
    return np.array(sorted(S),float)
I=icosians(); assert len(I)==120
g=I@I.T; adj=np.abs(g-p/2)<1e-6; G6=nx.Graph(np.argwhere(np.triu(adj)).tolist())
T=[c for c in nx.enumerate_all_cliques(G6) if len(c)==4]; assert len(T)==600
C=np.array([I[c].sum(0) for c in T]); C/=np.linalg.norm(C,axis=1)[:,None]
D=C@C.T; mx=np.sort(np.unique(D.round(6)))[-2]; A=np.abs(D-mx)<1e-5; assert (A.sum(1)==4).all()
E=np.argwhere(np.triu(A)); G=nx.Graph(E.tolist())
def key(v): return tuple((np.round(v,5)+0.).tolist())
def idx(X,Y): # index of rows of X in Y
    return (X@Y.T).argmax(1)
def order(q):
    x=q.copy();k=1
    while abs(x[0]-1)>1e-6: x=qm(x,q);k+=1
    return k
def gen(gs):
    S=[np.array([1.,0,0,0])]
    i=0
    while i<len(S):
        for h in gs:
            y=qm(S[i],h)
            if not any(np.abs(y-z).max()<1e-6 for z in S): S.append(y)
        i+=1
    return np.array(S)
def quotient(K,K2=None):
    lab=-np.ones(600,int);c=0
    perms=[idx(qm(k,C),C) for k in K]
    if K2 is not None: perms=[idx(qm(qm(k,C),h),C) for k in K for h in K2]
    for v in range(600):
        if lab[v]<0:
            orb={int(q[v]) for q in perms}
            for w in orb: lab[w]=c
            c+=1
    ed={tuple(sorted((int(lab[a]),int(lab[b])))) for a,b in E}
    return c,sorted(ed)
if __name__=='__main__':
    n,edges=quotient(gen([np.array([-1.,0.,0.,0.])]))
    assert n==300 and edges==list(map(tuple,json.load(open('cell120_quotients.json'))['C2']))
    print('Antipodal quotient matches all',len(edges),'edges')
