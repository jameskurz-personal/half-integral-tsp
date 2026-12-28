"""Rooted-atom LPs against JKW inputs. Exact rational certificates.
Interior tour of B=G-z0: singles F plus doubled forest D; F∪D connected spanning on B (JKW's invariant: the tour
restricted to the inside of every cut is connected). Root pattern = singles on delta(z0)."""
import subprocess,os,itertools,numpy as np,networkx as nx
from fractions import Fraction as Fr

HERE=os.path.dirname(os.path.abspath(__file__))
class Rooted:
    def __init__(s,edges,r,mode):
        s.E=[tuple(e) for e in edges];s.n=1+max(max(e) for e in s.E);s.m=len(s.E);s.r=r;s.mode=mode
        inp=f"{s.n} {s.m} {r} {mode}\n"+"\n".join(f"{u} {v}" for u,v in s.E)
        s.masks=np.frombuffer(subprocess.run([HERE+'/enum'],input=inp.encode(),stdout=subprocess.PIPE,check=True).stdout,dtype=np.uint64)
        s.S=((s.masks[:,None]>>np.arange(s.m,dtype=np.uint64))&np.uint64(1)).astype(np.int8)   # N x m
        s.rootE=[i for i,e in enumerate(s.E) if r in e]; s.intE=[i for i,e in enumerate(s.E) if r not in e]
        s.kids=[v for v in range(s.n) if v!=r]
        s.inc={v:[i for i,e in enumerate(s.E) if v in e] for v in range(s.n)}
        # component labels on B
        N=len(s.masks);lab=np.tile(np.arange(s.n),(N,1))
        for _ in range(s.n):
            ch=False
            for i in s.intE:
                u,v=s.E[i];on=s.S[:,i]==1
                mn=np.minimum(lab[:,u],lab[:,v])
                a=np.where(on,mn,lab[:,u]);b=np.where(on,mn,lab[:,v])
                if (a!=lab[:,u]).any() or (b!=lab[:,v]).any(): ch=True
                lab[:,u]=a;lab[:,v]=b
            if not ch:break
        s.lab=lab; k=np.array([[lab[j,v]==v for v in s.kids] for j in range(N)]).sum(1) if N<1 else (lab[:,s.kids]==np.array(s.kids)).sum(1)
        s.nc=k
        pw=(s.S[:,s.rootE]*np.array([1,2,4,8])).sum(1); s.pat=pw
F=Fr
COMP=[(3,12),(5,10),(9,6),(15,0)]
INP={'V0':{3:F(1,3),12:F(1,3),0:F(1,6),15:F(1,6),5:F(0),10:F(0),9:F(0),6:F(0)}}
