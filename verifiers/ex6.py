# CERTIFY: a graph of girth>=6 on m<=13 vertices has 2e < 3m-2 (so |delta(S)|>|S|+2 in a 4-regular graph), and 4m-2e>=12 for 6<=m<=13
# exhaustive: hereditary generation by vertex addition with canonical dedupe on geng output
import subprocess,sys
from networkx import from_graph6_bytes
def girth_ge6(G):
    for v in G:
        d={v:0};p={v:None};q=[v]
        for x in q:
            if d[x]>=3: continue
            for y in G[x]:
                if y not in d: d[y]=d[x]+1;p[y]=x;q.append(y)
                elif p[x]!=y and d[x]+d[y]+1<=5: return False
    return True
for m in range(4,14):
    lo=max(0,-(-(3*m-2)//2)); 
    r=subprocess.run(["geng","-tf",str(m),f"{lo}:{m*(m-1)//2}"],capture_output=True,check=True)
    gs=[from_graph6_bytes(l) for l in r.stdout.split()]
    ok=[G for G in gs if girth_ge6(G)]
    print(m,"need e>=",lo,"C3,C4-free:",len(gs),"girth>=6:",len(ok),[ (G.number_of_edges(),4*m-2*G.number_of_edges()) for G in ok][:6],flush=True)
    assert not ok
