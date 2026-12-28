"""K5, input V0, children all with M3=pairing 2, M2=pairing 1 (JKW region R), 0/1 interior edges: exact Farkas certificate of infeasibility.
Seek y (free on equalities), z>=0 on '>=' rows, w>=0 on loads with  y.A_eq + z.A_ge - w.L <= 0 for all columns and y.b + z/3 - 2w/3 > 0."""
from jkwlp import *;from scipy.optimize import linprog;import json
E=[(i,j) for i in range(5) for j in range(i+1,5)];R=Rooted(E,0,0);inp=INP['V0']
idx=[i for i in range(len(R.masks)) if inp.get(int(R.pat[i]),0)>0 and R.nc[i]==1]
code={v:(R.S[:,R.inc[v]].astype(int)*np.array([1,2,4,8])).sum(1) for v in R.kids}
rows=[];b=[];ty=[];nm=[]
for p in inp:rows.append([int(R.pat[i]==p) for i in idx]);b.append(inp[p]);ty.append('=');nm.append(f'root pattern {p}')
for v in R.kids:
    for a,c in COMP:rows.append([int(code[v][i]==a)-int(code[v][i]==c) for i in idx]);b.append(F(0));ty.append('=');nm.append(f'balance v{v} {a}/{c}')
    for j,t in((2,'='),(1,'>')):
        rows.append([int(code[v][i] in COMP[j]+(0,15)) for i in idx]);b.append(F(1,3));ty.append(t);nm.append(f'm{j}+s at v{v}')
for e in R.intE:rows.append([-int(R.S[i,e]) for i in idx]);b.append(F(-2,3));ty.append('>');nm.append(f'load {E[e]}')
A=np.array(rows,float);bd=[(-1,1) if t=='=' else (0,1) for t in ty]
r=linprog(-np.array([float(x) for x in b]),A_ub=A.T,b_ub=np.zeros(len(idx)),bounds=bd,method='highs');y=[F(x).limit_denominator(60) for x in r.x]
assert all(sum(y[k]*rows[k][c] for k in range(len(y)))<=0 for c in range(len(idx)));val=sum(a*c for a,c in zip(y,b));assert val>0
assert all(y[k]>=0 for k in range(len(y)) if ty[k]=='>')
print('columns',len(idx),'EXACT Farkas value',val,'> 0');print({nm[k]:str(y[k]) for k in range(len(y)) if y[k]})
