#!/usr/bin/env python3
"""Exact checks of displayed statements in the paper. Standard library only; Fractions and integers throughout.
usage: python3 -I check_v3.py"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
def ok(name, cond):
    assert cond, "FAILED " + name
    print("ok  ", name)

# 1. Table of parameters, and the posterior weights of the conditional sampler
def close(C, zeta, eta):
    assert 0 <= eta <= 1
    th = C/(C+4*(2*zeta-1+eta)); z = F(1,2)+th*(zeta-F(1,2)); g = (1-th)*C/16; b = (1-z)/4; a = z/4; o = F(1,2)-3*a; rho = 2-z
    assert F(1,2) < z <= F(4,7) and b >= g > 0 and a <= 2*o and a+o == 2*b and o/2 <= b and (1+o)/2 <= rho/2-F(1,8) and rho == 1+4*b
    return th, z, a, o, b, rho
G, OLD = F(4479,2000), F(222911,100000)
rows = {
 "general": (G, F(8,13), 1-2*F(24,169), "756951/2036951 1105816/2036951 276454/2036951 378227/4073902 931135/8147804 2968086/2036951", F(1457122,10**6)),
 "short": (F(11,5), F(8,13), 1-2*F(24,169), "1859/5059 2744/5059 686/5059 943/10118 2315/20236 7374/5059", F(1457601,10**6)),
 "bipartite": (G, F(2,3), 1-2*F(1,6), "4479/12479 6986/12479 3493/24958 1000/12479 5493/49916 17972/12479", F(1440180,10**6))}
for name, (C, ze, eta, s, dec) in rows.items():
    v = close(C, ze, eta)
    ok(f"parameters, {name}: rho = {v[5]} = {float(v[5]):.9f}", v == tuple(map(F, s.split())) and v[5] < dec)
ok("678/463 with eta = 1 and 5926578/4066973 at C = 8917/4000", close(F(11,5),F(8,13),F(1))[5] == F(678,463) < F(1464363,10**6)
   and close(F(8917,4000),F(8,13),F(121,169))[5] == F(5926578,4066973) < F(1457246,10**6))
ok("Version 1 factors at C = 222911/100000", close(OLD,F(8,13),F(121,169))[5] == F(49387058,33890653) < F(1457248,10**6)
   and close(OLD,F(2,3),F(2,3))[5] == F(2691644,1868733) < F(1440358,10**6))
for name in ("general", "short"):
    th, z, a, o, *_ = close(*rows[name][:3]); U, C_, Y = 1-th, 3*th/13, 10*th/13
    ok(f"posterior sums, {name}", U/8+Y*F(4,5)/4 == a == U/8+C_/2+Y*F(1,5)/4 and U/8+Y*F(1,5)/4 == o)
th, z, a, o, *_ = close(*rows["bipartite"][:3])
ok("posterior sums, bipartite", (1-th)/8+th*F(2,3)/4 == a == (1-th)/8+th/3/2 and (1-th)/8 == o)

# 2. Row inequality and H >= 0 for the allocation in the main text; equal-weight star ratios
# A nonzero polynomial of degree at most n is identified by its values at n+1 points.
a0, b0 = F(91,100), F(1191,500)
def H(x, c0=a0, c1=b0): W = x*(1-x); return W*(1+(1-2*x)*(c0+c1*W))
def slack(A, B): s = A+B; d = 1-s; return 1-A*A-B*B-d*d+d*s*s/(4-s)-H(A)-H(B)
def nu4(s, f):  # fourth difference in nu; for c4 nu^4 + c2 nu^2 + c0 it equals 24 c4
    return sum((-1)**i*c*f((s+i-2)/2,(s-i+2)/2) for i, c in enumerate((1,4,6,4,1)))/24
grid = [F(i,40) for i in range(1,40)]
ok("H >= 0", all((1-2*t)*(a0+b0*t-b0*t*t) == a0+(b0-2*a0)*t-2*b0*t*t-b0*t*t*(1-2*t) for t in grid)
   and (b0-2*a0)**2 == F(78961,250000) < F(10719,6250) == 8*b0*(1-a0))
ok("row: fourth coefficient in nu, even and quartic", all(nu4(s, slack) == -F(5,8)*b0*(1-s) for s in grid)
   and all(slack((s+v)/2,(s-v)/2) == slack((s-v)/2,(s+v)/2) for s in grid for v in grid[::7]))
ok("row at nu = 0", all(slack(x,x) == 2*x*(1-2*x)*(1-x)*(1/((1-x)*(1-x/2))-a0-b0*x*(1-x)) for x in grid if x != F(1,2))
   and all(1/((1-x)*(1-x/2))-(1+F(3,2)*x+F(7,4)*x*x) == x**3*(15-7*x)/(4*(2-x)*(1-x)) for x in grid)
   and (b0-F(3,2))**2 < 4*(1-a0)*(b0+F(7,4)))
ok("row at nu = s", all(slack(s,F(0)) == s*(1-s)*(1/(1-s/4)-(1-2*s)*(a0+b0*s*(1-s))) for s in grid)
   and all((1-s)*(1-s/2)-(1-2*s)*(1-s/4) == F(3,4)*s for s in grid))
ok("pair terms", all(2*F(3,10)-4*(1-(1-x)/4)*F(9,100) == (33-9*x)/100 and (1-x)**2*x/(3+x) == x*(1-x)**2/(4*(1-(1-x)/4)) for x in grid))
def star(c0, c1, f): x = F(1,3); b = x*(1-x*x)-2*x**3; return (4*H(x,c0,c1)+12*f(x)*b*b)/(2-4*x)
ok("star ratio at equal weights", star(a0, b0, lambda x: (33-9*x)/100) == F(7559,3375) > G and F(7559,3375)-G < F(21,10**5)
   and star(F(49,50), F(9,5), lambda x: (1+(1-x)/4+(1-x)**2/16)/4) == F(8959,4050) > F(11,5))

def slack2(A, B): d = 1-A-B; k = (F(49,50), F(9,5)); return 1-A*A-B*B-d*d+d*(1-d)**2/4-H(A,*k)-H(B,*k)
def ends2(y): s = y/(1+y); d = 1-s; return [slack2(*p)/d/s*(1+y)**3 for p in ((s/2,s/2),(s,F(0)))]
ok("row for C = 11/5: end point cubics", all(ends2(F(y)) == [F(107*y**3+128*y*y-20*y+4,200), F(223*y**3+628*y*y+47*y+2,100)] for y in range(1,9)) and 20**2 < 4*128*4)
ok("row for C = 11/5: leading coefficient -9/8, and H >= 0", all(nu4(F(k,10), slack2) == -F(9,8)*(1-F(k,10)) for k in range(1,9))
   and all(50*(1+(1-2*F(y,1+y))*(F(49,50)+F(9,5)*F(y,(1+y)**2)))*(1+y)**3 == y**3+11*y*y+289*y+99 for y in range(9)))

# 3. Cycle words: the chain with 24 states
rowsj = [[0,0,0,0,856,7962,1182,0],[0,0,2448,2124,984,3630,634,180],[0,0,0,5354,2668,1235,0,743]]
st = [(i,j,b) for i in range(5) for j in range(min(3,5-i)) for b in (0,1)]; ix = {s:k for k,s in enumerate(st)}
P = [[0]*24 for _ in st]
for (i,j,b), k in ix.items():
    if i: P[k][ix[(i-1,j,b^(i>1))]] += 10**4
    else:
        for t, p in enumerate(rowsj[j]):
            l, h_ = t//2+1, t%2
            if p: P[k][ix[(l,min(2,4-l),b^h_)]] += p
out = [0 if i == 0 else (-1)**b for i,j,b in st]
nz = [[(m,v) for m,v in enumerate(r) if v] for r in P]
pw = [[[int(a == b) for b in range(24)] for a in range(24)]]
for _ in range(219):
    Q = pw[-1]; pw.append([[sum(v*Q[m][c] for m,v in nz[r]) for c in range(24)] for r in range(24)])
tr = lambda n: sum(pw[n][a][a] for a in range(24))
prs = [(a,b,abs(out[a]-out[b])) for a in range(24) for b in range(24) if out[a] != out[b]]
ok("chain: 24 states, stochastic, no closed walk of length 5, positive trace for 55 <= n < 220",
   len(st) == 24 and all(sum(r) == 10**4 for r in P) and tr(5) == 0 and all(tr(n) > 0 for n in range(55,220)))
ok("chain: 12/13 at all required (n,d), 55 <= n < 220", all(13*sum(c*pw[d][a][b]*pw[n-d][b][a] for a,b,c in prs) >= 12*tr(n)
   for n in range(55,220) for d in range(2,n//2+1) if d != 3))
lo = [min(r[c] for r in pw[110]) for c in range(24)]; hi = [max(r[c] for r in pw[110]) for c in range(24)]
ok("chain: 108 tail bounds, positive column minima", min(lo) > 0
   and all(13*sum(c*pw[d][a][b]*lo[a] for a,b,c in prs) >= 12*sum(hi)*10**(4*d) for d in range(2,110) if d != 3)
   and 13*sum(c*lo[a]*lo[b] for a,b,c in prs) >= 12*sum(hi)*10**440)
w13 = [((-1,0,-1,1,-1,0,1,-1,1,0,1,-1,1),1), ((-1,0,-1,1,0,-1,1,-1,0,1,-1,0,1),2)]
v = {d: F(sum(m*sum(abs(w[i]-w[(i+d)%13]) for i in range(13)) for w,m in w13), 39) for d in range(2,7) if d != 3}
ok("words of length 13 reach exactly 12/13", min(v.values()) == F(12,13) and all(abs(w[i]+w[(i+1)%13]) <= 1 for w,_ in w13 for i in range(13)))

def words(n):
    lev = [(a,) for a in (-1,0,1)]
    for _ in range(n-1): lev = [w+(a,) for w in lev for a in (-1,0,1) if abs(w[-1]+a) <= 1]
    return [w for w in lev if abs(w[-1]+w[0]) <= 1]
D = lambda w, d: sum(abs(w[i]-w[(i+d)%len(w)]) for i in range(len(w)))
W13 = words(13)
ok("length 13: 94641 admissible words, max(D2+D5+2 D6) = 48", len(W13) == 94641 and max(D(w,2)+D(w,5)+2*D(w,6) for w in W13) == 48 and F(48,4*13) == F(12,13))

# 4. The 8-vertex obstruction
E8 = [e for e in combinations(range(8),2) if (e[0] < 4 <= e[1]) and e not in ((0,7),(3,4))]+[(0,3),(4,7)]
cut = lambda E, S: sum((a in S) != (b in S) for a,b in E)
ok("H_8 is an atom", all(sum(v in e for e in E8) == 4 for v in range(8)) and all(cut(E8,set(S)) >= 6 for k in range(2,5) for S in combinations(range(8),k)))
def cycles(E):
    left = set(E); res = []
    while left:
        a, b = e = left.pop(); c = [e]; s, x = a, b
        while x != s:
            f = next(g for g in left if x in g); left.remove(f); c.append(f); x = f[0]+f[1]-x
        res.append(c)
    return res
def two_factors(E, n):
    def rec(i, deg, cur):
        if i == len(E):
            if all(d == 2 for d in deg): yield tuple(cur)
            return
        a, b = E[i]
        if deg[a] < 2 and deg[b] < 2:
            deg[a] += 1; deg[b] += 1; cur.append(E[i]); yield from rec(i+1, deg, cur); cur.pop(); deg[a] -= 1; deg[b] -= 1
        rest = E[i+1:]
        if all(deg[u]+sum(u in f for f in rest) >= 2 for u in (a,b)): yield from rec(i+1, deg, cur)
    yield from rec(0, [0]*n, [])
tot = good = 0
for R in two_factors(E8, 8):
    if E8[0] not in R: continue
    B = [e for e in E8 if e not in R]; cs = cycles(R)+cycles(B); tot += 1
    assert ((0,3) in R) == ((4,7) in R)
    link = [[k for k,c in enumerate(cs) if any(v in e for e in c)] for v in range(8)]
    m = len(cs); conn3 = any(0 < sum(1 for x in link if len({(s>>k)&1 for k in x}) == 2) <= 3 for s in range(1,2**(m-1)))
    if not conn3: good += 1; assert any((0,3) in c and (4,7) in c for c in cs) and all(len(c) in (4,8) for c in cs)
ok(f"H_8: {tot} factorizations, {good} without a 3-edge cut, special pair as claimed", (tot,good) == (25,17))

# 5. Star prescriptions, prism values, epsilon range, census totals
ok("star ratio 2-2/k and range of epsilon", all((F(2*(k-1),k) > F(4,3)) == (k > 3) and 2*(k-1) == F(4,3)*k*(1+(1-F(3,k))/2) for k in range(3,30,2)))
atoms = [23,49,227,1354,9722,81305,755643,7635677]; cases = [1337]+[7*n*a for n,a in zip(range(10,17),atoms[1:])]
ok("census totals", sum(atoms) == 8484000 and sum(cases) == 943526913 and sum(cases)-98 == 943526815)
ok("prism: both marginals equal (L+3)/(3(L+2))", all((2+F(2,L+2))/6 == F(1,3)+(1-F(2,L+2))/(3*L) == F(L+3,3*(L+2)) for L in range(1,50)))

# 6. Excess maxima in the appendix on kappa (B = 20, short cycles have length 3 to 9), and chains
R_ = [None]+list(range(3,10)); low = {(0,1):11,(0,2):11,(0,3):10,(1,2):10,(1,3):9,(2,3):11}
f4 = (lambda j: F(1,j), lambda j: F(1,2*j), lambda j: F(1,j)-F(1,20), lambda j: F(1,2*j)-F(1,20))
best = max(sum((f(j) for f, j in zip(f4,v) if j), F(0)) for v in ((a,b,c,d) for a in R_ for b in R_ for c in R_ for d in R_)
           if all(v[i] is None or v[j] is None or v[i]+v[j] >= m for (i,j), m in low.items()))
ok("excess maximum for four slots: 827/1680 < 0.6", best == F(827,1680) < F(3,5) and F(1,9)+F(1,18) < best)
side = max(sum((F(1,x) for x in v), F(0))+sum((F(1,2*x) for x in w), F(0))
           for a in range(3) for t in range(4-a) if 2*a+t <= 4 for v in combinations_with_replacement(range(3,10), a) for w in combinations_with_replacement(range(3,10), t)
           if all(x+y >= 12 for x, y in combinations(v,2)) and all(x+y >= 11 for x in v for y in w) and all(x+y >= 10 for x, y in combinations(w,2)))
ok("excess maximum for the side demands: 11/24 < 0.6", side == F(11,24))
ok("80 codes", len(list(combinations(range(6),3)))+6*len(list(combinations(range(5),3))) == 80)
ok("two trees of depth five", 2*sum(3**i for i in range(6)) == 728)

print("ALL PASSED")
