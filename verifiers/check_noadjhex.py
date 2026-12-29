"""Exact constants in the proof of the theorem on atoms with no two hexagons sharing an edge.

Facts used for a general bound B, from |delta(S)| = 2|S|+2-2cyc(S), kappa >= B, n >= B+2:
  smallsets: connected S with cyc >= q has |S| >= B/2 - 1 + q
  F1: two short cycles sharing an edge: j+j' >= B/2+3; sharing exactly one vertex: >= B/2+2
  F2: disjoint, joined by i edges: j+j' >= B/2+i ; F3: j+j' >= B/2+1
  F4 (slot pairs, T): (cr,tr) B/2+1, (cr,cu) B/2+1, (cr,tu) B/2, (tr,cu) B/2, (tr,tu) B/2-1, (cu,tu) B/2+1
  one cycle touching both r and u: j >= B/2-1 = L.
"""
from fractions import Fraction as F
from itertools import product

def consts(eps, B):
    a = (1 - eps) / 4
    Lam = (1 + 2 * a) / 3
    pbar = (1 - 2 * a) / 3
    sig = a / 3 - 2 * Lam / B
    return a, Lam, pbar, sig

def g(j, B): return F(1, 2 * j) - F(1, B)

def exc_T(slot, j, B):
    return {'cr': F(1, j), 'tr': F(1, 2 * j), 'cu': F(1, j) - F(1, B), 'tu': F(1, 2 * j) - F(1, B)}[slot]

def root_excess_T(B, lengths):
    h = B // 2
    need = {('cr', 'tr'): h + 1, ('cr', 'cu'): h + 1, ('cr', 'tu'): h, ('tr', 'cu'): h, ('tr', 'tu'): h - 1, ('cu', 'tu'): h + 1}
    slots = ['cr', 'tr', 'cu', 'tu']
    best = F(0); arg = None
    L = h - 1
    opts = [None] + list(lengths)
    for choice in product(opts, repeat=4):
        ok = all(choice[slots.index(s)] is None or choice[slots.index(t)] is None or choice[slots.index(s)] + choice[slots.index(t)] >= need[s, t] for (s, t) in need)
        if not ok: continue
        v = sum(exc_T(s, j, B) for s, j in zip(slots, choice) if j is not None)
        if v > best: best, arg = v, choice
    # a single cycle touching both r and u (length exactly L) replaces tr and tu
    if L in lengths:
        for cr, cu in product(opts, repeat=2):
            if cr is not None and cr + L < h + 1: continue
            if cu is not None and cu + L < h: continue
            if cr is not None and cu is not None and cr + cu < h + 1: continue
            v = F(1, 2 * L) + F(1, 2 * L) - F(1, B) + (exc_T('cr', cr, B) if cr else 0) + (exc_T('cu', cu, B) if cu else 0)
            if v > best: best, arg = v, ('both', cr, cu)
    return best, arg

def root_excess_S(B, lengths):
    h = B // 2
    best = F(0); arg = None
    opts = list(lengths)
    # ports: root state is F or a pair (never empty), so at most 2 ports are in Y -> #touch <= 2;
    # each containing cycle uses 2 X-ports -> 2*#contain + #touch <= 4
    for nc in range(3):
        for nt in range(min(2, 4 - 2 * nc) + 1):
            if nc + nt == 0: continue
            for cs in product(opts, repeat=nc):
                for ts in product(opts, repeat=nt):
                    ok = True
                    for x in range(nc):
                        for y in range(x + 1, nc): ok &= cs[x] + cs[y] >= h + 2
                        for t in ts: ok &= cs[x] + t >= h + 1
                    for x in range(nt):
                        for y in range(x + 1, nt): ok &= ts[x] + ts[y] >= h
                    if not ok: continue
                    v = sum(F(1, c) for c in cs) + sum(F(1, 2 * t) for t in ts)
                    if v > best: best, arg = v, (cs, ts)
    return best, arg

def cyc_by_cyc(B, lengths, z=1):
    """lem:outcome beta=1, no two short components joined: per-cycle inequalities."""
    bad = []
    for j in lengths:
        checks = [(2 * j - 1, B * F(1, 2 * j)), (2 * j - 2, B * g(j, B)), (2 * j - 2, F(B, j)), (2 * j - 3, F(B, j) - 1)]
        if j == B // 2 - 1: checks.append((2 * j - 3, B * (F(1, 2 * j) + g(j, B))))
        for lhs, rhs in checks:
            if lhs < rhs: bad.append((j, lhs, rhs))
    return bad

out = []
def rep(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)

# ---------- Part (a): bipartite, kappa>=16, B=16, L=7, path repair eps = 1/(ell-1)
B = 16
for dem, ell in (('T', 13), ('S', 14)):
    eps = F(1, ell - 1); a, Lam, pbar, sig = consts(eps, B)
    H4 = pbar * g(4, B); H6 = pbar * g(6, B)
    pairs = {(l, lp): (Hl + Hlp) / sig for (l, Hl) in ((4, H4), (6, H6)) for (lp, Hlp) in ((4, H4), (6, H6)) if l + lp >= B // 2 + 1}
    rex = root_excess_T(B, [4, 6]) if dem == 'T' else root_excess_S(B, [4, 6])
    slack = 1 - F(6 if dem == 'T' else 4, B)
    rep('(a)', dem, 'ell', ell, 'eps', eps, 'a', a, 'Lam', Lam, 'pbar', pbar, 'sigma', sig, 'H4/s', H4 / sig, 'H6/s', H6 / sig,
        'pairs', {k: str(v) for k, v in pairs.items()}, 'single max', max(H4, H6) / sig, 'root excess', rex, 'slack', slack, 'cyc-by-cyc bad', cyc_by_cyc(B, [4, 6]))
    assert all(v <= 1 for v in pairs.values()) and rex[0] <= slack and rex[0] <= F(B - 4, B)

# ---------- Part (b): 4-EC, lambda>=12 (girth>=6), kappa>=14, B=14, L=6
B = 14
for dem, ell in (('T', 11), ('S', 12)):
    eps = F(1, ell - 1); a, Lam, pbar, sig = consts(eps, B)
    H6 = pbar * g(6, B)
    rex = root_excess_T(B, [6]) if dem == 'T' else root_excess_S(B, [6])
    slack = 1 - F(6 if dem == 'T' else 4, B)
    rep('(b)', dem, 'ell', ell, 'eps', eps, 'a', a, 'Lam', Lam, 'pbar', pbar, 'sigma', sig, 'g6', g(6, B), '2H6/s', 2 * H6 / sig,
        'root excess', rex, 'slack', slack, 'cyc-by-cyc bad', cyc_by_cyc(B, [6]))
    assert 2 * H6 <= sig and rex[0] <= slack

# ---------- Part (c): general, lambda>=12, kappa>=18, B=18, L=8, Jain eps = 2/ell
B = 18
for dem, ell in (('S', 16), ('T', 15)):
    eps = F(2, ell); a, Lam, pbar, sig = consts(eps, B)
    if dem == 'S':
        H6 = pbar * g(6, B) + (Lam - pbar) * g(7, B)   # second cycle sharing an edge at v: length >= 12-6=6, not 6 (no adj hex) -> 7
    else:
        H6 = pbar * g(6, B) + (Lam - pbar) * g(8, B)   # 6-6 and 6-7 sharing excluded -> 8
    H7 = Lam * g(7, B); H8 = Lam * g(8, B)
    H = {6: H6, 7: H7, 8: H8}
    pairs = {(l, lp): (H[l] + H[lp]) / sig for l in H for lp in H if lp >= l}
    rex = root_excess_T(B, [6, 7, 8]) if dem == 'T' else root_excess_S(B, [6, 7, 8])
    slack = 1 - F(6 if dem == 'T' else 4, B)
    rep('(c)', dem, 'ell', ell, 'eps', eps, 'a', a, 'Lam', Lam, 'pbar', pbar, 'sigma', sig, 'H6', H6, 'H6/s', H6 / sig, 'H7/s', H7 / sig, 'H8/s', H8 / sig,
        'pairs', {k: str(v) for k, v in pairs.items()}, 'root excess', rex, 'slack', slack, 'cyc-by-cyc bad', cyc_by_cyc(B, [6, 7, 8]))
    assert all(v <= 1 for v in pairs.values()) and rex[0] <= slack
    # what if the 6-7 hypothesis were dropped for T?
    if dem == 'T':
        H6x = pbar * g(6, B) + (Lam - pbar) * g(7, B)
        rep('(c) T WITHOUT the C6-C7 hypothesis: 2H6/s =', 2 * H6x / sig)

# ---------- sanity: reproduce app_kappa (B=20) numbers with the same formulas
B = 20
for dem, eps in (('T', F(2, 17)), ('S', F(1, 9))):
    a, Lam, pbar, sig = consts(eps, B)
    p3 = F(1, 12) + eps / 4
    p5 = F(1, 6) + 7 * eps / 48 if dem == 'T' else pbar
    Hs = {3: p3 * g(3, B), 4: pbar * g(4, B) + (Lam - pbar) * g(9, B), 5: p5 * g(5, B) + (Lam - p5) * g(8, B),
          6: pbar * g(6, B) + (Lam - pbar) * g(7, B), 7: Lam * g(7, B), 8: Lam * g(8, B), 9: Lam * g(9, B)}
    rep('B=20', dem, 'sigma', sig, {l: str(v / sig) for l, v in Hs.items()})
    rexT = root_excess_T(B, range(3, 10)) if dem == 'T' else root_excess_S(B, range(3, 10))
    rexT4 = root_excess_T(B, range(4, 10)) if dem == 'T' else None
    rep('B=20', dem, 'root excess (lengths 3..9)', rexT, '(cr,cu>=4 i.e. no special triangle):', rexT4)
for B, lengths in [(16,[4,6]), (14,[6]), (18,[6,7,8])]:
    assert not cyc_by_cyc(B,lengths)
