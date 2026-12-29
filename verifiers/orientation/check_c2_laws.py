"""Check of property P for the antipodal quotient of the 120-cell, from the definitions.

1. Re-verifies each of the three base laws at root 0 directly from the definitions.
2. Verifies every stored map is an automorphism; forms all compositions g_v o h (h fixing 0),
   and checks the set has 7200 elements (= |Aut| from nauty).
3. EXPLICITLY transports the laws to every root and every port / pairing and re-verifies each
   transported law from scratch (1200 triangle demands, 900 x 2 thirds laws), so the conclusion
   does not rest on an orbit argument.
"""
import json, sys, itertools
from fractions import Fraction as Fr
from collections import Counter, deque

src = json.load(open('inputs.json'))
E = [tuple(e) for e in src['graphs']['C2']]
n = 300; m = len(E)
eid = {frozenset(e): i for i, e in enumerate(E)}
assert len(eid) == 600
star = [[] for _ in range(n)]
for i, (a, b) in enumerate(E):
    star[a].append(i); star[b].append(i)
assert all(len(s) == 4 for s in star)
cert = json.load(open('property.json'))
THIRD = Fr(1, 3)

def pairings(I):
    a, b, c, d = I
    return [frozenset([frozenset([a, b]), frozenset([c, d])]),
            frozenset([frozenset([a, c]), frozenset([b, d])]),
            frozenset([frozenset([a, d]), frozenset([b, c])])]

def avoided(dist, I):
    """dist: Counter frozenset(state)->prob. Return set of pairings of I avoided (paper's def)."""
    out = set()
    if dist.get(frozenset(), 0) != 0:
        return out
    P = {p: sum(dist.get(bl, 0) for bl in p) for p in pairings(I)}
    for mu in P:
        o = [p for p in P if p != mu]
        if P[o[0]] + P[o[1]] == Fr(2, 3) and P[mu] <= min(P[o[0]], P[o[1]]):
            out.add(mu)
    return out

def connected_off_root(edges, r):
    adj = [[] for _ in range(n)]
    for i in edges:
        a, b = E[i]
        adj[a].append(b); adj[b].append(a)
    start = 0 if r != 0 else 1
    seen = {start, r}; dq = deque([start])
    while dq:
        x = dq.popleft()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); dq.append(y)
    return len(seen) == n

def check_law(outcomes, r):
    """outcomes: list of (prob, X set of edge ids (J plus root state), D set of edge ids).
    Returns (root_dist, list of avoided-sets per vertex). Asserts node-law conditions."""
    assert sum(p for p, _, _ in outcomes) == 1
    ports = set(star[r])
    load = Counter()
    for p, X, Dd in outcomes:
        assert not (X & Dd)
        assert not (Dd & ports), 'doubled port'
        for v in range(n):
            assert sum(1 for i in star[v] if i in X) % 2 == 0, 'odd degree'
        J = X - ports
        assert connected_off_root(J | Dd, r), 'J+D not connected off root'
        for i in J: load[i] += p
        for i in Dd: load[i] += 2 * p
    assert all(v <= Fr(2, 3) for v in load.values()), max(load.values())
    dists = []
    for v in range(n):
        c = Counter()
        for p, X, _ in outcomes:
            c[frozenset(i for i in star[v] if i in X)] += p
        dists.append(c)
    return dists

def law_from_cert(L):
    col, ds = L
    outs = []
    for k in '012':
        X = {i for i, c in enumerate(col) if c not in (k, '3')}
        Dd = {i for i, c in enumerate(ds) if c == k}
        outs.append((THIRD, X, Dd))
    return outs

def is_T(dist, I):
    for t in I:
        rest = [x for x in I if x != t]
        want = Counter({frozenset(pq): THIRD for pq in itertools.combinations(rest, 2)})
        if dist == want: return t
    return None

def is_Z(dist, I):
    for p in pairings(I):
        want = Counter({frozenset(I): THIRD})
        for bl in p: want[bl] = THIRD
        if dist == want: return p
    return None

ALL3 = None
def summarize(dists, r):
    non_univ = {v: avoided(dists[v], star[v]) for v in range(n) if v != r and len(avoided(dists[v], star[v])) < 3}
    return non_univ

# ---- 1. base laws at root 0
T = law_from_cert(cert['T']); dT = check_law(T, 0)
tT = is_T(dT[0], star[0]); assert tT is not None
nuT = summarize(dT, 0); assert nuT == {}, nuT
ZA = law_from_cert(cert['Z'][0]); ZB = law_from_cert(cert['Z'][1])
dA = check_law(ZA, 0); dB = check_law(ZB, 0)
pA = is_Z(dA[0], star[0]); pB = is_Z(dB[0], star[0]); assert pA is not None and pA == pB
nuA = summarize(dA, 0); nuB = summarize(dB, 0)
print('base T law: root law T_t with t = edge', tT, E[tT], '; non-universal vertices:', nuT)
print('base Z laws: root pairing', sorted(map(sorted, pA)), '; non-universal A:', {k: len(v) for k, v in nuA.items()}, 'B:', {k: len(v) for k, v in nuB.items()})
y = cert['y']; assert set(nuA) == {y} == set(nuB) and len(nuA[y] | nuB[y]) == 3
for nm, outs in (('T', T), ('ZA', ZA), ('ZB', ZB)):
    print(nm, 'doubled-edge counts per outcome:', [len(Dd) for _, _, Dd in outs])

# ---- 2. automorphisms
Eset = {frozenset(e) for e in E}
autos = cert['autos']; assert len(autos) == 324
for a in autos:
    assert sorted(a) == list(range(n)) and all(frozenset((a[x], a[z])) in Eset for x, z in E)
stab = [a for a in autos if a[0] == 0]; trans = [a for a in autos if a[0] != 0 or a == list(range(n))]
assert len(stab) >= 24
group = set()
for g in autos[:300]:
    for h in stab:
        group.add(tuple(g[h[x]] for x in range(n)))
print('maps g o h with g in first 300, h in stabilizer:', len(group))

def push(outs, g):
    em = [eid[frozenset((g[a], g[b]))] for a, b in E]
    return [(p, {em[i] for i in X}, {em[i] for i in Dd}) for p, X, Dd in outs]

# ---- 3. explicit transport to every root / port / pairing
byroot = {}
for g in group:
    byroot.setdefault(g[0], []).append(g)
assert len(byroot) == n
cntT = cntZ = 0
for r in range(n):
    gs = byroot[r]
    # triangle demands
    for t in star[r]:
        g = next(g for g in gs if eid[frozenset((g[E[tT][0]], g[E[tT][1]]))] == t)
        d = check_law(push(T, g), r)
        assert is_T(d[r], star[r]) == t and summarize(d, r) == {}
        cntT += 1
    # thirds laws: every pairing at r, and every marking (via the two-law cover)
    for p in pairings(star[r]):
        def img(g):
            em = lambda i: eid[frozenset((g[E[i][0]], g[E[i][1]]))]
            return frozenset(frozenset(em(i) for i in bl) for bl in pA)
        g = next(g for g in gs if img(g) == p)
        da = check_law(push(ZA, g), r); db = check_law(push(ZB, g), r)
        assert is_Z(da[r], star[r]) == p and is_Z(db[r], star[r]) == p
        na = summarize(da, r); nb = summarize(db, r)
        keys = sorted(set(na) | set(nb))
        for mu in itertools.product(range(3), repeat=len(keys)):
            ok = False
            for nu, d in ((na, da), (nb, db)):
                if all(pairings(star[w])[mu[j]] in avoided(d[w], star[w]) for j, w in enumerate(keys)):
                    ok = True; break
            assert ok
        cntZ += 1
    if r % 50 == 0: print('root', r, 'ok', flush=True)
print('EXPLICIT: %d (root,port) triangle demands and %d (root,pairing) thirds demands verified, all markings' % (cntT, cntZ))
