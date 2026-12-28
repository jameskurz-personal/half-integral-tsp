#!/usr/bin/env python3
"""P*_O for abelian Cayley atoms: replay of the proof in Section 4.

For every normalised two-generator presentation (m, s, c) of the paper, A = <a, b | ma = 0, sb = ca>, with
n = ms <= NMAX, the script
  * performs the switches prescribed by the text and checks that both colour
    classes are Hamilton cycles (Proposition: Hamilton decompositions);
  * finds the two decompositions required by the criterion for each root law,
    by the rule stated in the text;
  * for n <= NLAW builds the colouring certificates, completes the spare sets by
    matroid partition (Lemma: two spanning structures suffice) and verifies the
    resulting node laws from the definition.
The same is done for the Moebius ladders times K2.  The rule of the text does not
apply for (m, s) = (3, 3); the paper treats these two graphs with a table, which is
checked by verify_nine.py.  Here an independent exhaustive search closes all seven
root laws for them.
Usage: verify_cayley.py [NMAX NLAW] (default 36 18).  Standard library only.
"""
import sys
from fractions import Fraction as Fr
from math import gcd
from tsp43lib import (T_law, Z_law, check_node_law, components, covers_all_markings,
                      is_atom, need, pairings, root_name, stars)
import verify_census_small as census

S, CP, CM = "S", "C+", "C-"
E2 = lambda u, v: frozenset((u, v))


class Group:
    """Elements (i, j) = ib + ja with 0 <= i < s, j mod m and sb = ca."""

    def __init__(self, m, s, c):
        self.m, self.s, self.c, self.n = m, s, c % m, m * s
        self.sp = gcd(m, self.c)
        self.V = [(i, j) for i in range(s) for j in range(m)]
        self.g = {"a": self.red(0, 1), "A": self.red(0, -1), "b": self.red(1, 0), "B": self.red(-1, 0)}

    def red(self, i, j):
        k, i = divmod(i, self.s)
        return i, (j + k * self.c) % self.m

    def add(self, v, w):
        return self.red(v[0] + w[0], v[1] + w[1])

    def neg(self, v):
        return self.red(-v[0], -v[1])

    def simple(self):
        return len(set(self.g.values())) == 4 and (0, 0) not in self.g.values()


def word(G):
    """The switch letters of the proposition (one per band)."""
    s, p, m = G.s, G.sp, G.m
    if s == 1:
        return None
    tail = [p - 3, p - 2] if p > 2 else [1, 0]
    if s % 2 and p == 1:
        u = pow(G.c, -1, m)
        w = [0, 1 if 2 * u < m else -1] * ((s - 1) // 2)
    elif s % 2 and p % 2 == 0:
        w = list(range(p - 1)) + tail * ((s - p + 1) // 2)
        need(len(w) == s, "wrap word")
        return w
    elif (s - p) % 2 == 0:
        w = list(range(p - 1)) + tail * ((s - p) // 2)
    else:
        w = list(range(p)) + [p - 2, p - 1] * ((s - 1 - p) // 2)
    need(len(w) == s - 1, "path word")
    return w


def decomposition(G, switches):
    g = G.g
    F = {E2(v, G.add(v, g["a"])) for v in G.V}
    K = {E2(v, G.add(v, g["b"])) for v in G.V}
    for x in switches:
        xa, xb = G.add(x, g["a"]), G.add(x, g["b"])
        y = G.add(xa, g["b"])
        P, Q = {E2(x, xa), E2(xb, y)}, {E2(x, xb), E2(xa, y)}
        need(len({x, xa, xb, y}) == 4 and P <= F and Q <= K, "switch not available")
        F, K = (F - P) | Q, (K - Q) | P
    need(len(cycle(F, G.V[0])) == G.n == len(cycle(K, G.V[0])), "not Hamilton cycles")
    return F, K


def cycle(F, start):
    nb = {}
    for e in F:
        u, v = e
        nb.setdefault(u, []).append(v)
        nb.setdefault(v, []).append(u)
    seq, prev, cur = [start], None, start
    while True:
        nxt = nb[cur][0] if nb[cur][0] != prev else nb[cur][1]
        if nxt == start:
            return seq
        seq.append(nxt)
        prev, cur = cur, nxt


def types(G, F):
    out = {}
    for v in G.V:
        s = {x for x in "aAbB" if E2(v, G.add(v, G.g[x])) in F}
        out[v] = S if s in ({"a", "A"}, {"b", "B"}) else CP if s in ({"a", "b"}, {"A", "B"}) else CM
    return out


def jobs(G):
    """The laws needed at the root, as (F, K, y, kind, letter, displacement of v0)."""
    w = word(G)
    if w is None:
        Ds = [decomposition(G, [(0, 0)]), decomposition(G, [])]
    else:
        Ds = [decomposition(G, [(i, j % G.m) for i, j in enumerate(w)])]
    Ts, out = [types(G, F) for F, _ in Ds], []
    F, K, ty = Ds[0] + (Ts[0],)
    if G.n % 2 == 0:
        out = [(F, K, (0, 0), "T", x, None) for x in "aAbB"]
        for p in (CP, CM):
            wit = {}
            for y in G.V:
                if ty[y] == p:
                    wit.setdefault(ty[G.add(y, G.g["a"])], y)
            need(len(wit) >= 2, "two pairings at r + a")
            out += [(F, K, y, "Z", None, G.g["a"]) for y in list(wit.values())[:2]]
        return out
    for p in (CP, CM):
        out.append((F, K, next(y for y in G.V if ty[y] == p), "Z", None, None))
    for x in "aAbB":
        l, wit = G.g[x], {}
        for (F1, K1), t1 in zip(Ds, Ts):
            for y in G.V:
                q = G.add(y, l)
                for ok, v0 in ((t1[q] == S, G.add(q, l)), (t1[y] == S, G.add(y, G.neg(l)))):
                    if ok:                                  # the cycle runs straight on
                        u = G.add(v0, G.neg(y))
                        wit.setdefault(u, {}).setdefault(t1[v0], (F1, K1, y))
        u = next((u for u in wit if len(wit[u]) >= 2), None)
        if u is None:
            return None
        out += [(F1, K1, y, "T", x, u) for F1, K1, y in list(wit[u].values())[:2]]
    return out


def colouring(n, F, K, r, kind, t, v0):
    """Theorem (Hamilton-decomposable graphs), cases (a)-(d); colour 4 is spare."""
    if kind == "T" and t not in F:
        F, K = K, F
    if kind == "Z" and v0 is not None and cycle(F, r).index(v0) % 2 == 0:
        F, K = K, F
    col = {}
    for X, (p, q) in ((F, (3, 4)), (K, (1, 2))):
        w = cycle(X, v0 if kind == "T" and v0 is not None else r)
        es = [E2(w[i], w[(i + 1) % n]) for i in range(n)]
        if kind == "Z" and v0 is not None:                  # (d)
            d = w.index(v0)
            for i in range(n):
                k = i if i < d else n - 1 - i
                col[es[i]] = p if k % 2 == 0 else q
        else:                                               # (a), (b), (c)
            shift = es.index(t) + 1 if kind == "T" and v0 is None and X is F else 0
            for i in range(n):
                col[es[(i + shift) % n]] = p if i % 2 == 0 else q
    if kind == "T":
        need(col[t] == 4, "port t must be spare")
    return col


def spare_sets(V, r, E, col):
    """Disjoint D_13, D_23 by matroid partition (augmenting paths)."""
    W = [v for v in V if v != r]
    base = [components(W, [e for e in E if r not in e and col[frozenset(e)] in (i, 3)]) for i in (1, 2)]
    N, B = [e for e in E if r not in e and col[frozenset(e)] == 4], [[], []]

    def indep(j, X):
        edges = [(base[j][u], base[j][v]) for u, v in X]
        nodes = set(base[j].values())
        return len(set(components(nodes, edges).values())) == len(nodes) - len(edges)
    for e in N:
        pre, queue, end = {e: None}, [e], None
        for x in queue:
            for j in (0, 1):
                if x in B[j]:
                    continue
                if indep(j, B[j] + [x]):
                    end = (x, j)
                    break
                for y in B[j]:
                    if y not in pre and indep(j, [z for z in B[j] if z != y] + [x]):
                        pre[y] = x
                        queue.append(y)
            if end:
                break
        if end:
            x, j = end
            while x is not None:
                src = next((k for k in (0, 1) if x in B[k]), None)
                if src is not None:
                    B[src].remove(x)
                B[j].append(x)
                x, j = pre[x], src
    need(all(len(B[j]) == len(set(base[j].values())) - 1 for j in (0, 1)), "matroid partition")
    return B


def verify_law(V, F, K, r, kind, t, v0):
    """Build the law and check it from the definition; returns accepted markings."""
    n, idx = len(V), {v: i for i, v in enumerate(V)}
    col = colouring(n, F, K, r, kind, t, v0)
    E = sorted(tuple(sorted(e)) for e in col)
    c = [col[frozenset(e)] for e in E]
    D = [[E.index(e) for e in B] for B in spare_sets(V, r, E, col)]
    G = [(idx[u], idx[v]) for u, v in E]
    inner = [i for i, e in enumerate(E) if r not in e]
    law = [(Fr(1, 3), [i for i in inner if c[i] in p], d)
           for p, d in (((1, 2), []), ((1, 3), D[0]), ((2, 3), D[1]))]
    root, acc = check_node_law(n, G, idx[r], law)
    st = stars(n, G)[idx[r]]
    if kind == "T":
        want = T_law(st, E.index(tuple(sorted(t))))
    else:
        X = frozenset(i for i in st if frozenset(E[i]) in F)
        want = Z_law((X, frozenset(st) - X))
    need(root == want, "root law")
    return root_name(st, root), {v: s for v, s in acc.items()}, (idx[v0] if v0 else None)


def shifted(G, X, d):
    return {frozenset(G.add(v, d) for v in e) for e in X}


def moebius_times_k2(h, full):
    """M_{2h} x K2, h >= 3, connection set {a, -a, b = ha, b'}."""
    m = 2 * h
    V = [(e, j) for e in (0, 1) for j in range(m)]
    add = lambda v, w: ((v[0] + w[0]) % 2, (v[1] + w[1]) % m)
    g = {"a": (0, 1), "A": (0, m - 1), "b": (0, h), "c": (1, 0)}
    F = {E2(v, add(v, g["a"])) for v in V}
    K = {E2(v, add(v, g[x])) for v in V for x in "bc"}
    layer = lambda j: [(0, j), (0, j + h), (1, j + h), (1, j)]
    w = [0, 1] if h % 2 else [0, 1, 2]
    while len(w) < h - 1:
        w += [(w[-1] + 1) % 4, w[-1]]
    for j, s in enumerate(w):
        P = layer(j)
        Q = [add(v, g["a"]) for v in P]
        x, y = s, (s + 1) % 4
        X, Y = {E2(P[x], Q[x]), E2(P[y], Q[y])}, {E2(P[x], P[y]), E2(Q[x], Q[y])}
        need(X <= F and Y <= K, "switch not available")
        F, K = (F - X) | Y, (K - Y) | X
    need(len(cycle(F, V[0])) == 4 * h == len(cycle(K, V[0])), "not Hamilton cycles")
    ty = {}
    for v in V:
        s = frozenset(x for x in g if E2(v, add(v, g[x])) in F)
        ty[v] = frozenset((s, frozenset(g) - s))
    wit = []
    for p in sorted(set(ty.values()), key=lambda q: sorted(map(sorted, q))):
        for x in "bc":
            d = {}
            for y in V:
                if ty[y] == p:
                    d.setdefault(ty[add(y, g[x])], y)
            if len(d) > 1:
                wit.append((x, list(d.values())[:2]))
                break
    need(len(wit) >= 2, "two root pairings")
    cnt = 0
    if full:
        accs = {}
        for x in g:
            q, acc, _ = verify_law(V, F, K, V[0], "T", E2(V[0], g[x]), None)
            accs.setdefault(q, []).append(acc)
            cnt += 1
        for x, ys in wit[:2]:
            for y in ys:
                d = (y[0], -y[1] % m)
                sh = lambda X: {frozenset(add(v, d) for v in e) for e in X}
                q, acc, _ = verify_law(V, sh(F), sh(K), V[0], "Z", None, g[x])
                accs.setdefault(q, []).append(acc)
                cnt += 1
        need(len(accs) == 6 and all(covers_all_markings(a) for a in accs.values()), "coverage")
        if 4 * h <= 16:
            ix = {v: i for i, v in enumerate(V)}
            need(is_atom(4 * h, [tuple(ix[v] for v in e) for e in F | K]), "atom")
    return cnt


def main():
    NMAX, NLAW = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (36, 18)
    triples = laws = atoms = 0
    skipped = []
    for n in range(5, NMAX + 1):
        for s in range(1, n // 3 + 1):
            for c in range(n // s if n % s == 0 else 0):
                G = Group(n // s, s, c)
                if G.s < G.sp or not G.simple():
                    continue
                triples += 1
                if n <= 14:
                    ix = {v: i for i, v in enumerate(G.V)}
                    F, K = decomposition(G, [])if G.s == 1 else (
                        {E2(v, G.add(v, G.g["a"])) for v in G.V}, {E2(v, G.add(v, G.g["b"])) for v in G.V})
                    need(is_atom(n, [tuple(ix[v] for v in e) for e in F | K]), "atom")
                    atoms += 1
                J = jobs(G)
                if J is None:
                    skipped.append((G.m, G.s, G.c))
                    continue
                if n > NLAW:
                    continue
                accs = {}
                for F, K, y, kind, x, u in J:
                    d, o = G.neg(y), (0, 0)
                    t = E2(o, G.g[x]) if x else None
                    q, acc, _ = verify_law(G.V, shifted(G, F, d), shifted(G, K, d), o, kind, t, u)
                    accs.setdefault(q, []).append(acc)
                    laws += 1
                need(sum(q[0] == "T" for q in accs) == 4 and sum(q[0] == "Z" for q in accs) == 2, "six laws")
                need(all(covers_all_markings(a) for a in accs.values()), "coverage")
    need(skipped == [(3, 3, 1), (3, 3, 2)], "exceptions to the rule")
    print("two generators: %d presentations with n <= %d, %d handled by the rule of the text, %d are C_9(1,3) (see below)"
          % (triples, NMAX, triples - len(skipped), len(skipped)))
    print("                %d node laws checked in full for n <= %d; %d graphs with n <= 14 are atoms" % (laws, NLAW, atoms))
    C9 = sorted({tuple(sorted((i, (i + d) % 9))) for i in range(9) for d in (1, 3)})
    C33 = sorted({tuple(sorted((3 * i + j, x))) for i in range(3) for j in range(3)
                  for x in (3 * ((i + 1) % 3) + j, 3 * i + (j + 1) % 3)})
    for name, E in (("C_9(1,3)      ", C9), ("C_3 x C_3     ", C33)):
        st = stars(9, E)
        need(is_atom(9, E), "atom")
        k = [census.solve(9, E, st, 0, q) for q in [("Z", i) for i in range(3)] + [("T", t) for t in st[0]]]
        print("%s: all seven root laws by exhaustive search (%d laws)" % (name, sum(x for x, _ in k)))
    tot = sum(moebius_times_k2(h, h <= 6) for h in range(3, 41))
    print("Moebius x K2  : h = 3..40 Hamilton decompositions and witnesses; %d laws in full for h <= 6" % tot)
    print("RESULT: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
