#!/usr/bin/env python3
"""Checks for the second criterion (Section 6 and Appendix B of the paper).

 E1  Tight Hamiltonian cycles.  Random multigraphs are built by substitution.  The
     hierarchy is recomputed from all 4-edge cuts, the hypotheses of the theorem are
     decided from scratch, and a Hamiltonian cycle that meets every 4-edge cut twice
     is found by blind search.  The vector y = 2/3 - C/3 is tested on every cut.
 E2  Pair-Hamiltonian atoms: all 23 atoms with at most nine vertices except one, whose
     root-deleted graph is bipartite; and the rhombicuboctahedron, which is an atom,
     4-connected, not a line graph and not a Cayley graph of an abelian group.
 E3  The reduction at beta = 1/4, 1/5, 1/8 on random hierarchies of K_5, octahedra and
     doubled cycles.  Node laws are found by exact linear programming, composed as in
     the proof, and both conditions of the interpolation theorem are checked for every
     edge and every cut.
 E4  The laws at beta = 1/4 for line graphs, built from Appendix B: exact loads, full
     states, and all cut conditions by exact minimum cuts.  The truncated Petersen
     graph is included; its line graph has 45 vertices and no Hamiltonian cycle.
 E5  The two limit propositions: the count for two triangles joined by three doubled
     paths, and K_5 with two conflicting marks.
Samples support the proofs, they do not replace them.  Standard library only.
"""
import io
import random
from concurrent.futures import ProcessPoolExecutor
from contextlib import redirect_stdout
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product
from math import gcd
from tsp43lib import (components, graph6, is_atom, is_connected, need, pairings, simplex_feasible, stars)
from verify_census_small import quartic_graphs
from verify_fractional_laws import isomorphism
from verify_line_graphs import CUBIC, Cubic, two_trees

fs = frozenset
K5 = (5, list(combinations(range(5), 2)))
OCT = (6, [e for e in combinations(range(6), 2) if sum(e) != 5])
CYC = {k: (k, [(i, (i + 1) % k) for i in range(k) for _ in (0, 1)]) for k in (3, 4)}


def cut_sizes(n, E):
    """|delta(S)| for every S as a list indexed by bit masks."""
    adj = [[0] * n for _ in range(n)]
    for u, v in E:
        adj[u][v] += 1
        adj[v][u] += 1
    d = [0] * (1 << n)
    for S in range(1, 1 << n):
        low = (S & -S).bit_length() - 1
        R, k = S & (S - 1), 4
        for w in range(low + 1, n):
            if R >> w & 1:
                k -= 2 * adj[low][w]
        d[S] = d[R] + k
    return d


def hamiltonian(n, E, use=(), allow=None, start=0):
    """Hamiltonian cycles as edge sets (generator); `use` are edges at `start`;
    allow(v, e, f) may forbid a pair of edges at v."""
    st = stars(n, E)

    def go(path, seen, es):
        v = path[-1]
        for e in st[v]:
            w = E[e][0] + E[e][1] - v
            if es and allow and not allow(v, es[-1], e):
                continue
            if w == start and len(path) == n and e != es[0]:
                if all(x in (es[0], e) for x in use) and (not allow or allow(start, es[0], e)):
                    yield fs(es + [e])
            elif w not in seen:
                yield from go(path + [w], seen | {w}, es + [e])
    first = [use[0]] if use else st[start]
    for e in first:
        w = E[e][0] + E[e][1] - start
        yield from go([start, w], {start, w}, [e])


# ------------------------------------------------------------ hierarchies
def substitute(G, v, H, ext, perm):
    """Replace the vertex v of G by H - ext; the i-th edge at v goes to the
    perm[i]-th edge at ext."""
    (n, E), (m, F) = G, H
    a = {u: i for i, u in enumerate(u for u in range(n) if u != v)}
    b = {u: n - 1 + i for i, u in enumerate(u for u in range(m) if u != ext)}
    out = [(a[p], a[q]) for p, q in E if v not in (p, q)] + [(b[p], b[q]) for p, q in F if ext not in (p, q)]
    g = [a[p + q - v] for p, q in E if v in (p, q)]
    h = [b[p + q - ext] for p, q in F if ext in (p, q)]
    return n + m - 2, out + [(g[i], h[perm[i]]) for i in range(4)]


class Hierarchy:
    """The critical sets of G for the root 0, from the list of all cuts."""

    def __init__(self, n, E):
        self.n, self.E, self.d = n, E, cut_sizes(n, E)
        self.top = (1 << n) - 2
        self.four = [S for S in range(1, (1 << n) - 1) if self.d[S] == 4]
        need(min(self.d[1:-1]) == 4, "4-edge-connected")
        T = [S for S in self.four if not S & 1]
        crit = [S for S in T if not any(S & W and S & ~W and W & ~S for W in T)]
        self.kids = {}
        for X in crit:
            if X & (X - 1):
                sub = [Y for Y in crit if Y != X and not Y & ~X]
                self.kids[X] = [Y for Y in sub if not any(Y != Z and not Y & ~Z for Z in sub)]
                need(sum(self.kids[X]) == X, "children")
        self.kind, self.order, self.axis, self.q = {}, {}, {}, {}
        for X, ch in self.kids.items():
            where = {v: i + 1 for i, Y in enumerate(ch) for v in range(n) if Y >> v & 1}
            q = {e: (where.get(u, 0), where.get(v, 0)) for e, (u, v) in enumerate(E)
                 if where.get(u, 0) != where.get(v, 0)}
            self.q[X] = q
            mult = {}
            for e, (a, b) in q.items():
                mult.setdefault(fs((a, b)), []).append(e)
            if max(map(len, mult.values())) == 1:
                need(is_atom(len(ch) + 1, [tuple(sorted(x)) for x in q.values()]), "atom")
                self.kind[X] = "atom"
                continue
            need(all(len(x) == 2 for x in mult.values()), "doubled cycle")
            self.kind[X] = "cycle"
            seq = [0, min(b for p in mult if 0 in p for b in p if b)]
            while len(seq) <= len(ch):
                seq.append(next(b for p in mult if seq[-1] in p for b in p if b not in (seq[-1], seq[-2])))
            self.order[X] = seq
            self.axis[X] = fs(mult[fs((0, seq[1]))])

    def delta(self, X):
        return [e for e, (u, v) in enumerate(self.E) if (X >> u ^ X >> v) & 1]

    def crosses(self, Y, pair):
        return len(self.axis[Y] & set(pair)) == 1

    def tight_hypotheses(self):
        """Conditions (i), (ii), (iii) of the theorem on tight cycles."""
        for X, ch in self.kids.items():
            if self.kind[X] == "cycle":
                if X != self.top and all(self.kind.get(Y) == "cycle" for Y in ch):
                    return False
                continue
            ids = sorted(self.q[X])
            Q = [self.q[X][e] for e in ids]
            ok = lambda v, e, f: v == 0 or self.kind.get(ch[v - 1]) != "cycle" \
                or self.crosses(ch[v - 1], (ids[e], ids[f]))
            ports = [i for i, e in enumerate(ids) if 0 in Q[i]]
            for pair in ([()] if X == self.top else combinations(ports, 2)):
                if next(hamiltonian(len(ch) + 1, Q, pair, ok), None) is None:
                    return False
        return True


def e1():
    rng, done, below = random.Random(1), 0, 0
    pool = [K5, OCT, CYC[3], CYC[3], CYC[4]]
    while done < 150:
        G = rng.choice(pool)
        for _ in range(rng.randint(1, 3)):
            H = rng.choice(pool)
            if G[0] + H[0] - 2 <= 12:
                perm = list(range(4))
                rng.shuffle(perm)
                G = substitute(G, rng.randrange(1, G[0]), H, rng.randrange(H[0]), perm)
        n, E = G
        h = Hierarchy(n, E)
        if not h.tight_hypotheses():
            continue
        masks = [(S, fs(h.delta(S))) for S in h.four]
        C = next((c for c in hamiltonian(n, E) if all(len(c & m) == 2 for _, m in masks)), None)
        need(C is not None, "a tight Hamiltonian cycle exists")
        inC = [sum((S >> E[e][0] ^ S >> E[e][1]) & 1 for e in C) for S in range(1 << n)]
        need(all(2 * h.d[S] - inC[S] >= 6 for S in range(1, (1 << n) - 1)), "y is in the subtour polytope")
        done += 1
        below += any(h.kind[X] == "atom" and any(h.kind.get(Y) == "cycle" for Y in ch) for X, ch in h.kids.items())
    # the closing example: a triangle of the octahedron that avoids 0 (the vertices i and
    # 5 - i are not adjacent); its vertices 3, 4, 5 are split into doubled edges
    tri = (3, 4, 5)
    E = [e if set(e) <= set(tri) else tuple(v + 3 if v in tri else v for v in e) for e in OCT[1]]
    E += [(v, v + 3) for v in tri] * 2
    h = Hierarchy(9, E)
    need(h.kind[h.top] == "atom" and list(h.kind.values()).count("cycle") == 3 and not h.tight_hypotheses(), "example")
    need(not any(all(len(c & fs(h.delta(S))) == 2 for S in h.four) for c in hamiltonian(9, E)), "no tight cycle")
    print("E1  %d random hierarchies with (i)-(iii), %d with a doubled cycle below an atom: tight cycle found in all"
          % (done, below))


def pair_hamiltonian(n, E, roots=None):
    st = stars(n, E)
    return [r for r in (range(n) if roots is None else roots)
            if any(next(hamiltonian(n, E, p, None, r), None) is None for p in combinations(st[r], 2))]


def max_flow_at_least(n, E, S, T, k):
    """Whether k edge-disjoint paths join the vertex sets S and T."""
    adj = [[0] * n for _ in range(n)]
    for u, v in E:
        adj[u][v] += 1
        adj[v][u] += 1
    for _ in range(k):
        pre, queue = {s: None for s in S}, list(S)
        for u in queue:
            for w in range(n):
                if adj[u][w] and w not in pre:
                    pre[w] = u
                    queue.append(w)
        end = next((t for t in T if t in pre), None)
        if end is None:
            return False
        while pre[end] is not None:
            adj[pre[end]][end] -= 1
            adj[end][pre[end]] += 1
            end = pre[end]
    return True


def rhombicuboctahedron():
    V = sorted({p for s in product((-1, 1), repeat=3) for p in
                ((s[0], s[1], 3 * s[2]), (s[0], 3 * s[1], s[2]), (3 * s[0], s[1], s[2]))})
    # 3 stands for 1 + sqrt 2: neighbours differ by a sign change of a coordinate 1, or
    # by moving the long coordinate to another place
    E = []
    for a, b in combinations(range(24), 2):
        diff = [(x, y) for x, y in zip(V[a], V[b]) if x != y]
        if (len(diff) == 1 and abs(diff[0][0]) == 1) or \
                (len(diff) == 2 and all(x * y > 0 for x, y in diff)):
            E.append((a, b))
    return 24, E


def e2():
    bad, total = [], 0
    for n in range(5, 10):
        for A in quartic_graphs(n):
            E = [(u, v) for u in range(n) for v in sorted(A[u]) if u < v]
            if is_atom(n, E):
                total += 1
                bad += [(n, E, r) for r in pair_hamiltonian(n, E)]
    need(total == 23 and len(bad) == 1 and bad[0][0] == 9, "one exception, one root")
    n, E, r = bad[0]
    comp = {v: None for v in range(n) if v != r}
    first = min(comp)
    comp[first], queue = 0, [first]
    for u in queue:
        for e in E:
            if u in e and r not in e:
                w = sum(e) - u
                if comp[w] is None:
                    comp[w] = 1 - comp[u]
                    queue.append(w)
                need(comp[w] != comp[u], "bipartite")
    side = [comp[sum(e) - r] for e in E if r in e]
    need(sorted(side) == [0, 0, 1, 1], "two neighbours of the root on each side")
    n, E = rhombicuboctahedron()
    nb = [{sum(e) - v for e in E if v in e} for v in range(n)]
    need(len(E) == 48 and all(len(x) == 4 for x in nb), "4-regular")
    need(all(is_connected([v for v in range(n) if v not in X], [e for e in E if not set(e) & set(X)])
             for X in combinations(range(n), 3)), "4-connected")
    # A nontrivial cut with at most four edges has an edge inside each side.
    need(all(max_flow_at_least(n, E, e, f, 6) for e, f in combinations(E, 2) if not set(e) & set(f)), "atom")
    claw = [t for t in combinations(sorted(nb[0]), 3) if not any(b in nb[a] for a, b in combinations(t, 2))]
    need(claw, "a claw, so not a line graph")
    # In an abelian Cayley graph two neighbours v + a, v + b of v with b != -a have the
    # second common neighbour v + a + b, so at most two pairs at v have only one.
    alone = [p for p in combinations(sorted(nb[0]), 2) if len(nb[p[0]] & nb[p[1]]) == 1]
    need(len(alone) > 2, "not a Cayley graph of an abelian group")
    need(not pair_hamiltonian(n, E), "pair-Hamiltonian")
    print("E2  22 of the 23 atoms with n <= 9 are pair-Hamiltonian, the exception has a bipartite H - r; "
          "rhombicuboctahedron: all pairs")


# ------------------------------------------------------------ fixed beta
@lru_cache(None)
def even_inner(name):
    """(state at vertex 0, all chosen edges) with the inner part connected; D is empty."""
    n, E = K5 if name == "K5" else OCT
    st, inner = stars(n, E), [i for i, e in enumerate(E) if 0 not in e]
    out = []
    for b in range(1 << len(inner)):
        J = {e for k, e in enumerate(inner) if b >> k & 1}
        s = {e for e in st[0] if len(J & set(st[sum(E[e])])) % 2}
        X = J | s
        if s and all(len(X & set(x)) % 2 == 0 for x in st) and is_connected(range(1, n), [E[i] for i in J]):
            out.append((fs(s), fs(X)))
    return out


@lru_cache(None)
def beta_law(name, beta, marks, target):
    """Exact beta-law on K_5 or the octahedron, root 0, all other vertices large, D
    empty; marks: ((v, block), ...) for children with an axis; target: root law."""
    n, E = K5 if name == "K5" else OCT
    st, want = stars(n, E), dict(target)
    cols = [(s, X) for s, X in even_inner(name) if s in want]
    rows, rhs, kinds = [], [], []

    def row(f, b, eq=False):
        rows.append([Fr(f(s, X)) for s, X in cols])
        rhs.append(Fr(b))
        kinds.append(eq)
    L = 1 - 2 * beta
    for s, p in want.items():
        row(lambda a, X, s=s: a == s, p, True)
    for e in range(len(E)):
        if 0 not in E[e]:
            row(lambda a, X, e=e: e in X, 2 * L)
    for v in range(n):
        row(lambda a, X, v=v: len(X & set(st[v])), 2 + 2 * beta)
    for v, block in marks:
        row(lambda a, X, v=v, b=block: len(X & b) != 1, beta)
    for k in range(2, n - 1):
        for S in combinations(range(1, n), k):
            c = fs(i for i, (u, w) in enumerate(E) if (u in S) != (w in S))
            row(lambda a, X, c=c: len(X & c), 3 + L * (2 * len(c) - 9))
    for v in range(n):
        rest = [u for u in range(n) if u != v]
        for k in range(1, n - 1):
            for S in combinations(rest[1:], k):
                c = fs(i for i, (u, w) in enumerate(E) if v not in (u, w) and (u in S) != (w in S))
                row(lambda a, X, c=c: len(X & c), Fr(3, 2) + L * (2 * len(c) - Fr(9, 2)))
    A = [{i: r[j] for i, r in enumerate(rows) if r[j]} for j in range(len(cols))]
    slack = [i for i, eq in enumerate(kinds) if not eq]
    x = simplex_feasible(A + [{i: Fr(1)} for i in slack], rhs)
    return None if x is None else tuple((w, cols[j][1]) for j, w in x.items() if j < len(cols))


class Skip(Exception):
    """A node demand is infeasible, so the hypotheses fail for this input."""


def loads(h, beta):
    """Compose node laws from the top to the bottom as in the proof."""
    z = [Fr(0)] * len(h.E)

    def isbad(X, s):
        return len(s) == 4 or (h.kind.get(X) == "cycle" and len(h.axis[X] & s) != 1)

    def node(X, q):
        """q: state law of X, or None at the top."""
        kids, law = h.kids[X], []
        if h.kind[X] == "atom":
            name, ids = ("K5" if len(kids) == 4 else "OCT"), sorted(h.q[X])
            n, F = K5 if name == "K5" else OCT
            H = [tuple(sorted(h.q[X][e])) for e in ids]
            iso = {}
            need(isomorphism(n, H, F, (0, 0), lambda f: iso.update(f) or True), "isomorphism")
            to = {e: F.index(tuple(sorted((iso[a], iso[b])))) for e, (a, b) in zip(ids, H)}
            back = {i: e for e, i in to.items()}
            marks = tuple(sorted((iso[i + 1], fs(to[e] for e in h.axis[Y])) for i, Y in enumerate(kids)
                                 if h.kind.get(Y) == "cycle"))

            def get(target):
                res = beta_law(name, beta, marks, tuple(sorted(((fs(to[e] for e in s), p) for s, p in target),
                                                               key=lambda t: sorted(t[0]))))
                if res is None:
                    raise Skip
                return [(w, fs(back[i] for i in T)) for w, T in res]
            if q is None:
                law = get([(fs(rng.sample(h.delta(X), 2)), Fr(1))])
            else:
                full = fs(h.delta(X))
                f = q.get(full, Fr(0))
                for g, w in q.items():
                    if g != full:
                        w = w / (1 - f)
                        law += [(w * (1 - f / beta) * p, T) for p, T in get([(g, Fr(1))])]
                        if f:
                            law += [(w * f / beta * p, T) for p, T in get([(g, 1 - beta), (full, beta)])]
        else:
            seq = h.order[X]
            m = len(kids)
            pair = [[e for e, ab in h.q[X].items() if set(ab) == {seq[i], seq[(i + 1) % (m + 1)]}]
                    for i in range(m + 1)]
            child = [None] + [kids[seq[i] - 1] for i in range(1, m + 1)]
            step = lambda i, e, side: next(f for f in side if h.kind.get(child[i]) != "cycle"
                                           or h.crosses(child[i], (e, f)))
            for s, w in ({None: Fr(1)} if q is None else q).items():
                if s is not None and isbad(X, s):
                    law.append((w, s | {e for p in pair[1:m] for e in p}))
                    continue
                e = [None] * (m + 1)
                if s is None:
                    e[0], j = pair[0][0], m + 1
                else:
                    (e[0],), (e[m],) = s & set(pair[0]), s & set(pair[m])
                    j = next((i for i in range(1, m + 1) if h.kind.get(child[i]) != "cycle"), None)
                    if j is None:
                        raise Skip
                for i in range(1, j):
                    e[i] = step(i, e[i - 1], pair[i])
                for i in range(m, j, -1):
                    e[i - 1] = step(i, e[i], pair[i - 1])
                law.append((w, fs(e)))
        need(sum(w for w, _ in law) == 1, "total mass")
        for w, T in law:
            for e in T:
                if X == h.top or e not in h.delta(X):
                    z[e] += w
        for Y in kids:
            if Y & (Y - 1):
                dY, qY = set(h.delta(Y)), {}
                for w, T in law:
                    s = fs(T & dY)
                    qY[s] = qY.get(s, 0) + w
                qY = {s: w for s, w in qY.items() if w}
                need(fs() not in qY and sum(w for s, w in qY.items() if isbad(Y, s)) <= beta, "invariant")
                node(Y, qY)
    rng = random.Random(len(h.E))
    node(h.top, None)
    return z


def e3():
    out = []
    for beta, goal in ((Fr(1, 4), 25), (Fr(1, 5), 10), (Fr(1, 8), 10)):
        rng, done, skipped, below, cuts, control = random.Random(int(1 / beta)), 0, 0, 0, 0, 0
        while done < goal:
            G = rng.choice([K5, OCT, CYC[3], CYC[4]])
            for _ in range(rng.randint(1, 3)):
                H = rng.choice([K5, OCT, CYC[3]])
                if G[0] + H[0] - 2 <= 11:
                    perm = list(range(4))
                    rng.shuffle(perm)
                    G = substitute(G, rng.randrange(1, G[0]), H, rng.randrange(H[0]), perm)
            h = Hierarchy(*G)
            try:
                z = loads(h, beta)
            except Skip:
                skipped += 1
                continue
            L = 1 - 2 * beta
            need(max(z) <= 2 * L, "loads")
            for S in range(1, 1 << (h.n - 1)):
                zS = sum(z[e] for e, (u, v) in enumerate(h.E) if (S >> u ^ S >> v) & 1)
                need(zS <= 3 + L * (2 * h.d[S] - 9), "cut condition")
                cuts += 1
                control += h.d[S] == 4 and zS > 2 + beta     # the bound for beta / 2
            done += 1
            below += any(h.kind[X] == "atom" and any(h.kind.get(Y) == "cycle" for Y in ch)
                         for X, ch in h.kids.items())
        need(control, "control: the same laws violate the condition for beta / 2")
        out.append("%s: %d (%d with a cycle below an atom, %d skipped, %d cuts)" % (beta, done, below, skipped, cuts))
    print("E3  composed laws satisfy both conditions; beta = " + "; ".join(out))


# ------------------------------------------------------------ line graphs
def min_cut(names, w):
    """Global minimum cut (Stoer-Wagner) for integer weights w[u][v]."""
    A, V, best = {u: dict(w[u]) for u in names}, list(names), None
    while len(V) > 1:
        wt, last, prev = {v: A[V[0]].get(v, 0) for v in V[1:]}, V[0], None
        while wt:
            u = max(wt, key=wt.get)
            cut = wt.pop(u)
            prev, last = last, u
            for v, c in A[u].items():
                if v in wt:
                    wt[v] += c
        best = cut if best is None else min(best, cut)
        for v, c in A[last].items():
            if v != prev:
                A[prev][v] = A[prev].get(v, 0) + c
                A[v][prev] = A[prev][v]
                del A[v][last]
        A[prev].pop(last, None)
        del A[last]
        V.remove(last)
    return best


def quarter_law(B, r, f, fp, target, rng):
    """Appendix B.  target: None (state {f, f'} always), "x", "y" or "F".  Returns the
    weights W and the probabilities of the full state."""
    x, y = B.E[r]
    g, gp = B.third(x, r, f), B.third(y, r, fp)
    law = [(w * Fr(3, 2), M) for w, M in B.edmonds() if r not in M]
    if target:
        law = [(w / 4, M) for w, M in law] + [(w * Fr(3, 4), M) for w, M in B.edmonds()]
    need(sum(w for w, _ in law) == 1, "matching law")
    used, full, root = [Fr(0)] * len(B.HE), [Fr(0)] * B.m, {}
    H = range(B.m)
    for w, M in law:
        two = r in M
        ends = {} if not two else {x: target in ("x", "F"), y: target in ("y", "F")}
        # pieces of the 2-factor
        cyc = [B.E[e] for e in H if e not in M]
        both = two and target == "F"
        comp = components(range(B.n), cyc)
        verts = list(range(B.n))
        if both and comp[x] == comp[y]:
            verts = [b for b in verts if b not in (x, y)]
            comp = components(verts, [e for e in cyc if not set(e) & {x, y}])
        items = [(e,) + tuple(comp[b] for b in B.E[e]) for e in sorted(M) if e not in (r, g, gp)]
        for tree in two_trees({comp[b] for b in verts}, items):
            det = {}                                   # probability that e detours at b
            for e in M:
                a, b = B.E[e]
                if e == r:
                    det[e] = {k: Fr(int(v)) for k, v in ends.items()}
                elif e in tree:
                    det[e] = {a: Fr(1), b: Fr(1)}
                elif e in (f, fp, g, gp):
                    c = x if e in (f, g) else y
                    det[e] = {b_: Fr(int((b_ == c) == (e in (f, fp)))) for b_ in (a, b)}
                else:
                    det[e] = {a: Fr(1, 2), b: Fr(1, 2)}
            p = w / 2
            for e in M:
                if sum(det[e].values()) == 2:
                    full[e] += p
                for b in B.E[e]:
                    i, j = [k for k in B.inc[b] if k != e]
                    used[B.h[b, fs((e, i))]] += p * det[e][b]
                    used[B.h[b, fs((e, j))]] += p * det[e][b]
                    used[B.h[b, fs((i, j))]] += p * (1 - det[e][b])
            # one random outcome: parity, connectivity, state at the root
            J = set()
            for e in M:
                a, b = B.E[e]
                da = det[e][a] == 1 or (det[e][a] == Fr(1, 2) and rng.random() < 0.5)
                db = det[e][b] == 1 if det[e][b] != Fr(1, 2) else not da
                for c, d in ((a, da), (b, db)):
                    i, j = [k for k in B.inc[c] if k != e]
                    J |= {B.h[c, fs((e, i))], B.h[c, fs((e, j))]} if d else {B.h[c, fs((i, j))]}
            deg = [0] * B.m
            for i in J:
                for v in B.HE[i]:
                    deg[v] += 1
            need(all(k in (2, 4) for k in deg), "degrees")
            need(is_connected([v for v in H if v != r], [B.HE[i] for i in J if r not in B.HE[i]]), "connected")
            s = fs(sum(B.HE[i]) - r for i in J if r in B.HE[i])
            root[s] = root.get(s, 0) + p
    want = {fs((f, fp)): Fr(3, 4) if target else Fr(1)}
    if target:
        want[{"x": fs((f, g)), "y": fs((fp, gp)), "F": fs((f, g, fp, gp))}[target]] = Fr(1, 4)
    need(root == want, "root law")
    return [1 - u for u in used], full


LEAST = [Fr(9), Fr(9)]           # smallest weights seen in the two cut conditions


def line_graph_case(B, roots, targets, rng, pairs=4):
    cnt = 0
    for r in roots:
        x, y = B.E[r]
        choices = [(f, fp) for f in B.inc[x] if f != r for fp in B.inc[y] if fp != r]
        for f, fp in choices[:pairs]:
            for target in targets:
                W, full = quarter_law(B, r, f, fp, target, rng)
                need(min(W) >= 0 and max(p for v, p in enumerate(full) if v != r) <= Fr(1, 4), "loads, full states")
                q = 1
                for u in W:
                    q = q * u.denominator // gcd(q, u.denominator)
                w = {v: {} for v in range(B.m)}
                for i, (a, b) in enumerate(B.HE):
                    w[a][b] = w[a].get(b, 0) + int(W[i] * q)
                    w[b][a] = w[a][b]
                LEAST[0] = min(LEAST[0], Fr(min_cut(range(B.m), w), q))
                need(LEAST[0] >= Fr(3, 2), "every cut has weight at least 3/2")
                for v in range(B.m):
                    part = {u: {t: c for t, c in w[u].items() if t != v} for u in w if u != v}
                    LEAST[1] = min(LEAST[1], Fr(min_cut(list(part), part), q))
                need(LEAST[1] >= Fr(3, 4), "every partition of H - v has weight at least 3/4")
                cnt += 1
    return cnt


def e4():
    rng = random.Random(5)
    petersen = [(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)] \
        + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    sort = lambda E: sorted(tuple(sorted(e)) for e in E)
    K4, K33 = Cubic(4, list(combinations(range(4), 2))), Cubic(6, [(i, j) for i in range(3) for j in range(3, 6)])
    prism = Cubic(6, sort([(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)]))
    cube = Cubic(8, [(i, i | 1 << k) for i in range(8) for k in range(3) if not i >> k & 1])
    P = Cubic(10, sort(petersen))
    out, a, b = [], (None, "x", "y"), (None, "x", "y", "F")
    for name, B, T in (("K4", K4, a), ("prism", prism, a), ("K33", K33, b), ("cube", cube, b)):
        out.append("%s %d" % (name, line_graph_case(B, range(B.m), T, rng)))
    out.append("Petersen %d" % line_graph_case(P, (0, 5, 10), b, rng))
    three = [B for B in (Cubic(*graph6(s)) for s in CUBIC[10]) if B.three_connected()]
    out.append("10 vertices %d" % sum(line_graph_case(B, rng.sample(range(B.m), 2), a, rng, 1) for B in three))
    # Petersen graph with every vertex replaced by a triangle
    port, E = {}, []
    for v in range(10):
        inc = [i for i, e in enumerate(petersen) if v in e]
        port.update({(v, i): 3 * v + k for k, i in enumerate(inc)})
        E += [(3 * v, 3 * v + 1), (3 * v, 3 * v + 2), (3 * v + 1, 3 * v + 2)]
    TP = Cubic(30, sort(E + [(port[u, i], port[v, i]) for i, (u, v) in enumerate(petersen)]))
    need(next(hamiltonian_petersen(petersen), None) is None, "Petersen graph has no Hamiltonian cycle")
    roots = [TP.idx[fs((0, 1))], next(i for i, (u, v) in enumerate(TP.E) if u // 3 != v // 3)]
    out.append("truncated Petersen %d" % line_graph_case(TP, roots, (None, "x"), rng, 1))
    # the minimum cut routine against brute force
    for _ in range(20):
        w = {v: {} for v in range(7)}
        for a, b in combinations(range(7), 2):
            w[a][b] = w[b][a] = rng.randrange(6)
        need(min_cut(range(7), w) == min(sum(w[a][b] for a in range(7) for b in range(7) if S >> a & 1 > S >> b & 1)
                                         for S in range(1, 127)), "minimum cut")
    print("E4  laws at beta = 1/4 on L(B), numbers of laws: " + ", ".join(out))
    print("    smallest weights: cuts %s (needed 3/2), partitions of H - v %s (needed 3/4)" % tuple(LEAST))


def hamiltonian_petersen(E):
    nb = [[sum(e) - v for e in E if v in e] for v in range(10)]

    def go(path):
        if len(path) == 10:
            if path[0] in nb[path[-1]]:
                yield path
            return
        for w in nb[path[-1]]:
            if w not in path:
                yield from go(path + [w])
    return go([0])


# ------------------------------------------------------------ limits
def e5():
    # two triangles 0,1,2 and 3+..; three doubled paths with l edges
    for l in (2, 3):
        tri = [(0, 1), (0, 2), (1, 2)]
        name = lambda i, k: i if k == 0 else 3 + i if k == l else 6 + 3 * (k - 1) + i
        paths = [(name(i, k), name(i, k + 1)) for i in range(3) for k in range(l)]
        T = tri + [(a + 3, b + 3) for a, b in tri]
        n, best = 3 * l + 3, None
        for m in product(range(3), repeat=3 * l):
            if any((m[l * i + k] + m[l * i + k + 1]) % 2 for i in range(3) for k in range(l - 1)):
                continue
            if best is not None and sum(m) >= best:
                continue
            for t in product(range(3), repeat=6):
                deg = [0] * n
                for (u, v), k in zip(paths + T, m + t):
                    deg[u] += k
                    deg[v] += k
                if any(d % 2 for d in deg):
                    continue
                if is_connected(range(n), [e for e, k in zip(paths + T, m + t) if k]):
                    best = sum(m)
                    break
        need(best >= 4 * l - 2, "number of path edges of a tour")
    # K5: r = 0, a = 1, b = 2, c = 3, d = 4
    n, E = K5
    st, inner = stars(n, E), [i for i, e in enumerate(E) if 0 not in e]
    ix = {fs(e): i for i, e in enumerate(E)}
    blk = {1: fs((ix[fs((1, 2))], ix[fs((1, 4))])), 3: fs((ix[fs((3, 2))], ix[fs((3, 4))]))}
    good = {}
    for lab in product(range(3), repeat=6):
        J, D = [{i for i, k in zip(inner, lab) if k == q} for q in (1, 2)]
        if not is_connected(range(1, 5), [E[i] for i in J | D]):
            continue
        s = {e for e in st[0] if len(J & set(st[sum(E[e])])) % 2}
        cross = sum(len((J | s) & set(st[v])) == 2 and len((J | s) & blk[v]) == 1 for v in (1, 3))
        key = fs(sum(E[e]) for e in s)
        good[key] = max(good.get(key, 0), cross)
    four = [fs((u, v)) for u in (1, 3) for v in (2, 4)]
    need(all(good[p] <= 1 for p in four), "one of the two marks fails for the four pairs")
    need(all(sum(fs(p) in four for p in combinations([v for v in range(1, 5) if v != t], 2)) == 2
             for t in range(1, 5)), "two of three pairs under each triangle law")
    print("E5  doubled paths: at least 4l - 2 path edges for l = 2, 3; K5: two conflicting marks force beta >= 1/3")


CHECKS = {"e1": e1, "e2": e2, "e3": e3, "e4": e4, "e5": e5}


def run(name):
    out = io.StringIO()
    with redirect_stdout(out):
        CHECKS[name]()
    return out.getvalue()


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:                # results are printed in order
        for text in pool.map(run, CHECKS):
            print(text, end="")
    print("RESULT: ALL CHECKS PASSED")
