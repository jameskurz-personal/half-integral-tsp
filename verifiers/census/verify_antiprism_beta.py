#!/usr/bin/env python3
"""Antiprisms and line graphs as free parts at beta <= 1/4 (Section 7 of the paper).

The antiprism A_n is C_n(1,2) with vertices 0..n-1 and root 0.  A mark at v is written
as the step h in {-1, -2, 2} whose edge forms a block with the edge of step +1.
data/antiprism.json has one record [n, v, h, pair, mixed, cycle, law] for each base case.
Edges are numbered in lexicographic order; a set of edges is the sum of 2^i.

 A1  All 396 records: a Hamiltonian cycle for beta = 0 and a law for beta = 1/4 that
     satisfy the conditions of the proof, including those at the gaps.
 A2  The extension step.  For orders 12, 14 and 16 the extended cycles and laws are built
     and tested directly against the definition of a beta-law, without using the lemma.
 A3  Hamilton decompositions: the pattern B C C B A ... A, the table for the octahedron,
     and laws for many marked children, again tested directly.
 A4  Two marks on a triangle through the root: one of them is bad in every outcome.
 A5  The laws for L(B) with s = {f, g} for K_{3,3}, the cube and the Petersen graph.
A2, A3 and A5 test examples of statements that are proved in the paper.
Exact arithmetic, standard library only.
"""
import json
import os
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product
from math import gcd
from tsp43lib import components, is_connected, need
from verify_beta import min_cut
from verify_line_graphs import Cubic, two_trees

HERE = os.path.dirname(os.path.abspath(__file__))
Q = Fr(1, 4)
fs = frozenset
STEPS = (1, 2, -2, -1)


@lru_cache(None)
def graph(n):
    E = [(u, v) for u, v in combinations(range(n), 2) if min(v - u, n - v + u) <= 2]
    need(len(E) == 2 * n, "antiprism")
    ix = {e: i for i, e in enumerate(E)}
    # num[v][h]: number of the edge from v to v + h
    num = [{h: ix[min(v, (v + h) % n), max(v, (v + h) % n)] for h in STEPS} for v in range(n)]
    return E, num


def decode(n, mask):
    need(0 < mask < 1 << 2 * n, "mask")
    return fs(i for i in range(2 * n) if mask >> i & 1)


def is_bad(n, X, v, h):
    """X has the full state at v, or a block of the mark h."""
    num = graph(n)[1][v]
    x = {k for k in STEPS if num[k] in X}
    return len(x) == 4 or x == {1, h} or x == set(STEPS) - {1, h}


def outcome(n, X):
    """(B1) with D empty and all children large."""
    E, num = graph(n)
    need(all(sum(i in X for i in num[v].values()) in (2, 4) for v in range(n)), "even, no empty state")
    need(is_connected(range(1, n), [E[i] for i in X if E[i][0] != 0]), "connected without the root")


def check_cycle(n, X, pair, marks):
    outcome(n, X)
    E, num = graph(n)
    need(len(X) == n and is_connected(range(n), [E[i] for i in X]), "Hamiltonian cycle")
    need(X & set(num[0].values()) == {num[0][h] for h in pair}, "pair at the root")
    need(not any(is_bad(n, X, v, h) for v, h in marks.items()), "marks crossed")


def check_law(n, law, pair, mixed, marks):
    """The conditions of Definition 6.3 for beta = 1/4, D empty, all children large, and
    the vertex-deletion condition for every vertex.  Returns the unused weights."""
    E, num = graph(n)
    F = set(num[0].values())
    W, root, wrong = [Fr(1)] * (2 * n), {}, {v: Fr(0) for v in marks}
    for X, w in law:
        need(w > 0, "positive weight")
        outcome(n, X)
        root[fs(X & F)] = root.get(fs(X & F), 0) + w
        for i in X:
            W[i] -= w
        for v, h in marks.items():
            wrong[v] += w * is_bad(n, X, v, h)
    g = fs(num[0][h] for h in pair)
    need(root == ({g: 1 - Q, fs(F): Q} if mixed else {g: Fr(1)}), "root law")
    need(min(W) >= 0 and max(wrong.values(), default=0) <= Q, "loads and marks")
    # weights of all cuts, before and after deletion of a vertex, as integers
    q = 4
    for x in W:
        q = q * x.denominator // gcd(q, x.denominator)
    w = [[0] * n for _ in range(n)]
    for i, (u, v) in enumerate(E):
        w[u][v] = w[v][u] = int(W[i] * q)
    full = (1 << n) - 1
    to = []                                         # to[x][S]: weight between x and S
    for x in range(n):
        t = [0]
        for v in range(n):
            c = w[x][v]
            t += [a + c for a in t]
        to.append(t)
    cut = [0]                                       # cut[S] for S inside {0..v-1}
    for v in range(n):
        d = sum(w[v])
        cut += [a + d - 2 * b for a, b in zip(cut, to[v])]
    need(min(cut[1:full]) >= q * Fr(3, 2), "every cut")
    for x in range(n):
        t, b = to[x], 1 << x
        # S avoids x, S and V - x - S nonempty: weight cut[S] - to[x][S]
        need(min(cut[S] - t[S] for S in range(1, full - b) if not S & b) >= q * Fr(3, 4), "cuts after a deletion")
    return W


def gap(n, i):
    """The step-one edge i, i+1 and the pair i-1, i+1 and i, i+2."""
    num = graph(n)[1]
    return num[i % n][1], fs((num[(i - 1) % n][2], num[i % n][2]))


def pattern(n, i, X):
    e, two = gap(n, i)
    t = (e in X, len(two & X))
    need(t in ((True, 0), (False, 2), (True, 2)), "selection at the gap")
    return t


def extend(n, i, k, sets):
    """Insert k (even) vertices after i.  Returns the images of the edge sets; vertices
    up to i keep their names and later ones move by k."""
    need(k % 2 == 0, "even")
    old, new, m = graph(n)[1], graph(n + k)[1], n + k
    move = lambda v: v if v <= i else v + k
    e, two = gap(n, i)
    image = {old[v][h]: [new[move(v)][h]] for v in range(n) for h in (1, 2) if old[v][h] not in two | {e}}
    image[e] = [new[v][1] for v in range(i, i + k + 1)]
    a, b = old[(i - 1) % n][2], old[i][2]
    image[a] = [new[v % m][2] for v in range(i - 1, i + k, 2)]
    image[b] = [new[v % m][2] for v in range(i, i + k + 1, 2)]
    need(sorted(j for x in image.values() for j in x) == list(range(2 * m)), "a partition of the new edges")
    return [fs(j for t in X for j in image[t]) for X in sets]


def gaps(n, v):
    return {8: [], 10: [(10 + v) // 2], 12: [v // 2, (12 + v) // 2]}[n]


def cycle_gaps(n, v, C):
    """Gaps for the cycle: after the mark, and for n = 12 also a nonadjacent one before."""
    ok = [i for i in range(n) if pattern_ok(n, i, C)]
    if n == 10:
        return next([i] for i in ok if i >= v)
    return next([j, i] for i in ok for j in ok if j < v <= i and 2 <= i - j <= n - 2)


def pattern_ok(n, i, C):
    e, two = gap(n, i)
    return (e in C, len(two & C)) in ((True, 0), (False, 2))


def records():
    with open(os.path.join(HERE, "data", "antiprism.json")) as fh:
        for n, v, h, pair, mixed, cyc, law in json.load(fh):
            pair = fs(p if p <= 2 else p - n for p in pair)
            law = [(decode(n, m), Fr(w)) for m, w in law]
            yield n, v, h, pair, mixed, decode(n, cyc), law


def a1_a2():
    seen, built = set(), 0
    for n, v, h, pair, mixed, C, law in records():
        seen.add((n, v, h, pair, mixed))
        check_cycle(n, C, pair, {v: h})
        W = check_law(n, law, pair, mixed, {v: h})
        num = graph(n)[1]
        for i in gaps(n, v):
            for X, _ in law:
                pattern(n, i, X)
            e, two = gap(n, i)
            p, q = W[e], {W[j] for j in two}
            need(len(q) == 1 and p + min(q) >= Fr(3, 4), "p + q")
            for u in (i, i + 1):
                need(sum(W[j] for j in num[u].values() if j != e and j not in two) >= Fr(3, 4), "two other edges")
        zero = [] if n == 8 else cycle_gaps(n, v, C)
        # direct tests of extended laws: numbers of vertices added before and after the mark
        add = None
        if n == 10:
            add = (0, 2) if v in (1, 4) else (0, 6) if (v, h) == (5, -1) else None
        elif n == 12:
            add = (2, 2) if (v, h) == (5, 2) else (0, 2) if h == -2 else None
        if add:
            sets, m, shift = [X for X, _ in law], n, 0
            for i, k in zip(([0] if n == 10 else []) + gaps(n, v), add):
                if k:
                    sets, m, shift = extend(m, i + shift, k, sets), m + k, shift + k
            nv = v + add[0]
            check_law(m, [(X, w) for X, (_, w) in zip(sets, law)], pair, mixed, {nv: h})
            cyc, m, shift = [C], n, 0
            for i, k in zip(([0] if n == 10 else []) + zero, add):
                if k:
                    cyc, m, shift = extend(m, i + shift, k, cyc), m + k, shift + k
            check_cycle(m, cyc[0], pair, {nv: h})
            built += 1
    rows = [(8, j) for j in range(1, 5)] + [(10, j) for j in range(1, 6)] + [(12, 5), (12, 6)]
    want = {(n, v, h, fs(p), k) for n, v in rows for h in (-1, 2, -2) for p in combinations(STEPS, 2) for k in (0, 1)}
    need(seen == want and len(seen) == 396, "all base cases")
    print("A1  396 base cases: Hamiltonian cycles for beta = 0 and laws for beta = 1/4")
    print("A2  %d extended laws and cycles of orders 12, 14 and 16 satisfy the definition" % built)


def symbols(n, C):
    """A, B, C at each vertex: the partner of step +1 is -1, -2, +2."""
    out = ""
    for v in range(n):
        num = graph(n)[1][v]
        x = {h for h in STEPS if num[h] in C}
        need(len(x) == 2, "2-factor")
        x = x if 1 in x else set(STEPS) - x
        out += {-1: "A", -2: "B", 2: "C"}[(x - {1}).pop()]
    return out


STEP = {"A": -1, "B": -2, "C": 2}


def decomposition(n, start):
    """Step-one cycle and the two parity cycles with four edges exchanged at start."""
    num = graph(n)[1]
    a = [(start + i) % n for i in range(3)]
    C = {num[v][1] for v in range(n)} - {num[a[0]][1], num[a[2]][1]} | {num[a[0]][2], num[a[1]][2]}
    C = fs(C)
    return C, fs(range(2 * n)) - C


def a3():
    tested = 0
    for n in range(6, 21, 2):
        for start in (0, 1, n - 1):
            pair = decomposition(n, start)
            for C in pair:
                need(is_connected(range(n), [graph(n)[0][i] for i in C]) and len(C) == n, "Hamiltonian")
                s = symbols(n, C)
                need("".join(s[(start + i) % n] for i in range(n)) == "BCCB" + "A" * (n - 4), "pattern")
    # octahedron: for each root symbol two decompositions; at 1, 2, 4, 5 no common symbol
    table = {}
    for start in range(6):
        s = symbols(6, decomposition(6, start)[0])
        table.setdefault(s[0], []).append(s)
    need({k: sorted(x) for k, x in table.items()} == {"A": ["AABCCB", "ABCCBA"], "B": ["BAABCC", "BCCBAA"],
                                                     "C": ["CBAABC", "CCBAAB"]}, "table")
    need(all(x[0][v] != x[1][v] for x in table.values() for v in (1, 2, 4, 5)), "different symbols")
    whole = lambda n: fs(range(2 * n))
    cases = [(6, start, {v: m}) for start in range(6) for v in (1, 2, 4, 5) for m in "ABC"]
    cases += [(n, start, dict(zip(range(5, n - 1), marks))) for n in (8, 10, 12) for start in (0, 1, n - 1)
              for marks in ("B" * n, "C" * n, "BC" * n)]
    for n, start, marks in cases:
        pair = decomposition(n, start)
        s = symbols(n, pair[0])
        if any(s[v] == m for v, m in marks.items()):
            need(n == 6, "marks avoided")
            continue
        marks = {v: STEP[m] for v, m in marks.items()}
        for C in pair:
            p = [h for h in STEPS if graph(n)[1][0][h] in C]
            check_cycle(n, C, p, marks)
            check_law(n, [(C, Fr(1))], p, 0, marks)
            check_law(n, [(C, 1 - Q), (whole(n), Q)], p, 1, marks)
            tested += 2
    print("A3  decompositions for n = 6, 8, ..., 20; %d laws with one or n - 6 marks tested directly" % tested)


def a4():
    k = 0
    for n in (8, 10):
        E, num = graph(n)
        even = [fs()]
        # cycle space: triangles v, v+1, v+2 and the step-one cycle
        basis = [fs((num[v][1], num[(v + 1) % n][1], num[v][2])) for v in range(n)] + [fs(num[v][1] for v in range(n))]
        for b in basis:
            even += [x ^ b for x in even]
        need(len(set(even)) == 2 ** (n + 1), "cycle space")
        for T in ((0, 1, 2), (0, 1, n - 1), (0, n - 2, n - 1)):
            ids = [E.index(e) for e in combinations(sorted(T), 2)]
            for p in combinations(num[0].values(), 2):
                if len(set(p) & set(ids)) != 1:
                    continue
                for X in even:
                    if X & set(num[0].values()) != set(p):
                        continue
                    states = [X & set(num[v].values()) for v in T[1:]]
                    need(not all(len(x) == 2 and len(x & set(ids)) == 1 for x in states), "a bad child")
                    k += 1
    print("A4  two marks on a triangle through the root: a bad child in all %d cases" % k)


def block_law(B, r, both, matchings):
    """Proposition on free line graphs: r in M always, detour at x only or (both) at x and y."""
    x, y = B.E[r]
    used, full = [Fr(0)] * len(B.HE), [Fr(0)] * B.m
    for w, M in matchings:
        need(r in M, "r in M")
        cyc = [B.E[e] for e in range(B.m) if e not in M]
        verts, comp = list(range(B.n)), components(range(B.n), cyc)
        if both and comp[x] == comp[y]:
            verts = [b for b in verts if b not in (x, y)]
            comp = components(verts, [e for e in cyc if not set(e) & {x, y}])
        items = [(e,) + tuple(comp[b] for b in B.E[e]) for e in sorted(M) if e != r]
        for tree in two_trees({comp[b] for b in verts}, items):
            det = {e: dict.fromkeys(B.E[e], Fr(1) if e in tree else Fr(1, 2)) for e in M}
            det[r] = {x: Fr(1), y: Fr(int(both))}
            for e in M:
                full[e] += w / 2 * (sum(det[e].values()) == 2)
                for b in B.E[e]:
                    i, j = [k for k in B.inc[b] if k != e]
                    used[B.h[b, fs((e, i))]] += w / 2 * det[e][b]
                    used[B.h[b, fs((e, j))]] += w / 2 * det[e][b]
                    used[B.h[b, fs((i, j))]] += w / 2 * (1 - det[e][b])
            # one outcome: every fair edge detours at its first end
            J = set()
            for e in M:
                for k, b in enumerate(B.E[e]):
                    i, j = [t for t in B.inc[b] if t != e]
                    d = det[e][b] == 1 or (det[e][b] == Fr(1, 2) and k == 0)
                    J |= {B.h[b, fs((e, i))], B.h[b, fs((e, j))]} if d else {B.h[b, fs((i, j))]}
            deg = [sum(v in B.HE[i] for i in J) for v in range(B.m)]
            need(all(d in (2, 4) for d in deg) and deg[r] == (4 if both else 2), "degrees")
            need(is_connected([v for v in range(B.m) if v != r], [B.HE[i] for i in J if r not in B.HE[i]]), "connected")
    return used, full


def perfect_matchings(B):
    def go(free, M):
        if not free:
            yield fs(M)
            return
        v = min(free)
        for e in B.inc[v]:
            if set(B.E[e]) <= free:
                yield from go(free - set(B.E[e]), M + [e])
    return list(go(fs(range(B.n)), []))


def a5():
    edges = lambda E: sorted(tuple(sorted(e)) for e in E)
    K33 = Cubic(6, [(i, j) for i in range(3) for j in range(3, 6)])
    cube = Cubic(8, [(i, i | 1 << k) for i in range(8) for k in range(3) if not i >> k & 1])
    P = Cubic(10, edges([(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)]
                        + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]))
    out = []
    for name, B in (("K33", K33), ("cube", cube), ("Petersen", P)):
        cnt = 0
        for r in range(B.m):
            Ms = [M for M in perfect_matchings(B) if r in M]
            if B is P:
                need(len(Ms) == 2 and Ms[0] & Ms[1] == {r}, "two perfect matchings, only r in common")
            # a law with probability at most 1/2 on the other edges: the uniform one or two matchings
            laws = [[Fr(1, len(Ms))] * len(Ms)] + [[Fr(int(k in p), 2) for k in range(len(Ms))]
                                                  for p in combinations(range(len(Ms)), 2)]
            law = next(q for q in laws if all(sum(w for w, M in zip(q, Ms) if e in M) <= Fr(1, 2)
                                              for e in range(B.m) if e != r))
            law = [(w, M) for w, M in zip(law, Ms) if w]
            one, two = block_law(B, r, False, law), block_law(B, r, True, law)
            for t in (Fr(0), Q):
                W = [1 - (1 - t) * a - t * b for a, b in zip(one[0], two[0])]
                full = [(1 - t) * a + t * b for a, b in zip(one[1], two[1])]
                need(min(W) >= 0 and max(p for e, p in enumerate(full) if e != r) <= Q and full[r] == t, "full states")
                q = 4
                for u in W:
                    q = q * u.denominator // gcd(q, u.denominator)
                w = {v: {} for v in range(B.m)}
                for i, (a, b) in enumerate(B.HE):
                    w[a][b] = w[b][a] = int(W[i] * q)
                need(min_cut(range(B.m), w) >= q * Fr(3, 2), "cuts")
                for v in range(B.m):
                    part = {u: {s: c for s, c in w[u].items() if s != v} for u in w if u != v}
                    need(min_cut(list(part), part) >= q * Fr(3, 4), "cuts after a deletion")
                cnt += 1
        out.append("%s %d" % (name, cnt))
    print("A5  line graphs with a block of the clique pairing at the root: " + ", ".join(out) + " laws")


if __name__ == "__main__":
    a1_a2()
    a3()
    a4()
    a5()
    print("RESULT: ALL CHECKS PASSED")
