#!/usr/bin/env python3
"""Exact checks of the finite statements in the section on limits of simpler constructions.

 B1  C_7(1,2): the 30 two-factors have 0 or 2 'skew' vertices, but uniform
     transitions would need 7/3 on average.  They correspond to the cyclic binary
     words in the proof: every run of the letter a has length two.
 B2  Octahedron: under every exact-thirds root law the antipode of the root is
     in the antipodal pairing with probability >= 2/3 or exactly 0, never 1/3.
 B3  K5: the Split-Edmonds face misses an exact-thirds root law, even without
     the connectivity requirement.
 B4  K5: for each root pairing, 10 of the 81 markings are avoided by no
     three-colour certificate; for 9 markings this holds for two root pairings.
     The table of words in the paper is compared.
 B5  L(Petersen), clique marking: no integral colouring certificate exists for a
     T law or for Z_p with p different from the clique pairing at the root.
 B6  Doubled triangle, root law T_t: children restricted to conv(T), or to the
     exact-thirds triangle, cannot support it.
Exhaustive searches over explicit finite sets; standard library only.
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations, product
from tsp43lib import (T_law, TWOTHIRDS, Z_law, is_connected, need, pairings,
                      simplex_feasible, stars)

fs = frozenset


def two_factors(n, E):
    st, out = stars(n, E), []

    def go(v, S):
        if v == n:
            out.append(S)
            return
        have = [e for e in st[v] if e in S]
        free = [e for e in st[v] if min(E[e]) >= v]
        k = 2 - len(have)
        if 0 <= k <= len(free):
            for c in combinations(free, k):
                go(v + 1, S | set(c))
    go(0, fs())
    return out


def even_sets(n, E, r):
    """All J (edges anywhere) with even degree at every vertex."""
    st = stars(n, E)
    inner = [i for i, e in enumerate(E) if r not in e]
    for b in range(1 << len(inner)):
        J = {e for k, e in enumerate(inner) if b >> k & 1}
        s = {e for e in st[r] if len(J & set(st[sum(E[e]) - r])) % 2}
        X = fs(J | s)
        if all(len(X & set(x)) % 2 == 0 for x in st):
            yield X


def b1():
    n = 7
    E = [(i, (i + d) % n) for i in range(n) for d in (1, 2)]
    st, hist = stars(n, E), {}
    F = two_factors(n, E)
    for S in F:
        k = 0
        for v in range(n):
            steps = {(sum(E[e]) - 2 * v) % n for e in st[v] if e in S}
            k += steps in ({n - 2, 1}, {n - 1, 2})
        hist[k] = hist.get(k, 0) + 1
    need(len(F) == 30 and hist == {0: 2, 2: 28}, "two-factors of C7(1,2)")
    ix, words = {fs(e): i for i, e in enumerate(E)}, set()
    for a, y in product((0, 1), product((0, 1), repeat=7)):
        if all(y[i] != a or y[i - 1] != y[(i + 1) % 7] for i in range(7)):
            S = {ix[fs((i, (i + 2) % 7))] for i in range(7) if y[i]}
            S |= {ix[fs((i, (i + 1) % 7))] for i in range(7) if a ^ y[i - 1] ^ y[i]}
            words.add(fs(S))
            need(all((y[i - 1], y[i], y[(i + 1) % 7]).count(a) <= 2 for i in range(7)), "runs of length two")
    need(words == set(F), "the words of the proof give exactly the two-factors")
    print("B1  C_7(1,2): 30 two-factors, skew vertices 0 (twice) or 2 (28 times); needed mean 7/3")


def b2():
    E = [e for e in combinations(range(6), 2) if e not in ((0, 1), (2, 3), (4, 5))]
    st, ix = stars(6, E), {e: i for i, e in enumerate(E)}
    anti = [fs((ix[1, 2], ix[1, 3])), fs((ix[1, 4], ix[1, 5]))]
    out = []
    for p in pairings(st[0]):
        axis = fs((ix[0, 2], ix[0, 3])) in p
        for X in even_sets(6, E, 0):
            if any(len(X & set(st[v])) != 2 for v in range(1, 6)):
                continue
            s = X & set(st[0])
            if s in (p[0], p[1]):
                need((X & set(st[1]) in anti) == axis, "antipode, block state")
            elif len(s) == 4:
                need(X & set(st[1]) not in anti, "antipode, full state")
        out.append("2/3" if axis else "0")
    need(sorted(out) == ["0", "0", "2/3"], "octahedron summary")
    print("B2  octahedron: antipodal pairing at the antipode has probability", ", ".join(out))


def b3():
    """Root law Z_p with p = {01,02 | 03,04}; the vertices 1..4 may only be in
    state F or cross mu(v).  Then the edge 13 lies in every admissible even set,
    so its load is 1, while the Split-Edmonds face needs exactly 2/3.  The same
    happens for p' = {01,04 | 02,03} with the edge 24."""
    E = list(combinations(range(5), 2))
    st, ix = stars(5, E), {e: i for i, e in enumerate(E)}
    block = lambda v, a, b: fs((ix[min(v, a), max(v, a)], ix[min(v, b), max(v, b)]))
    mu = {1: (0, 2), 2: (0, 3), 3: (0, 4), 4: (0, 1)}     # one block of mu(v): edges to these
    for (u, w), edge in (((1, 2), (1, 3)), ((1, 4), (2, 4))):      # p and p'
        B1, out = block(0, u, w), []
        B2 = fs(st[0]) - B1
        for X in even_sets(5, E, 0):
            ok = X & set(st[0]) in (B1, B2, B1 | B2)
            for v, (a, b) in mu.items():
                x, m = X & set(st[v]), block(v, a, b)
                ok &= len(x) == 4 or (len(x) == 2 and x not in (m, fs(st[v]) - m))
            if ok:
                out.append(X)
        need(len(out) == 4 and all(ix[edge] in X for X in out), "common edge")
        print("B3  K5, Split-Edmonds face, block {0%d,0%d}: %d admissible even sets, all contain"
              " the edge %d%d" % ((u, w, len(out)) + edge))


def b4():
    E = list(combinations(range(5), 2))
    st = stars(5, E)
    vec, count = [set(), set(), set()], 0
    for col in product(range(3), repeat=9):
        col = (0,) + col
        P = []
        for v in range(5):
            q = [i for i, (a, b) in enumerate(pairings(st[v]))
                 if len({col[e] for e in a}) == 1 == len({col[e] for e in b})]
            if len(q) != 1:
                break
            P.append(q[0])
        else:
            if all(is_connected(range(1, 5), [E[e] for e in range(10) if col[e] != c and 0 not in E[e]])
                   for c in range(3)):
                vec[P[0]].add(tuple(P[1:]))
                count += 1
    table = ["0000 0011 1122 1210 2101 2222", "0120 0211 1000 1102 2012 2221", "0111 0202 1021 1112 2000 2220"]
    need([sorted("".join(map(str, w)) for w in V) for V in vec] == [t.split() for t in table], "table of the paper")
    per, two = [0, 0, 0], 0
    for mu in product(range(3), repeat=4):
        miss = [not any(all(a != b for a, b in zip(mu, w)) for w in V) for V in vec]
        per = [x + y for x, y in zip(per, miss)]
        two += sum(miss) >= 2
        need(sum(miss) < 3, "no marking is missed for all three")
    need(count == 36, "18 colourings up to renaming the other two colours")
    need([len(V) for V in vec] == [6, 6, 6] and per == [10, 10, 10] and two == 9, "K5 count")
    print("B4  K5: 10 of 81 markings missed for each root pairing; 9 missed for two root pairings")


def b5():
    """Exhaustive search over the ten triangles of L(Petersen).

    In an admissible colouring every vertex v of H is ordinary (four colours) or
    lifted along a pairing other than its clique pairing.  Either way the two
    edges of v inside one triangle differ, so each triangle carries three
    different colours: 24 states.  At v = cd let P, Q be the colour pairs in the
    two triangles.  Ordinary means P, Q disjoint; lifted off the clique pairing
    means P = Q without the spare colour 3."""
    out = [(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)]
    B = out + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    inc = [[i for i, e in enumerate(B) if c in e] for c in range(10)]
    order = [0, 1]                               # B[0] = (0, 1) is the root
    while len(order) < 10:                       # next: the triangle with most fixed neighbours
        order.append(max((d for d in range(10) if d not in order),
                         key=lambda d: sum(sum(B[x]) - d in order for x in inc[d])))
    # a state at c gives, for each edge x of B at c, (colour toward y, colour toward z)
    states = list(permutations(range(4), 3))

    def pair(c, st, x):
        """colours of the two triangle edges at x, ordered by the other edge"""
        i = inc[c].index(x)                      # st[k] colours the edge opposite inc[c][k]
        j, k = [t for t in range(3) if t != i]
        return st[k], st[j]                      # edge to inc[c][j], edge to inc[c][k]

    def count(root_ok):
        val, nodes = {}, [0]

        def go(k):
            nodes[0] += 1
            if k == 10:
                return 1
            c, tot = order[k], 0
            for st in states:
                val[c] = st
                good = True
                for x in inc[c]:
                    d = sum(B[x]) - c
                    if d not in val:
                        continue
                    if x == 0:
                        good = root_ok(pair(0, val[0], 0), pair(1, val[1], 0))
                    else:
                        P, Q = set(pair(c, st, x)), set(pair(d, val[d], x))
                        good = not P & Q or (P == Q and 3 not in P)
                    if not good:
                        break
                if good:
                    tot += go(k + 1)
                del val[c]
            return tot
        return go(0), nodes[0]

    tot = 0
    for side, pos in product(range(2), repeat=2):      # T law: the unused port is spare
        n, k = count(lambda P, Q: not set(P) & set(Q) and (P, Q)[side][pos] == 3)
        need(n == 0, "T certificate exists")
        tot += k
    for flip in range(2):                              # Z_p, p one of the two crossing pairings
        n, k = count(lambda P, Q: 3 not in P and P == (Q[::-1] if flip else Q))
        need(n == 0, "Z certificate exists")
        tot += k
    # Control: relax one vertex.  If the root may also be lifted along its clique
    # pairing it uses one colour in each triangle; the search must then succeed.
    need(control(B, inc, order, pair) > 0, "control")
    print("B5  L(Petersen), clique marking: no admissible colouring for 4 T laws and 2 Z laws"
          " (%d nodes); control succeeds" % tot)


def control(B, inc, order, pair):
    free = list(permutations(range(4), 3))
    val = {}

    def go(k):
        if k == 10:
            return 1
        c = order[k]
        opts = free if c > 1 else [s for s in product(range(4), repeat=3)
                                   if len(set(pair(c, s, 0))) == 1 and 3 not in pair(c, s, 0)]
        for s in opts:
            val[c] = s
            good = True
            for x in inc[c]:
                d = sum(B[x]) - c
                if d not in val or d == c:
                    continue
                P, Q = pair(c, s, x), pair(d, val[d], x)
                if x == 0:
                    good = P[0] != Q[0]
                else:
                    P, Q = set(P), set(Q)
                    good = len(P) == 2 == len(Q) and (not P & Q or (P == Q and 3 not in P))
                if not good:
                    break
            if good and go(k + 1):
                return 1
            del val[c]
        return 0
    return go(0)


def b6():
    E = [(0, 1), (0, 1), (0, 2), (0, 2), (1, 2), (1, 2)]
    st = stars(3, E)
    cols = []
    for J in ((), (4,), (5,), (4, 5)):
        for s in ((), (0, 1), (2, 3), (0, 2), (0, 3), (1, 2), (1, 3), (0, 1, 2, 3)):
            X = fs(J + s)
            if any(len(X & set(st[v])) % 2 for v in (1, 2)):
                continue
            for D in ((), (4,), (5,), (4, 5)):
                if not set(D) & set(J) and J + D:
                    cols.append((X, D))
    child = {"T": lambda S: [T_law(S, t) for t in S],
             "Z": lambda S: [Z_law(p) for p in pairings(S)]}
    for kind in "TZ":
        for t in st[0]:
            q = T_law(st[0], t)
            rows, b = {}, []

            def row(key, rhs):
                rows[key] = len(b)
                b.append(rhs)
            row("one", Fr(1))
            for e in (4, 5):
                row(("load", e), TWOTHIRDS)
            for s in {X & set(st[0]) for X, _ in cols} | set(q):
                row(("root", s), q.get(s, Fr(0)))
            for v in (1, 2):
                for s in ({X & set(st[v]) for X, _ in cols}
                          | {s for L in child[kind](st[v]) for s in L}):
                    row(("st", v, s), Fr(0))
            A = []
            for X, D in cols:
                c = {rows["one"]: Fr(1), rows["root", X & set(st[0])]: Fr(1)}
                for e in (4, 5):
                    if e in X or e in D:
                        c[rows["load", e]] = Fr(1 + (e in D))
                for v in (1, 2):
                    c[rows["st", v, X & set(st[v])]] = Fr(1)
                A.append(c)
            for v in (1, 2):
                for L in child[kind](st[v]):
                    A.append({rows["st", v, s]: -x for s, x in L.items()})
            for e in (4, 5):
                A.append({rows["load", e]: Fr(1)})
            need(simplex_feasible(A, b) is None, "restricted children should fail")
    print("B6  doubled triangle: T-only and thirds-only children fail at all four T root laws")


if __name__ == "__main__":
    for f in (b1, b2, b3, b4, b5, b6):
        f()
    print("RESULT: ALL CHECKS PASSED")
