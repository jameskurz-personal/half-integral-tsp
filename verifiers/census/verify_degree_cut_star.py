#!/usr/bin/env python3
"""The bound 8761/6000 for single atoms (Section 10 of the paper): the finite parts.

Put F = d_U + d_V + det R as in the lemma on six-edge stars.  The lemma needs F < 11/250
on the domain 1/2 <= p <= 1, 0 <= rho <= 1/2, given the inequalities proved in the paper.

 D1  The recursion printed in the paper: 8,668 boxes, with the stated number at each depth.
 D2  A second subdivision with other comparison values and another test of the last
     inequality (a quadratic in v): 4,892 rectangles that cover the domain.
 D3  The constants: 8761/6000, the term 4283/(6000 n) and the comparison with 5841/4000.
 D4  The prism over K_{3,3}: all trees of the limiting law, marginals 1/3 and activities
     3/4, 3/4, 41/54, 41/54, 41/54.
 D5  Activities from signed determinants agree with sums over all trees, and the method of
     conditional expectations works, on the prism and on K_5 (odd order).
D1 and D2 share the reduction to (p, rho), which is proved by hand.  D4 and D5 are examples.
Exact arithmetic, standard library only.
"""
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations
from tsp43lib import components, is_atom, need

BOUND, CAP = Fr(11, 250), Fr(159, 500)
DEPTHS = {2: 4, 3: 18, 4: 49, 5: 264, 6: 26, 7: 67, 8: 208, 9: 702, 10: 2482, 11: 3280, 12: 1568}


def weight_cap(l, h):
    """Upper bound for the squared entries of a_U / |a_U| when p >= l, p <= h."""
    w = (CAP if h <= Fr(27, 50) else Fr(1, 3)) / l
    need(Fr(1, 3) <= w < 1, "w")
    return w


def accept(l, h, d, e):
    """The test of the paper on the box [l, h] x [d, e]."""
    H = Fr(3, 5) ** 5
    if h < 1:
        w, m = weight_cap(l, h), e / (1 - h)
        for j in (Fr(1, 8), Fr(3, 20)):
            f, g = 1 - 2 * j, (1 + 2 * j) / 3
            L = max(0, (2 / g - 2) / w, (2 / g - 2 / f) / (1 - w))
            H = min(H, f * g ** 3 * ((1 + 1 / f + 1 / g + L * m) / 5) ** 5)
    S0, T0 = 2 * l - 1 + 2 * (1 - l) * d, 1 - 2 * h + 2 * h * d
    B, A = (1 - l + l * e) ** 2, 1 - 2 * d
    Z = H / A
    if max(0, -T0) * B >= BOUND:
        return False
    if S0 * Z >= T0 * B * B:
        return H - S0 * Z / B - T0 * B < BOUND
    return H < BOUND or (H - BOUND) ** 2 < 4 * S0 * Z * T0


def d1():
    need(5 * CAP ** 2 > Fr(27, 50) ** 2 + Fr(23, 50) ** 2, "the cap on one coordinate")
    need(Fr(1, 27) < BOUND, "the cases settled first")
    count, unprocessed = Counter(), [(Fr(1, 2), Fr(1), Fr(0), Fr(1, 2), 0)]
    while unprocessed:
        l, h, d, e, k = unprocessed.pop()
        if accept(l, h, d, e):
            count[k] += 1
            continue
        need(k < 16, "depth")
        x, y = (l + h) / 2, (d + e) / 2
        unprocessed += [(a, b, c, g, k + 1) for a, b in ((l, x), (x, h)) for c, g in ((d, y), (y, e))]
    need(dict(count) == DEPTHS, "numbers of boxes")
    need(sum(Fr(c, 4 ** k) for k, c in count.items()) == 1, "the boxes fill the domain")
    print("D1  F < 11/250: %d boxes, depth at most %d" % (sum(count.values()), max(count)))


def accept2(l, h, d, e):
    H = Fr(3, 5) ** 5
    if h < 1:
        w, m = weight_cap(l, h), e / (1 - h)
        for f in (Fr(7, 10), Fr(3, 4), Fr(4, 5)):
            g = (2 - f) / 3
            # sum of the five quotients, linear in (k_1, k_2); maximum at a corner of the
            # triangle k_1, k_2 >= 0, w k_1 + (1 - w) k_2 <= m
            total = [1 - 2 * a + (1 - 2 * b) / f + (1 + 2 * a + 2 * b) / g for a, b in ((0, 0), (m / w, 0), (0, m / (1 - w)))]
            H = min(H, f * g ** 3 * (max(total) / 5) ** 5)
    S0, T0, A = l - (1 - l) * (1 - 2 * d), 1 - h - h * (1 - 2 * d), 1 - 2 * d
    B = (1 - l * (1 - e)) ** 2
    if max(0, -T0) * B >= BOUND:
        return False
    # want P(v) = T_0 v^2 + (BOUND - H) v + S_0 H / A > 0 for 0 < v <= B
    P = lambda v: T0 * v * v + (BOUND - H) * v + S0 * H / A
    if T0 <= 0:
        return P(B) > 0                             # concave, and P(0) >= 0
    if H < BOUND:
        return True
    a = min(B, (H - BOUND) / (2 * T0))              # minimum of the convex function on [0, B]
    return P(a) > 0


def d2():
    unprocessed, area, count = [(Fr(1, 2), Fr(1), Fr(0), Fr(1, 2))], Fr(0), 0
    while unprocessed:
        l, h, d, e = unprocessed.pop()
        if accept2(l, h, d, e):
            area += (h - l) * (e - d)
            count += 1
        elif h - l >= 2 * (e - d):
            x = (l + h) / 2
            unprocessed += [(l, x, d, e), (x, h, d, e)]
        else:
            need(e - d > Fr(1, 10 ** 6), "depth")
            y = (d + e) / 2
            unprocessed += [(l, h, d, y), (l, h, y, e)]
    need(area == Fr(1, 4), "the rectangles fill the domain")
    print("D2  second subdivision: %d rectangles" % count)


def d3():
    q = (3 + BOUND) / 4
    need(q == Fr(761, 1000) and Fr(4, 3) + q / 6 == Fr(8761, 6000), "constant")
    need((2 + 3 * q) / 6 == Fr(4283, 6000), "odd orders")
    for n in range(5, 100, 2):                      # expected cost at odd order, for C = 2
        M0, e0, a = Fr(n - 1, 2 * n), Fr(1, n), Fr(1, n)
        need(1 + (2 + q) * (M0 - e0) / 3 + (e0 + a) / 3 == Fr(8761, 6000) - Fr(4283, 6000 * n), "odd orders")
        need(Fr(5841, 4000) - Fr(8569, 12000 * n) - Fr(8761, 6000) + Fr(4283, 6000 * n) == Fr(n - 3, 12000 * n),
             "comparison at odd orders")
    need(Fr(5841, 4000) - Fr(8761, 6000) == Fr(1, 12000), "comparison")
    need(Fr(4, 3) + Fr(41, 54) / 6 == Fr(473, 324), "limit of the method")
    print("D3  4/3 + q/6 = 8761/6000 for q = 761/1000, and 4/3 + (41/54)/6 = 473/324")


def det(A):
    """Fraction-free elimination for an integer matrix."""
    A, sign, prev = [list(r) for r in A], 1, 1
    for i in range(len(A) - 1):
        k = next((k for k in range(i, len(A)) if A[k][i]), None)
        if k is None:
            return 0
        if k != i:
            A[i], A[k], sign = A[k], A[i], -sign
        for a in range(i + 1, len(A)):
            for b in range(i + 1, len(A)):
                A[a][b] = (A[i][i] * A[a][b] - A[a][i] * A[i][b]) // prev
        prev = A[i][i]
    return sign * A[-1][-1] if A else 1


class Contracted:
    """An atom, a matching M of ordinary pairs (contracted) and single vertices.
    weight: positive integers on the remaining edges A; light: edges of the prism that
    get weight eps -> 0, so that a tree has exactly two of them."""

    def __init__(self, n, E, M, drop, weight, light):
        need(is_atom(n, E), "atom")
        self.M = M
        self.A = [e for e in E if e not in M and e not in drop]
        group = list(M) + [(v,) for v in range(n) if all(v not in e for e in M)]
        self.k = len(group)
        ix = {v: i for i, g in enumerate(group) for v in g}
        self.ends = [(ix[u], ix[v]) for u, v in self.A]
        self.w = [weight(*e) for e in self.ends]
        self.light = {i for i, e in enumerate(self.A) if light(e)}
        self.need_light = 2 if self.light else 0
        self.triples = [tuple({i for i, e in enumerate(self.A) if v in e} for v in pair) for pair in M]
        self.trees = []
        for T in combinations(range(len(self.A)), self.k - 1):
            if len(self.light & set(T)) == self.need_light and \
                    len(set(components(range(self.k), [self.ends[i] for i in T]).values())) == 1:
                p = 1
                for i in T:
                    p *= self.w[i]
                self.trees.append((set(T), p))
        self.total = sum(p for _, p in self.trees)

    def mean(self, f):
        return Fr(sum(p * f(T) for T, p in self.trees), self.total)

    def tree_sum(self, yes, no, signs):
        """Sum over trees containing yes and avoiding no of weight times (-1)^|T & signs|."""
        merge = components(range(self.k), [self.ends[i] for i in yes])
        if len(set(merge.values())) != self.k - len(yes):
            return 0
        ix = {v: i for i, v in enumerate(sorted(set(merge.values())))}

        def value(eps):
            m = [[0] * len(ix) for _ in ix]
            for i, (a, b) in enumerate(self.ends):
                a, b = ix[merge[a]], ix[merge[b]]
                if i in yes or i in no or a == b:
                    continue
                c = self.w[i] * (-1 if i in signs else 1) * (eps if i in self.light else 1)
                m[a][a] += c
                m[b][b] += c
                m[a][b] -= c
                m[b][a] -= c
            return det([r[1:] for r in m[1:]])
        scale = (-1) ** len(signs & yes)
        for i in yes:
            scale *= self.w[i]
        if not self.light:
            return scale * value(1)
        # every tree has at least two light edges; coefficient of eps^2, by interpolation
        k = self.need_light - len(self.light & yes)
        if k < 0:
            return 0
        pts = range(0, 7)
        ys = [Fr(value(x)) for x in pts]
        coeff = [Fr(0)] * 7
        for i in pts:                               # Lagrange polynomials
            poly = [Fr(1)]
            for j in pts:
                if j != i:
                    poly = [(poly[t - 1] if t else 0) - (j * poly[t] if t < len(poly) else 0)
                            for t in range(len(poly) + 1)]
                    poly = [c / (i - j) for c in poly]
            coeff = [a + ys[i] * b for a, b in zip(coeff, poly)]
        need(all(c == 0 for c in coeff[:k]), "no tree with fewer light edges")
        return scale * coeff[k]


def inactive(T, U, V):
    return len(T & U) % 2 == 1 and len(T & V) % 2 == 1


def d4_d5():
    k33 = [(i, j) for i in range(3) for j in range(3, 6)]
    prism = sorted(k33 + [(a + 6, b + 6) for a, b in k33] + [(i, i + 6) for i in range(6)])
    # rungs matched, rung 0-6 distinguished; its ends are light
    P = Contracted(12, prism, [(i, i + 6) for i in range(1, 6)], [(0, 6)], lambda a, b: 1, lambda e: 0 in e or 6 in e)
    # K_5: vertex 4 missed by M_0 = {01, 23}, edge 01 dropped; weights with marginals 1/3
    K = Contracted(5, list(combinations(range(5), 2)), [(2, 3)], [], lambda a, b: 3 if 0 in (a, b) else 2, lambda e: False)
    out = []
    for name, X in (("prism", P), ("K_5", K)):
        need(all(X.mean(lambda T: i in T) == Fr(1, 3) for i in range(len(X.A))), "marginals 1/3")
        act = [X.mean(lambda T: not inactive(T, U, V)) for U, V in X.triples]
        need(all(len(U) == len(V) == 3 and U | V == {i for i, e in enumerate(X.ends) if j in e}
                 for j, (U, V) in enumerate(X.triples)), "stars of six edges")
        need(max(act) < Fr(761, 1000), "activity below q")
        out.append((name, act))
        # conditional expectations, for costs that are not uniform
        cost = [1 + (19 * i + 11) % 31 for i in range(len(X.A))]
        pair = [1 + (7 * i + 3) % 13 for i in range(len(X.M))]
        value = lambda T: sum(cost[i] for i in T) + sum(Fr(c, 3) for c, (U, V) in zip(pair, X.triples)
                                                        if not inactive(T, U, V))

        def mean(yes, no):
            z = X.tree_sum(yes, no, set())
            if z == 0:
                return 0, None
            t = sum(cost[i] * X.tree_sum(yes | {i}, no, set()) for i in range(len(X.A)) if i not in no)
            for c, (U, V) in zip(pair, X.triples):
                t += Fr(c, 12) * (3 * z + X.tree_sum(yes, no, U) + X.tree_sum(yes, no, V) - X.tree_sum(yes, no, U | V))
            return z, Fr(t) / z
        yes, no = set(), set()
        z, start = mean(yes, no)
        need(z == X.total and start == X.mean(value), "determinants agree with the sum over trees")
        now = start
        for i in range(len(X.A)):
            (a, u), (b, v) = mean(yes | {i}, no), mean(yes, no | {i})
            if a and (not b or u <= v):
                yes, now2 = yes | {i}, u
            else:
                no, now2 = no | {i}, v
            need(now2 <= now, "no larger mean")
            now = now2
        need(any(T == yes for T, _ in X.trees) and value(yes) == now <= start, "a tree at most the mean")
    need(out[0][1] == [Fr(3, 4)] * 2 + [Fr(41, 54)] * 3 and out[1][1] == [Fr(3, 4)], "activities")
    print("D4  prism over K_{3,3}: activities %s" % ", ".join(map(str, out[0][1])))
    print("D5  signed determinants and conditional expectations agree with all trees (prism, K_5)")


if __name__ == "__main__":
    d1()
    d2()
    d3()
    d4_d5()
    print("RESULT: ALL CHECKS PASSED")
