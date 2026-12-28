#!/usr/bin/env python3
"""Marked children that defeat the second criterion (Section 7, first part).

The antiprism A_n is C_n(1,2) with vertices 0..n-1 and root 0; A_6 is the octahedron.
Every outcome (J + s, D) with the required root state is listed, by brute force over all
even sets, and the inequality used in the paper is checked on each of them.  b_v is 1 if
the state at v is bad and a_v = (degree of v - 2)/2, with doubled edges counted twice.

 O1  A_6, mark {1,4 | 2,5} at 3, s = {01,04}:  b_3 + a_1 + a_4 >= 1, also if all other
     children are single vertices and any edges between them may be doubled.
 O2  A_6, marks {2,3 | 0,5} at 1 and {1,3 | 0,4} at 2:  b_1 + b_2 + a_3 >= 1 for
     s = {01,02}, and b_1 + b_2 + a_4 >= 1 for s = {01,04}; every pairing at the root is
     crossed by one of these two pairs.
 O3  A_n for n <= 10 and each triangle that avoids the root, marked by separating
     triangle edges from the others: some child of the triangle is bad.
 O4  A_6, marks {2,5 | 0,3} at 1 and {1,4 | 0,3} at 2: the free demand holds at
     beta = 0 (six cycles) and forces beta = 0.
 O5  A_8, marks {0,1 | 3,4} at 2 and {2,6 | 3,5} at 4: the free demand holds at
     beta = 1/4 (twelve stored laws) and forces beta >= 1/4.
The conclusions for beta follow by taking expectations.  Standard library only.
"""
import json
import os
from fractions import Fraction as Fr
from itertools import combinations
from tsp43lib import is_atom, is_connected, need, pairings, stars

HERE = os.path.dirname(os.path.abspath(__file__))
fs = frozenset


class Antiprism:
    def __init__(self, n):
        self.n = n
        self.E = [(u, v) for u, v in combinations(range(n), 2) if (v - u) % n in (1, 2, n - 1, n - 2)]
        need(is_atom(n, self.E), "atom")
        self.ix = {fs(e): i for i, e in enumerate(self.E)}
        self.st = [fs(s) for s in stars(n, self.E)]
        self.sets = None

    def at(self, v, ends):
        return fs(self.ix[fs((v, w))] for w in ends)

    def even(self):
        """All sets with an even number of edges at every vertex and a nonempty root state,
        by completing the vertices in order.  There are 2^(n+1) - 2^(n-2) of them: even sets
        form the cycle space, and those avoiding the root the cycle space of A_n - 0."""
        if self.sets is None:
            def go(v, X):
                if v == self.n:
                    yield X
                    return
                later = [i for i in self.st[v] if self.E[i][0] == v]
                for k in range(len(later) + 1):
                    if (len(X & self.st[v]) + k) % 2 == 0:
                        for add in combinations(later, k):
                            yield from go(v + 1, X.union(add))
            self.sets = [X for X in go(0, fs()) if X & self.st[0]]
            need(len(set(self.sets)) == len(self.sets) == 2 ** (self.n + 1) - 2 ** (self.n - 2), "number of even sets")
        return self.sets

    def outcomes(self, s, large):
        """All (X, D) with (B1): X even with state s at 0 (None: any), D avoids X, the
        root and the large children, X + D connected on the other vertices."""
        W = range(1, self.n)
        free = [i for i, e in enumerate(self.E) if not set(e) & (large | {0})]
        for X in self.even():
            if s is not None and X & self.st[0] != s:
                continue
            if any(not X & self.st[v] for v in large):
                continue
            rest = [i for i in free if i not in X]
            for k in range(len(rest) + 1):
                for D in combinations(rest, k):
                    if is_connected(W, [self.E[i] for i in X | set(D) if 0 not in self.E[i]]):
                        yield X, fs(D)


def bad(A, X, v, block):
    x = X & A.st[v]
    return int(x in (block, A.st[v] - block, A.st[v]))


def excess(A, X, D, v):
    return Fr(len(X & A.st[v]) + 2 * len(D & A.st[v]) - 2, 2)


def o1():
    A, count = Antiprism(6), []
    U, m = A.at(0, (1, 4)), A.at(3, (1, 4))
    for large in ({3}, {1, 2, 3, 4, 5}):
        val = [bad(A, X, 3, m) + excess(A, X, D, 1) + excess(A, X, D, 4) for X, D in A.outcomes(U, large)]
        need(min(val) == 1, "one mark")
        count.append(len(val))
    print("O1  octahedron, one mark: %d outcomes with single vertices, %d with large children, minimum 1" % tuple(count))


def o2():
    A, L = Antiprism(6), {1, 2, 3, 4, 5}
    m1, m2, k = A.at(1, (2, 3)), A.at(2, (1, 3)), 0
    for s, v in (((1, 2), 3), ((1, 4), 4)):
        val = [bad(A, X, 1, m1) + bad(A, X, 2, m2) + excess(A, X, D, v) for X, D in A.outcomes(A.at(0, s), L)]
        need(min(val) == 1, "two marks")
        k += len(val)
    need(all(any(A.at(0, s) not in p for s in ((1, 2), (1, 4))) for p in pairings(A.st[0])), "every axis")
    print("O2  octahedron, two marks: %d outcomes, minimum 1 for both pairs; no axis removes both" % k)


def o3():
    k = 0
    for n in (6, 8, 10):
        A = Antiprism(n)
        for T in combinations(range(1, n), 3):
            if all(fs(e) in A.ix for e in combinations(T, 2)):
                block = {v: A.at(v, [w for w in T if w != v]) for v in T}
                need(all(sum(bad(A, X, v, block[v]) for v in T) >= 1 for X in A.even()
                         if all(X & A.st[v] for v in T)), "triangle")
                k += 1
    print("O3  %d triangles that avoid the root: always a bad child" % k)


def o4():
    A, L = Antiprism(6), {1, 2, 3, 4, 5}
    m = {1: A.at(1, (2, 5)), 2: A.at(2, (1, 4))}
    K = fs(i for i, (u, v) in enumerate(A.E) if (u in (0, 4, 5)) != (v in (0, 4, 5)))
    need(len(K) == 6, "six-edge cut")
    val = [sum(bad(A, X, v, b) for v, b in m.items()) + Fr(len(X & K), 2) for X, _ in A.outcomes(A.at(0, (1, 2)), L)]
    need(min(val) == 3, "functional at least 3")
    # E(b_1 + b_2) <= 2 beta and E|X & K| <= 3 + 3(1 - 2 beta), so 3 <= 3 - beta
    pairs = set()
    for c in ZERO:
        cyc = [int(x) for x in c]
        X = fs(A.ix[fs(e)] for e in zip(cyc, cyc[1:] + cyc[:1]))
        need(sorted(cyc) == list(range(6)) and len(X) == 6, "Hamiltonian cycle")
        need(not any(bad(A, X, v, b) for v, b in m.items()), "marks crossed")
        pairs.add(X & A.st[0])
    need(len(pairs) == 6, "all six pairs at the root")
    print("O4  octahedron, two marks: %d outcomes force beta = 0; six Hamiltonian cycles for beta = 0" % len(val))


ZERO = ["015342", "012354", "012345", "021354", "021345", "042315"]


def o5():
    A, L = Antiprism(8), set(range(1, 8))
    m = {2: A.at(2, (0, 1)), 4: A.at(4, (2, 6))}
    val = [sum(bad(A, X, v, b) for v, b in m.items()) + excess(A, X, D, 3) + excess(A, X, D, 7)
           for X, D in A.outcomes(A.at(0, (2, 7)), L)]
    need(min(val) == 1, "functional at least 1")
    with open(os.path.join(HERE, "data", "antiprism8_two_marks.json")) as fh:
        laws = json.load(fh)
    want = {(p, k) for p in combinations((1, 2, 6, 7), 2) for k in (0, 1)}
    need(sorted((tuple(p), k) for p, k, _ in laws) == sorted(want), "twelve targets")
    F = A.st[0]
    for p, mixed, law in laws:
        W, root, wrong = [Fr(1)] * 16, {}, {v: Fr(0) for v in m}
        for mask, w in law:
            X, w = fs(i for i in range(16) if mask >> i & 1), Fr(w)
            need(w > 0 and mask < 1 << 16 and all(len(X & s) in (2, 4) for s in A.st), "even")
            need(is_connected(range(1, 8), [A.E[i] for i in X if 0 not in A.E[i]]), "connected")
            root[X & F] = root.get(X & F, 0) + w
            for i in X:
                W[i] -= w
            for v, b in m.items():
                wrong[v] += w * bad(A, X, v, b)
        g = A.at(0, p)
        need(root == ({g: Fr(3, 4), F: Fr(1, 4)} if mixed else {g: Fr(1)}), "root law")
        need(min(W) >= 0 and max(wrong.values()) <= Fr(1, 4), "loads and marks")
        for S in range(1, 1 << 7):
            cut = [i for i, (u, v) in enumerate(A.E) if (S >> u ^ S >> v) & 1]
            need(sum(W[i] for i in cut) >= Fr(3, 2), "cuts")
            for v in range(8):
                rest = [i for i in cut if v not in A.E[i]]
                if rest:                            # both sides nonempty without v
                    need(sum(W[i] for i in rest) >= Fr(3, 4), "cuts after deleting a vertex")
    print("O5  A_8, two marks: %d outcomes force beta >= 1/4; twelve laws for beta = 1/4" % len(val))


if __name__ == "__main__":
    for check in (o1, o2, o3, o4, o5):
        check()
    print("RESULT: ALL CHECKS PASSED")
