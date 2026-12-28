#!/usr/bin/env python3
"""Pooling the outcomes of all one-spare matchings (Section 9 of the paper).

The two examples and their markings are those of verify_spare.py.  An outcome is a pair
(X, D): X = J + s is the set of edges of odd multiplicity, D the set of doubled edges.
It is a k-spare outcome if it comes from a pair (N, L) with at most k edges that may be
doubled and from a perfect matching of G(N, L').

 Q1  The k-spare outcomes are listed twice: from the definition (all N, all perfect
     matchings of G) and by completing even sets vertex by vertex and testing whether a
     suitable N exists.  Both lists agree.
 Q2  Ten vertices, case T, k = 1: the functional Phi of the paper is nonnegative on
     every outcome, but its mean under any law as required is at most -4/3.
 Q3  Nine vertices, case S, k = 1: the three outcomes printed in the paper, each with
     probability 1/3, are a node law that avoids the marking, with root law on the side.
 Q4  Ten vertices, k = 2: three outcomes that do the same for the target T_t.
Exact arithmetic, standard library only.
"""
import json
import os
from fractions import Fraction as Fr
from itertools import combinations
from tsp43lib import T_law, Z_law, check_node_law, is_atom, is_connected, need, pairings, stars
from verify_spare import cubic, matchings

HERE = os.path.dirname(os.path.abspath(__file__))
fs = frozenset


class Example:
    def __init__(self, d):
        self.n, self.E, self.r = d["n"], [tuple(e) for e in d["E"]], d["root"]
        need(is_atom(self.n, self.E), "atom")
        self.ix = {fs(e): i for i, e in enumerate(self.E)}
        self.st = stars(self.n, self.E)
        self.t = d.get("t")
        self.W = [v for v in range(self.n) if v != self.r]
        self.half = {int(v): fs(self.edge(int(v), w) for w in b[0]) for v, b in d["mark"].items()}
        need(sorted(self.half) == self.W, "a mark at every vertex")
        self.mark = dict(self.half)
        if self.t is None:
            self.half[self.r] = fs(self.edge(self.r, w) for w in d["alpha"][0])
        taken = {self.r} | (set() if self.t is None else set(self.E[self.t]))
        self.spare = [i for i, e in enumerate(self.E) if not taken & set(e)]

    def edge(self, u, v):
        return self.ix[fs((u, v))]

    def name(self, S):
        return " ".join("%d%d" % self.E[i] for i in sorted(S, key=lambda i: self.E[i]))

    def joined(self, X, D):
        return is_connected(self.W, [self.E[i] for i in X | D if self.r not in self.E[i]])

    def spares(self, k):
        """All matchings of at most k spare edges."""
        for j in range(k + 1):
            for N in combinations(self.spare, j):
                if len({v for i in N for v in self.E[i]}) == 2 * j:
                    yield fs(N)

    def by_definition(self, k):
        out, base = set(), fs() if self.t is None else fs((self.t,))
        for N in self.spares(k):
            cov = {v for i in N | base for v in self.E[i]}
            G = cubic(self.n, self.E, N | base, {v: h for v, h in self.half.items() if v not in cov})
            for M in matchings(G):
                X = fs(i for i in range(2 * self.n) if i not in N | base and "e%d" % i not in M)
                out |= {(X, D) for D in subsets(N) if self.joined(X, D)}
        return out

    def by_even_sets(self, k):
        out, base = set(), set() if self.t is None else set(self.E[self.t])
        for X in self.even_sets(0, fs()):
            state = lambda v: X & set(self.st[v])
            block = lambda v: state(v) in (self.half[v], fs(self.st[v]) - self.half[v])
            if self.t in X or (self.t is None and block(self.r)):
                continue
            must = {v for v in self.W if block(v)}
            for N in self.spares(k):
                if not N & X and must <= base | {v for i in N for v in self.E[i]}:
                    out |= {(X, D) for D in subsets(N) if self.joined(X, D)}
        return out

    def even_sets(self, v, X):
        """All X with two or four edges at every vertex."""
        if v == self.n:
            yield X
            return
        later = [i for i in self.st[v] if self.E[i][0] + self.E[i][1] - v > v]
        for add in subsets(later):
            if len(X & set(self.st[v])) + len(add) in (2, 4):
                yield from self.even_sets(v + 1, X | add)

    def law(self, outcomes):
        """Check three outcomes of probability 1/3; returns the law at the root."""
        at_r = set(self.st[self.r])
        root, acc = check_node_law(self.n, self.E, self.r, [(Fr(1, 3), X - at_r, D) for X, D in outcomes])
        for v in self.W:
            m = [i for i, p in enumerate(pairings(self.st[v])) if self.mark[v] in p]
            need(set(m) <= acc[v], "marking avoided")
        for s in root:
            need(sum(X & at_r == s for X, _ in outcomes) == 3 * root[s], "root state")
        return root


def subsets(S):
    S = sorted(S)
    return [fs(c) for k in range(len(S) + 1) for c in combinations(S, k)]


def edges(ex, text):
    return fs(ex.edge(int(a), int(b)) for a, b in text.split())


def phi(ex, X, D):
    """The functional of the paper on the ten-vertex example."""
    crosses = lambda v: len(X & set(ex.st[v])) == 2 and len(X & ex.mark[v]) == 1
    mult = lambda text: sum((i in X) + 2 * (i in D) for i in edges(ex, text))
    return (-4 - 4 * (ex.edge(0, 4) in X) - (ex.edge(0, 6) in X) - (ex.edge(0, 7) in X)
            - 3 * crosses(1) - 4 * crosses(2) - 4 * crosses(3) - 2 * crosses(4) - crosses(5)
            + 2 * sum(crosses(v) for v in (6, 7, 8, 9))
            + 2 * mult("14 58 59") + mult("26 27 28 29 36 37 38 39 46 47"))


def main():
    with open(os.path.join(HERE, "data", "spare_certificates.json")) as fh:
        S, T = [Example(d) for d in json.load(fh)]
    need(S.t is None and T.t == T.edge(0, 5), "cases S and T")
    need(T.mark[5] in (edges(T, "05 15"), edges(T, "58 59")), "the mark at 5")
    pool = {}
    for name, ex, k in (("S", S, 1), ("T", T, 1), ("T", T, 2)):
        pool[name, k] = ex.by_definition(k)
        need(pool[name, k] == ex.by_even_sets(k), "both enumerations agree")
    print("Q1  outcomes: case S, one spare edge %d; case T, one %d, two %d; two enumerations agree"
          % (len(pool["S", 1]), len(pool["T", 1]), len(pool["T", 2])))

    values = [phi(T, X, D) for X, D in pool["T", 1]]
    need(min(values) == 0, "Phi >= 0 on all one-spare outcomes")
    mean = -4 + Fr(2, 3) * (-4 - 1 - 1 - 3 - 4 - 4 - 2 - 1 + 2 * 4 + 2 * 3 + 10)
    need(mean == Fr(-4, 3), "mean")
    need(min(phi(T, X, D) for X, D in pool["T", 2]) < 0, "Phi is negative with two spare edges")
    print("Q2  ten vertices: Phi >= 0 on all %d outcomes (0 on %d of them), required mean at most %s"
          % (len(values), values.count(0), mean))

    three = [(edges(S, a), edges(S, b)) for a, b in PRINTED]
    need(all(o in pool["S", 1] for o in three), "one-spare outcomes")
    need(S.law(three) in [Z_law(p) for p in pairings(S.st[S.r]) if S.half[S.r] not in p], "a thirds law on the side")
    print("Q3  nine vertices: three pooled one-spare outcomes form a law as required")

    three = [(edges(T, a), edges(T, b)) for a, b in TWO]
    need(all(o in pool["T", 2] for o in three), "two-spare outcomes")
    need(T.law(three) == T_law(T.st[0], T.t), "root law T_t")
    print("Q4  ten vertices: three two-spare outcomes form a law with root law T_t")


# edges of odd multiplicity; doubled edges
PRINTED = [("03 06 13 15 16 18 24 25 27 28 36 37 46", "58"),
           ("04 06 13 18 25 27 36 48 57", "07"),
           ("03 04 15 16 24 28 37 46 48 57", "")]
TWO = [("06 07 14 15 26 28 38 39 47 59", ""),
       ("04 07 14 18 26 27 28 29 36 38 58 59", ""),
       ("04 06 15 18 27 29 36 39 47 58", "19")]

if __name__ == "__main__":
    main()
    print("RESULT: ALL CHECKS PASSED")
