#!/usr/bin/env python3
"""End-to-end tour laws, checked with a program that uses none of the theory.

A law is a probability distribution on multigraphs of a 4-regular multigraph G.
The checker verifies, exactly: total mass 1; every outcome is spanning,
connected and has all degrees even and positive; every edge copy has expected
multiplicity at most 2/3.  By Lemma 2.1 of the paper these conditions imply that the
point has gap <= 4/3.  The checker does not classify the hierarchies.

Part 1 replays stored laws: necklaces of doubled cycles, C_7(1,2) with a K_5 in
each of its six children, and random nested mixtures of doubled cycles with
atoms on 5 to 8 vertices.
Part 2 builds laws from scratch for random hierarchies of doubled cycles, using
only the explicit two-line law of the cycle lemma in the paper, and checks them.
Standard library only.
"""
import json
import os
import random
from fractions import Fraction as Fr
from itertools import combinations
from tsp43lib import THIRD, TWOTHIRDS, is_connected, need

HERE = os.path.dirname(os.path.abspath(__file__))
HALF = Fr(1, 2)


def check(n, E, law):
    deg = [0] * n
    for u, v in E:
        need(u != v, "loop")
        deg[u] += 1
        deg[v] += 1
    need(deg == [4] * n, "not 4-regular")
    total, load = Fr(0), [Fr(0)] * len(E)
    for w, J, D in law:
        w = Fr(w)
        need(all(type(e) is int and 0 <= e < len(E) for e in list(J) + list(D)), "edge numbers")
        need(w > 0 and len(set(J) | set(D)) == len(J) + len(D), "J and D overlap")
        total += w
        d = [0] * n
        for e, k in [(e, 1) for e in J] + [(e, 2) for e in D]:
            load[e] += k * w
            d[E[e][0]] += k
            d[E[e][1]] += k
        need(all(x > 0 and x % 2 == 0 for x in d), "degrees")
        need(is_connected(range(n), [E[e] for e in list(J) + list(D)]), "connected")
    need(total == 1 and max(load) <= TWOTHIRDS, "mass or load")


# ---------------------------------------------------------------- Part 2
class Part:
    """A leaf (one vertex) or X = A u B joined by two edges m, n (binarised cycle)."""

    def __init__(self, bd, m=None, n=None, A=None, B=None):
        self.bd, self.m, self.n, self.A, self.B = bd, m, n, A, B


def random_part(rng, bd, size, E):
    if size == 1:
        v = E["next"]
        E["next"] += 1
        for e in bd:
            E["ends"].setdefault(e, []).append(v)
        return Part(bd)
    m, n = E["edges"], E["edges"] + 1
    E["edges"] += 2
    bd = bd[:]
    rng.shuffle(bd)
    k = rng.randint(1, size - 1)
    A = random_part(rng, bd[:2] + [m, n], k, E)
    B = random_part(rng, bd[2:] + [m, n], size - k, E)
    return Part(bd, m, n, A, B)


def glue(cols, part, pool):
    """Attach to each column (w, X, D) an inner outcome of `part` drawn from the
    realisations in pool[state].  Only marginals matter, so couple greedily."""
    bd, out = frozenset(part.bd), []
    for w, X, D in cols:
        q = pool[X & bd]
        while w:
            t = min(w, q[-1][0])
            out.append((t, X | q[-1][1], D | q[-1][2]))
            w -= t
            q[-1][0] -= t
            if not q[-1][0]:
                q.pop()
    need(all(not q for q in pool.values()), "state laws agree")
    return out


def realise(X, target):
    """A law on (w, T, D) for the part X; T contains the state at the boundary.
    target = ('T', t) or ('Z', block, block) with a pairing crossing the axis."""
    f = frozenset
    if X.A is None:
        if target[0] == "T":
            return [(THIRD, f(c), f()) for c in combinations([e for e in X.bd if e != target[1]], 2)]
        return [(THIRD, f(target[1]), f()), (THIRD, f(target[2]), f()), (THIRD, f(X.bd), f())]
    m, n, A, B = X.m, X.n, X.A, X.B
    if target[0] == "Z":
        b1, b2 = f(target[1]), f(target[2])
        cols = [(THIRD * HALF, b | {e}, f()) for b in (b1, b2) for e in (m, n)]
        cols += [(THIRD * HALF, b1 | b2, f([e])) for e in (m, n)]
        wantA = wantB = [(HALF, ("T", m)), (HALF, ("T", n))]
    else:
        t = target[1]
        if t not in A.bd:
            A, B = B, A
        p1 = next(e for e in A.bd if e not in (t, m, n))
        p2, q2 = [e for e in B.bd if e not in (m, n)]
        # B needs a point of the side of its thirds triangle opposite {p2q2|mn};
        # take the corner that B can realise.
        x, y = (m, n)
        if B.A is not None:
            axis = {f(e for e in B.bd if e in B.A.bd), f(e for e in B.bd if e in B.B.bd)}
            if f((p2, x)) in axis:
                x, y = y, x
        cols = [(THIRD, f((p1, p2, x)), f()), (THIRD, f((p1, q2, y)), f()),
                (THIRD, f((p2, q2, m, n)), f())]
        wantA, wantB = [(Fr(1), ("T", t))], [(Fr(1), ("Z", (p2, x), (q2, y)))]
    for P, want in ((A, wantA), (B, wantB)):
        if P.A is None:
            continue
        pool = {}
        for lam, g in want:
            for w, T, D in realise(P, g):
                pool.setdefault(T & f(P.bd), []).append([lam * w, T, D])
        cols = glue(cols, P, pool)
    return cols


def main():
    with open(os.path.join(HERE, "data", "tour_laws.json")) as fh:
        for fam in json.load(fh):
            for r in fam["laws"]:
                check(r["n"], r["E"], r["law"])
            print("stored: %4d laws, n <= %d  (%s)"
                  % (len(fam["laws"]), max(r["n"] for r in fam["laws"]), fam["family"]))
    rng, big, supp = random.Random(43), 0, 0
    for k in range(200):
        size = rng.randint(2, 40)
        E = dict(next=1, edges=4, ends={e: [0] for e in range(4)})
        top = random_part(rng, [0, 1, 2, 3], size, E)
        ends = [tuple(E["ends"][e]) for e in range(E["edges"])]
        law = [(w, sorted(T), sorted(D)) for w, T, D in realise(top, ("T", rng.randrange(4)))]
        check(size + 1, ends, law)
        big, supp = max(big, size + 1), max(supp, len(law))
    print("built : %4d laws for random hierarchies of doubled cycles, n <= %d, support <= %d"
          % (k + 1, big, supp))
    print("RESULT: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
