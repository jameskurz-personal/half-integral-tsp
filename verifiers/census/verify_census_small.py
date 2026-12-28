#!/usr/bin/env python3
"""P*_O for every degree-cut atom with 5 <= n <= NMAX (default 9), from scratch.

 1. All connected simple quartic graphs are generated here (no geng), without
    isomorphic copies, and the list is certified by the identity
    sum n!/|Aut| = number of labelled connected graphs, the right side coming from
    an independent degree recursion.
 2. Atoms are selected by brute force over all cuts.
 3. For every atom, every root and each of the seven root laws, integral
    colouring certificates are searched and then checked as node laws by
    tsp43lib.check_node_law; the accepted markings must cover all of
    {0,1,2}^(V-r).
Usage: verify_census_small.py [NMAX].  Standard library only.
"""
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial
from tsp43lib import (T_law, Z_law, check_node_law, components, covers_all_markings,
                      is_atom, is_connected, need, pairings, root_name, stars)

SCHNETZ = {5: 1, 6: 1, 7: 2, 8: 5, 9: 14, 10: 49, 11: 227, 12: 1354}


def labelled_quartic(n):
    """Number of labelled simple 4-regular graphs, by a recursion on the
    multiset of residual degrees."""
    @lru_cache(None)
    def f(c):                                    # c[d] = number of vertices needing d more edges
        d = max((k for k in range(5) if c[k]), default=0)
        if d == 0:
            return 1
        c = list(c)
        c[d] -= 1
        tot = 0
        for pick in product(*(range(min(d, c[k]) + 1) for k in range(1, 5))):
            if sum(pick) != d:
                continue
            w, e = 1, c[:]
            for k, x in zip(range(1, 5), pick):
                w *= comb(c[k], x)
                e[k] -= x
                e[k - 1] += x
            tot += w * f(tuple(e))
        return tot
    return f((0, 0, 0, 0, n))


def labelled_connected(n):
    """Labelled connected 4-regular graphs, from the numbers A of all of them."""
    A = [1] + [labelled_quartic(k) if k >= 5 else 0 for k in range(1, n + 1)]
    C = [0] * (n + 1)
    for k in range(1, n + 1):
        C[k] = A[k] - sum(comb(k - 1, i - 1) * C[i] * A[k - i] for i in range(1, k))
    return C[n]


def quartic_graphs(n):
    """Connected quartic graphs up to isomorphism: vertices are saturated in the
    order of discovery, new vertices getting the next free names."""
    reps, adj = {}, [set() for _ in range(n)]

    def invariant():
        return tuple(sorted((sum(len(adj[u] & adj[v]) for u in adj[v]),
                             len(set().union(*(adj[u] for u in adj[v])) | adj[v] | {v}))
                            for v in range(n)))

    def go(v, seen):
        if v == n:
            A = [set(x) for x in adj]
            cls = reps.setdefault(invariant(), [])
            if not any(maps(A, B, 1) for B in cls):
                cls.append(A)
            return
        if v >= seen:
            return
        k = 4 - len(adj[v])
        old = [u for u in range(v + 1, seen) if len(adj[u]) < 4 and u not in adj[v]]
        for j in range(max(0, k - len(old)), min(k, n - seen) + 1):
            new = list(range(seen, seen + j))
            for c in combinations(old, k - j):
                ch = list(c) + new
                for u in ch:
                    adj[u].add(v)
                    adj[v].add(u)
                go(v + 1, seen + j)
                for u in ch:
                    adj[u].discard(v)
                    adj[v].discard(u)
    go(0, 1)
    return [A for cls in reps.values() for A in cls]


def maps(A, B, limit=None):
    """Number of isomorphisms A -> B (stop at `limit`)."""
    n, order, parent, cnt = len(A), [0], [None], 0
    for k in range(n):
        for w in sorted(A[order[k]]):
            if w not in order:
                order.append(w)
                parent.append(k)
    back = [[i for i in range(k) if order[i] in A[order[k]]] for k in range(n)]
    stack = [[s] for s in range(n)]
    while stack:
        img = stack.pop()
        k = len(img)
        if k == n:
            cnt += 1
            if cnt == limit:
                return cnt
            continue
        for w in B[img[parent[k]]]:
            if w not in img and all(w in B[img[i]] for i in back[k]) \
                    and len(B[w] & set(img)) == len(back[k]):
                stack.append(img + [w])
    return cnt


def colourings(n, E, st, r, q, lift):
    """Colourings of the paper's Definition of a certificate; colour 3 is spare."""
    lift = dict(lift)
    if q[0] == "Z":
        lift[r] = pairings(st[r])[q[1]]
    order, queue, col = [], [r] + sorted(lift), [None] * len(E)
    for v in queue:
        for e in st[v]:
            if e not in order:
                order.append(e)
                queue += [w for w in E[e] if w not in queue]
    mate = {(v, a): b for v, p in lift.items() for bl in p for a in bl for b in bl if a != b}

    def ok(e):
        for v in E[e]:
            if v in lift and col[e] == 3:
                return False
            for g in st[v]:
                if g != e and col[g] is not None and \
                        (col[g] == col[e]) != (v in lift and mate[v, e] == g):
                    return False
        return True

    def go(k):
        if k == len(order):
            yield tuple(col)
            return
        e = order[k]
        choice = (3,) if q == ("T", e) else (0, 1, 2) if q[0] == "T" and r in E[e] else range(4)
        for x in choice:
            col[e] = x
            if ok(e):
                yield from go(k + 1)
            col[e] = None
    return go(0)


def certificate(n, E, r, col):
    """Spare sets making the three outcomes connected on V - r, or None."""
    W = [v for v in range(n) if v != r]
    spare = [e for e in range(len(E)) if col[e] == 3 and r not in E[e]]
    outs = [[e for e in range(len(E)) if col[e] in c and r not in E[e]] for c in ((0, 1), (0, 2), (1, 2))]
    base = [components(W, [E[e] for e in J]) for J in outs]
    if sum(len(set(b.values())) - 1 for b in base) > len(spare):
        return None
    for lab in product(range(4), repeat=len(spare)):
        D = [[e for e, x in zip(spare, lab) if x == k] for k in range(3)]
        if all(is_connected(set(b.values()), [(b[E[e][0]], b[E[e][1]]) for e in d])
               for b, d in zip(base, D)):
            return [(Fr(1, 3), J, d) for J, d in zip(outs, D)]
    return None


def solve(n, E, st, r, q):
    """Laws at (r, q) whose accepted markings cover everything."""
    W = [v for v in range(n) if v != r]
    want = Z_law(pairings(st[r])[q[1]]) if q[0] == "Z" else T_law(st[r], q[1])
    parity = (n - (q[0] == "Z")) % 2
    for size in (parity, parity + 2):
        for L in combinations(W, size):
            accs = []
            for ps in product(range(3), repeat=size):
                lift = {v: pairings(st[v])[p] for v, p in zip(L, ps)}
                for col in colourings(n, E, st, r, q, lift):
                    law = certificate(n, E, r, col)
                    if law:
                        got, acc = check_node_law(n, E, r, law)
                        need(got == want and root_name(st[r], got) == q, "root law")
                        accs.append(acc)
                        break
            if accs and covers_all_markings(accs):
                return len(accs), size
    raise ValueError("no covering family for %s" % ((n, E, r, q),))


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    for n in range(5, nmax + 1):
        G = quartic_graphs(n)
        need(sum(factorial(n) // maps(A, A) for A in G) == labelled_connected(n), "labelled count")
        atoms = []
        for A in G:
            E = [(u, v) for u in range(n) for v in sorted(A[u]) if u < v]
            if is_atom(n, E):
                atoms.append(E)
        need(len(atoms) == SCHNETZ[n], "atom count")
        cases = laws = 0
        lifts = [0] * 5
        for E in atoms:
            st = stars(n, E)
            for r in range(n):
                for q in [("Z", i) for i in range(3)] + [("T", t) for t in st[r]]:
                    k, size = solve(n, E, st, r, q)
                    cases += 1
                    laws += k
                    lifts[size] += 1
        need(cases == 7 * n * len(atoms), "case count")
        print("n = %2d: %3d connected quartic graphs, %2d atoms, %5d cases (atom, root, root law), "
              "%5d laws; lifted vertices 0/1/2/3: %s" % (n, len(G), len(atoms), cases, laws, lifts[:4]),
              flush=True)
    print("RESULT: P*_O holds for every atom with at most %d vertices" % nmax)


if __name__ == "__main__":
    main()
