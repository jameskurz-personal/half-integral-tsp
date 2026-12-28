#!/usr/bin/env python3
"""Checks for the spare-matching construction (Section 9 of the paper).

 S1  Proposition (at most three matching edges): for every atom with at most eight
     vertices, every matching N with |N| <= 3 and sampled pairings at the split
     vertices, the cubic graph G(N, L') has no bridge; also for random inputs on
     three atoms with nine and ten vertices.  The nine-vertex example with |N| = 4
     has a bridge.
 S2  Proposition (one spare edge is not enough): both examples are atoms, the first
     one is planar (a plane rotation system is given), all pairs (N, L) in question
     are listed, and for each the stored rational numbers satisfy Farkas' condition
     against every perfect matching of G.
 S3  The stored laws with two spare edges are node laws that avoid the marking and
     have the required root law.
Exact arithmetic, standard library only.
"""
import json
import os
import random
from fractions import Fraction as Fr
from itertools import combinations, product
from tsp43lib import (T_law, check_node_law, is_atom, is_connected, need, pairings,
                      graph6, stars)
from verify_census_small import quartic_graphs

HERE = os.path.dirname(os.path.abspath(__file__))


def cubic(n, E, N, split):
    """G(N, L'): {label: (end, end)}; split[v] = set of edges at one half of v."""
    end = lambda i, v: (v, i in split[v]) if v in split else (v, None)
    G = {"e%d" % i: (end(i, a), end(i, b)) for i, (a, b) in enumerate(E) if i not in N}
    G.update({"v%d" % v: ((v, True), (v, False)) for v in split})
    deg = {}
    for ends in G.values():
        for x in ends:
            deg[x] = deg.get(x, 0) + 1
    need(set(deg.values()) == {3}, "G is cubic")
    return G


def bridges(G):
    V = {x for e in G.values() for x in e}
    return [k for k in G if not is_connected(V, [e for q, e in G.items() if q != k])]


def matchings(G):
    at = {}
    for k, ends in G.items():
        for x in ends:
            at.setdefault(x, []).append(k)
    out = []

    def go(free, M):
        if not free:
            out.append(frozenset(M))
            return
        x = min(free, key=lambda y: (sum(set(G[k]) <= free for k in at[y]), y[0], bool(y[1])))
        for k in at[x]:
            if set(G[k]) <= free and len(set(G[k])) == 2:
                go(free - set(G[k]), M + [k])
    go(frozenset(at), [])
    return out


def atoms(n):
    for A in quartic_graphs(n):
        E = [(u, v) for u in range(n) for v in sorted(A[u]) if u < v]
        if is_atom(n, E):
            yield E


def s1():
    tests = 0
    for n in range(5, 9):
        for E in atoms(n):
            st = stars(n, E)
            for size in range(4):
                for N in combinations(range(2 * n), size):
                    cov = {v for i in N for v in E[i]}
                    if len(cov) < 2 * size:
                        continue
                    rest = [v for v in range(n) if v not in cov]
                    # every choice of pairings if at most two vertices are split, else a sample
                    every = product(range(3), repeat=len(rest))
                    if len(rest) > 2:
                        rng = random.Random(repr((E, N)))
                        every = [[rng.randrange(3) for _ in rest] for _ in range(3)]
                    for c in every:
                        split = {v: pairings(st[v])[p][0] for v, p in zip(rest, c)}
                        need(not bridges(cubic(n, E, N, split)), "bridge with |N| <= 3")
                        tests += 1
    rng = random.Random(3)
    for g in ("HEhethk", "HCpvV_{", "I?rDtps\\?"):
        n, E = graph6(g)
        st = stars(n, E)
        for _ in range(300):
            N = []
            for i in rng.sample(range(2 * n), 2 * n):
                if len(N) < 3 and not {v for j in N for v in E[j]} & set(E[i]):
                    N.append(i)
            cov = {v for i in N for v in E[i]}
            split = {v: rng.choice(pairings(st[v]))[0] for v in range(n) if v not in cov}
            need(not bridges(cubic(n, E, N, split)), "bridge with |N| <= 3")
            tests += 1
    E = [tuple(map(int, e)) for e in "03 04 06 07 14 15 16 17 25 26 27 28 35 37 38 46 48 58".split()]
    need(is_atom(9, E), "atom")
    N = [E.index(e) for e in ((0, 3), (1, 5), (2, 6), (4, 8))]
    G = cubic(9, E, N, {7: {E.index((2, 7)), E.index((3, 7))}})
    need(bridges(G) == ["v7"], "the spoke at the root is a bridge")
    print("S1  |N| <= 3: no bridge in %d cases; the example with |N| = 4 has a bridge" % tests)


# Neighbours of each vertex in cyclic order in a plane drawing of the nine-vertex atom.
ROTATION = [[3, 7, 4, 6], [3, 6, 8, 5], [5, 8, 4, 7], [0, 6, 1, 7], [2, 8, 6, 0], [1, 8, 2, 7], [4, 1, 3, 0], [2, 0, 3, 5], [4, 2, 5, 1]]


def faces(n, E, rot):
    need(all(sorted(rot[v]) == sorted(a + b - v for a, b in E if v in (a, b)) for v in range(n)), "rotation")
    darts, count = {(u, v) for e in E for u, v in (e, e[::-1])}, 0
    while darts:
        d = first = min(darts)
        count += 1
        while True:
            darts.remove(d)
            u, v = d
            d = (v, rot[v][(rot[v].index(u) + 1) % 4])
            if d == first:
                break
    return count


def s2_s3():
    with open(os.path.join(HERE, "data", "spare_certificates.json")) as fh:
        data = json.load(fh)
    need([d["case"] for d in data] == ["S", "T"], "two examples")
    for d in data:
        n, E, r = d["n"], [tuple(e) for e in d["E"]], d["root"]
        ix = {frozenset(e): i for i, e in enumerate(E)}
        need(is_atom(n, E), "atom")
        t = d.get("t")
        base = [] if t is None else [t]
        need(t is None or r in E[t], "t is a port")
        half = {int(v): {ix[frozenset((int(v), w))] for w in b[0]} for v, b in d["mark"].items()}
        for v, b in d["mark"].items():
            need(sorted(b[0] + b[1]) == sorted(a + c - int(v) for a, c in E if int(v) in (a, c)), "marks")
        if t is None:
            half[r] = {ix[frozenset((r, w))] for w in d["alpha"][0]}

        def system(N):
            """G, and for each perfect matching the set J on V - r (None: too many parts)."""
            cov = {v for i in N for v in E[i]}
            G = cubic(n, E, N, {v: h for v, h in half.items() if v not in cov and v in range(n)})
            Js = [(M, [i for i in range(2 * n) if i not in N and "e%d" % i not in M and r not in E[i]])
                  for M in matchings(G)]
            return G, Js
        W = [v for v in range(n) if v != r]
        joined = lambda J: is_connected(W, [E[i] for i in J])
        allowed = [i for i in range(2 * n) if r not in E[i] and not (t is not None and set(E[i]) & set(E[t]))]
        need(sorted(c["N"] for c in d["farkas"]) == [[]] + [[i] for i in allowed], "all pairs (N, L)")
        total = 0
        for c in d["farkas"]:
            G, Js = system(base + c["N"])
            u, w = {k: Fr(x) for k, x in c["u"].items()}, {int(k): Fr(x) for k, x in c["w"].items()}
            need(set(u) == set(G) and sorted(w) == c["N"] and min(list(w.values()) + [0]) >= 0, "labels")
            for M, J in Js:
                for k in range(len(c["N"]) + 1):
                    for D in combinations(c["N"], k):
                        if joined(J + list(D)):
                            need(sum(u[e] for e in M) + sum(w[e] for e in D) >= 0, "Farkas row")
                total += 1
            need(sum(u.values()) + sum(w.values()) < 0, "Farkas right side")
        # two spare edges
        N = d["two"]["N"]
        need(len(N) == 2 and set(N) <= set(allowed), "two spare edges")
        G, Js = system(base + N)
        J_of, law, load = dict(Js), [], {}
        for p, M, D in d["two"]["law"]:
            need(frozenset(M) in J_of and set(D) <= set(N), "matching")
            law.append((Fr(p), J_of[frozenset(M)], D))
            for e in M:
                load[e] = load.get(e, 0) + Fr(p)
        need(all(load.get(e, 0) == Fr(1, 3) for e in G), "marginals 1/3")
        root, acc = check_node_law(n, E, r, law)
        st = stars(n, E)
        for v, b in d["mark"].items():
            m = [i for i, p in enumerate(pairings(st[int(v)])) if frozenset(half[int(v)]) in p][0]
            need(m in acc[int(v)], "marking avoided")
        if t is not None:
            need(root == T_law(st[r], t), "root law T_t")
        else:
            cross = [p for p in pairings(st[r]) if frozenset(half[r]) not in p]
            need(root.get(frozenset(st[r]), 0) == Fr(1, 3) and frozenset(half[r]) not in root
                 and all(root.get(p[0], 0) == root.get(p[1], 0) for p in cross), "root law on the side")
        print("S2  case %s, %d vertices: %d pairs (N, L) excluded, %d perfect matchings checked"
              % (d["case"], n, len(d["farkas"]), total))
        print("S3  spare edges %s: exact law with %d outcomes" % (" ".join("%d%d" % E[i] for i in N), len(law)))
    E = [tuple(e) for e in data[0]["E"]]
    need(9 - 18 + faces(9, E, ROTATION) == 2, "plane drawing")
    print("S2  the nine-vertex example is planar: %d faces" % faces(9, E, ROTATION))


if __name__ == "__main__":
    s1()
    s2_s3()
    print("RESULT: ALL CHECKS PASSED")
