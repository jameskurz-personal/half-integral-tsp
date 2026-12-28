#!/usr/bin/env python3
"""Certificate for lambda* >= 21/19 (Remark on half-integral versus general points).

Not used for any theorem of the paper.  See README.md in this folder for the
argument.  The minimiser is a search with a cutoff, not a separate dual certificate.
This script checks, exactly, that x is a point of the subtour polytope
on 46 vertices and that c.x = 38, that nestmin's input describes the same data,
and then runs nestmin (C++, integers only), which proves that every 'long column'
costs at least 84.  Hence lambda* >= 84 / (2 * 38) = 21/19.
"""
import json
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))


def min_cut(n, w):
    """Stoer-Wagner in exact arithmetic."""
    A, V, best = [r[:] for r in w], list(range(n)), None
    while len(V) > 1:
        wt, order = {v: A[V[0]][v] for v in V[1:]}, [V[0]]
        while wt:
            u = max(wt, key=lambda v: wt[v])
            last = wt.pop(u)
            order.append(u)
            for v in wt:
                wt[v] += A[u][v]
        best = last if best is None else min(best, last)
        s, t = order[-2:]
        for v in V:
            A[s][v] += A[t][v]
            A[v][s] = A[s][v]
        V.remove(t)
    return best


def main():
    with open(os.path.join(HERE, "L2_point.json")) as fh:
        d = json.load(fh)
    n, E, x, c = d["n"], d["E"], [Fr(v) for v in d["x"]], d["c"]
    w = [[Fr(0)] * n for _ in range(n)]
    for (u, v), y in zip(E, x):
        w[u][v] += y
        w[v][u] += y
    if any(sum(r) != 2 for r in w) or min_cut(n, w) != 2 or min(x) < 0:
        raise SystemExit("x is not in the subtour polytope")
    if sum(a * b for a, b in zip(c, x)) != 38 or min(c) < 0:
        raise SystemExit("c.x != 38")
    with open(os.path.join(HERE, "L2.in")) as fh:
        rows = [list(map(int, line.split())) for line in fh if line.strip()]
    if rows[0] != [n, len(E)] or any(
            {r[0], r[1]} != set(e) or r[2] != (y == 1) or r[3] != k
            for r, e, y, k in zip(rows[1:], E, x, c)):
        raise SystemExit("input file differs")
    # the nested sets: four disjoint sets of nine vertices inside two disjoint sets of 21,
    # inner sets first, each with three boundary edges and three different end vertices
    k = rows[len(E) + 1]
    sets = rows[len(E) + 2:]
    if not (len(E) == len(x) == len(c) and all(0 <= u < v < n for u, v in map(sorted, E))
            and k == [6] and [r[0] for r in sets] == [9] * 4 + [21] * 2
            and all(len(set(r[1:])) == r[0] == len(r) - 1 and set(r[1:]) <= set(range(n)) for r in sets)):
        raise SystemExit("malformed input")
    inner, outer = [set(r[1:]) for r in sets[:4]], [set(r[1:]) for r in sets[4:]]
    if any(a & b for f in (inner, outer) for i, a in enumerate(f) for b in f[:i]) \
            or not all(any(a <= b for b in outer) for a in inner):
        raise SystemExit("the sets are not nested as required")
    for a in inner + outer:
        cut = [e for e in E if len(a & set(e)) == 1]
        if len(cut) != 3 or len({v for e in cut for v in e if v in a}) != 3:
            raise SystemExit("a set does not have three boundary edges with different ends")
    with tempfile.TemporaryDirectory() as tmp:
        exe = os.path.join(tmp, "nestmin")
        subprocess.run([os.environ.get("CXX", "c++"), "-O2", "-std=c++17", "-o", exe,
                        os.path.join(HERE, "nestmin.cpp")], check=True)
        with open(os.path.join(HERE, "L2.in")) as fh:
            out = subprocess.run([exe, "84"], stdin=fh, check=True, timeout=300,
                                 stdout=subprocess.PIPE, universal_newlines=True).stdout
    if "OK: no long column has c.l < 84" not in out:
        raise SystemExit(out)
    print("x in SEP(46), c.x = 38, every long column costs >= 84: lambda* >= 21/19")
    print("RESULT: ALL CHECKS PASSED")


if __name__ == "__main__":
    sys.exit(main())
