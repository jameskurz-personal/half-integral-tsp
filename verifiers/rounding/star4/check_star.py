"""Second check of the star inequality with constant 4479/2000.

The polynomial is built here from the formula printed in the paper and compared with
that formula in exact fractions. The program then checks the saved case tree. It does
not import or reuse star.py; the only shared input is the tree in certificate.json.gz.
Exponents are plain tuples and all coefficients are Python integers.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, isqrt, prod
from multiprocessing import Pool
import gzip
import json
import os
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

PAIRS = list(combinations(range(4), 2))
C, A0, B0 = F(4479, 2000), F(91, 100), F(1191, 500)
SCALE = 1600 * 10**6
OTHER = {(i, j): [v for v in range(4) if v not in (i, j)] for i, j in permutations(range(4), 2)}


def pair(i, j):
    return PAIRS.index((min(i, j), max(i, j)))


def integer(q):
    q = SCALE * F(q)
    assert q.denominator == 1
    return int(q)


def polynomial():
    """SCALE * D^5 * (left side - right side), with D the product of the four degrees."""
    from sympy import ZZ
    from sympy.polys.rings import ring
    R, *gens = ring("w:6", ZZ)
    w = lambda i, j: gens[pair(i, j)]
    d = [sum((w(i, j) for j in range(4) if j != i), R(0)) for i in range(4)]
    D = d[0]*d[1]*d[2]*d[3]
    sq, b = {}, {}                      # D*M_ij^2 and D*sqrt(d_i d_j)*b_ij
    for (i, j), (k, l) in OTHER.items():
        sq[i, j] = w(i, j)**2 * d[k]*d[l]
        b[i, j] = w(i, j)*(D-sq[i, j]) - d[i]*d[j]*w(k, l)*(w(i, k)*w(j, l)+w(i, l)*w(j, k))
    x = [sum((sq[i, j] for j in range(4) if j != i), R(0)) for i in range(4)]
    cycles = R(0)
    for i, j, k, l in permutations(range(4)):
        cycles += sq[i, j]*sq[j, k] - D*w(i, j)*w(j, k)*w(k, l)*w(l, i)
    total = SCALE*D**3*cycles - integer(C)*D**4*(2*D-sum(x, R(0)))
    for y in x:
        W = y*(D-y)
        total += W*(SCALE*D**3 + (D-2*y)*(integer(A0)*D**2+integer(B0)*W))
    for (i, j), (k, l) in OTHER.items():
        total += D*d[k]*d[l]*b[i, j]**2*(integer(F(33, 100))*D-integer(F(9, 100))*x[i])
        diff = w(i, k)*b[k, j]*d[l] - w(i, l)*b[l, j]*d[k]
        total += integer(F(9, 100))*D*d[i]*d[j]*diff**2
    return {tuple(map(int, m)): int(c) for m, c in total.terms()}


def printed(weights, constant=C):
    """Evaluate the printed inequality, for integer weights whose degrees are squares."""
    w = lambda i, j: weights[pair(i, j)]
    d = [sum(w(i, j) for j in range(4) if j != i) for i in range(4)]
    root = [isqrt(v) for v in d]
    assert all(r*r == v > 0 for r, v in zip(root, d))
    M = [[F(0) if i == j else F(w(i, j), root[i]*root[j]) for j in range(4)] for i in range(4)]
    x = [sum(v*v for v in row) for row in M]
    b = {(i, j): M[i][j]*(1-M[i][j]**2)-M[k][l]*(M[i][k]*M[j][l]+M[i][l]*M[j][k])
         for (i, j), (k, l) in OTHER.items()}
    left = sum(M[i][j]**2*M[j][k]**2-M[i][j]*M[j][k]*M[k][l]*M[l][i]
               for i, j, k, l in permutations(range(4)))
    left += sum(v*(1-v)*(1+(1-2*v)*(A0+B0*v*(1-v))) for v in x)
    left += sum((F(132, 100)-F(36, 100)*x[i])*b[i, j]**2/4 for i, j in b)
    left += F(9, 100)*sum((M[i][k]*b[k, j]-M[i][l]*b[l, j])**2 for (i, j), (k, l) in OTHER.items())
    return left, 2-sum(x), prod(d)


def value(p, v):
    powers = [[t**e for e in range(21)] for t in v]
    return sum(c*prod(powers[i][e] for i, e in enumerate(m)) for m, c in p.items())


def add_variable(p, i, j):
    """Substitute y_i + y_j for y_i."""
    out = {}
    for m, c in p.items():
        for h in range(m[i]+1):
            n = list(m)
            n[i] -= h
            n[j] += h
            n = tuple(n)
            out[n] = out.get(n, 0) + comb(m[i], h)*c
    return out


def leaf(p, debits):
    for m, n, u, v, t in debits:
        assert all(type(z) is int and z >= 0 for z in (*m, *n, u, v, t))
        assert len(m) == len(n) == 6 and sum(m) == sum(n) == 20 and 4*u*v >= t*t
        middle = [a+b for a, b in zip(m, n)]
        assert all(z % 2 == 0 for z in middle)
        for key, change in ((tuple(m), -u), (tuple(n), -v), (tuple(z//2 for z in middle), t)):
            p[key] = p.get(key, 0) + change
    assert min(p.values()) >= 0


def walk(p, node):
    if type(node) is list:
        leaf(p, node)
        return 1, len(node)
    i, j = node["split"]
    assert i != j and {i, j} <= set(range(6)) and len(node["children"]) == 2
    a = walk(add_variable(p, i, j), node["children"][0])
    b = walk(add_variable(p, j, i), node["children"][1])
    return a[0]+b[0], a[1]+b[1]


def cone(row):
    order = row["order"]
    p = {tuple(m[e] for e in order): c for m, c in P.items()}
    for i in range(5, 0, -1):
        p = add_variable(p, i, i-1)
    p = {m: c*16**m[5] for m, c in p.items()}
    y = [2, 3, 1, 4, 2, 1]
    w = [0]*6
    for i, e in enumerate(order):
        w[e] = sum(y[:i]) + (16 if i == 5 else 1)*y[i]
    assert value(p, y) == value(P, w)
    return walk(p, row["tree"])


def start(p):
    global P
    P = p


def main():
    p = polynomial()
    assert all(sum(m) == 20 for m in p)
    symmetries = {tuple(pair(s[i], s[j]) for i, j in PAIRS) for s in permutations(range(4))}
    for s in symmetries:
        assert all(p.get(tuple(m[s[i]] for i in range(6))) == c for m, c in p.items())
    print(len(p), "monomials of degree 20, invariant under", len(symmetries), "symmetries")

    points = 0
    for w in product(range(8), repeat=6):
        d = [sum(w[k] for k, e in enumerate(PAIRS) if v in e) for v in range(4)]
        if any(v == 0 or isqrt(v)**2 != v for v in d) or w != min(tuple(w[e] for e in s) for s in symmetries):
            continue
        left, right, D = printed(w)
        assert value(p, w) == SCALE*D**5*(left-C*right)
        points += 1
    assert points >= 30
    left, right, _ = printed((3,)*6)
    assert left/right == F(7559, 3375) > C
    print("Agrees with the printed formula at", points, "exact points; ratio at equal weights 7559/3375")

    here = os.path.dirname(os.path.abspath(__file__))
    with gzip.open(os.path.join(here, "certificate.json.gz"), "rt") as f:
        data = json.load(f)
    assert F(data["constant"]) == C
    covered = [tuple(s[e] for e in row["order"]) for row in data["cones"] for s in symmetries]
    assert sorted(covered) == list(permutations(range(6)))
    with Pool(min(8, os.cpu_count() or 1), start, (p,)) as pool:
        counts = pool.map(cone, data["cones"], chunksize=1)
    leaves, debits = map(sum, zip(*counts))
    assert (len(counts), leaves, debits) == (30, 347, 22572)
    print("CHECKED", len(counts), "orders,", leaves, "leaves,", debits, "replacements")


if __name__ == "__main__":
    main()
