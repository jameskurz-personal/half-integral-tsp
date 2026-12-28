#!/usr/bin/env python3
"""Exact check of the cycle-node lemma (hand proof in Section 3 of the paper).

The node is the doubled triangle: root ext, children 1 and 2.
  ports  p1, q1 at child 1;  p2, q2 at child 2;  inner edges m, n (both 1-2).
For each root law needed (Z_beta, Z_gamma and T_t for the four ports) we write
down the explicit law of the paper and check, in exact arithmetic,
  * parity at both children, connectivity of J u D on {1,2},
  * loads Pr[J] + 2 Pr[D] <= 2/3 on m and n,
  * the prescribed root law,
  * the state laws at the children claimed in the paper.
The seven values of the mixing parameter are samples; the proof covers the whole
interval because the laws are affine in it.
Then the description of the polytopes K_p of the paper is checked: the laws that avoid
the pairing p and have edge marginals <= 2/3 are conv(T_0..T_3, Z_b, Z_c) (exact vertex
enumeration).  The empty state, called O below, never occurs.
Standard library only.
"""
from fractions import Fraction as Fr
from itertools import combinations
import sys

THIRD = Fr(1, 3)
fails = 0


def need(ok, msg):
    global fails
    if not ok:
        fails += 1
        print("  FAIL:", msg)


def state_law(law, v):
    """law: list of (prob, s, J, D). Edges at v, in a fixed order, as a set."""
    edges = {1: ("p1", "q1", "m", "n"), 2: ("p2", "q2", "m", "n")}[v]
    out = {}
    for pr, s, J, D in law:
        st = frozenset(e for e in edges if e in s or e in J)
        out[st] = out.get(st, 0) + pr
    return {k: x for k, x in out.items() if x}


def check(law, name):
    need(sum(x[0] for x in law) == 1, name + ": total mass")
    load = {"m": Fr(0), "n": Fr(0)}
    for pr, s, J, D in law:
        need(pr >= 0 and not (J & D) and (J | D) <= {"m", "n"}, name + ": column")
        need(len(J | D) >= 1, name + ": connected on {1,2}")
        for ports in (("p1", "q1"), ("p2", "q2")):
            need((sum(e in s for e in ports) + len(J)) % 2 == 0, name + ": parity")
        for e in J:
            load[e] += pr
        for e in D:
            load[e] += 2 * pr
    need(max(load.values()) <= Fr(2, 3), name + ": load")


def root_law(law):
    out = {}
    for pr, s, J, D in law:
        if pr:
            out[s] = out.get(s, 0) + pr
    return out


def Z(block1, block2):
    b1, b2 = frozenset(block1), frozenset(block2)
    return {b1: THIRD, b2: THIRD, b1 | b2: THIRD}


def T(edges, t):
    rest = [e for e in edges if e != t]
    return {frozenset(c): THIRD for c in combinations(rest, 2)}


def mix(lam, A, B):
    out = {}
    for k, x in A.items():
        out[k] = out.get(k, 0) + lam * x
    for k, x in B.items():
        out[k] = out.get(k, 0) + (1 - lam) * x
    return {k: x for k, x in out.items() if x}


def main():
    fs = frozenset
    E1, E2 = ("p1", "q1", "m", "n"), ("p2", "q2", "m", "n")
    half = Fr(1, 2)
    # --- root laws Z_beta, Z_gamma: pairings crossing the axis {p1q1|p2q2} ---
    for other in ("p2", "q2"):
        o2 = "q2" if other == "p2" else "p2"
        A, B = fs(["p1", other]), fs(["q1", o2])
        law = []
        for s in (A, B):
            for e in ("m", "n"):
                law.append((THIRD * half, s, fs([e]), fs()))
        for e in ("m", "n"):
            law.append((THIRD * half, A | B, fs(), fs([e])))
        name = "Z root, block p1" + other
        check(law, name)
        need(root_law(law) == Z(A, B), name + ": root law")
        for v, E in ((1, E1), (2, E2)):
            want = {}
            for t in E[2:]:                 # average of T_m and T_n
                for k, x in T(E, t).items():
                    want[k] = want.get(k, 0) + x * half
            need(state_law(law, v) == want, name + ": child %d = (T_m+T_n)/2" % v)
    # --- root laws T_t; by symmetry t = q1, but all four ports are run ---
    ren = [{}, {"p1": "q1", "q1": "p1"},
           {"p1": "p2", "q1": "q2", "p2": "p1", "q2": "q1"},
           {"p1": "q2", "q1": "p2", "p2": "p1", "q2": "q1"}]
    for f in ren:
        g = lambda S: fs(f.get(e, e) for e in S)
        t = f.get("q1", "q1")
        u = 1 if t in ("p1", "q1") else 2
        w = 3 - u
        Eu, Ew = (E1, E2) if u == 1 else (E2, E1)
        for num in range(0, 7):
            a = Fr(num, 6)
            law = [(THIRD * a, g(["p1", "p2"]), fs("m"), fs()),
                   (THIRD * (1 - a), g(["p1", "p2"]), fs("n"), fs()),
                   (THIRD * a, g(["p1", "q2"]), fs("n"), fs()),
                   (THIRD * (1 - a), g(["p1", "q2"]), fs("m"), fs()),
                   (THIRD, g(["p2", "q2"]), fs("mn"), fs())]
            name = "T root, unused port %s, a=%s" % (t, a)
            check(law, name)
            need(root_law(law) == T(("p1", "q1", "p2", "q2"), t), name + ": root")
            need(state_law(law, u) == T(Eu, t), name + ": child holding t")
            x, y = f.get("p2", "p2"), f.get("q2", "q2")
            want = mix(a, Z((x, "m"), (y, "n")), Z((x, "n"), (y, "m")))
            need(state_law(law, w) == want, name + ": other child on its side")
    print("cycle node: 2 Z laws and 4 x 7 T laws checked")

    # --- K_p: vertices of {laws that avoid p, edge marginals <= 2/3} --------
    # variables: F and the six pairs of {0,1,2,3}; O = 0.
    pairs = [fs(c) for c in combinations(range(4), 2)]
    states = [fs(range(4))] + pairs
    pairing = [(fs([0, 1]), fs([2, 3])), (fs([0, 2]), fs([1, 3])), (fs([0, 3]), fs([1, 2]))]

    def solve(rows, rhs):
        """Solve a square-or-larger exact system; None if not a unique solution."""
        M = [r[:] + [b] for r, b in zip(rows, rhs)]
        k, r = len(M[0]) - 1, 0
        for c in range(k):
            piv = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
            if piv is None:
                return None
            M[r], M[piv] = M[piv], M[r]
            iv = 1 / M[r][c]
            M[r] = [z * iv for z in M[r]]
            for i in range(len(M)):
                if i != r and M[i][c] != 0:
                    q = M[i][c]
                    M[i] = [z - q * w for z, w in zip(M[i], M[r])]
            r += 1
        if any(M[i][k] != 0 for i in range(r, len(M))):
            return None
        return [M[i][k] for i in range(k)]

    for p in range(3):
        P = lambda q: [Fr(int(s in pairing[q])) for s in states]
        others = [q for q in range(3) if q != p]
        eq = [([Fr(1)] * 7, Fr(1)),
              ([a + b for a, b in zip(P(others[0]), P(others[1]))], Fr(2, 3))]
        ineq = []                                  # row . x <= rhs
        for q in others:                           # Pr[q-odd] <= 2/3
            ineq.append(([sum(P(z)[i] for z in range(3) if z != q) for i in range(7)], Fr(2, 3)))
        for e in range(4):
            ineq.append(([Fr(int(e in s)) for s in states], Fr(2, 3)))
        for i in range(7):
            ineq.append(([Fr(-int(j == i)) for j in range(7)], Fr(0)))
        verts = set()
        for tight in combinations(ineq, 5):
            sol = solve([r for r, _ in eq] + [r for r, _ in tight], [b for _, b in eq] + [b for _, b in tight])
            if sol and all(sum(a * b for a, b in zip(r, sol)) <= c for r, c in ineq):
                verts.add(tuple(sol))
        want = set()
        for t in range(4):
            L = T(tuple(range(4)), t)
            want.add(tuple(L.get(s, Fr(0)) for s in states))
        for q in others:
            L = Z(*pairing[q])
            want.add(tuple(L.get(s, Fr(0)) for s in states))
        need(verts == want, "vertices of K_%d" % p)
    print("K_p = conv(T_0..T_3, Z_b, Z_c): vertex lists agree for p = 0, 1, 2")
    print("RESULT:", "ALL CHECKS PASSED" if not fails else "%d FAILURES" % fails)
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
