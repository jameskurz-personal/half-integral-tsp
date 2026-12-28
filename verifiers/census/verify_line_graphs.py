#!/usr/bin/env python3
"""P*_O for line graphs of 3-connected cubic graphs: replay of the proof.

For a cubic graph B, a root edge r = xy and each of the six root laws (four T
laws, two Z laws at the crossing pairings) the law of the proof is built from
its description: an Edmonds law of perfect matchings with marginals 1/3 (exact
rational), detour choices, ladder couplings, weak edge, spanning trees and
doubled edges.  The support of the resulting law is enumerated, with the choices of
doubled edges coupled by a common threshold (only their marginals and connectivity
matter), and parity, connectivity, loads, the root law and the vertex laws are
verified exactly.  For even Moebius ladders with r a rung the extra law with the
clique pairing at the root is checked as well.
Families: every 3-connected cubic graph with 8 or 10 vertices (the Petersen graph
included), the prism on 6, and prisms and Moebius ladders with 4 to 7 rungs.
Usage: verify_line_graphs.py [8|10].  Standard library only.
"""
import sys
from fractions import Fraction as Fr
from itertools import combinations, product
from tsp43lib import (THIRD, TWOTHIRDS, check_node_law, components, covers_all_markings,
                      graph6, need, pairings, root_name, simplex_feasible)

HALF = Fr(1, 2)
CUBIC = {8: "G?zTb_ GCrb`o GCZJd_ GCXmd_ GCY^B_".split(),
         10: ("I?BeeOwM? I?Bcu`gM? I?bFB_wF? I?bEHow[? I?`bfAWF? I?`cu`oJ? I?`cspoX? I?`bM_we? "
              "I?`cm`gM? I?`cmPoM? I?`amQoM? I?`c]`oM? ICOfBaKF? ICOf@pSb? ICOef?kF? ICOedPKL? "
              "ICOedO[X? ICQRD_kQ_ ICQRD_iR?").split()}


class Cubic:
    def __init__(self, n, E):
        self.n, self.E, self.m = n, [tuple(e) for e in E], len(E)
        self.inc = [[i for i, e in enumerate(self.E) if b in e] for b in range(n)]
        need(all(len(x) == 3 for x in self.inc), "not cubic")
        self.idx = {frozenset(e): i for i, e in enumerate(self.E)}
        need(len(self.idx) == self.m, "not simple")
        self.h, self.HE = {}, []                       # edges (b; e, e') of the line graph
        for b in range(n):
            for e, f in combinations(self.inc[b], 2):
                self.h[b, frozenset((e, f))] = len(self.HE)
                self.HE.append((e, f))
        self._law = None

    def end(self, e, b):
        return sum(self.E[e]) - b

    def third(self, b, *used):
        return next(e for e in self.inc[b] if e not in used)

    def three_connected(self):
        return all(len(set(components(range(self.n), [e for i, e in enumerate(self.E) if i not in c]).values())) == 1
                   for k in (1, 2) for c in combinations(range(self.m), k))

    def edmonds(self):
        """An exact law on perfect matchings with all marginals 1/3."""
        if self._law is None:
            P = []

            def go(left, M):
                if not left:
                    P.append(frozenset(M))
                    return
                b = min(left)
                for e in self.inc[b]:
                    if self.end(e, b) in left:
                        go(left - {b, self.end(e, b)}, M + [e])
            go(frozenset(range(self.n)), [])
            x = simplex_feasible([{e: Fr(1) for e in M} for M in P], [THIRD] * self.m)
            need(x is not None, "Edmonds law")
            self._law = [(w, P[j]) for j, w in sorted(x.items())]
        return self._law


def two_trees(nodes, items):
    """Two edge-disjoint spanning trees among items (key, u, v), as key lists."""
    X = [i for i, (_, u, v) in enumerate(items) if u != v]
    F = [set(), set()]

    def indep(S):
        c = components(nodes, [items[i][1:] for i in S])
        return len(set(c.values())) == len(nodes) - len(S)
    for e in X:
        pre, queue, end = {e: None}, [e], None
        for x in queue:
            for j in (0, 1):
                if x in F[j]:
                    continue
                if indep(F[j] | {x}):
                    end = (x, j)
                    break
                for y in sorted(F[j]):
                    if y not in pre and indep((F[j] - {y}) | {x}):
                        pre[y] = x
                        queue.append(y)
            if end:
                break
        if end:
            x, j = end
            while x is not None:
                src = next((k for k in (0, 1) if x in F[k]), None)
                if src is not None:
                    F[src].remove(x)
                F[j].add(x)
                x, j = pre[x], src
    need(len(F[0]) == len(F[1]) == len(nodes) - 1, "Nash-Williams-Tutte")
    return [[items[i][0] for i in sorted(f)] for f in F]


def ladder(B, x, y, a, b):
    """Follow the ladder that starts with the rails a (at x) and b (at y)."""
    A, C, R = [x, B.end(a, x)], [y, B.end(b, y)], [(a, b)]
    while True:
        rung = B.idx[frozenset((A[-1], C[-1]))]
        ea, eb = B.third(A[-1], R[-1][0], rung), B.third(C[-1], R[-1][1], rung)
        na, nb = B.end(ea, A[-1]), B.end(eb, C[-1])
        R.append((ea, eb))
        if na in A + C or nb in A + C:
            need({na, nb} == {x, y}, "ladder ends")
            return A, C, R, ("moebius" if na == y else "prism")
        if na == nb or frozenset((na, nb)) not in B.idx:
            return A, C, R, None
        A.append(na)
        C.append(nb)


def z_plan(B, r, x, y, f, fp, seen):
    """Detour data for the root law whose pairing joins f (at x) with fp (at y)."""
    g, gp = B.third(x, r, f), B.third(y, r, fp)
    direct = {(r, x): Fr(0), (r, y): Fr(0)}        # y_e^b of the special edges
    joined = lambda a, b: (a == f) == (b == fp)
    tri = [(a, b) for a in (f, g) for b in (fp, gp) if B.end(a, x) == B.end(b, y)]
    if tri:                                         # Case I
        seen.add("triangle")
        (a, b), = tri
        v = B.end(a, x)
        h = B.third(v, a, b)
        direct[h, v] = Fr(int(joined(a, b)))
        direct[h, B.end(h, v)] = 1 - direct[h, v]
        return direct, {}, B.edmonds(), None
    plan = {}
    for a, b in product((f, g), (fp, gp)):          # Case II
        if frozenset((B.end(a, x), B.end(b, y))) not in B.idx:
            continue
        A, C, R, circ = ladder(B, x, y, a, b)
        t0 = joined(a, b)
        if circ is None:
            seen.add("ladder")
            for i in range(1, len(R)):
                need(frozenset(R[i]) not in plan, "coupled pairs are disjoint")
                plan[frozenset(R[i])] = (A[i], C[i], R[i], t0 ^ bool(i % 2))
            continue
        k = len(A)
        seen.add(circ + ("-even" if k % 2 == 0 else "-odd"))
        if k % 2:
            for i in range(1, k - 1):
                plan[frozenset(R[i])] = (A[i], C[i], R[i], t0 ^ bool(i % 2))
            return direct, plan, B.edmonds(), None
        rungs = [B.idx[frozenset(p)] for p in zip(A, C)]
        if circ == "prism":
            law = [(THIRD, frozenset(rungs))] + [
                (THIRD, frozenset(R[i][(i + j) % 2] for i in range(k))) for j in range(2)]
            return direct, {}, law, None
        j = 2                                       # the exceptional rung e_2
        typ = [t0 ^ bool(i % 2) for i in range(j)] + [t0 ^ bool((k - 1 - i) % 2) for i in range(j, k)]
        for i in range(1, k - 1):
            plan[frozenset(R[i])] = (A[i], C[i], R[i], typ[i])
        law = B.edmonds()
        q = sum((w for w, M in law if set(R[0]) <= M), Fr(0))
        need(all(sum((w for w, M in law if set(R[i]) <= M), Fr(0)) == q for i in range(k)), "rail identity")
        direct[rungs[j], A[j]] = direct[rungs[j], C[j]] = (1 - 3 * q) / 2
        return direct, plan, law, rungs[j]
    return direct, plan, B.edmonds(), None


def weak_edge(B, r, x, y):
    rest = [v for v in range(B.n) if v not in (x, y)]
    inner = [e for e in range(B.m) if not set(B.E[e]) & {x, y}]
    weak = [m for m in inner
            if len(set(components(rest, [B.E[e] for e in inner if e != m]).values())) > 1]
    need(len(weak) <= 1, "at most one weak edge")
    return weak[0] if weak else None


def build(B, r, kind, f, fp=None, seen=None):
    """Build the law (kind 'T': port (x; r, f); kind 'Z': f joined with fp)."""
    x, y = B.E[r]
    if x not in B.E[f]:
        x, y = y, x
    exc, plan, weak = None, {}, None
    if kind == "T":
        g, law = B.third(x, r, f), B.edmonds()
        direct = {(r, x): Fr(1), (r, y): Fr(0), (f, x): Fr(1), (f, B.end(f, x)): Fr(0),
                  (g, x): Fr(0), (g, B.end(g, x)): Fr(1)}
    else:
        direct, plan, law, exc = z_plan(B, r, x, y, f, fp, seen)
        weak = weak_edge(B, r, x, y)
        if weak is not None:
            seen.add("weak edge")
            need(all((weak in M) == (r in M) for _, M in law), "weak edge follows r")
    d = lambda e, b: direct.get((e, b), HALF)
    ports = {i for i, e in enumerate(B.HE) if r in e}
    others, out = [e for e in range(B.m) if e != r], {}
    for wM, M in law:
        at = [next(e for e in B.inc[b] if e in M) for b in range(B.n)]
        cells, used = [], set()

        def couple(a, p, b, q, parallel):
            """a detours at p iff b detours at q (parallel) or iff not (anti)."""
            need(not {a, b} & used, "coupled edges are disjoint")
            used.update((a, b))
            cells.append([(HALF, {a: {p} if c else {B.end(a, p)},
                                  b: {q} if c == parallel else {B.end(b, q)}}) for c in (True, False)])
        if kind == "Z" and r not in M:
            couple(at[x], x, at[y], y, (at[x] == f) == (at[y] == fp))
        for key, (p, q, (a, b), typ) in plan.items():
            if key <= M:
                couple(a, p, b, q, typ)
        for e in sorted(M - used):
            u, v = B.E[e]
            full = 1 - d(e, u) - d(e, v)
            need(full >= 0, "mass of F")
            cells.append([(p, {e: s}) for p, s in ((d(e, v), {u}), (d(e, u), {v}), (full, {u, v})) if p])
        cut = kind == "Z" and r in M
        keep = [b for b in range(B.n) if not (cut and b in (x, y))]
        node = components(keep, [e for i, e in enumerate(B.E) if i not in M and set(e) <= set(keep)])
        ban = {r, f} if kind == "T" else {r}
        if weak is not None and not cut:
            ban |= {at[b] for b in B.E[weak]}
        items = [(e, node[B.E[e][0]], node[B.E[e][1]]) for e in sorted(M) if e not in ban
                 for _ in range(2 if cut and e == weak else 1)]
        trees = two_trees(set(node.values()), items)
        for combo in product(*cells):
            w, det = wM, {}
            for p, c in combo:
                w *= p
                det.update(c)
            J = set()
            for b in range(B.n):
                e = at[b]
                a, c = [k for k in B.inc[b] if k != e]
                if b in det[e]:
                    J |= {B.h[b, frozenset((e, a))], B.h[b, frozenset((e, c))]}
                else:
                    J.add(B.h[b, frozenset((a, c))])
            J -= ports
            comp = components(others, [B.HE[i] for i in J])
            for t in trees:
                links = []
                for e in t:
                    if len(det[e]) == 2:
                        continue
                    b = next(b for b in B.E[e] if b not in det[e])
                    a, c = [k for k in B.inc[b] if k != e]
                    sp = [k for k in (a, c) if d(k, b) != HALF]
                    need(len(sp) <= 1, "one special edge per vertex")
                    s = sp[0] if sp else a
                    k = a + c - s
                    ys = d(s, b)
                    ch = [(p, B.h[b, frozenset((e, z))]) for p, z in ((ys, s), (1 - ys, k)) if p]
                    need(all(i not in ports for _, i in ch), "no port is doubled")
                    need(len({comp[z] for p, z in ((ys, s), (1 - ys, k)) if p}) == 1, "link targets")
                    links.append(ch)
                # Only marginals and connectivity matter, and all choices of one link
                # join the same components: couple the choices by a common threshold.
                cuts = sorted({Fr(0), Fr(1)} | {ch[0][0] for ch in links})
                for lo, hi in zip(cuts, cuts[1:]):
                    D = frozenset(ch[0][1] if hi <= ch[0][0] else ch[1][1] for ch in links)
                    key = (frozenset(J), D)
                    out[key] = out.get(key, 0) + w * HALF * (hi - lo)
    return [(w, J, D) for (J, D), w in out.items()], exc


def clique_law(k):
    """Law Z at the clique pairing, Moebius ladder with k rungs, k even, r a rung."""
    x, y = 0, k
    B = Cubic(2 * k, sorted({tuple(sorted((i, (i + 1) % (2 * k)))) for i in range(2 * k)}
                            | {(i, i + k) for i in range(k)}))
    ed = lambda u, v: B.idx[frozenset((u % (2 * k), v % (2 * k)))]
    r = ed(x, y)
    # rail cycle of B' starting with phi (through x): phi, a1a2, ..., psi (through y), b1b2, ...
    ring = [None] + [ed(i, i + 1) for i in range(1, k - 1)] + [None] + [ed(k + i, k + i + 1) for i in range(1, k - 1)]
    outcomes = [([ed(i, i + k) for i in range(1, k)], None),
                ([e for e in ring[0::2] if e is not None], x), ([e for e in ring[1::2] if e is not None], y)]
    ports, others, out = {i for i, e in enumerate(B.HE) if r in e}, [e for e in range(B.m) if e != r], {}
    for N, z in outcomes:
        fixed = {e: B.end(e, z) for e in B.inc[z] if e != r} if z is not None else {}
        at = {}
        for e in N:
            for b in B.E[e]:
                need(b not in at, "matching")
                at[b] = e
        for e, b in fixed.items():
            need(b not in at, "matching")
            at[b] = e
        need(set(at) == set(range(2 * k)) - {x, y}, "all other vertices are covered")
        for coin in product((0, 1), repeat=len(N)):
            det = {e: B.E[e][c] for e, c in zip(N, coin)}
            det.update(fixed)
            J = set()
            for b in range(2 * k):
                if b in (x, y):
                    continue                                # only ports there (or nothing, if b = z)
                e = at[b]
                a, c = [i for i in B.inc[b] if i != e]
                J |= {B.h[b, frozenset((e, a))], B.h[b, frozenset((e, c))]} if det[e] == b \
                    else {B.h[b, frozenset((a, c))]}
            comp, items = components(others, [B.HE[i] for i in J]), []
            for e in N:
                b = next(b for b in B.E[e] if b != det[e])
                tg = [c for c in B.inc[b] if c != e and not set(B.E[c]) & {x, y}] or \
                     [c for c in B.inc[b] if c != e]
                need(len({comp[c] for c in tg}) == 1, "link targets")
                items.append(((b, e, tuple(tg)), comp[e], comp[tg[0]]))
            if z is not None:
                p, q = [e for e in B.inc[z] if e != r]
                items.append(((z, p, (q,)), comp[p], comp[q]))
            for t in two_trees(set(comp.values()), items):
                for c in (0, 1):
                    D = frozenset(B.h[b, frozenset((e, tg[c % len(tg)]))] for b, e, tg in t)
                    key = (frozenset(J), D)
                    out[key] = out.get(key, 0) + THIRD * HALF ** len(N) * HALF * HALF
    q, acc = check_node_law(B.m, B.HE, r, [(w, J, D) for (J, D), w in out.items()])
    blocks = {frozenset(B.h[b, frozenset((r, e))] for e in B.inc[b] if e != r) for b in (x, y)}
    name = root_name(sorted(ports), q)
    need(name[0] == "Z" and set(pairings(ports)[name[1]]) == blocks, "clique pairing at the root")
    need(all(len(a) == 3 for a in acc.values()), "universal")


def all_laws(B, r, seen):
    x, y = B.E[r]
    cnt = 0
    for b in (x, y):
        for f in B.inc[b]:
            if f != r:
                law, _ = build(B, r, "T", f)
                q, acc = check_node_law(B.m, B.HE, r, law)
                ports = sorted(i for i, e in enumerate(B.HE) if r in e)
                need(root_name(ports, q) == ("T", B.h[b, frozenset((r, f))]), "T law")
                need(all(len(a) == 3 for a in acc.values()), "T law is universal")
                cnt += 1
    f, bad = B.third(x, r), []
    for fp in [e for e in B.inc[y] if e != r]:
        law, exc = build(B, r, "Z", f, fp, seen)
        q, acc = check_node_law(B.m, B.HE, r, law)
        ports = sorted(i for i, e in enumerate(B.HE) if r in e)
        name = root_name(ports, q)
        block = frozenset((B.h[x, frozenset((r, f))], B.h[y, frozenset((r, fp))]))
        need(name[0] == "Z" and block in pairings(ports)[name[1]], "Z law")
        need(all(len(a) == 3 for v, a in acc.items() if v != exc), "universal off e_j")
        if exc is not None:
            seen.add("exceptional rung")
            bad.append({0, 1, 2} - acc[exc])
        cnt += 1
    if bad:
        need(all(len(b) == 1 for b in bad) and bad[0] != bad[1], "different bad marks")
    return cnt


def circular(k, moebius):
    E = [(i, i + k) for i in range(k)]
    if moebius:
        E += [(i, (i + 1) % (2 * k)) for i in range(2 * k)]
    else:
        E += [(i, (i + 1) % k) for i in range(k)] + [(k + i, k + (i + 1) % k) for i in range(k)]
    return Cubic(2 * k, sorted(tuple(sorted(e)) for e in E))


def main():
    seen, tot = set(), 0
    limit = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    prism = circular(3, False)
    tot += sum(all_laws(prism, r, seen) for r in range(prism.m))
    print("prism on 6 vertices: %d laws" % tot, flush=True)
    for n in (8, 10):
        if n > limit:
            continue
        good = [B for B in (Cubic(*graph6(s)) for s in CUBIC[n]) if B.three_connected()]
        need(len(good) == {8: 4, 10: 14}[n], "number of 3-connected cubic graphs")
        k = sum(all_laws(B, r, seen) for B in good for r in range(B.m))
        print("%d vertices: %d graphs, every root, %d laws" % (n, len(good), k), flush=True)
        tot += k
    k = 0
    for h in range(4, 8):
        for mo in (False, True):
            B = circular(h, mo)
            k += sum(all_laws(B, r, seen) for r in (B.idx[frozenset((0, h))], B.idx[frozenset((0, 1))]))
    print("prisms and Moebius ladders with 4 to 7 rungs: %d laws" % k, flush=True)
    tot += k
    for h in (4, 6):
        clique_law(h)
    print("Moebius ladders with 4 and 6 rungs: law at the clique pairing")
    need(seen == {"triangle", "weak edge", "ladder", "prism-odd", "prism-even", "moebius-odd",
                  "moebius-even", "exceptional rung"} or limit < 10, "every case of the proof occurs: %s" % seen)
    print("RESULT: ALL CHECKS PASSED (%d laws)" % (tot + 2))


if __name__ == "__main__":
    main()
