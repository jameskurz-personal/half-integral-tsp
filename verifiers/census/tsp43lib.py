"""Shared exact-arithmetic helpers (standard library only).

Conventions follow the paper.  H is a simple 4-regular graph on 0..n-1 with an
edge list E, r is the root.  A *node law* is a list of (weight, J, D): J and D
are disjoint sets of edges not at r; the state at r is recomputed from parity.
The empty state is called O in comments and messages, the full state F.  The
pairings of four edges a < b < c < d are numbered 0: ab|cd, 1: ac|bd, 2: ad|bc.
"""
from fractions import Fraction as Fr
from itertools import combinations, product

THIRD, TWOTHIRDS = Fr(1, 3), Fr(2, 3)


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def graph6(s):
    s = s.strip()
    n = ord(s[0]) - 63
    bits = "".join(format(ord(c) - 63, "06b") for c in s[1:])
    E, k = [], 0
    for v in range(1, n):
        for u in range(v):
            if bits[k] == "1":
                E.append((u, v))
            k += 1
    return n, E


def stars(n, E):
    return [[i for i, e in enumerate(E) if v in e] for v in range(n)]


def pairings(four):
    """The three partitions of a 4-set into two 2-sets, as pairs of frozensets."""
    a, b, c, d = sorted(four)
    f = frozenset
    return [(f((a, b)), f((c, d))), (f((a, c)), f((b, d))), (f((a, d)), f((b, c)))]


def components(verts, edges):
    par = {v: v for v in verts}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for u, v in edges:
        par[find(u)] = find(v)
    return {v: find(v) for v in verts}


def is_connected(verts, edges):
    return len(set(components(verts, edges).values())) == 1


def is_atom(n, E):
    """Simple, 4-regular, and every cut with >= 2 vertices on both sides has
    >= 6 edges.  Brute force over all vertex sets (Gray code)."""
    if len({frozenset(e) for e in E}) != 2 * n or len(E) != 2 * n:
        return False
    if any(u == v for u, v in E) or any(len(s) != 4 for s in stars(n, E)):
        return False
    adj = [0] * n
    for u, v in E:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    S, cut, size = 0, 0, 0
    for g in range(1, 1 << (n - 1)):
        v = (g & -g).bit_length() - 1
        inside = bin(adj[v] & S).count("1")
        if S >> v & 1:
            cut += 2 * inside - 4
            size -= 1
        else:
            cut += 4 - 2 * inside
            size += 1
        S ^= 1 << v
        if 2 <= size <= n - 2 and cut < 6:
            return False
        if size in (1, n - 1) and cut != 4:
            return False
    return True


def Z_law(p):
    return {p[0]: THIRD, p[1]: THIRD, p[0] | p[1]: THIRD}


def T_law(ports, t):
    return {frozenset(c): THIRD for c in combinations([e for e in ports if e != t], 2)}


def root_name(star, law):
    """Identify a root law as ('Z', i) (i = index of the pairing) or ('T', t)."""
    for i, p in enumerate(pairings(star)):
        if law == Z_law(p):
            return ("Z", i)
    for t in star:
        if law == T_law(star, t):
            return ("T", t)
    return None


def check_node_law(n, E, r, law):
    """Exact check of a node law without state O.

    Returns (root law, accepted) where accepted[v] is the set of forbidden
    pairings mu (indices 0,1,2) for which the law at v avoids mu (the set W_mu)."""
    star = stars(n, E)
    ports, others = frozenset(star[r]), [v for v in range(n) if v != r]
    load, st, total = [Fr(0)] * len(E), [{} for _ in range(n)], Fr(0)
    for w, J, D in law:
        need(all(type(e) is int and 0 <= e < len(E) for e in list(J) + list(D)), "edge numbers")
        need(len(set(J)) == len(list(J)) and len(set(D)) == len(list(D)), "repeated edge")
        w, J, D = Fr(w), frozenset(J), frozenset(D)
        need(w > 0 and not J & D and not (J | D) & ports, "bad column")
        total += w
        need(is_connected(others, [E[i] for i in J | D]), "J u D not connected on V - r")
        s = frozenset(e for e in ports if len(J & set(star[sum(E[e]) - r])) % 2)
        X = J | s
        for v in range(n):
            x = X & set(star[v])
            need(len(x) % 2 == 0, "odd degree")
            st[v][x] = st[v].get(x, 0) + w
        for e in X:
            load[e] += w
        for e in D:
            load[e] += 2 * w
    need(total == 1, "total mass")
    need(max(load) <= TWOTHIRDS, "load above 2/3")
    acc = {}
    for v in others:
        need(frozenset() not in st[v], "state O at %d" % v)
        P = [st[v].get(a, 0) + st[v].get(b, 0) for a, b in pairings(star[v])]
        acc[v] = {m for m in range(3)
                  if sum(P) - P[m] == TWOTHIRDS and all(P[m] <= P[q] for q in range(3))}
        need(acc[v], "no marking accepted at %d" % v)
    return st[r], acc


def covers_all_markings(accs):
    """accs: list of dicts v -> set of accepted markings, one per law.  True if
    every assignment v -> {0,1,2} is accepted by at least one law."""
    special = [v for v in accs[0] if any(len(a[v]) < 3 for a in accs)]
    need(len(special) <= 11, "too many special vertices")
    return all(any(all(m in a[v] for v, m in zip(special, mu)) for a in accs)
               for mu in product(range(3), repeat=len(special)))


def automorphism_orbit(n, E, r):
    """The orbit of r under Aut(H), by backtracking along a BFS order."""
    adj = [set() for _ in range(n)]
    for u, v in E:
        adj[u].add(v)
        adj[v].add(u)
    order, parent = [r], [None]
    for k in range(n):
        for w in sorted(adj[order[k]]):
            if w not in order:
                order.append(w)
                parent.append(k)

    def extend(img):
        k = len(img)
        if k == n:
            return True
        for w in adj[img[parent[k]]]:
            if w not in img and all((order[i] in adj[order[k]]) == (img[i] in adj[w]) for i in range(k)):
                if extend(img + [w]):
                    return True
        return False
    return {s for s in range(n) if extend([s])}


def simplex_feasible(cols, b):
    """Exact phase-one simplex (Bland's rule): x >= 0 with sum x_j cols[j] = b.
    cols are dicts row -> value.  Returns {j: x_j} or None."""
    m, N = len(b), len(cols)
    sg = [1 if v >= 0 else -1 for v in b]
    T = [{} for _ in range(m)]
    for j, c in enumerate(cols):
        for i, v in c.items():
            if v:
                T[i][j] = Fr(v) * sg[i]
    rhs = [Fr(v) * s for v, s in zip(b, sg)]
    for i in range(m):
        T[i][N + i] = Fr(1)
    basis, z = [N + i for i in range(m)], {}
    for i in range(m):
        for j, v in T[i].items():
            if j < N:
                z[j] = z.get(j, 0) - v
    while True:
        cand = [j for j, v in z.items() if v < 0 and j < N]
        if not cand:
            break
        e = min(cand)
        rows = [(rhs[i] / T[i][e], basis[i], i) for i in range(m) if T[i].get(e, 0) > 0]
        i = min(rows)[2]
        pv = T[i][e]
        T[i] = {j: v / pv for j, v in T[i].items()}
        rhs[i] /= pv
        for k in range(m):
            f = T[k].get(e, 0) if k != i else 0
            if f:
                for j, v in T[i].items():
                    w = T[k].get(j, 0) - f * v
                    if w:
                        T[k][j] = w
                    else:
                        T[k].pop(j, None)
                rhs[k] -= f * rhs[i]
        f = z[e]
        for j, v in T[i].items():
            w = z.get(j, 0) - f * v
            if w:
                z[j] = w
            else:
                z.pop(j, None)
        basis[i] = e
    if any(basis[i] >= N and rhs[i] for i in range(m)):
        return None
    return {basis[i]: rhs[i] for i in range(m) if basis[i] < N and rhs[i]}
