#!/usr/bin/env python3
"""Exact replay of the fractional node laws that close the census.

(1) L(Petersen), n = 15.  The stored laws realise all seven root laws (three
    Z laws and four T laws) at root 0 for every marking; the graph is vertex
    transitive, so P*_O holds for it.
(2) The eight (atom, root, root law) cases with n = 16 that integral colouring
    certificates do not cover.  The six graphs are rebuilt here: they are the
    six isomorphism classes of one-vertex insertions into L(Petersen).

Each law is checked from the definition: parity, connectivity, loads <= 2/3,
root law, no state O, and the set of forbidden pairings accepted at each vertex.
Standard library only; exact rational arithmetic.
"""
import json
import os
from itertools import combinations
from tsp43lib import (check_node_law, covers_all_markings, automorphism_orbit,
                      is_atom, need, root_name, stars)

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name):
    with open(os.path.join(HERE, "data", name)) as fh:
        return json.load(fh)


def line_graph_petersen():
    out = [(i, (i + 1) % 5) for i in range(5)] + [(i, i + 5) for i in range(5)]
    B = out + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    return 15, [(i, j) for i, j in combinations(range(15), 2) if set(B[i]) & set(B[j])]


def isomorphism(n, E1, E2, fix=None, accept=None):
    """Backtracking isomorphism test; fix = (a, b) forces a -> b, and accept, if
    given, is a further condition on the complete map (a dictionary)."""
    A, B = [[set() for _ in range(n)] for _ in range(2)]
    for X, E in ((A, E1), (B, E2)):
        for u, v in E:
            X[u].add(v)
            X[v].add(u)
    r = fix[0] if fix else 0
    order, parent = [r], [None]
    for k in range(n):
        for w in sorted(A[order[k]]):
            if w not in order:
                order.append(w)
                parent.append(k)

    def ext(img):
        k = len(img)
        if k == n:
            return accept is None or accept(dict(zip(order, img)))
        for w in B[img[parent[k]]]:
            if w not in img and all((order[i] in A[order[k]]) == (img[i] in B[w]) for i in range(k)):
                if ext(img + [w]):
                    return True
        return False
    return any(ext([s]) for s in ([fix[1]] if fix else range(n)))


def isomorphic(n, E1, E2):
    return isomorphism(n, E1, E2)


def cases(g):
    """Group the laws of one graph by (root, root law) and check each group."""
    n, E = g["n"], [tuple(e) for e in g["E"]]
    star, groups = stars(n, E), {}
    for rec in g["laws"]:
        q, acc = check_node_law(n, E, rec["root"], rec["law"])
        name = root_name(star[rec["root"]], q)
        need(name is not None, "root law is not one of the seven")
        groups.setdefault((rec["root"], name), []).append(acc)
    for key, accs in groups.items():
        need(covers_all_markings(accs), "markings not covered at %s" % (key,))
    return groups


def main():
    g = load("laws_line_graph_petersen.json")[0]
    n, E = g["n"], [tuple(e) for e in g["E"]]
    LP = line_graph_petersen()
    need(is_atom(n, E) and isomorphic(n, E, LP[1]), "graph is not L(Petersen)")
    gr = cases(g)
    need({r for r, _ in gr} == {0} and len(gr) == 7, "seven root laws at root 0")
    need(automorphism_orbit(n, E, 0) == set(range(n)), "vertex transitivity")
    print("L(Petersen): atom, vertex transitive, 7 root laws, %d exact laws, all 3^14 markings"
          % len(g["laws"]))

    # one-vertex insertions: delete two disjoint edges, join a new vertex to the four ends
    ins = []
    pairs = [(e, f) for e, f in combinations(LP[1], 2) if not set(e) & set(f)]
    need(len(pairs) == 345, "345 pairs of disjoint edges")
    for e, f in pairs:
        ins.append([x for x in LP[1] if x not in (e, f)] + [(v, 15) for v in e + f])
    data = load("laws_n16_exceptions.json")
    hit = [0] * len(data)
    for X in ins:
        k = [i for i, d in enumerate(data) if isomorphic(16, X, [tuple(e) for e in d["E"]])]
        need(len(k) == 1, "insertion matches exactly one listed graph")
        hit[k[0]] += 1
    need(all(hit), "every listed graph is an insertion")
    total = 0
    for d in data:
        need(is_atom(16, [tuple(e) for e in d["E"]]), "atom")
        gr = cases(d)
        need(all(name[0] == "Z" for _, name in gr), "only Z laws are exceptional")
        total += len(gr)
    need(total == 8, "eight cases")
    print("n = 16: 345 insertions fall into %d classes %s, all atoms; %d cases covered by %d exact laws"
          % (len(data), sorted(hit), total, sum(len(d["laws"]) for d in data)))
    print("RESULT: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
