#!/usr/bin/env python3
"""The two atoms on nine vertices, C_9(1,3) and C_3 x C_3 (Section 4 of the paper).

The table of the paper lists two Hamilton decompositions for each graph.  This script
checks the table and every statement of the proof: Hamiltonian cycles, complementary
edge sets, the pairings at 0 and at v_0, the even positions of the ports, and the
automorphisms.  Then it builds the six laws of P*_O at the root 0 from the displayed
decompositions and checks them, from the definition, for all 3^8 markings.
Standard library only.
"""
from itertools import permutations
from tsp43lib import covers_all_markings, is_atom, need
from verify_cayley import E2, verify_law

TABLE = {
    "C_9(1,3)": [("012347856", "036714528", "16|38"), ("012563478", "032854176", "18|36")],
    "C_3 x C_3": [("012534786", "028541763", "16|23"), ("012586743", "028714536", "13|26")]}
# port at 0 -> (v_0, column of the cycle, numbers of the port, pairings at v_0)
PORTS = {
    "C_9(1,3)": {1: (2, 0, [8, 8], ["13|58", "15|38"]), 3: (5, 1, [4, 6], ["24|68", "26|48"])},
    "C_3 x C_3": {1: (3, 0, [6, 2], ["06|45", "04|56"])}}
GRAPH = {
    "C_9(1,3)": {E2(i, (i + d) % 9) for i in range(9) for d in (1, 3)},
    "C_3 x C_3": {E2(3 * i + j, x) for i in range(3) for j in range(3)
                  for x in (3 * ((i + 1) % 3) + j, 3 * i + (j + 1) % 3)}}


def edges(word):
    v = [int(c) for c in word]
    need(sorted(v) == list(range(9)), "visits every vertex once")
    return [E2(v[i], v[(i + 1) % 9]) for i in range(9)]


def pairing(v, C, K):
    return frozenset(frozenset(w for e in X if v in e for w in e if w != v) for X in (C, K))


def parse(text):
    return frozenset(frozenset(map(int, b)) for b in text.split("|"))


def number(word, v0, e):
    """Number of the edge e when the cycle is numbered 1, ..., 9 from v0."""
    i = word.index(str(v0))
    return edges(word[i:] + word[:i]).index(e) + 1


def main():
    for name, rows in TABLE.items():
        E = GRAPH[name]
        need(is_atom(9, [tuple(sorted(e)) for e in E]), "atom")
        D = []
        for w, k, p in rows:
            C, K = edges(w), edges(k)
            need(len(set(C)) == 9 == len(set(K)) and not set(C) & set(K) and set(C) | set(K) == E, "decomposition")
            need(pairing(0, C, K) == parse(p), "pairing at 0")
            D.append((set(C), set(K)))
        need(rows[0][2] != rows[1][2], "different pairings at 0")
        autos = [a for a in permutations(range(9)) if a[0] == 0
                 and all(E2(a[u], a[v]) in E for u, v in map(tuple, E))]
        ports, laws = {}, {}
        for q, (v0, col, numbers, pairs) in PORTS[name].items():
            for (w, p, d) in zip(rows, pairs, D):
                need(number(w[col], v0, E2(0, q)) == numbers[rows.index(w)], "number of the port")
                need(pairing(v0, *d) == parse(p), "pairing at v_0")
            need(all(x % 2 == 0 for x in numbers) and pairs[0] != pairs[1], "even numbers, different pairings")
            for a in autos:
                ports.setdefault(a[q], (a, q, v0))
        need(sorted(ports) == sorted(next(iter(e - {0})) for e in E if 0 in e), "all four ports")
        V = list(range(9))
        for F, K in D:                                   # thirds laws, no lifted vertex
            name_q, acc, _ = verify_law(V, F, K, 0, "Z", None, None)
            laws.setdefault(name_q, []).append(acc)
        for port, (a, q, v0) in ports.items():           # triangle laws, one lifted vertex
            for F, K in D:
                image = lambda X: {frozenset(a[v] for v in e) for e in X}
                name_q, acc, _ = verify_law(V, image(F), image(K), 0, "T", E2(0, port), a[v0])
                laws.setdefault(name_q, []).append(acc)
        need(sorted(q[0] for q in laws) == ["T"] * 4 + ["Z"] * 2, "six root laws")
        need(all(covers_all_markings(x) for x in laws.values()), "every marking")
        print("%-9s: table correct; 6 root laws from %d displayed laws, all 3^8 markings"
              % (name, sum(map(len, laws.values()))))
    print("RESULT: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
