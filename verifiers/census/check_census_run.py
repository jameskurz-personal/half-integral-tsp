#!/usr/bin/env python3
"""Final accounting for one run of run_census_full.sh.  Exit status 0 only if

 * the numbers of connected quartic graphs, atoms and cases (7 per atom and root)
   are those of the paper, and for n <= 16 the weighted number of labelled graphs
   agrees with a recursion that does not use the graph generator;
 * every case is covered by verified colouring certificates or is in the residual
   list, without repetitions;
 * the residual list is empty for n <= 14, and for n = 15, 16 it is matched one to
   one with the cases closed by the exact rational laws in data/, which are verified
   again here;
 * for archived runs, the SHA-256 values of the certificate streams are the archived
   ones.

usage: check_census_run.py work-directory n pieces fresh|archived
       check_census_run.py --residual n file       (only the third item)
Standard library only.
"""
import os
import re
import sys
from tsp43lib import graph6, is_atom, need, pairings, stars
from verify_census_small import labelled_connected
from verify_fractional_laws import cases, isomorphic, isomorphism, line_graph_petersen, load

HERE = os.path.dirname(os.path.abspath(__file__))
QUARTIC = {10: 59, 11: 265, 12: 1544, 13: 10778, 14: 88168, 15: 805491, 16: 8037418}
ATOMS = {10: 49, 11: 227, 12: 1354, 13: 9722, 14: 81305, 15: 755643, 16: 7635677}
# The four triangle laws in the notation of the C++ programs: the ports are sorted by
# their other ends, and the name says which port is left out.
OMIT = {"T111": 0, "T100": 1, "T010": 2, "T001": 3}


def lines(path):
    with open(path) as fh:
        return fh.read().splitlines()


def ends(E, v):
    """Other ends of the edges at v, in increasing order (the port order)."""
    return sorted(a + b - v for a, b in E if v in (a, b))


def pairing_ends(E, v, i):
    a = ends(E, v)
    j = i + 1
    return frozenset((frozenset((a[0], a[j])), frozenset(x for k, x in enumerate(a) if k not in (0, j))))


def suppress(n, E, r, p):
    """Delete r and join the ends inside each block of p; None if not simple."""
    new = [tuple(sorted(b)) for b in p]
    old = [e for e in E if r not in e]
    if set(new) & set(old):
        return None
    name = {v: i for i, v in enumerate(v for v in range(n) if v != r)}
    return [tuple(sorted((name[a], name[b]))) for a, b in old + new]


def residual_petersen(keys):
    """n = 15: L(Petersen), clique marking: four T laws and two Z laws at each root."""
    names = {k[0] for k in keys}
    need(len(names) == 1, "one exceptional graph at n = 15")
    n, E = graph6(names.pop())
    need(is_atom(n, E) and isomorphic(n, E, line_graph_petersen()[1]), "the graph is L(Petersen)")
    edge, want = set(E), set()
    for r in range(n):
        want |= {(r, q) for q in OMIT}
        clique = [i for i in range(3)
                  if all(tuple(sorted(b)) in edge for b in pairing_ends(E, r, i))]
        need(len(clique) == 1, "one clique pairing")
        want |= {(r, "Z%d" % i) for i in range(3) if i != clique[0]}
    need({k[1:] for k in keys} == want and len(keys) == 90, "the 90 cases of L(Petersen)")
    g = load("laws_line_graph_petersen.json")[0]
    need(isomorphic(n, E, [tuple(e) for e in g["E"]]), "graph of the stored laws")
    need(len(cases(g)) == 7, "seven laws at one root; the graph is vertex transitive")


def residual_insertions(keys):
    """n = 16: exactly the roots and pairings whose suppression gives L(Petersen)."""
    LP = line_graph_petersen()[1]
    want = set()
    graphs = {g: graph6(g) for g in {k[0] for k in keys}}
    for g, (n, E) in graphs.items():
        need(n == 16 and is_atom(n, E), "atom")
        for r in range(n):
            for i in range(3):
                X = suppress(n, E, r, pairing_ends(E, r, i))
                if X is not None and isomorphic(15, X, LP):
                    want.add((g, r, "Z%d" % i))
    need(set(keys) == want and len(keys) == 8 and len(graphs) == 6, "the eight insertion cases")
    # match them with the verified laws: same root, same pairing, other vertex names
    stored = []
    for d in load("laws_n16_exceptions.json"):
        E = [tuple(e) for e in d["E"]]
        for (r, (kind, i)) in cases(d):
            need(kind == "Z", "only thirds laws")
            blocks = pairings(stars(16, E)[r])[i]
            stored.append((E, r, frozenset(frozenset(sum(E[e]) - r for e in b) for b in blocks)))
    used = set()
    for g, r, q in keys:
        n, E = graphs[g]
        p = pairing_ends(E, r, int(q[1]))
        hit = [j for j, (F, s, b) in enumerate(stored) if j not in used and isomorphism(
            n, E, F, (r, s), lambda f: frozenset(frozenset(f[x] for x in c) for c in p) == b)]
        need(hit, "no stored law for %s %d %s" % (g, r, q))
        used.add(hit[0])
    need(len(used) == len(stored) == 8, "laws and cases correspond")


def check_residual(n, rows):
    keys = [(g, int(r), q) for g, r, q in (x.split() for x in rows)]
    need(len(set(keys)) == len(keys), "repeated residual case")
    if n == 15:
        residual_petersen(keys)
    elif n == 16:
        residual_insertions(keys)
    else:
        need(not keys, "%d cases are open" % len(keys))
    print("residual: %d cases%s" % (len(keys), ", all closed by verified rational laws" if keys else ""))


def check_run(B, n, P, mode):
    graphs = atoms = labelled = covered = uncovered = retried = 0
    residual, digest = [], []
    logs = [os.path.join(B, "filter.all")] if mode == "archived" and n <= 15 else []
    for k in range(P):
        Q = os.path.join(B, "piece%d" % k)
        if not logs or mode == "fresh" or n == 16:
            logs.append(os.path.join(Q, "filter.log"))
        text = lines(os.path.join(Q, "check.log"))
        need(len(text) == 1, "checker output of piece %d" % k)
        m = re.match(r"check_certificates laws ZT graphs (\d+) certs (\d+) cases_covered (\d+) uncovered (\d+) "
                     r"label_mismatch 0 ", text[0])
        need(m, "checker output of piece %d: %s" % (k, text[0]))
        g, _, c, u = map(int, m.groups())
        need(g == len(lines(os.path.join(Q, "atoms"))) and c + u == 7 * n * g, "cases of piece %d" % k)
        need(u == len(lines(os.path.join(Q, "requested"))), "uncovered cases of piece %d" % k)
        atoms, covered, uncovered = atoms + g, covered + c, uncovered + u
        part = lines(os.path.join(Q, "residual"))
        retried += u - len(part)
        residual += part
        digest += lines(os.path.join(Q, "sha256"))
    for path in logs:
        m = re.match(r"n %d quartic (\d+) atoms (\d+) .* labelled_quartic (\d+) " % n, " ".join(lines(path)))
        need(m, "filter output")
        graphs, labelled = graphs + int(m.group(1)), labelled + int(m.group(3))
    print("n = %d: %d quartic graphs, %d atoms, %d cases, %d after one lift, %d more after two lifts, %d residual"
          % (n, graphs, atoms, covered + uncovered, covered, retried, len(residual)))
    check_residual(n, residual)
    need(graphs == QUARTIC[n] and atoms == ATOMS[n], "expected %d graphs and %d atoms" % (QUARTIC[n], ATOMS[n]))
    need(labelled == labelled_connected(n), "labelled count")
    print("labelled connected quartic graphs: %d, as in the recursion" % labelled)
    if mode == "archived":
        name = "n16_stream_sha256.txt" if n == 16 else "n14_n15_stream_sha256.txt"
        rows = [x.split()[-1] if n == 16 else x.split()[0] for x in lines(os.path.join(HERE, name))]
        want = rows if n == 16 else rows[:3] if n == 14 else rows[3:]
        need(digest == want, "SHA-256 values differ from the archive")
        print("all %d SHA-256 values agree with the archive" % len(want))


def main():
    if sys.argv[1] == "--residual":
        check_residual(int(sys.argv[2]), lines(sys.argv[3]))
    else:
        check_run(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])


if __name__ == "__main__":
    main()
