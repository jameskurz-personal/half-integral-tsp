"""Check the proposition on symmetric port laws for doubled cycles.

The cycle has a root and k-1 children A_1,...,A_(k-1). Two ports lead to A_1 and two to
A_(k-1). Two parallel copies join consecutive children. All states are enumerated.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

PAIRS = list(combinations(range(4), 2))         # ports 0,1 at A_1 and 2,3 at A_(k-1)


def child_states(s, J):
    """States at the children. J lists the chosen copies in each inner pair."""
    sides = [tuple(i in s for i in (0, 1)), *J, tuple(i in s for i in (2, 3))]
    return [a+b for a, b in zip(sides, sides[1:])]


def cheapest(k, s):
    """Least total multiplicity on each inner pair, over all even connected choices."""
    best = [None]*(k-2)
    for J in product(product((0, 1), repeat=2), repeat=k-2):
        if any(sum(c) % 2 for c in child_states(s, J)):
            continue
        for i, pair in enumerate(J):
            cost = sum(pair) or 2                # an unused pair needs one doubled copy
            best[i] = cost if best[i] is None else min(best[i], cost)
    return best


for k in range(3, 8):
    states = [frozenset(), frozenset(range(4)), *map(frozenset, PAIRS)]
    costs = {s: cheapest(k, s) for s in states}
    for i in range(k-2):
        cross = sum(costs[s][i] for s in states if len(s) == 2 and len(s & {0, 1}) == 1)
        same = sum(costs[s][i] for s in states if len(s) == 2 and len(s & {0, 1}) != 1)
        assert (cross, same) == (4, 4)          # expectation 4/3 for the uniform pair law
        assert costs[states[0]][i] == costs[states[1]][i] == 2
    s = frozenset((0, 1))
    pairs_only = any(all(sum(c) == 2 for c in child_states(s, J))
                     for J in product(product((0, 1), repeat=2), repeat=k-2))
    assert pairs_only == (k % 2 == 0)
    print(f"k={k}: load bound 4/3 on each inner pair;",
          "child states can all be pairs" if pairs_only else "no choice keeps all child states pairs")

for k in (4, 6, 8):
    child = [Counter() for _ in range(k-1)]
    load = Counter()
    for ports in PAIRS:
        s = frozenset(ports)
        crossing = len(s & {0, 1}) == 1
        for coins in product((0, 1), repeat=k-2):
            weight = F(1, 6*2**(k-2))
            J, D = [], []
            for i, c in enumerate(coins):
                one = (int(c == 0), int(c == 1))
                full = (i % 2 == 1) == (s == {0, 1})
                J.append(one if crossing else (1, 1) if full else (0, 0))
                D.append((0, 0) if crossing or full else one)
            assert all(sum(a)+sum(b) > 0 for a, b in zip(J, D))
            for v, state in enumerate(child_states(s, J)):
                assert sum(state) == 2
                child[v][state] += weight
            for i in range(k-2):
                for e in (0, 1):
                    load[i, e] += weight*(J[i][e]+2*D[i][e])
    assert all(len(law) == 6 and set(law.values()) == {F(1, 6)} for law in child)
    assert set(load.values()) == {F(2, 3)} and len(load) == 2*(k-2)
    print(f"k={k}: every child law is uniform on the six pairs and every load is 2/3")
