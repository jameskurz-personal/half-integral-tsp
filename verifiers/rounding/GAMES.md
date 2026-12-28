# Direct constraints and factorization mixtures

For one admissible coloring a single specified disjoint same-cycle pair can always get at least $2/5$ at $r=4/5$. Use $x_i=1,x_j=-1$ and zeros elsewhere in the split-graph extension. The simultaneous problem has a different feasible region. With independent fair cycle seeds the only remaining decisions are probabilities on even link subsets Z of J. Indeed any such subset integrates around every cycle and gives a lift, and every lift has such a Z. Every same-cycle disagreement is the xor of the arc links. Pair constraints are therefore linear inequalities on the **distribution**. A prescription of first-order marginals need not enforce them.

For a fixed coloring, first randomizing link marginals and then taking feasible extensions with overall mean $4/5$ yields a feasible law in this same LP by averaging. Conversely choosing a single deterministic Z from a feasible LP law is already such a randomization. Further randomization cannot bypass a dual bound for this LP. This conclusion concerns the specified link means and same-cycle probabilities. It leaves open other methods of balancing stars.

## Three finite games

Use a row for each admissible unordered factorization F and each even Z. For disjoint pairs let A be thirteen times the disagreement in the balanced construction conditional on this row, including the $3/13$ color alternative. It is 8 on opposite colors, 5 on different cycles of like color, and 10 times the arc xor otherwise. For incident pairs the analogous scores are 8 for opposite colors and $10Z_v$ otherwise. Use three sets of rules.

1. **Fixed** uses the first admissible coloring in the enumeration and requires $E(5Z_v-4)=0$ for each v.
2. **Mix** uses all admissible colorings with $E[1_F(5Z_v-4)]=0$ for every F and v.
3. **Pool** uses all admissible colorings with $E[1_{\tau_v=j}(5Z_v-4)]=0$ for every v and every local partition j into like-color pairs. The partition is indexed by the partner of the first incident edge. This lets conditional link rates vary across colorings. It enforces exactly the necessary correction to incident score 8 wherever a particular pair has like color.

Denote these homogeneous equality columns by B. For a nonnegative vector x of row masses, minimize $M=\sum x$ subject to $A^Tx\ge1,\ B^Tx=0$. Dividing by M gives the best possible minimum disjoint disagreement $1/(13M)$ in the stated game. Its worst disjoint sign mean is $b=1-2/(13M)$. Dual weights $y\ge0$ and free v satisfy $Ay+Bv\le1$, with $\sum y=M$. Thus each equality of primal and dual objectives certifies an optimum.

## The eight-vertex graph

[atoms.in](atoms.in) fixes the edge order of the graph called g5. [games.py](games.py) generates 17 admissible factorizations and 1,824 rows. The three dictionaries for each mode of [game_g5.json](game_g5.json) store the nonzero entries of x, y and v in that order, indexed from zero. The verifier clears denominators and checks both sides of the linear program using integers.

| Rule | Optimal worst sign mean b | Minimum disagreement (1−b)/2 |
|---|---|---|
| Fixed | 33/65 | 16/65 |
| Mix | 11/91 | 40/91 |
| Pool | 11/91 | 40/91 |

The 24/169 obstruction in Theorem 1.5(b) concerns the coarse score assigned to edges on the same cycle. The optimized link law uses the positions of both edges on that cycle.
