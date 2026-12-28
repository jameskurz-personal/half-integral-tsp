# What the matching distribution can and cannot guarantee

## A short switch on the 62-vertex graph

On [the original input](badround.json), the shore 0 through 30 has 32 crossing edges. The supplied matching takes 31. Removing it leaves precisely the edge 30–61 across the cut. The two induced halves of the residual are subdivided cubic graphs. The input has λ=12.

A single alternating cycle works here. Toggle
$$
25,44,55,9,29,45,49,11,25.
$$
It replaces four deleted cross edges with four deleted internal edges. The residual cut rises from one to five and the entire residual is bridgeless. [Switched matching](switch.json)

## Failure with probability one under exact quarter marginals

There is a **simple nonbipartite quartic atom with λ=12 and 992 vertices** and a law on perfect matchings with every edge marginal exactly 1/4, such that **every sampled residual has a bridge**. It also has a bridgeless choice. This rules out reasoning from the marginals alone, including the claim that every decomposition gives positive probability of success. It does not rule out selecting a good distribution.

Use 16 copies of the 62-vertex graph, numbered cyclically. In each remove the induced matching
$$
 B_0=\{31–47,32–49,33–52\},\qquad
 B_1=\{34–55,35–58,40–46\}.
$$
At interface i between copies i−1 and i, use the triple with subscript i mod 2. For each of its edges xy replace the two removed copies by the two cross edges joining x to the other y in opposite directions between cells. There are six links per interface and twelve per cell. The graph is simple and quartic and retains the nonbipartite first half of a cell.

### Cyclic connectivity

In the internal graph of a cell (the base minus the six edges), a nonconstant cut of size below six must have a shore which is a single vertex or two adjacent vertices with at most one link end in that shore. Indeed the same cut in the base has size at most eleven, hence a forest shore. For a forest on s vertices the internal cut is at least 2s+2−s=s+2, since the removed edges are a matching. At s=3 a disconnected forest costs at least seven. A connected tree costs at least six because its three vertices cannot all be link ends, which are independent in the internal graph. For s=2 disconnected the lower bound is 8−2=6, and adjacent vertices have at most one link end. So only a singleton or an adjacent pair can occur.

Consider a cyclic cut below twelve in the ring. At most one cell costs at least six internally. Make each other split cell constant, moving its small shore to its large side. This cannot increase the cut since at most one link is affected. On either original global shore, the removed fragments are trees with at most one external incidence each, hence on no cycle of that shore. Original cycles remain. If all cells are now constant, a nontrivial cut costs at least twelve. Otherwise the one remaining split cell costs at least six internally, so the path of other cells must be constant or another six links cross. With all other cells on the same side, the opposite shore contains a cycle entirely within the split cell. Reinstating its six original edges costs no more across the cut than the links they replace. In the base the other shore may in principle have lost its cycle. If it is a forest of size s, however, then since the split cell has 12 link ends, at least 12−s outgoing links are cut, and at least s+2 internal edges cross. This already costs at least fourteen. Otherwise the base cyclic bound gives twelve. Contradiction. Isolating one whole cell attains twelve, with both shores cyclic. The same reasoning or the quartic forest formula shows atomicity.

### Eight equally weighted tickets

[ring.json](ring.json) stores 16 base matchings as zero-based edge indices. Assign row i to cell i. The rows at each interface have the same selected subset of its triple. Use both crossed copies for each selected pair. Rotate the list through all eight even shifts. Within each parity of the list each base edge occurs exactly twice. Hence internal and switched edges all have marginal 1/4. Positions 12 and 15 in the original list are the supplied bad matching. A bad cell retains the bridge cut around its first 31 vertices since none of the six switched edges touches them. [ring.py](ring.py) checks the eight matchings and actual bridges. The original search used SAT and an Euler tour to order the rows. Replay uses the saved rows. The [base cut check](cuts.py) uses a SAT solver to enumerate cuts of size at most 12 with minimum internal degree two on each side. A minimum cyclic cut can be chosen with this property. Moving a vertex of internal degree at most one preserves both cycles and reduces the cut.

For a good choice repeat the switched matching of the first section in every cell. It uses no B edge. The new residual is a graph cover of the good cubic base residual. Each cycle of the base lifts to disjoint cycles, so the cover has no bridge.
