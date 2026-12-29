# A zero-doubling obstruction at every odd order at least five

The following proof uses the seven root laws, the marking condition in `tsp43lib.check_node_law`, and connectivity on the vertices other than the root. It allows arbitrary probability distributions.

## Construction

Take a root $r$ and $k$ disjoint pairs of vertices $L_1,\ldots,L_k$, with $k\ge2$. Join consecutive pairs by all four edges of a $K_{2,2}$. Add the edge within each of the two end pairs and join $r$ to all four end vertices. There are $2k+1$ vertices. Every vertex has degree four, and the graph is simple and connected.

## The graph is an atom

Consider any cut with at least two vertices on both sides. Call a layer split if its two vertices are separated. Each link touching a split layer contributes exactly two crossing edges. A link between unsplit layers contributes four if they lie on different sides, zero otherwise. Each split end contributes another two from its internal edge and the root edges together. An unsplit end opposite the root contributes two.

* With no split layer, a change of sides costs four. A single change puts the ends on opposite sides, adding two. With no change the only possible proper cut isolates the root.
* With one split layer the incident links and possible end contribution cost four. If no further edge crosses, all unsplit layers on either side of it must lie on the root side, so the cut isolates a single vertex. Otherwise the cost is at least six.
* With at least two split layers, count the touched links and the split ends as distinct positions on the chain with one extra position at either end. Two distinct layers touch at least three such positions, each costing two.

Thus all nontrivial cuts have size at least six.

## A marking that rules out every simple law

At each interior vertex mark the partition into the two edges to the preceding layer and the two edges to the next. At an end vertex mark the root edge and its same-layer edge together, opposite the two edges to its neighboring layer. Choose either Z law that pairs each left root port with a right root port.

For a zero-doubling outcome, write $X$ for the even subgraph after recovering the root ports by parity. Score one point at a nonroot vertex if $X$ meets either block of its marking in odd size. The two blocks have the same parity. The definition of acceptance requires probability $2/3$ of a point at every vertex. The expected score must therefore be $4k/3$.

In each of the two pair states of the root, exactly one root edge enters each end. The number of selected edges in the first link is odd by the parity sum on the first layer. The same parity propagates from link to link by the parity sum on each interior layer. Each layer then has exactly one scoring vertex, for a total of $k$.

In the full root state every link has even parity by the same argument. The score in each layer is zero or two. If every vertex scored, it would use exactly one edge of each marked block. Thus every nonroot vertex would have degree two in $X$. Deleting the full root leaves four vertices of degree one and the others of degree two, giving only $2k-2$ edges on $2k$ vertices. This violates the required connectivity. Hence the full-state score is at most $2k-2$.

Each root state has mass $1/3$. The score bound gives

$$
\mathbb E[\mathrm{score}]\le\frac{k+k+(2k-2)}{3}
=\frac{4k-2}{3}<\frac{4k}{3}.
$$

This proves failure for both cross-pair Z laws. It also shows where doubled edges can matter. They can connect components without changing the parity score.

## Correspondence with the census

| Order | Root | Layers in order | Failing laws |
|---|---|---|---|
| 9 | 6 | (0,3) (7,8) (1,2) (4,5) | Z1, Z2 |
| 11 | 0 | (5,7) (1,2) (9,10) (3,4) (6,8) | Z0, Z2 |
| 13 | 10 | (0,4) (8,9) (2,3) (6,7) (11,12) (1,5) | Z0, Z2 |

The script `replay/verify_chain.py` checks the graph labels, pairings and score bounds. The sparse integer inequalities in `zero/farkas.json` give a second proof for these six keys, with fewer marked vertices participating in the bound. The markings in those two proofs may differ.
