# Full condition (T) at cyclic edge-connectivity 24

## Main theorem

Let A be a simple quartic atom of order n ≥ 10. Assume every cut having a cycle on each side has size at least 24. Then A satisfies (T) at **every** root. All four input laws work for **every** assignment of child pairings. No assumption on descendants, Hamiltonicity or bipartiteness is needed.

Here z is the root, B = A − z, and a child is any vertex of B. A pattern records which incident edges are single. A balanced law has equal probabilities on complementary patterns. In pairing j the two complementary 2-sets have total mass m_j. The empty and full patterns together have mass s. Write U for equal mass on the six 2-sets, and V_j for mass 2/3 in j and 1/3 in s, balanced. Their convex hull R′ is given by balance, s ≤ 1/3 and all m_j+s ≥ 1/3. For each prescribed j_v the output at v must satisfy equality there. We require an even multigraph on A, multiplicities 0,1,2, with connected spanning restriction to B and every interior expected multiplicity at most 2/3. Root edges represent boundary parities.

The proof first constructs three even edge sets. Together with their complements they give six equally likely choices of singles. Their conditional child laws will be U or V_h with h different from the prescribed j_v. We control the probability of the latter event by coupling two spanning trees. We then pay for connectivity across the six choices in aggregate.

## 1. Cuts and transitions

The girth is at least 12. Indeed a shortest cycle of length g is induced and cuts 2g edges. If g < 12 the complement must be a forest, so n ≤ 2g−1. For g ≤ 5 this contradicts n ≥ 10. For 6 ≤ g ≤ 11 the depth-two trees at both ends of an edge already give n ≥ 26. In particular n ≥ 26 throughout. Every cut with at least 11 vertices per side has size ≥ 24, since a forest on m ≥ 11 vertices has 2m+2c ≥ 2m+2 exits, where c is its number of components. The two depth-five trees at an edge give n ≥ 2(1+3+9+27+81+243) = 728. This existence argument is separate from the census through order 12 and gives no running time for sampling.

Choose any transition system P, one pairing of incident edges at each nonroot vertex. Leave the four ends at z unpaired. Following the transitions partitions E(A) into closed trails and exactly two open trails ending at root stubs. Each, closed through z when necessary, contains a cycle and visits at least 11 distinct nonroot vertices. Define K(P) to have these trails as nodes and one edge per child v joining the trails of its two visits, possibly a loop.

**Packing claim.** K(P) admits a spanning tree distribution with each marginal ≤ α = 1/6. For a partition into h ≥ 2 groups, let q be the number of K(P) edges crossing. For group i, let t_i count nonroot vertices shared by i and the other groups, and b_i the number of root stubs belonging to i. Assign nonroot vertices exclusive to i to its shore, those exclusive to the rest to the opposite shore, and divide the t_i shared vertices so both shores have ≥ 11 nonroot vertices. This is possible since both visit sets have size ≥ 11 and n−1 ≥ 22. Put z opposite i. At most 2t_i+b_i edges cross, by charging each mixed vertex for its two incidences in the group opposite its assignment and charging z for the stubs in i. Thus

    24h ≤ Σ(2t_i+b_i) = 4q+4,  q ≥ 6h−1.

This implies the claim by the spanning tree packing theorem. Equivalently, for any nonnegative costs, the minimum tree cost is the integral over thresholds of the number of components of the cheap-edge graph minus one, by Kruskal's algorithm. The partition inequality bounds that integral by α times the sum of costs. Separation from the convex hull of tree vectors plus the nonnegative orthant gives the asserted marginal bound. We use this integral and separation argument again below.

## 2. First bit with no child defects

Use the prescribed pairings J = (j_v). Fix **any** spanning tree T in K(J). We will assign a bit f_e to each edge. At every child exactly two bits will be 1. Its equal-bit pairing P_v will agree with j_v only on a subset Y of the tree edges T (identified by their vertex labels).

Fix the four root bits temporarily to any even pattern. Require the bit to flip at each visit of each J-trail except at vertices of Y, where it stays the same at both visits. On each closed trail the number of flips must be even. On each open trail it must have parity equal to the XOR of its endpoint bits. These are degree parity equations on Y in K(J). The demands sum to zero modulo two since there are two visits per child and the root pattern is even. There is a unique solution Y ⊆ T by leaf elimination.

The bit sequences on the two open trails are now fixed. Each closed trail has one free phase, meaning that we can complement its bits. At a vertex of Y the two visits must have opposite constant values to give degree two. These are XOR constraints on the phases along a forest. They can be solved unless the two open nodes are connected in Y and their fixed phases disagree with the required relation. All other vertices already have two 1s and their equal-bit pairing is different from J.

* For input U choose a root 2-set taking both stubs of one open trail, or a 2-set taking one stub from each. Their two solutions Y differ by precisely the tree path joining the open nodes, since both endpoint demands toggle. The two open nodes are distinct. Their path is nonempty, and the solutions are complementary on each path edge. At most one solution contains the entire path. Choose one without it.
* For input V_p the choices for f at z are empty or one side of p. If that side meets each open trail once, use the same path argument. Otherwise switching from empty to that side complements the entire sequence on just one open trail and leaves Y unchanged. If the path is present exactly one choice satisfies its phase relation, and if absent both work.

Thus f exists and P is a transition system with P_v = j_v exactly on Y. In particular no vertex in B has constant f. This step uses the freedom to mix the root types inside the final six choices.

## 3. Coupling the trees

Let H = K(P). Each P-trail has constant f. The visits at a child have opposite f values, so H is bipartite and loopless. We need a low-cost spanning tree of H avoiding Y. Here H itself depends on T. For **any** nonnegative vertex weights w, put W = Σ_v w_v. We show that one can choose T, f and a tree D of H−Y such that

    w(D) ≤ (1/6 + (1/5)(2+1/6)) W = (3/5) W.             (1)

Construct a graph C on the 2n original edge labels. At child v make two links joining the paired labels of J and a third link joining one label from each pair. Call the latter the bridge link b_v (it need not be a graph-theoretic bridge). Each of the three costs w_v. There are no links at z. Contracting the paired links gives K(J) with edges b_v. Let c be the minimum spanning tree cost of C.

**Two-tree selection.** There is a tree T of K(J) and a tree R of C using no b_v with v in T, with

    cost(R) ≤ c + (1/5)(2+1/6) W.

To see this, use the tree marginals of §1 for the first tree. For the second, mix a minimum tree of C with weight 4/5 and a lifted random tree of K(J) with weight 1/5. A lift takes a spanning forest of the paired links within all trails and the indicated bridge links. Its expected cost is at most (2+α)W. Each bridge link has combined marginal at most α + 4/5 + α/5 = 1. The two fractional trees can be coupled integrally with these marginals. On the disjoint copies of their edge sets take the direct sum of the two graphic matroids and intersect with the partition matroid allowing at most one copy per bridge label, with the other links unrestricted apart from unit capacity. The fractional point is in both independence polytopes. By [Edmonds' matroid intersection polytope theorem](https://math.mit.edu/~goemans/18438F09/lec12.pdf) it is a mixture of common independent sets. Total rank is attained, hence both forests in every positive term are trees. Choose a term with second cost no larger than the mean. This proves the selection bound.

**Transfer to H.** Apply §2 to the selected T. For a threshold t ≥ 0 let X be the vertices with w_v > t. Let C_t keep the three links at each vertex outside X and no others. Write C'_t for the same graph with b_v also removed for v in Y. Let Δ(t) be the increase in component count from C_t to C'_t. Since R survives deletion of these bridge links, Kruskal's formula gives

    ∫ Δ(t) dt = MST(C − {b_v : v in Y}) − c ≤ (1/5)(2+1/6)W.

Add the two P-links at each v in X to both threshold graphs. The increase in component count between them can only decrease. Indeed the rank gain from restoring the deleted links decreases when the common starting edge set grows, by graphic rank submodularity. The augmented first graph has the component count of H−X and the second that of H−(X∪Y). To check this, outside X the four labels are connected unless a bridge was deleted, in which case just the J pairs remain and J=P there. In X only the P pairs remain. Contracting all P pairs proves the correspondence, even if K(J) has loops. For large t, C'_t is connected, so H−Y is connected. Integrating the component inequality and applying §1 to H gives (1).

## 4. Second bit and exact child laws

At the root choose g to be a 2-set of a different pairing from f for U. For V_p choose a side of p if f is empty, and choose empty if f is a side of p. Along P-trails require g to flip at both visits of every vertex except a set Z ⊆ D, where it stays constant at each visit. The same parity equations as in §2 have a solution on D. No phase constraint is needed because g may have degree 0 or 4.

Conditional on this construction, choose uniformly from f, g, f XOR g and their three complements as sets of singles. All have even degrees. At the root these give exactly the required input. Outside Z, g splits each equal-f pair, so the three sets realize the three distinct pairings. At v in Z, g is constant on each equal-f pair. One of g and f XOR g is constant on all four edges, the other has pairing P_v. The conditional child law is therefore V_{P_v}. Since Z avoids Y, P_v differs from j_v. Both U and this V satisfy the required equality and R′ inequalities.

By (1), for every w ≥ 0 some construction has w(Z) ≤ 3W/5. By finite convex separation there is a **single distribution** on the constructions with Pr(v in Z) ≤ p = 3/5 simultaneously for all v. Indeed if the constant vector p lay outside the convex hull of the indicator vectors plus the nonnegative orthant, a separating functional would have nonnegative coefficients, contradicting (1). Thus every child has s ≤ p/3 = 1/5. The probability of zero singles at any specified child is at most p/6. Every edge is single with probability 1/2.

## 5. Paying for connectivity

For fixed singles, contract their components in B and add a doubled connecting tree on the quotient. We show that one can randomize the tree conditionally so that each interior edge has unconditional connector probability at most 1/12.

Give interior edges arbitrary nonnegative costs. At threshold t let X be the expensive edges (cost > t), x = |X|. For a sample of singles S, consider B with all cheap edges and all singles, and write L and s₀ for its numbers of components of size ≥ 11 and < 11 respectively. Put a = |X ∖ S|. Every nonisolated component of the singles in B has ≥ 11 vertices. It contains a cycle or, if a tree, has two leaves adjacent to z, giving a cycle through z. Thus a small component consists exclusively of vertices having zero singles, since a vertex with a root single must also have an interior single. Each such component is a component of B−X. The latter has at most x/2+1 components by the four-edge cut bound in A, allowing four root incidences in the sum. Taking one fixed representative of each gives

    E s₀ ≤ (p/6)(x/2+1),     E a = x/2.

If the cheap-plus-singles graph is disconnected, each large component has ≥ 24 exits in A when its complement has ≥ 11 vertices. There can be one exceptional large component if the complement is too small. In that case all other components are small. For the ordinary case, summing cuts gives 24L+4s₀ ≤ 2a+4, hence

    L+s₀−1 ≤ a/12 + (5/6)s₀ − 5/6.                       (2)

In the exceptional case L = 1. Its complement in A contains z and at most nine other vertices, so s₀ ≤ 9. The large component has at least four exits, so 4+4s₀ ≤ 2a+4 and a ≥ 2s₀. Thus in every case, including connected samples,

    L+s₀−1 ≤ a/12 + (5/6)s₀.                              (3)

If B−X has at least one large component, it has at most x/2 small ones by the same four-exit count. We improve E s₀ to px/12, and (3) gives E(L+s₀−1) ≤ x/24 + (5/6)px/12 = x/12.

If every component of B−X is small, B−X is a forest by girth. Then x ≥ (2n−4)−(n−2) = n−2 ≥ 78 (only 56 is needed), using just the depth-three trees from the ends of an edge (n ≥ 80). At least half the samples have a ≥ x/2 by complementation. For those samples (2) holds even in the exceptional case, since s₀ ≤ 9 there and a ≥ 28 ≥ 2s₀+10. It holds for connected samples with a ≥ 28 as well. Consequently the expected right side of (3) can be reduced by 5/12. This more than covers the extra (5/6)p/6 from the earlier bound on E s₀. Again E(L+s₀−1) ≤ x/12.

Integrate in t. By Kruskal's formula the expected minimum cost of a connecting tree is at most one twelfth the sum of edge costs. The choices of conditional tree laws form a product of finite simplices. Separating its set of expected connector vectors plus the nonnegative orthant, as in §4, gives the asserted simultaneous bound. Doubling costs two units, so every load is ≤ 1/2+2/12 = 2/3. Only edges outside the singles can be used by a quotient tree. The doubles preserve all patterns and ensure interior connectivity. This proves the theorem. ∎

## Scope and obstructions

* The construction supplies a sufficient test even at lower connectivity. For a fixed law of singles, the exact criterion for conditional trees with uniform marginal cap b is E[components(B−X plus singles)−1] ≤ b|X| for every X ⊆ E(B). Necessity follows by counting connectors across components and sufficiency by the same threshold integral. In particular small marginal errors in the child pairings alone give no guarantee of a successful repair. At s = 0 the three lower bounds already force exact equality, and adding doubled connectors never changes a pairing.
* A single law for all assignments forces all three equalities at each child, hence s=0 and U there. In any sample with this property every child has exactly two incident singles in A. Complementing all single bits gives the other factor without altering the pairing, so the all-U marginal problem without loads is exactly the complementary factor problem tested in the census. Infeasibility here rules out even arbitrary connector strategies for the stronger target.
* If A is bipartite the two parts are equal. The sum of single degrees on each side must agree. If all children have two singles the root must also have two. Thus **every V input fails the stronger target**. PG(2,3) and GQ(3,3) give certified examples at λ=12 and 16. Even an arbitrarily high fixed connectivity would not overcome this obstruction on a bipartite instance. At a root whose deletion leaves a bipartition with two neighbors on each side, the pairing keeping the two sides together is impossible without defects, so U also fails the stronger target there.
* In the near example on 81 vertices remove vertex 80. The two parts have size 40. With root 3 and all children of degree two in singles, if root 3 has two singles, the two singles at 80 must go one to each part. If root 3 has zero or four, both singles at 80 must go to the same part to balance the signed sum. Thus for fixed root type the pairing grouping the parts at 80 has probability either zero or one. For U input it is zero. These are the imbalance cases in [verify_large.py](verify_large.py).
* For comparison, if an atom of order ≥ 10 and cyclic connectivity ≥ 12 has a proper four-edge-coloring, take the three pairings of color classes and their complements. This proves the U-input case with U at all children by [Theorem 6](S22_PROOFS.md)'s no-defect connector bound. It includes even-order Hamilton-decomposable atoms by alternating colors on both cycles. This observation alone does not give the V inputs.

## Remaining range

Full (T) for all λ ≥ 12, for all λ ≥ 10, for Hamiltonian or Hamilton-decomposable atoms without a connectivity threshold, and for arbitrary atoms remains unsettled here. The estimate in the first case of §5 uses the entire connector budget at λ = 24, since 1/24 + (5/6)(3/5)/12 = 1/12. The quantitative loss in §5 comes from charging all small components to zero-single vertices. At λ=12 the large-component term alone can consume the entire asymptotic connector budget under this estimate.
