# A computation for λ* ≥ 21/19

This is only for the remark comparing half-integral and general points. No theorem of the paper uses it.

**Definitions.** λ\* is the supremum over metrics of (best half-integral subtour point) / (best subtour point). For a point x of the subtour polytope call an edge with x_e = 1 an *arm*. A *long column* is a vector t in {0,…,4}^E such that all degrees are even and every proper cut has value at least 4. Its load is l_e = t_e on fractional edges and l_e = max(t_e, 4 − t_e) on arms.

**Claim.** If c ≥ 0 and every long column satisfies c·l ≥ K, then λ\* ≥ K / (2 c·x).

**Proof.** Replace every arm by a path of L edges with x = 1 and cost c_e/L each. This gives a subtour point x_L with the same cost c·x. Let d be the shortest-path pseudometric of the resulting graph; some costs are zero. (For a metric add ε > 0 to all distances between different points at each fixed L, and let ε tend to 0 before L tends to infinity. The support of x is connected and the edges of cost 0 do not connect all vertices, so the subtour value stays positive.) Take any half-integral subtour point h for d, and replace the copies of the edges in 2h by shortest paths. The result is a multigraph F with even degrees, all proper cuts at least 4, and cost 2 d·h.

1. Reduce every multiplicity above 4 by 2 until it is at most 4. This lowers no cut below 4, keeps parity, and does not raise the cost.
2. Two different edges of one path form a cut, so their multiplicities add up to at least 4. If t is the smallest multiplicity on the path, all others are at least max(t, 4 − t), so the path costs at least (1 − 1/L) c_e max(t, 4 − t).
3. Let t_e be the multiplicity on fractional edges and the smallest multiplicity on each path. Multiplicities on a path have constant parity, so t has even degrees. A proper cut of the original graph extends to a cut that meets each crossing path in its smallest edge only, so it has t-value at least 4. So t is a long column.
4. Hence 2 d·h ≥ (1 − 1/L) K for every h, while the subtour optimum is at most c·x. Let L tend to infinity. ∎

**Data.** `L2_point.json` has x (46 vertices, 73 edges) and c, with c·x = 38. `nestmin.cpp` computes the minimum of c·l over long columns by dynamic programming over nested 3-edge cuts, in integers, and finds that it is at least K = 84. So λ\* ≥ 84/76 = 21/19. This is a limiting ratio for L → ∞, not a statement about the 46-point instance itself.

**Why the dynamic program is exact.** The input has four disjoint nine-vertex sets inside two disjoint 21-vertex sets, each with three boundary edges that have different ends; the script checks this. For such a set fix the multiplicities of the three boundary edges. Keep the minimum internal cost for each triple of internal cut minima, capped at four, that separate each terminal from the other two. Keep only realisations that satisfy parity and all cuts with the exterior contracted to one vertex. To combine children, enumerate the local edges and the assignments of sides to the exposed vertices. Each child that is split contributes its stored minimum for the isolated terminal, and a child that is not split can contribute zero. A nontrivial cut that is invisible on the exposed vertices lies inside a child, where it was already checked. A state with the same boundary, no greater cost and no smaller cut minima dominates another one in every continuation. Raising the multiplicity of an edge of cost zero to three or four, according to parity, hurts no cut. Each arm costs at least twice its edge cost, which gives the pruning bound. Excluding every final cost below 84 suffices. We have run the program but have no second independent implementation.

Run `python3 -B -W error verify_lambda.py` (needs a C++17 compiler; a few seconds).
