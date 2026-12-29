# Balanced laws at a cut

Here “universal” refers to the balanced patterns of Section 3. See also [the construction at cyclic connectivity 24](S25_PROOFS.md).

G is 4-regular and 4-edge-connected, possibly with parallel edges. "Load" is expected multiplicity. An *atom* A is a simple quartic graph in which every cut with at least two vertices on each side has ≥ 6 edges. Its root z₀ stands for the outside of a cut; the other vertices ("children") stand for the children of the cut; B = A − z₀.

At a 4-edge boundary the *pattern* is the set of edges used exactly once; the other edges are used 0 or 2 times. Patterns are even. The six 2-sets split into three complementary pairs, the *pairings* j = 0, 1, 2. For a law on patterns write m_j for the probability of pairing j, and s for the probability that all four or none are single. The law is *balanced* if complementary patterns are equally likely. This is JKW's "two pictures equally likely".

For a cycle cut C with children a₁,…,a_k, let e(C) be the pairing {edges at a₁ | edges at a_k}. In JKW's states, m_{e(C)} = p₃, s = p₄, and p₁, p₂ are the other two pairings. So JKW's region is

  R: balanced, m_{e(C)} + s = 1/3, m_{(state 2)} + s ≥ 1/3.

Define the label-free region

  **R′: balanced, m_j + s ≥ 1/3 for j = 0, 1, 2, and s ≤ 1/3.**

R′ is a tetrahedron with vertices U = (1/3,1/3,1/3; 0) and V_j = (m_j = 2/3, s = 1/3). For a point of R′ the weights are 1−3s on U and (3/2)(m_j+s−1/3) on V_j. In JKW coordinates U = v₄, and V₀, V₁, V₂ include v₂ and v₃. For any labelling, R ∩ R′ = conv(v₂, v₃, v₄): only the corner v₁ is lost.

## 1. The chain step stays in R′

**Lemma 1.** Let C be a cycle cut whose boundary law lies in R. JKW's rules give loads exactly 2/3 on the edges between children. Every child gets a balanced law in R′. If the child is itself a cycle cut c, then m_{e(c)} + s = 1/3.

*Proof.* Write TB, LR, TT for the three pairings of a child's edges: (top one side, bottom other side), (both left | both right), (both top | both bottom). JKW's proof of Theorem 2 gives, with t = p₄ for k even and t = 1/9 for k odd,

  m_TB = 1/2 − t/2, m_LR = m_TT = 1/6 + t/2, s = 1/6 − t/2, 0 ≤ t ≤ 1/3.

So m_LR + s = m_TT + s = 1/3, m_TB + s = 2/3 − t ≥ 1/3, and s ≤ 1/6. If c is a cycle cut, JKW's Fact 6 says each end of c holds one left and one right edge, so e(c) = TT. ∎

## 2. Interface theorem

**Condition (T) for (A, z₀).** For each input π ∈ {U, V₀, V₁, V₂} and each assignment c ↦ j_c of pairings to the children, there is a law on multisets X ⊆ 2E(A) with all degrees even such that:
- X restricted to B is connected and spans B;
- the pattern at z₀ has law π;
- every edge of B has load ≤ 2/3;
- every child c has law in R′ with m_{j_c} + s = 1/3.

By convexity (T) then holds for every π ∈ R′.

**Balanced-universal cuts.** A cut D is *universal* if for every balanced boundary law there is an interior law, given as a kernel from boundary patterns, such that all degrees in D are even, D is connected inside, and interior loads are ≤ 2/3. Singletons are universal.

**Theorem 2.** Fix a root r and JKW's hierarchy of critical cuts. Suppose every degree cut D is either (i) one whose contracted atom satisfies (T) at the vertex representing the outside, or (ii) universal. Then G has a law on connected spanning Eulerian multisubgraphs with every load ≤ 2/3. Hence min tour ≤ (4/3)·c·x.

*Proof.* A degree cut's contracted graph is simple with all nontrivial cuts ≥ 6: by JKW Fact 2 it has no proper tight set, and two parallel edges on ≥ 4 vertices would give a cut of size ≤ 4.

Give the top cut V∖{r} the law U. Unused edges at r get multiplicity 0. Work down, stopping at universal cuts. Invariant: every cut reached has its boundary law in R′, and if the cut is a cycle cut C then also m_{e(C)} + s = 1/3.
- *Cycle cut.* The invariant puts its law in R for either choice of the state-2 pairing. Apply Lemma 1. (For the top cut, U is in R for every labelling.)
- *Degree cut of type (i).* Set j_c = e(c) for children that are cycle cuts and choose j_c arbitrarily otherwise. Apply (T). Children satisfy the invariant.
- *Universal cut.* R′ is balanced, so an interior kernel exists and fills in everything below. The recursion stops here.

Each step is a kernel determined solely by the pattern at the cut, so only that marginal matters and the steps compose. Doubled boundary edges are already paid for one level up. Inside every cut the restriction is connected, by induction from the leaves. Finally r has two single edges under U. All degrees are even. ∎

**Where JKW §4's wording matters.** Their sentence asks that a law in the region on the parent induces laws *on the children* in the region, with loads ≤ 2/3. An earlier draft quoted this as "loads ≤ 2/3 on every non-root edge" only. That is not sufficient: by Lemma 3a below, a cycle-cut child c whose law has m_{e(c)} + s > 1/3 cannot be completed at loads ≤ 2/3. The load-only version suffices exactly where the children are universal.

## 3. The corner v₁ is impossible, so R′ is the right region

**Lemma 3a.** Let C be a cycle cut and take any law on even multisubgraphs that is connected inside C, with loads ≤ 2/3 on the edges between children. Then m_{e(C)} + s ≤ 1/3 at C. No JKW rule is assumed.

*Proof.* Consider the two parallel edges between consecutive children. They and the two outside edges at a₁ form a cut, so their total multiplicity has the parity of the single edges at a₁. When the pattern is in pairing e(C) or in s, that parity is even, and connectivity makes the total ≥ 2. Otherwise it is odd, so ≥ 1. The expected total is therefore ≥ 1 + m_{e(C)} + s, and it is ≤ 4/3. ∎

**Theorem 3.** Let z₀ab be a triangle in an atom. Let p₀, p_a, p_b be the pairings at z₀, a, b that contain the two triangle edges there. If m_{p_a}+s ≤ 1/3 at a and m_{p_b}+s ≤ 1/3 at b, then m_{p₀}+s ≥ 1/3 at z₀. This holds for every law on even multisubgraphs, whatever the loads, balance or connectivity.

*Proof.* Let x_v = 1 if exactly one of the two triangle edges at v is single. Each triangle edge is counted at two corners, so x₀ + x_a + x_b is even, hence ≤ 2. Also P(x_v = 0) = m_{p_v} + s. So P(x₀=1) ≤ 2 − 2/3 − 2/3 = 2/3. ∎

**Corollary.** Suppose z₀ lies on a triangle z₀ab with a and b cycle cuts whose end pairings are p_a and p_b. In any scheme that is connected inside every cut and has loads ≤ 2/3, the law at z₀ satisfies m_{p₀}+s ≥ 1/3.
- Input v₁ = (0, 2/3, 1/3, 0) has m + s = 0 in its state-1 pairing. So it fails on K₅, the smallest atom, for every labelling of the root. "Any distribution in R" in JKW §4 is therefore impossible for degree cuts, not only for JKW's rules.
- On K₅ the root lies on triangles through all three pairings. So the inputs in R that work for all children structures are exactly R ∩ R′, using (T) for K₅.

## 4. Two factor lemmas

Let N be the four neighbours of z₀ in an atom A and let I ⊆ N have |I| ∈ {0, 2, 4}. An *I-factor* is F ⊆ E(B) with degree 1 on I and 2 elsewhere. Adding the root edges to I makes it a 2-factor of A (or of A − z₀ if I = ∅). We need |I| ∈ {0, 2}.

**Lemma 4.** An I-factor exists unless B is bipartite with parts S ⊇ I and T ⊇ N∖I.

*Proof.* By Tutte's f-factor theorem we need θ(S,T) = f(S) + Σ_T(d_B − f) − e(S,T) − q(S,T) ≥ 0 for all disjoint S, T, and θ is even because f(V(B)) is. Let D = |I∩S| + |T∩(N∖I)| and ρ = |N∩(S∪T)| ≥ D. Then f(S) + Σ_T(d_B−f) = 2|S| + 2|T| − D. Counting degrees of S∪T in A gives 4|S|+4|T| = 2e(S)+2e(T)+2e(S,T)+Σ_C δ_B(C)+ρ, over the components C of B−S−T. Since δ_B(C) = δ_A(C) − |N∩C| and ρ + Σ|N∩C| = 4,

  θ ≥ e(S) + e(T) + Σ_C(½δ_A(C) − [C odd]) − 2.

Each component contributes ≥ 1. So θ ≤ −2 forces no components, S and T independent, and D = ρ = 4, which is the exception. ∎

**Lemma 5.** In the exceptional case, for every u ∈ T∖N there is F ⊆ E(B) with degree 0 at u, 1 on I and 2 elsewhere. Its complement has degree 4 at u, 1 on N∖I, and 2 elsewhere.

*Proof.* Put f(u) = 0. Then f(S) = f(T): counting E(B) gives 2|S| − 2|T| = |I| − 2, so f(S) = 2|S|−|I| = 2|T|−2. By the bipartite degree theorem we need f(X) ≤ f(Y) + e(X, T∖Y) for X ⊆ S, Y ⊆ T. Write f = d_B/2 + ε, with ε = −½ on I, +½ on N∖I, −2 at u, and 0 elsewhere. The condition becomes ε(X) − ε(Y) ≤ ½δ_B(Z), Z = X∪Y. The left side is −½|Z∩N| + 2[u∈Y], and δ_B(Z) = δ_A(Z) − |Z∩N|. So it follows from δ_A(Z) ≥ 4. ∎

Lemma 4 agrees with exhaustive enumeration on all 1,995 rooted atoms of order ≤ 11.

## 5. Cyclic edge-connectivity ≥ 12

**Theorem 6.** Let A be a simple quartic atom on n ≥ 10 vertices in which every cut with a cycle on both sides has ≥ 12 edges. Then for every root z₀ and every balanced input law there is a law on multisubgraphs X with X|_B connected and spanning, loads ≤ 2/3 on B, and a balanced law at every child.

So a degree cut with such an atom whose children are all universal is universal. In particular Theorem 6 covers all four extreme points of R under all labellings, in the load-only sense.

*Proof.*
**Cuts.** If |S| ≥ 5 and |V∖S| ≥ 5 then δ(S) ≥ 12. This is the hypothesis if both sides have cycles. An acyclic side with m vertices and c components has δ = 2m + 2c ≥ 12. The girth g is ≥ 6: a shortest cycle with g ≤ 5 is induced and cuts 2g ≤ 10 edges, so its complement is a forest with 2m + 2c = 2g, giving n ≤ g + m ≤ 9. Then n ≥ 26 (Moore bound).

**Modes.** It is enough to treat the four balanced types separately, namely the three pairings and s. For type {I | N∖I}, and for s (I = ∅ versus N), Lemma 4 gives E(B) = F₁ ⊔ F₂ where F₁ has root pattern I, F₂ has root pattern N∖I, and all other degrees are 2, 2. In the exceptional case use Lemma 5 with u uniform on T∖N. With probability ½ take F₁ as single edges plus doubled connectors from F₂; otherwise take F₂ plus doubled connectors from F₁. The vertex u is drawn first, before this choice. The root law is the requested balanced type. At each child the patterns of F₁ and F₂ are complementary, so the child law is balanced; at u it is "none" or "all four".

**Connectors, no isolated u.** Every component of F_i in B has ≥ 5 vertices. It either contains a cycle, or it is a forest whose leaves lie in N; then it contains a path between two neighbours of z₀, which closes to a cycle of length ≥ 6 through z₀. Take a partition of V(B) into k ≥ 2 unions of components. Each class and its complement have ≥ 5 vertices, so the number of crossing edges is ≥ ½(12k − 4) = 6k − 2. All of them lie in the other factor. By Nash-Williams–Tutte/Edmonds there is a law of connecting trees with every marginal ≤ max_k (k−1)/(6k−2) ≤ 1/6 − η₁, where η₁ = 1/(3(3K−1)) and K ≤ (n−1)/5 is the number of components.

**Connectors, u isolated.** Join u by one of its four edges, uniformly (none goes to z₀). For the other components, a partition into k ≥ 2 classes has ≥ ½(12k − 4 − 4) = 6k − 4 crossing edges not at u. So there is a tree law with marginals ≤ 1/6 − η₂, where η₂ = 1/(6(3K′−2)) and K′ ≤ (n−2)/5. Both η₁ and η₂ are ≥ η = 5/(6(3n−8)).

**Loads.** For fixed factors, an edge is single in exactly one of the two modes and a candidate connector in the other. Its load is ½·1 + ½·2y = ½ + y, with y its connector marginal (y = 0 if there is only one component to connect). Without defect, y < 1/6. With defect, an edge has at most one end in T, so it is at u with probability ≤ 1/|T∖N|. Averaged over u,

  y ≤ (1/|T∖N|)·¼ + (1 − 1/|T∖N|)(1/6 − η) ≤ 1/6 whenever |T∖N| − 1 ≥ 1/(12η) = (3n−8)/10.

If I = ∅ then A is bipartite and |T∖N| = n/2 − 4. If |I| = 2 then |T∖N| = (n−1)/2 − 2. The inequality holds for n ≥ 21, and n ≥ 26. ∎

**Remark.** The same count with cyclic connectivity 10 gives crossing ≥ 5k − 2, which is ≥ 6(k−1) for k ≤ 4. So when no defect is needed, it suffices there that both factors have ≤ 4 components.

## 6. Consequences

**Corollary 7.** Let x be a half-integral point. Suppose that for some root every degree cut is of one of two kinds:
- its atom has order ≤ 11 (or is L(Petersen), Robertson's graph or Q₄), with arbitrary children; or
- its atom has n ≥ 10 and cyclic edge-connectivity ≥ 12, and none of its descendants is a cycle cut or a degree cut of the first kind.

Then the integrality gap at x is ≤ 4/3. With no degree cuts this is JKW's theorem.

The restriction in the second kind is that Theorem 6 controls only balance at a child, while a cycle-cut child also needs m_{e(c)} + s = 1/3.

**Conjecture T.** Every atom (simple quartic, every nontrivial cut ≥ 6) satisfies (T) at every root. By Theorem 2 this implies the half-integral 4/3 conjecture.
