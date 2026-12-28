# Half-Integral Points of the Subtour Polytope

A randomized polynomial-time algorithm rounds any half-integral solution of the metric traveling salesman relaxation to a tour with expected cost factor below **1.45725**, improving the peer-reviewed [Klein–Taziki bound of 1.49776](https://doi.org/10.4230/LIPIcs.APPROX/RANDOM.2025.21) by just over **0.0405** when the solution is optimal. The paper proves **4/3** for arbitrarily nested minimum cuts with specified pieces, rings of pentagons or hexagons and 4-regular networks of polygon pairs, while **4/3 for all half-integral points remains open**.

**James Kurz** · Independent Researcher · [james.kurz@gmail.com](mailto:james.kurz@gmail.com) · [ORCID 0009-0005-1784-7675](https://orcid.org/0009-0005-1784-7675)

## What the bounds mean

A fractional route assigns a weight to each edge. Here every edge has value 0, ½ or 1, every city has total degree two, and each cut has value at least two. For at least three cities and nonnegative rational metric costs, the algorithm first samples edges so all degrees are even. It then pays to connect the components. Its exact factor is 49,387,058 / 33,890,653. Exact sampling takes expected polynomial time. A separate capped algorithm runs in worst-case polynomial time with the same expected-cost bound.

* **Where to look for a counterexample.** Double the fractional route and split along minimum cuts. For every choice of root, a counterexample must have a piece called an atom with at least **17 vertices**, an **induced claw** (a center with three mutually nonadjacent neighbors) and **λ ≤ 12**. Here λ is the smallest cut with a cycle on each side. The restriction applies to a piece, even in a much larger instance.
* **What the polygon result allows.** A ring has at least three polygons and a unit path across each seam. All pentagons or all hexagons allow arbitrary wiring. Mixed sizes 3 through 6 allow one to three paths per seam. In a network, each vertex of a connected 4-regular multigraph becomes a pair of equal-sized polygons of size 3 through 6. The resulting point must satisfy the subtour constraints.
* **Where a natural rule fails.** On a ring of odd $k \ge 5$ hexagons, a prescribed star-matching rule can cost $2-2/k$ times the fractional value under nonnegative support prices. This prices the chosen edges before shortcutting. It gives a limit on that rule alone.

## Quickstart

With the dependencies available, run `bash verify_all.sh` from the repository root. For a clean installation use Python 3.9 or newer, Bash and a C++17 compiler. On macOS the Apple command line tools provide Clang. On Linux use GCC or Clang.

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
bash verify_all.sh
```

The runner verifies [SHA256SUMS](SHA256SUMS), builds in a temporary directory and reports each group. A failed check returns a nonzero exit code. Replay needs no network access. Set `PYTHON` and `CXX` to select executables, `VERIFY_JOBS=2` to limit concurrent groups or `VERBOSE=1` for the underlying output.

| Command | Scope |
|---|---|
| `bash verify_all.sh --fast` | Arithmetic, word bounds, link game, saved laws, small witnesses, chain nodes and archive comparisons |
| `bash verify_all.sh` | Adds the 16 companion scripts, the 11/5 star proof, conditional sampler, ring automata, all ten interface shards, flow and cut checks |
| `bash verify_all.sh --full` | Adds the two larger star proofs and a second implementation of the interface census. Allow extra time for exact polynomial expansion. |
| `CHAIN_STREAMS=/path/to/streams bash verify_all.sh --full` | Also verifies all 72 [external chain files](verifiers/chains/README.md) and replays their laws |

**Census scope.** The manuscript audit reran all orders through 15 and **12 of 240** order-16 pieces, including all eight exceptional cases. The other 228 rely on the archived complete run. All modes compare **246 first-stage stream hashes** from two archived checks. Regenerating the large census requires nauty and the [separate census commands](verifiers/census/README.md). The two historical checkers shared the graph generator and witness streams.

## Theorem-to-verifier table

Paths below start in [verifiers/](verifiers/). The programs check finite claims, identities and examples. The proofs of the reductions, running times, induction steps and infinite families are in the monograph. A sample check has no claim to completeness.

| Result | Script or proof | Scope of the check |
|---|---|---|
| Theorem 1.1(a,b), general and bipartite rounding | [rounding/check_v3.py](verifiers/rounding/check_v3.py), [conditional.py](verifiers/rounding/conditional.py) | Ratios, mixture probabilities and row identities. Compares 688 conditional distributions on six graphs in both orientations. The bipartite factor is below 1.440358 when all atoms of order at least six are bipartite. |
| Cycle word lemma | [rounding/verify.py](verifiers/rounding/verify.py), [words.cpp](verifiers/rounding/words.cpp), [tail.py](verifiers/rounding/tail.py), [exact.py](verifiers/rounding/exact.py) | Words through length 54, 24 Markov states, 10,931 finite inequalities and 108 bounds for the analytic tail. The length-13 optimum uses 94,641 words. |
| Star inequality and the shorter proof | [rounding/star1/star.py](verifiers/rounding/star1/star.py), [rowproof.py](verifiers/rounding/star1/rowproof.py), [star2/star.py](verifiers/rounding/star2/star.py) | At γ = 11/5 and 222911/100000 the degree-20 checks cover 720 orders each, with 238 and 905 terminal cones. The latter requires full mode. |
| Stronger constant in the remark | [rounding/star3/row.py](verifiers/rounding/star3/row.py), [strong.py](verifiers/rounding/star3/strong.py), [derivation](verifiers/rounding/star3/UNIVERSAL.md) | At γ = 8917/4000, full mode compares 552 degree-24 cones and 32,905 cancellations to the saved record. |
| Theorem 1.2(i), atoms through order 16 | [census/verify_census_small.py](verifiers/census/verify_census_small.py), [test_census_driver.py](verifiers/census/test_census_driver.py), [check_certificates.cpp](verifiers/census/check_certificates.cpp), [verify_fractional_laws.py](verifiers/census/verify_fractional_laws.py) | Enumerates orders 5–9, replays fixtures for 10–11, checks 39 rational laws. The complete count of 8,484,000 atoms and 943,526,913 cases includes [archived runs](verifiers/census/README.md). |
| Theorem 1.2(ii,iii), simple line-graph bases and abelian Cayley graphs | [census/verify_line_graphs.py](verifiers/census/verify_line_graphs.py), [verify_cayley.py](verifiers/census/verify_cayley.py) | Tests finite constructions. The general arguments are in the line-graph and Cayley appendices. |
| Theorem 1.2(iv,v), λ ≥ 14 or κ ≥ 20 with order at least 22 | [interface/check_k5.py](verifiers/interface/check_k5.py), [chains/constants8.py](verifiers/chains/constants8.py), [rounding/check_v3.py](verifiers/rounding/check_v3.py) | The K₅ lemma has 81 markings and seven demands, giving 567 laws. The other checks cover length bounds and excess maxima for bicyclic cuts. The order restriction applies to the κ case. |
| Theorem 1.2(vi), six-sum lemma | [chains/nodes.py](verifiers/chains/nodes.py), [verify_class8.py](verifiers/chains/verify_class8.py) | Checks all cuts of 1,670 nodes and filters 13 types. The external replay checks 2,400,913 laws and 230,133 conditions. |
| Theorem 1.2(vii), named graph lemma | [census/extra.py](verifiers/census/extra.py), [extra.cert](verifiers/census/extra.cert), [C++ checker](verifiers/census/check_certificates.cpp) | Two checks of 133 cases on Robertson’s graph and 182 on the incidence graph of PG(2,3). |
| Corollary 1.3 and Lemma 1.6 | Sections 1 and 3 | Written deductions from the nested theorem, claw characterization and equivalence between tours and edge loads. |
| Second interface, condition (T) | [interface/verify.py](verifiers/interface/verify.py), [b1_census.py](verifiers/interface/b1_census.py), [verify_large.py](verifiers/interface/verify_large.py) | 60,356 inputs on 1,653 atoms through order 12. Full mode repeats this with a separate checker. Larger examples are individual tests. |
| Interface obstructions and gluing | [k5_simple_farkas.py](verifiers/interface/k5_simple_farkas.py), [thmN_check.py](verifiers/interface/thmN_check.py), [chain_check.py](verifiers/interface/chain_check.py), [glue_test.py](verifiers/interface/glue_test.py) | A 5/9 separation on 18 columns, triangle and defect checks, short chains and an 11-vertex gluing example. [S22, Theorem 6](verifiers/interface/S22_PROOFS.md) and [S25, Sections 1–5](verifiers/interface/S25_PROOFS.md) give the distinct existence results at λ ≥ 12 and 24 for order at least 10. |
| Comparison with Roberts | [interface/check_divisions.py](verifiers/interface/check_divisions.py) | Searches every root for two Hamilton decompositions with different divisions on the 1,653 representatives and Robertson’s graph. |
| Theorem 1.4(a,b), at most two pentagons and series insertions | [obstructions/check_structures.py](verifiers/obstructions/check_structures.py), [polygons/verify_modules.py](verifiers/polygons/verify_modules.py), [rounding/exact.py](verifiers/rounding/exact.py) | Part (a) and the polynomial algorithm are proved in the paper. Structural examples include square swaps and bipartite lifts. Two checks cover 152 two-terminal wirings. |
| Theorem 1.4(c,d), ring lemma | [polygons/verify_ring.py](verifiers/polygons/verify_ring.py), [short.py](verifiers/polygons/short.py), [b1_ring.cpp](verifiers/polygons/b1_ring.cpp) | 282 states, 4,284 arcs, 296 closure tests and 17,696 bases. The second automaton has 1,491 states. |
| Theorem 1.4(e), four-terminal module lemma | [polygons/verify_modules.py](verifiers/polygons/verify_modules.py), [b2_modules.py](verifiers/polygons/b2_modules.py) | 249 normalized configurations, 2,408 triples and 114,112 raw tests. |
| Theorem 1.5(a,b), limitations of matching and coloring | [polygons/obstruction.py](verifiers/polygons/obstruction.py), [rounding/check_v3.py](verifiers/rounding/check_v3.py), [games.py](verifiers/rounding/games.py) | Odd ring examples and 25 factorizations of the eight-vertex atom. The 24/169 barrier concerns a coarse score. The [optimized link game](verifiers/rounding/GAMES.md) attains 40/91. |
| Theorem 1.5(c), 300 vertices | [cell120.py](verifiers/obstructions/cell120/cell120.py), [verify_certs.py](verifiers/obstructions/cell120/verify_certs.py), [lam10.py](verifiers/obstructions/cell120/lam10.py) | Reconstructs the graph numerically, checks two exact violations and 344 integer flows. The cut reduction is in Section 5. |
| Theorem 1.5(d,e), prism and nine squares | [rounding/check_v3.py](verifiers/rounding/check_v3.py), Section 5 | Tests the prism identity for lengths 1–49. The general argument and the nine-square obstruction are written proofs. |
| 992-vertex example | [bridges/cuts.py](verifiers/obstructions/bridges/cuts.py), [ring.py](verifiers/obstructions/bridges/ring.py), [proof](verifiers/obstructions/bridges/BRIDGES.md) | Enumerates stable shores on the 62-vertex base. All eight perfect matchings have a bridge in the complement, with edge marginals 1/4. |

## Repository layout

[paper/](paper/) holds the compiled PDF ([paper_final.pdf](paper/paper_final.pdf)) and full LaTeX sources (`build.sh` builds cleanly with `tectonic`). [verifiers/rounding/](verifiers/rounding/) covers the approximation factors. [census/](verifiers/census/), [chains/](verifiers/chains/) and [interface/](verifiers/interface/) cover nested cuts. [polygons/](verifiers/polygons/) and [obstructions/](verifiers/obstructions/) hold the constructions and limits. [The archive index](verifiers/ARCHIVE.md) maps the manuscript’s source names to this layout.

## Prior and concurrent work

[Klein and Taziki](https://doi.org/10.4230/LIPIcs.APPROX/RANDOM.2025.21) proved 1.49776 for an optimal half-integral point. This is the best undisputed peer-reviewed general factor identified in the manuscript’s literature review. Wu and Peng report 143/96 in a [preprint](https://doi.org/10.5281/zenodo.25062180) and treat [mixed hierarchies and claw-free supports](https://doi.org/10.5281/zenodo.25060020).

Boyd and Carr proved 4/3 for half-triangles. [Boyd and Sebő](https://arxiv.org/abs/1705.02385) obtained 10/7 for square points. [Haddadan and Newman](https://arxiv.org/abs/1907.02120) glued tour distributions across tight three-edge cuts. [Jin, Klein and Williamson](https://arxiv.org/abs/2211.04639) proved 4/3 for cycle-cut instances. [51mns](https://github.com/51mns/TSP-Mixed-Hierarchy) reports an extension to hierarchies including K₅.

Raymond Roberts’s [RayVR/tsp-lean at 7f369886](https://github.com/RayVR/tsp-lean/tree/7f369886199eb805e7c5fa34644cfd2d0361f512) predates this manuscript on square points, several triangle and pentagon mixtures, certain rings, and nesting via two Hamilton decompositions with different root divisions. His library also addresses the degree-cut obstruction and bipartite reduction. The comparison uses the source at that revision. This repository does not build the Lean library.

[Cook, Hougardy and Petrich](https://arxiv.org/abs/2603.12995) studied half-integral extreme points through 18 vertices. Here the order bound applies separately to each piece of a larger graph. [Villa, Vercesi, Barta and Mastrolilli](https://arxiv.org/abs/2507.07003) proved 4/3 when an optimal solution has at most $n+6$ positive entries. Kim and Wormald’s work on Hamilton decompositions explains why random 4-regular graphs have ratio one with probability tending to one.

## Provenance and AI disclosure

James Kurz chose the questions, directed the research, selected the results and takes responsibility for the manuscript. Under his direction, OpenAI Astra 6.3 and Anthropic Claude Opus 5.6 developed most of the arguments, wrote programs and checked each other’s work. Opus drafted the monograph. xAI Grok 4.7 assisted with literature searches and proposed editorial edits. The work has not undergone human peer review or formal verification in a proof assistant.

## Citation and license

James Kurz. *Half-Integral Points of the Subtour Polytope: Rounding, Nested Minimum Cuts, and the Four-Thirds Conjecture*. 28 December 2026. Zenodo DOI: [10.5281/zenodo.25729513](https://doi.org/10.5281/zenodo.25729513).

See [CITATION.cff](CITATION.cff) for machine-readable metadata. The manuscript, code and certificates are licensed under [Creative Commons Attribution 4.0 International](LICENSE).
