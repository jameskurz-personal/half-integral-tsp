# Half-Integral Points of the Subtour Polytope

**Rounding, Nested Minimum Cuts, and the Four-Thirds Conjecture** · Version 2 · James Kurz

What is the shortest round trip through a set of cities? This is the traveling salesman problem, and no fast exact method is known. The usual approach first solves an easier version in which a road may be used halfway. Its answer is a lower bound on every real tour. The question is how much is lost when that answer is turned into a real tour.

This work studies answers in which every road is used fully, half or not at all. These cases are conjectured to be the hardest. We give a fast randomized algorithm whose tour is, on average, less than **45.72%** longer than the relaxed answer. The best earlier peer-reviewed guarantee for such answers was 49.78%, and the classical one is 50%. The loss is conjectured never to exceed one third. We prove that bound for large families of cases, and we show that a counterexample with half-used roads must contain an irreducible piece with at least 18 nodes.

[Read the paper (PDF)](paper/main.pdf) · [Zenodo, Version 2](https://doi.org/10.5281/zenodo.25736459) · [Zenodo, all versions](https://doi.org/10.5281/zenodo.25729512) · [Zenodo, Version 1](https://doi.org/10.5281/zenodo.25729513) · Hexagon `hexagon:2612.10617v2` · [ORCID](https://orcid.org/0009-0005-1784-7675)

## Main results

| Question | Result | Where |
|---|---|---|
| How well can any half-integral solution be rounded? | Expected factor 2968086/2036951 < **1.457122**, in randomized polynomial time | Theorem 1.1(a) |
| What if all larger pieces are bipartite? | Factor 17972/12479 < **1.440180** | Theorem 1.1(b) |
| When does the conjectured factor 4/3 hold for nested minimum cuts? | For all pieces with at most 17 vertices and for several infinite classes, mixed and nested to any depth | Theorem 1.2 |
| What must a counterexample look like? | For every choice of root it has a piece with at least **18** vertices, an induced claw and further restrictions | Corollary 1.3 |
| What if the half-edges form short cycles? | Factor 4/3 for rings and networks of polygons with 3 to 6 sides, under stated conditions | Theorem 1.4 |
| Where do these methods stop? | Explicit examples that defeat natural stronger statements, none of them a counterexample to 4/3 | Theorem 1.5 |

The four-thirds conjecture itself remains open. Subsequent cycle-space work ([`half-integral-cycle-space-tsp`](https://github.com/jameskurz-personal/half-integral-cycle-space-tsp), December 2026) improves the general half-integral bound to 677/468 (about 1.4466), proves 87/61 (about 1.426) for planar supports and 10/7 for flat cubic-skeleton networks, and reaches 7/5 for bipartite-atom decompositions; a companion paper ([`cubic-uniform-tour-covers`](https://github.com/jameskurz-personal/cubic-uniform-tour-covers)) settles the 8/9-uniform tour cover (4/3 at 2/3-uniform points) conjecture for all simple 3-edge-connected cubic graphs, with a complete Lean 4 proof in its version 2. Klein and Taziki proved the earlier factor 1.49776 for optimal half-integral solutions. Section 1.6 of the paper compares these results with other published and concurrent work, including the Lean library of Raymond Roberts.

## What changed in Version 2

- The rounding factors drop from 1.457248 to 1.457122 and from 1.440358 to 1.440180.
- The exact census covers all 82,698,184 pieces with 17 vertices, or 9,841,083,896 cases. The bound on a counterexample moves from 17 to 18 vertices.
- New infinite classes include the Coxeter quotients W(K₄) mod 2k for every k ≥ 1.
- New polygon results cover some cases with three or four pentagons and networks of hexagons.
- New obstructions show where doubled edges are needed and where symmetric laws fail.

Every theorem of Version 1 is retained. The section "Changes since Version 1" in the paper has the details.

## Check the computations

The proofs use finite computations, all checked in exact integer or rational arithmetic. You need Python 3.10 or newer, Bash, a C++17 compiler available as `c++`, `g++` and `clang++`, and `geng` from [nauty](https://pallini.di.uniroma1.it/).

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
bash verify_all.sh
```

| Command | What it checks |
|---|---|
| `bash verify_all.sh --checksums` | File digests only |
| `bash verify_all.sh --fast` | Arithmetic, saved laws, small witnesses and the Coxeter family |
| `bash verify_all.sh --v2` | The nested-cut, polygon and orientation checks added in Version 2 |
| `bash verify_all.sh` | The standard suite, including both programs for the new rounding certificate |
| `bash verify_all.sh --full` | Also the two earlier star certificates, a second interface census and the orientation search through order 15 |

The standard suite does not regenerate the large census streams. It checks their digests, the certificates for the harder cases and the exact laws. The [order-17 replay guide](verifiers/census17/replay/README.md) explains a full regeneration. To replay the laws for chains of pieces, set `CHAIN_STREAMS` to the [72 stream files](verifiers/chains/README.md) and use `--full`.

Table 4 of the paper matches each computation to its program and digest. The rounding certificate is in [verifiers/rounding/star4](verifiers/rounding/star4/). `star.py` finds it, and `check_star.py` rebuilds the inequality from the paper and checks the certificate without sharing code.

## Repository

| Path | Contents |
|---|---|
| [paper/](paper/) | PDF, LaTeX source and `build.sh` (needs TeX Live and Poppler) |
| [verifiers/](verifiers/) | Programs and certificates, grouped by topic, with an [index](verifiers/ARCHIVE.md) |
| [METADATA.md](METADATA.md) | Publication record and release steps |
| [CITATION.cff](CITATION.cff) | Citation data |

## Related Papers

| Paper | Subject | Repository | Zenodo DOI |
|---|---|---|---|
| *Cycle-Space Couplings, Four-Cut Decompositions, and the Ten-Sevenths Barrier in Half-Integral TSP* | Follow-up cycle-space bounds: 677/468 in general, 87/61 planar, 7/5 bipartite, 13/128 uniform slope | [`half-integral-cycle-space-tsp`](https://github.com/jameskurz-personal/half-integral-cycle-space-tsp) | [10.5281/zenodo.25826086](https://doi.org/10.5281/zenodo.25826086) |
| *Random Even Subgraphs and the Four-Thirds Conjecture for 2/3-Uniform Points* | Companion paper: unconditional 8/9 cubic tour covers (4/3 at 2/3-uniform points) and 11/8 baselines | [`cubic-uniform-tour-covers`](https://github.com/jameskurz-personal/cubic-uniform-tour-covers) | [10.5281/zenodo.25826081](https://doi.org/10.5281/zenodo.25826081) |
| *Half-Integral Points of the Subtour Polytope* (Version 2) | Tours from half-integral solutions (`hexagon:2612.10617v2`) | [`half-integral-tsp`](https://github.com/jameskurz-personal/half-integral-tsp) | [10.5281/zenodo.25736459](https://doi.org/10.5281/zenodo.25736459) (concept [25729512](https://doi.org/10.5281/zenodo.25729512)) |
| *Below Three-Halves for Half-Integral Weighted 2-Edge-Connected Spanning Subgraphs* | Networks that survive the loss of any one link, with each link bought at most once | [`half-integral-2ecss`](https://github.com/jameskurz-personal/half-integral-2ecss) | [10.5281/zenodo.25736458](https://doi.org/10.5281/zenodo.25736458) |
| *Explicit Rounding for Metric TSP on Subtour Points with a Cut Gap* | Tours from solutions with other fractions, when cuts are bounded away from the minimum | [`gapped-subtour-rounding`](https://github.com/jameskurz-personal/gapped-subtour-rounding) | [10.5281/zenodo.25736461](https://doi.org/10.5281/zenodo.25736461) |
| *Uniform Tour Covers of Cubic Graphs and Laminar Four-Edge Cuts* | Uniform tour covers and laminar four-edge-cut matching laws on cubic networks | [`uniform-tour-covers`](https://github.com/jameskurz-personal/uniform-tour-covers) | [10.5281/zenodo.25736463](https://doi.org/10.5281/zenodo.25736463) |

## Release tags

Version 1 is commit `7327f1b4813ea9f69b440bbab29b49a67eb7cabe`. Tag it `v1.0.0` before pushing Version 2, then tag the new release `v2.0.0`. [METADATA.md](METADATA.md) lists the remaining steps.

## About

James Kurz is an independent researcher ([ORCID 0009-0005-1784-7675](https://orcid.org/0009-0005-1784-7675), [james.kurz@gmail.com](mailto:james.kurz@gmail.com)).

He chose the problem, directed the work and decided which results to present. Under his direction, AI systems developed and drafted most of the mathematical arguments, wrote the programs and prepared the text. Independent programs and AI systems from different model families checked parts of the work. It has not had human peer review or been verified in a proof assistant. The author takes full responsibility for the content.

Licensed under [CC BY 4.0](LICENSE).
