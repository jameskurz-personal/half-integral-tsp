# Replaying the atom census

Run `bash run_all.sh` here to run all 16 companion checks. The small census enumerates orders 5 through 9. The driver tests at 10 and 11 use the supplied graph6 lists and exercise error handling. The 39 rational laws close 90 cases at order 15 by symmetry and eight cases at order 16. Several scripts also cover results from the earlier companion paper outside this monograph.

| Script | What it checks |
|---|---|
| `verify_cycle_reduction.py` | The explicit laws of the cycle lemma, and the vertices of the polytopes K_μ |
| `verify_tours.py` | Tour laws end to end with a theory-free checker: 178 stored laws and 200 laws built from the cycle lemma |
| `verify_line_graphs.py` | The laws for line graphs, built from the proof: all 3-connected cubic graphs on 8 and 10 vertices, prisms, Möbius ladders |
| `verify_nine.py` | The table of Hamilton decompositions for the two atoms on nine vertices, and the six laws they give for every marking |
| `verify_cayley.py` | Hamilton decompositions, pairings and laws for abelian Cayley graphs |
| `verify_census_small.py` | The census for n ≤ 9 from scratch, including the graph generation. `verify_census_small.py 10` also works (slower) |
| `verify_fractional_laws.py` | 15 exact laws for L(Petersen) and 24 for the eight cases at order 16 |
| `verify_beta.py` | The second criterion: tight Hamiltonian cycles, pair-Hamiltonian atoms, composed laws at fixed β, line graphs at β = 1/4, the two limit propositions |
| `verify_barriers.py` | The finite checks of the section on limits of simpler constructions |
| `verify_spare.py` | Spare matchings: no bridge for at most three edges, the example with four, and the exact Farkas certificates on nine and ten vertices |
| `verify_planar_obstructions.py` | Marked children that defeat the second criterion in the octahedron and in the antiprism on eight vertices, by listing all outcomes; the two examples that hold for one value of β only |
| `verify_antiprism_beta.py` | The 396 certificates in `data/antiprism.json` for antiprisms with one marked child; extended laws of orders 12, 14 and 16 tested directly; Hamilton decompositions for many marks; line graphs as free parts |
| `verify_pooled_obstruction.py` | Pooled outcomes with one spare edge: the certificate on ten vertices against all 258 outcomes, listed in two ways, and the law with three outcomes on nine vertices |
| `verify_degree_cut_star.py` | The factor 8761/6000 for single atoms: the exact check of the star inequality with two different subdivisions, the constants, and the prism over K_{3,3} |
| `test_census_driver.py` | The census driver: complete runs for n = 10, 11 and forced errors that it must reject |
| `optional_lambda/verify_lambda.py` | The remark λ* ≥ 21/19. No theorem uses it |

## Full enumeration

Run these commands from this directory with nauty 2.8.9 and its `geng` on PATH. They can take substantially longer than the bundled checks. Set `JOBS` to choose how many pieces run at once. The driver uses temporary disk space and removes successful runs.

```bash
for n in 10 11 12 13; do bash run_census_full.sh geng "$n" || exit 1; done
for n in 14 15 16; do bash run_census_full.sh geng "$n" archived || exit 1; done
```

The driver compares the atoms with graph headers from each certificate stream. A first-stage search or retry counts only when the checker validates its witness. The graph counts and an independent labelled count provide consistency checks. Completeness still relies on the graph generator and the atom filter.

## How the shards map to the records

| Order | Partition of the input | Seed for piece k | Generated laws | Extra marking audit modulus |
|---|---|---|---|---|
| 14 | Filter the entire order first, then take one-based row number modulo 3 equal to k | 14000 + k | ZOT | 50021 |
| 15 | Same partition as 14 | 15000 + k | ZOT | 500009 |
| 16 | Run `geng -c -q -d4 -D4 16 32:32 k/240` and then filter | 160000 + k | ZT | 1000003 |

[n14_n15_stream_sha256.txt](n14_n15_stream_sha256.txt) has three lines per order, 14 first, then 15, in piece order 0, 1, 2. The numbered rows of [n16_stream_sha256.txt](n16_stream_sha256.txt) use numeric order. The unnumbered [order-16 checker output](n16_checker_output.txt) uses **lexicographic order of decimal IDs**. Assign its rows to `sorted(range(240), key=str)`, beginning 0, 1, 10, 100. The 246 digests cover only the streams before retry. The two archived verifiers consume the same streams from the same generator.

The manuscript audit repeated every order through 15. At order 16, pieces 49, 65, 103, 113, 120 and 122 had no residuals. Pieces 142, 157, 191, 20, 206 and 208 had 2, 1, 1, 1, 1 and 2 respectively. The [12 replay records](archive/replayed.tsv) cover 411,224 atoms and 46,057,088 cases. The other 228 pieces rely on the archived complete run. [exact.py](../rounding/exact.py) reconciles those records, the two archived sets of digests, order-16 counts and exceptional keys. Comparing records does not regenerate the streams.

The theorem uses three Z and four T demands. Historical ZOT logs include six auxiliary O demands. For the seven demands, order 15 has 809 first-stage misses. A second search with two lifted vertices closes 719. The 90 remaining cases and the eight order-16 residuals are covered by [verify_fractional_laws.py](verify_fractional_laws.py). Retry streams have no archived digest. [The archived driver summary](driver_replay_output.txt) records the counts for the seven demands.

## Named graphs

The separate [extra.cert](extra.cert) file holds the order-19 and order-26 witnesses. [extra.py](extra.py) reconstructs the graph identities and verifies the laws. The top-level runner also compiles [check_certificates.cpp](check_certificates.cpp) with `-DNMAX=26` for these inputs. Its final argument is zero to use exact enumeration of the relevant markings without the additional brute-force audit of all irrelevant markings. The general census driver accepts orders 10 through 16.
