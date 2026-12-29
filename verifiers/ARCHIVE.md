# From the paper to this repository

The table maps the Version 1 research archive to the corresponding files in this release. Table 4 in Version 2 uses the release digests. Full repository digests are in [SHA256SUMS](../SHA256SUMS). Digests can differ after porting, reformatting JSON or recompressing data. The [chain stream manifest](chains/STREAMS.sha256) covers the 72 external witnesses.

| Archive name | Repository file | Archive SHA-256 | Repository SHA-256 |
|---|---|---|---|
| `star1/star.py` | [rounding/star1/star.py](rounding/star1/star.py) | `4deb96783fee` | `4deb96783fee` |
| `star2/star.py` | [rounding/star2/star.py](rounding/star2/star.py) | `97214e2d8a34` | `97214e2d8a34` |
| `words/cycles.json` | [rounding/cycles.json](rounding/cycles.json) | `e8d9c4b66f79` | `e8d9c4b66f79` |
| `words/bridge.json` | [rounding/bridge.json](rounding/bridge.json) | `95e042f5f53e` | `95e042f5f53e` |
| `words/verify.py` | [rounding/verify.py](rounding/verify.py) | `49c15a1af224` | `49c15a1af224` |
| `words/tail.py` | [rounding/tail.py](rounding/tail.py) | `31cf5efd3b62` | `31cf5efd3b62` |
| `check27/exact.py` | [rounding/exact.py](rounding/exact.py) | `4c3966ea0962` | `f676d818e67e` |
| `k5/k5_laws.json` | [interface/k5_laws.json](interface/k5_laws.json) | `a3557fbca496` | `a3557fbca496` |
| `k5/check_k5.py` | [interface/check_k5.py](interface/check_k5.py) | `bd454ff7b497` | `bd454ff7b497` |
| `census/check_certificates.cpp` | [census/check_certificates.cpp](census/check_certificates.cpp) | `28c7cfda3fc1` | `c2b93547daaf` |
| `census/filter_atoms.cpp` | [census/filter_atoms.cpp](census/filter_atoms.cpp) | `c030b5090dc0` | `2598c0a6249a` |
| `census/generate_certificates.cpp` | [census/generate_certificates.cpp](census/generate_certificates.cpp) | `29a79a081c91` | `29a79a081c91` |
| `census/generate_two_lift.cpp` | [census/generate_two_lift.cpp](census/generate_two_lift.cpp) | `f238358d7d77` | `f238358d7d77` |
| `census/n14_n15_stream_sha256.txt` | [census/n14_n15_stream_sha256.txt](census/n14_n15_stream_sha256.txt) | `a08deeaae0a7` | `a08deeaae0a7` |
| `census/n16_stream_sha256.txt` | [census/n16_stream_sha256.txt](census/n16_stream_sha256.txt) | `8fb043248079` | `8fb043248079` |
| `census-data/laws_line_graph_petersen.json` | [census/data/laws_line_graph_petersen.json](census/data/laws_line_graph_petersen.json) | `5a1dba24d8c9` | `5a1dba24d8c9` |
| `census-data/laws_n16_exceptions.json` | [census/data/laws_n16_exceptions.json](census/data/laws_n16_exceptions.json) | `ad2ccf08cc88` | `ad2ccf08cc88` |
| `census-driver/verify_census_small.py` | [census/verify_census_small.py](census/verify_census_small.py) | `5b6ce2896d0f` | `5b6ce2896d0f` |
| `census-driver/verify_fractional_laws.py` | [census/verify_fractional_laws.py](census/verify_fractional_laws.py) | `ff3a1c01d605` | `ff3a1c01d605` |
| `census-driver/run_census_full.sh` | [census/run_census_full.sh](census/run_census_full.sh) | `e56ad1ff5993` | `7911e265d061` |
| `census-driver/check_census_run.py` | [census/check_census_run.py](census/check_census_run.py) | `88f173033405` | `d1c7239eaad3` |
| `check27/extra.cert` | [census/extra.cert](census/extra.cert) | `8b4112998f40` | `8b4112998f40` |
| `check27/extra.py` | [census/extra.py](census/extra.py) | `81b22d93ff0f` | `60233a592147` |
| `chains-data/class8.txt` | [chains/class8.txt](chains/class8.txt) | `a9eb250699f5` | `a9eb250699f5` |
| `chains-data/types.json` | [chains/types.json](chains/types.json) | `bd8822a01e45` | `bd8822a01e45` |
| `chains/verify_class8.py` | [chains/verify_class8.py](chains/verify_class8.py) | `45fa9103ddd7` | `45fa9103ddd7` |
| `chains/constants8.py` | [chains/constants8.py](chains/constants8.py) | `8176b04c4fbb` | `8907e2823227` |
| `polygons/ring.json` | [polygons/ring.json](polygons/ring.json) | `afd177cfa55b` | `afd177cfa55b` |
| `polygons/short.jsonl` | [polygons/short.jsonl](polygons/short.jsonl) | `aa750cecb074` | `aa750cecb074` |
| `polygons/verify_ring.py` | [polygons/verify_ring.py](polygons/verify_ring.py) | `2eaa3ea3eaa9` | `2eaa3ea3eaa9` |
| `check25/b1_ring.cpp` | [polygons/b1_ring.cpp](polygons/b1_ring.cpp) | `f570f85df254` | `f570f85df254` |
| `polygons/modules.json` | [polygons/modules.json](polygons/modules.json) | `ad33e41bcb4e` | `ad33e41bcb4e` |
| `polygons/verify_modules.py` | [polygons/verify_modules.py](polygons/verify_modules.py) | `a0858f2106a0` | `a0858f2106a0` |
| `check25/b2_modules.py` | [polygons/b2_modules.py](polygons/b2_modules.py) | `3208bea039f7` | `3208bea039f7` |
| `polygons/two.json` | [polygons/two.json](polygons/two.json) | `16a73364cb6c` | `16a73364cb6c` |
| `check27/exact.py` | [rounding/exact.py](rounding/exact.py) | `4c3966ea0962` | `f676d818e67e` |
| `interface/verify.py` | [interface/verify.py](interface/verify.py) | `dd6351e3fca8` | `8f7d5bbf6b75` |
| `check26/b1_census.py` | [interface/b1_census.py](interface/b1_census.py) | `b56b127472d6` | `298299f9b7a5` |
| `interface-k5/k5_simple_farkas.py` | [interface/k5_simple_farkas.py](interface/k5_simple_farkas.py) | `177a7e1e88b8` | `e628c0cebeeb` |
| `cell120-data/cert_C2_S.json` | [obstructions/cell120/cert_C2_S.json](obstructions/cell120/cert_C2_S.json) | `d0c57c3b0f9c` | `d0c57c3b0f9c` |
| `cell120-data/cert_C2_T.json` | [obstructions/cell120/cert_C2_T.json](obstructions/cell120/cert_C2_T.json) | `66e43a23c4f7` | `66e43a23c4f7` |
| `cell120/verify_certs.py` | [obstructions/cell120/verify_certs.py](obstructions/cell120/verify_certs.py) | `30355f66992a` | `a030bf88e645` |
| `cell120/lam10.py` | [obstructions/cell120/lam10.py](obstructions/cell120/lam10.py) | `ee1202b6c35b` | `0cf31e27606c` |
| `bridges/ring.json` | [obstructions/bridges/ring.json](obstructions/bridges/ring.json) | `0b465efdfa19` | `0b465efdfa19` |
| `bridges/ring.py` | [obstructions/bridges/ring.py](obstructions/bridges/ring.py) | `393bb037a8f1` | `c9884384815e` |
| `k5/check_divisions.py` | [interface/check_divisions.py](interface/check_divisions.py) | `9c62041d6051` | `2fb5578803dd` |
| `star1/rowproof.py` | [rounding/star1/rowproof.py](rounding/star1/rowproof.py) | `5ef0ce9f517d` | `3233b217cc0f` |
| `multifac/strong.py` | [rounding/star3/strong.py](rounding/star3/strong.py) | `98237bb0f7c6` | `11c6699583e8` |
| `multifac/row.py` | [rounding/star3/row.py](rounding/star3/row.py) | `569cbb777d27` | `569cbb777d27` |
| `multifac/star.log` | [rounding/star3/star.log](rounding/star3/star.log) | `2012b6aa4865` | `2012b6aa4865` |
| `multifac/UNIVERSAL.md` | [rounding/star3/UNIVERSAL.md](rounding/star3/UNIVERSAL.md) | `31feb9bbe8dc` | `b1b0ac5f6b88` |
| `words/game_g5.json` | [rounding/game_g5.json](rounding/game_g5.json) | `37a7149bfc69` | `37a7149bfc69` |
| `words/games.py` | [rounding/games.py](rounding/games.py) | `d9b2e6a8d282` | `4bab31bc1f52` |
| `words/atoms.in` | [rounding/atoms.in](rounding/atoms.in) | `1c8cec64dcf2` | `9d037770c7dd` |
| `words/GAMES.md` | [rounding/GAMES.md](rounding/GAMES.md) | `6c50549876a2` | `8cc8fbf962c5` |
| `nodes/quot12.txt` | [chains/quot12.txt](chains/quot12.txt) | `b13eb63d2108` | `b13eb63d2108` |
| `polygons/short.py` | [polygons/short.py](polygons/short.py) | `ac952de1845a` | `f00e5e4296ba` |
| `interface/data/all.jsonl` | [interface/data/all.jsonl](interface/data/all.jsonl) | `1b5772b71a9b` | `e081e09721e4` |
| `interface/cert/base0.gz` | [interface/cert/base0.gz](interface/cert/base0.gz) | `57aa130eb646` | `57aa130eb646` |
| `interface/cert/base1.gz` | [interface/cert/base1.gz](interface/cert/base1.gz) | `e270facda651` | `e270facda651` |
| `interface/cert/base2.gz` | [interface/cert/base2.gz](interface/cert/base2.gz) | `b89a366d3097` | `229255dac71c` |
| `interface/cert/base3.gz` | [interface/cert/base3.gz](interface/cert/base3.gz) | `c6161a60e03c` | `c6161a60e03c` |
| `interface/cert/base4.gz` | [interface/cert/base4.gz](interface/cert/base4.gz) | `56b07297748d` | `8c30612a4e78` |
| `interface/cert/base5.gz` | [interface/cert/base5.gz](interface/cert/base5.gz) | `77909510406f` | `77909510406f` |
| `interface/cert/base6.gz` | [interface/cert/base6.gz](interface/cert/base6.gz) | `39d89e504c28` | `39d89e504c28` |
| `interface/cert/base7.gz` | [interface/cert/base7.gz](interface/cert/base7.gz) | `00a951750d58` | `85b4aea08909` |
| `interface/cert/base8.gz` | [interface/cert/base8.gz](interface/cert/base8.gz) | `0e45c3d938ed` | `0e45c3d938ed` |
| `interface/cert/base9.gz` | [interface/cert/base9.gz](interface/cert/base9.gz) | `0e66164e63b9` | `0e66164e63b9` |
| `interface/cert/fix0.gz` | [interface/cert/fix0.gz](interface/cert/fix0.gz) | `b6467ff28bd6` | `b6467ff28bd6` |
| `interface/cert/fix1.gz` | [interface/cert/fix1.gz](interface/cert/fix1.gz) | `99ddb9a95047` | `99ddb9a95047` |
| `interface/cert/fix2.gz` | [interface/cert/fix2.gz](interface/cert/fix2.gz) | `1af0d60e1dc0` | `1af0d60e1dc0` |
| `interface/cert/fix3.gz` | [interface/cert/fix3.gz](interface/cert/fix3.gz) | `c0780ca3055d` | `c0780ca3055d` |
| `interface/cert/fix4.gz` | [interface/cert/fix4.gz](interface/cert/fix4.gz) | `b8ec5af7157b` | `b8ec5af7157b` |
| `interface/cert/fix5.gz` | [interface/cert/fix5.gz](interface/cert/fix5.gz) | `bccc03365787` | `bccc03365787` |
| `interface/cert/fix6.gz` | [interface/cert/fix6.gz](interface/cert/fix6.gz) | `b6ebdf5f9c2a` | `b6ebdf5f9c2a` |
| `interface/cert/fix7.gz` | [interface/cert/fix7.gz](interface/cert/fix7.gz) | `a16c77c404ca` | `a16c77c404ca` |
| `interface/cert/fix8.gz` | [interface/cert/fix8.gz](interface/cert/fix8.gz) | `2728da94cac2` | `2728da94cac2` |
| `interface/cert/fix9.gz` | [interface/cert/fix9.gz](interface/cert/fix9.gz) | `362ac51e6440` | `362ac51e6440` |
| `interface-base/PROOFS.md` | [interface/S22_PROOFS.md](interface/S22_PROOFS.md) | `e01b1b67dee1` | `d818ae2958b0` |
| `interface/PROOFS.md` | [interface/S25_PROOFS.md](interface/S25_PROOFS.md) | `298f0c9835d9` | `3734ca9c9628` |
| `cell120-data/cell120_quotients.json` | [obstructions/cell120/cell120_quotients.json](obstructions/cell120/cell120_quotients.json) | `722acd4da016` | `722acd4da016` |
| `cell120/cell120.py` | [obstructions/cell120/cell120.py](obstructions/cell120/cell120.py) | `3a0592724dc4` | `1225c3e8e4eb` |
| `bridges/badround.json` | [obstructions/bridges/badround.json](obstructions/bridges/badround.json) | `5bb586821c83` | `5bb586821c83` |
| `bridges/cuts.py` | [obstructions/bridges/cuts.py](obstructions/bridges/cuts.py) | `65bbc49b4712` | `650859a8994e` |
| `bridges/BRIDGES.md` | [obstructions/bridges/BRIDGES.md](obstructions/bridges/BRIDGES.md) | `f37f4f392756` | `fbc19dbef613` |
| `census/n14_n15_checker_output.txt` | [census/n14_n15_checker_output.txt](census/n14_n15_checker_output.txt) | `c02524319db1` | `c02524319db1` |
| `census/n16_checker_output.txt` | [census/n16_checker_output.txt](census/n16_checker_output.txt) | `f62857d16508` | `f62857d16508` |
| `census-check-data/ec14_0.sha` | [census/archive/W3_CEN/receipts/ec14_0.sha](census/archive/W3_CEN/receipts/ec14_0.sha) | `b42fad5c49ce` | `b42fad5c49ce` |
| `census-check-data/ec14_1.sha` | [census/archive/W3_CEN/receipts/ec14_1.sha](census/archive/W3_CEN/receipts/ec14_1.sha) | `91004b72e088` | `91004b72e088` |
| `census-check-data/ec14_2.sha` | [census/archive/W3_CEN/receipts/ec14_2.sha](census/archive/W3_CEN/receipts/ec14_2.sha) | `40d7fc93fd61` | `40d7fc93fd61` |
| `census-check-data/ec15_0.sha` | [census/archive/W3_CEN/receipts/ec15_0.sha](census/archive/W3_CEN/receipts/ec15_0.sha) | `3f4084235fe3` | `3f4084235fe3` |
| `census-check-data/ec15_1.sha` | [census/archive/W3_CEN/receipts/ec15_1.sha](census/archive/W3_CEN/receipts/ec15_1.sha) | `1dddbb5e5336` | `1dddbb5e5336` |
| `census-check-data/ec15_2.sha` | [census/archive/W3_CEN/receipts/ec15_2.sha](census/archive/W3_CEN/receipts/ec15_2.sha) | `e2e8c00756e6` | `e2e8c00756e6` |
| `census-check-data/n16_sha.txt` | [census/archive/W3_CEN/receipts/n16_sha.txt](census/archive/W3_CEN/receipts/n16_sha.txt) | `8fb043248079` | `8fb043248079` |
| `census-check-data/n16_ver.txt` | [census/archive/W3_CEN/receipts/n16_ver.txt](census/archive/W3_CEN/receipts/n16_ver.txt) | `6fb01b8cbb1c` | `6fb01b8cbb1c` |

## Added in Version 2

The rounding certificate is in [rounding/star4](rounding/star4/). It replaces the one in `rounding/star2`, which is kept for comparison with Version 1. The other additions are [census17](census17/), [orientation](orientation/), [doubled_cycles.py](doubled_cycles.py), [ex6.py](ex6.py), [check_noadjhex.py](check_noadjhex.py), [verify_wk4_infinite_family.py](verify_wk4_infinite_family.py) and the mixed modules in [polygons](polygons/).

## What changed for replay

* The census checker validates the graph6 length before copying, and the runner tests rejection of an oversized input. Census scripts use this directory layout.
* The word enumerator uses standard headers. The link game contains just the eight-vertex instance. The word and sampler checks use the bundled tables.
* The interface programs use a Python 3.9 population-count fallback. The K₅ check uses the included enumerator and the part of the rooted model needed to construct its columns. The Hamilton test reads the shipped representatives and Robertson's graph.
* The flow check includes the automorphism routine. The bridge verifier reads the supplied matchings and checks the switched matching. The cut program restricts its search to the relevant base graph.
* The constants checker reports a failed inequality through its exit status. The supplementary proofs clarify the support of the star inequality, total prices, auxiliary graphs, and the exceptional component count.

Some independent checks and discovery programs in the research archive are outside the scope of this bundle. The runner lists the checks it actually performs.
