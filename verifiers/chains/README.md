# Six-sum chains

[quot12.txt](quot12.txt) records the quotient ID, vertex count, blob count, original order, edge count and endpoint pairs. Blobs have the lowest vertex numbers. [class8.txt](class8.txt) selects 1,670 nodes. [nodes.py](nodes.py) checks degrees and every cut of the selected nodes. [verify_class8.py](verify_class8.py) reads the hard types in [types.json](types.json) and excludes Q3, leaving 13.

The full witness set has 12 leaf files and 60 gzip streams, totaling 42,510,205 bytes. These are archived in the companion Zenodo deposit ([10.5281/zenodo.25729513](https://doi.org/10.5281/zenodo.25729513)). The repository contains the [SHA-256 digest of each stream](STREAMS.sha256).

Place the 72 files together in an external directory, preserving the filenames, compression and bytes. From the repository root, run

```bash
CHAIN_STREAMS=/path/to/streams bash verify_all.sh --full
```

The runner checks every stream digest before passing the paths to the law verifier. It expects 2,400,913 laws and 230,133 pole and root conditions. For each fixed incidence set the checker tests the conditional matching marginals, connectivity off the root, and coverage of the required markings and admissible fillings. The paper proves the induction over glued chains.
