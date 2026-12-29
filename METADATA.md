# Version 2 publication metadata

**Half-Integral Points of the Subtour Polytope: Rounding, Nested Minimum Cuts, and the Four-Thirds Conjecture**

James Kurz · Independent Researcher · james.kurz@gmail.com · [0009-0005-1784-7675](https://orcid.org/0009-0005-1784-7675)

English · Mathematics · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · manuscript dated 28 December 2026

## Hexagon

Update the existing work `hexagon:2612.10617` as Version 2. Keep the exact title and author above. Use the abstract from page 1. The five lines below are the version note.

```text
Both rounding factors improve: 1.457248 becomes 1.457122 in general and 1.440358 becomes 1.440180 when every atom of order at least six is bipartite.
The census now covers 82,698,184 atoms of order 17, so every half-integral counterexample contains an atom of order at least 18.
New classes include cyclic connectivity at least 12 through order 51 and the Coxeter quotients W(K₄) modulo 2k for every k ≥ 1.
We add laminar four-edge cut avoidance, further pentagon cases, polygon networks and a tree packing off the root.
Doubled edges are necessary at every odd order from 5, and no symmetric family of port laws closes under an odd doubled cycle.
```

## Zenodo

Choose **New version** on [the existing deposit](https://zenodo.org/records/25729513). Keep the Version 1 DOI `10.5281/zenodo.25729513` attached to Version 1 only. The [Version 2 DOI](https://doi.org/10.5281/zenodo.25736459) is `10.5281/zenodo.25736459`, and the [concept DOI](https://doi.org/10.5281/zenodo.25729512) is `10.5281/zenodo.25729512`.

| Field | Value |
|---|---|
| Resource | Publication, preprint (research monograph) |
| Version | 2.0.0 |
| Version 2 DOI | https://doi.org/10.5281/zenodo.25736459 |
| Concept DOI | https://doi.org/10.5281/zenodo.25729512 |
| Creator | Kurz, James |
| Affiliation | Independent Researcher |
| ORCID | https://orcid.org/0009-0005-1784-7675 |
| Contact | james.kurz@gmail.com |
| Rights | CC-BY-4.0, open access |
| Publication date | Actual deposit publication date |
| Language | English |
| Description | Page 1 abstract followed by the five-line change note |
| Subjects | Metric traveling salesman problem, subtour polytope, half-integral rounding, integrality gap, minimum cuts, graph decomposition, perfect matchings |
| Repository | https://github.com/jameskurz-personal/half-integral-tsp |
| Previous version | hexagon:2612.10617v1 and https://doi.org/10.5281/zenodo.25729513 |

**MSC 2020** primary 90C27. Secondary 90C57, 05C70, 05C45, 05C40, 68W25.

## Release sequence

1. Tag the original commit as described in the README before updating the repository. Retain the Version 1 tag permanently.
2. The reserved Version 2 DOI `10.5281/zenodo.25736459` is recorded beside the concept DOI `10.5281/zenodo.25729512` in the declarations, `CITATION.cff`, and the BibTeX entry below, with Version 1 references (`10.5281/zenodo.25729513`) kept intact.
3. Run the build, check the page limit and regenerate the release manifest and ZIP with `python3 package.py`. Verify the package in a clean directory. Upload only the public files, including the PDF, sources and verification assets.
4. Push the reviewed release and tag v2.0.0. Publish the Zenodo version, then the Hexagon revision. Check public links while signed out. Add links to the companion repositories in the README once they are public.
5. In ORCID, edit the existing work, keeping the title and original DOI. Add the new version DOI and link the concept DOI as the version group. Update the description and preferred URL. Keep one work and check the public record.

## Rounding constants

| Case | Version 2 | Version 1 |
|---|---|---|
| General | 2968086/2036951 < 1.457122 | 49387058/33890653 < 1.457248 |
| Bipartite atoms | 17972/12479 < 1.440180 | 2691644/1868733 < 1.440358 |
| Shorter proof | 7374/5059 < 1.457601 | the same |

The uniform rank constant is 4479/2000. Its certificate has 30 orders up to symmetry, 347 cones and 22,572 replacements. `verifiers/rounding/star4/star.py` (SHA-256 prefix `f1fd83f06e70`) produces it, and `check_star.py` checks it without shared code.

## BibTeX

```bibtex
@misc{KurzHalfIntegralTSPv2,
  author        = {Kurz, James},
  title         = {{Half-Integral Points of the Subtour Polytope: Rounding, Nested Minimum Cuts, and the Four-Thirds Conjecture}},
  year          = {2026},
  version       = {2},
  howpublished  = {Research monograph, hexagon:2612.10617v2},
  doi           = {10.5281/zenodo.25736459},
  url           = {https://doi.org/10.5281/zenodo.25736459},
  note          = {Version 2 (concept DOI 10.5281/zenodo.25729512). CC BY 4.0}
}
```
