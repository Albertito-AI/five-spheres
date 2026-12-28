# Five Spheres and the Weight of Light

## Five Spheres IX · How Far Can a Signal Come Home? Cosmic topology, moving observers and primordial correlations

[Zenodo · 10.5281/zenodo.25704376](https://doi.org/10.5281/zenodo.25704376)

**Version 9.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[26-page working paper](Five_Spheres_IX.pdf) · [Mathematical source](Five_Spheres_IX.tex) · [Offline experiment](Five_Spheres_IX_Lab.html) · [Numerical results](checks.txt)

How can a person with unlimited proper time fail to decide whether space has finite volume? The paper fixes the expansion history and varies the translations by which spatial points are identified. A receiver at speed up to β can obtain direct returns for periods shorter than (1+β)T, with T the remaining conformal duration in light-travel units. A calibrated direction and an unknown direction lead to different experiments.

- [Proofs in the signal model](Routes.tex) cover route gluing, moving receivers, the whole past, free fall and the optimal worst error for a hidden axis. For period 5T/4 and speed cap 4/5 the error infimum is 3/8. Every legal deadline falls short of this optimum.
- [Proofs for a spherical covariance](Markers.tex) recover the period list in the open ball of radius max((1+β)T, T+r) from equality of all active laws for the specified frozen Gaussian marks of range r. The grid test uses one field. Its variance can still be large on practical grids.
- The main file gives the contrast with an analytic Gaussian preparation. The expansion example uses homogeneous dust and vacuum. No observed sky, theory of particle production or gravitational backreaction is assumed. Version 9 changes the unknown from present acceleration to global geometry. It does not extend the finite growth theorem to all possible instruments.

## Reproduce the calculations

Download the repository, open the HTML file locally for the interactive illustration, or use Python 3.12 and pdfLaTeX with the packages in [style.tex](style.tex). Run from this directory in a fresh environment.

```sh
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

The original results are in [checks.txt](checks.txt). The build regenerates this file, the vector figures and the paper. Verify the checksums before rebuilding. Typography, PDF metadata and last digits can vary by platform. The grid computation in [grid.py](grid.py) evaluates covariance products with multiplicities, without simulated data. The optimisation check uses a fixed random seed. Numerical examples cannot certify an infinite-dimensional theorem.

## Provenance

The independent mathematical cosmology series by Albert Tan Sin Hon. The problem concerns which features of a spacetime can be inferred from specified observations.

The first eight editions remain in the [series archive](https://doi.org/10.5281/zenodo.25683498) and the [Atlas project history](https://github.com/Albertito-AI/atlas-open-mathematics/tree/815ffa15b68ad63d33f4d86eec7bf4abc398bb58/research/null_cross). The independent identity series has its own [repository](https://github.com/Albertito-AI/observational-identity).

OpenAI Codex assisted with research, writing, proofs, computation, illustrations and internal adversarial review. Reviewer agents also contributed to construction of the arguments. External peer review and historical priority remain open.

[CC BY 4.0 for text and figures](LICENSE-CONTENT.md) · [MIT for code](LICENSE)
