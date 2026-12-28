# Five Spheres and the Weight of Light

## Five Spheres XIII

## Can Gravity Betray a Hidden Universe? A retarded tensor response and an obstruction to total momentum

[Zenodo · 10.5281/zenodo.25707556](https://doi.org/10.5281/zenodo.25707556)

**Version 13.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[33-page paper](v13/Five_Spheres_XIII.pdf) · [Offline experiment](v13/Five_Spheres_XIII_Lab.html) · [Mathematical source](v13/Five_Spheres_XIII.tex) · [Numerical checks](v13/checks.txt)

A gravitational wave and a constraint answer two different questions. For one massless conformal scalar and a prescribed expansion, compact transverse, trace-free readings agree in a common past under a switched linear tensor response. For a five-component family of receivers the least variance grows as log(1/ε) up to factors near the supported energy infimum, using the spectral estimate in XII. A sharp ray formula at fixed energy and a cancelling example show why the conclusion needs restrictions on the receiver.

If this scalar current alone is prescribed as the total first-order momentum, a global obstruction appears. When the period exceeds twice the gap, the integrated constraints require determinant equality everywhere on the cover. At zero mixed covariance the charge variance per volume has a positive lower bound at bounded energy. For ℓ > 4 + 2√3 in gap units the smallest possible maximum covariance change on normalised local pairs is Γ/ℓ³. This is a result for covariance forms. It does not construct a full nonlinear gravitational solution.

The offline experiment tests the geometry of the bound. The calculations include 64 signed Gaussian systems, 5,120 directional checks and three finite volume projections.

## Reproduction

Open the [version directory](v13/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v13
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Five Spheres XII](https://doi.org/10.5281/zenodo.25706844) · [Source at the previous revision](https://github.com/Albertito-AI/five-spheres/tree/3ade6ac5e30188af4741c46a70147017b03b507c)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v13/LICENSE-CONTENT.md) · [MIT for software](v13/LICENSE)
