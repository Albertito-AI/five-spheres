# Five Spheres and the Weight of Light

## Five Spheres XIV

## Can a Hidden Universe Obey Einstein’s Equations? Total momentum, compact correlations and an exact dust construction

[Zenodo · 10.5281/zenodo.25708599](https://doi.org/10.5281/zenodo.25708599)

**Version 14.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[36-page paper](v14/Five_Spheres_XIV.pdf) · [Offline experiment](v14/Five_Spheres_XIV_Lab.html) · [Mathematical source](v14/Five_Spheres_XIV.tex) · [Numerical checks](v14/checks.txt)

Two groups of conformal fields must each retain independent copies of a prescribed radial law. Can correlations between the groups cancel the summed momentum? In three spatial dimensions, under the compact support, zero mixed marginal and regularity assumptions of the paper, the universal group sizes are precisely the multiples of four. The smallest universal system therefore has eight fields. See Theorem 4 and Corollary 5, pages 10 to 14.

A second argument solves the forced periodic linear equations on an expanding vacuum for the specified conserved sources with zero charges. The solution operator is spatially nonlocal. Equality of the resulting local metric laws remains open.

Theorem 9 gives two fixed, exact classical dust solutions with positive cosmological constant. One has compact torus sections. The other has an aperiodic marked pattern on Euclidean space. Every lifetime past has a counterpart in the other solution. The comparison allows a different match for each anchor. The construction starts at a singularity and does not solve quantum backreaction.

The offline experiment explores field groups and local windows. Checks include 640 eight-field tests, 500 Fourier constraints, 320 shell comparisons and all 256 window words at each offset in a small three-dimensional example.

## Register of results and editions

[Read the register](v14/Five_Spheres_XIV_Register.pdf) · [Edition index with file digests](v14/Five_Spheres_XIV_Register.csv)

The register names selected results for reference, gives page numbers and assumptions, and identifies earlier editions by revision and digest. In the last row of the index, use the accompanying Zenodo edition for the version DOI. Cite the paper and theorem directly. Descriptive names are proposed for this series. The record documents publication and leaves questions of priority open.

## Reproduction

Open the [version directory](v14/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v14
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Five Spheres XIII](https://doi.org/10.5281/zenodo.25707556) · [Source at the previous revision](https://github.com/Albertito-AI/five-spheres/tree/bd30d156202cf3f3614a90e7fd40a3d33e2cf12e)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v14/LICENSE-CONTENT.md) · [MIT for software](v14/LICENSE)
