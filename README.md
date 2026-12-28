# Five Spheres and the Weight of Light

## Five Spheres XII

## The Least Energy of a Hidden Universe. Cubic support and the logarithmic cost in stress fluctuations

[Zenodo · 10.5281/zenodo.25706844](https://doi.org/10.5281/zenodo.25706844)

**Version 12.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[35-page paper](v12/Five_Spheres_XII.pdf) · [Offline experiment](v12/Five_Spheres_XII_Lab.html) · [Mathematical source](v12/Five_Spheres_XII.tex) · [Numerical checks](v12/checks.txt)

How much does a local measurement fluctuate when a quantum field conceals the spatial period at nearly minimal mean energy? For one free conformal scalar and a specified support cube, this paper gives an exact dual characterisation of the infimum, proves relaxed attainment and shows that a regular minimiser cannot exist. Every relaxed minimiser carries excess mass of order 1/R above high frequency R in gap units.

Within ε of the optimal dimensionless mean cost, the infimum of the stress variance grows as log(1/ε) up to constants. The smooth nonnegative spacetime window is fixed in units of the gap. The result applies to the supported construction. Both spaces give the same local variance. The numerical optimum, unrestricted uniqueness and the response of a fluctuating metric remain open.

The [earlier work of Vemprala](https://hexagonmath.org/pdf/2612.09744v1#page=1) gives fourth-power bounds and a self-consistent example. See the paper for prior work on smeared energy, the inputs from X and XI and the limits of the mean expansion model. The lab evaluates finite lower tests and a separate comparison spectrum.

## Reproduction

Open the [version directory](v12/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v12
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Five Spheres XI](https://doi.org/10.5281/zenodo.25706214) · [Source at the previous revision](https://github.com/Albertito-AI/five-spheres/tree/41b30a3044f8f6c53ed87666b0ff5aeb88b7653c)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v12/LICENSE-CONTENT.md) · [MIT for software](v12/LICENSE)
