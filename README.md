# Five Spheres and the Weight of Light

## Five Spheres XI

## Can the Universe Afford to Hide Itself? Self-consistent horizons, spectral rigidity and cubic symmetry

[Zenodo · 10.5281/zenodo.25706214](https://doi.org/10.5281/zenodo.25706214)

**Version 11.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[36-page paper](v11/Five_Spheres_XI.pdf) · [Offline experiment](v11/Five_Spheres_XI_Lab.html) · [Mathematical source](v11/Five_Spheres_XI.tex) · [Numerical checks](v11/checks.txt)

What if the field changes the horizon it must hide? For a free conformal scalar on the specified regular expanding branch the paper proves a strictly decreasing threshold for the period of a cubic space at a given density ceiling. It proves a positive cost at every finite period, derives the limiting radial energy distribution and shows that bounding its mean scaled frequency forces a strict penalty.

The cubic construction is the key test of the assumptions. Symmetry under signed permutations keeps the mean stress isotropic and permits a strictly lower leading cost than a rotationally invariant state. This is a nonconstructive existence proof. The amount saved and the exact cubic optimum are unknown. The model is not an estimate of the size of the physical universe.

The [Vemprala preprint](https://hexagonmath.org/pdf/2612.09744v1#page=1) gives earlier matching, fourth-power bounds and a self-consistent example. The radial finite-range construction in Five Spheres X is an input. See the paper for dependencies and scope. The lab distinguishes the necessary and sufficient radial bounds.

## Reproduction

Open the [version directory](v11/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v11
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Five Spheres X](https://doi.org/10.5281/zenodo.25705648) · [Source at the previous revision](https://github.com/Albertito-AI/five-spheres/tree/54c28891c87ab7583f03ef8892e415f0c431b413)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v11/LICENSE-CONTENT.md) · [MIT for software](v11/LICENSE)
