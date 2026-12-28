# Five Spheres and the Weight of Light

## Five Spheres XV

## Can Pressure Reveal a Hidden Universe? Lifetime observations, interacting fluids and the boundary of analyticity

[Zenodo · 10.5281/zenodo.25714092](https://doi.org/10.5281/zenodo.25714092)

**Version 15.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[25-page paper](v15/Five_Spheres_XV.pdf) · [Offline experiment](v15/Five_Spheres_XV_Lab.html) · [Mathematical source](v15/Five_Spheres_XV.tex) · [Numerical checks](v15/checks.txt)

Can a fluid carrying sound and pressure gradients reveal whether space closes on itself? Theorem 5, page 15, constructs one compact and uncountably many noncompact futures under the same positive cosmological constant and equation of state with pressure a fixed fraction of density strictly between zero and one third. All causal trajectories through a given anchor have their records matched by one identification. The counterpart may change with the anchor. Sampling on time and low density slices also agrees under the three specified spatial averages.

The preparation is a regular expanding slice. The proof depends on small data, future stability and a finite travel bound. It does not establish a common primordial history. Theorems 6 and 7 and Corollary 8, pages 19 to 23, separate exact open isometry of analytic initial metrics from exponentially close finite-duration records in a common gauge.

The offline experiment changes the travel and smoothing scales. Checks cover derivatives, conformal travel, finite word inversion and Gaussian tails.

## Register of results and editions

[Read the register](v15/Five_Spheres_XV_Register.pdf) · [Edition index with file digests](v15/Five_Spheres_XV_Register.csv)

The register gives names, page numbers and assumptions for this edition. Use the accompanying Zenodo version identifier for the last row of the edition index. The names serve as references within the series.

## Reproduction

Open the [version directory](v15/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v15
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Five Spheres XIV](https://doi.org/10.5281/zenodo.25708599) · [Source at the previous revision](https://github.com/Albertito-AI/five-spheres/tree/5108b211abd426b02e44bf5ae733ce32263246f4)

OpenAI Codex assisted with research, derivations, writing, computation, graphics and internal adversarial review. Some reviewers also helped develop the arguments. This working paper has not received independent journal review. Priority remains open.

[CC BY 4.0 for original text and illustrations](v15/LICENSE-CONTENT.md) · [MIT for software](v15/LICENSE)
