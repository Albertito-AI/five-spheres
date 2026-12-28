# Five Spheres and the Weight of Light

## Five Spheres X

## What Does It Cost to Hide a Universe? Finite correlations, gravitating matter and the shape of space

[Zenodo · 10.5281/zenodo.25705648](https://doi.org/10.5281/zenodo.25705648)

**Version 10.0 · 28 December 2026 · Albert Tan Sin Hon · [ORCID](https://orcid.org/0009-0001-8996-7933)**

[32-page paper](v10/Five_Spheres_X.pdf) · [Offline experiment](v10/Five_Spheres_X_Lab.html) · [Mathematical source](v10/Five_Spheres_X.tex) · [Numerical checks](v10/checks.txt)

How much excess energy must a quantum field carry for a cubic space to agree with its infinite cover throughout each individual past?

For an ordinary periodic conformal scalar with a homogeneous isotropic cover in the stated class, the infimum of cover energy density times the fourth power of the gap tends to π²/30 as the gap divided by conformal duration tends to zero. This coefficient is approached under the quantum uncertainty constraint. The fixed-range infimum is unattained by regular states.

The paper also gives a trichotomy for plane-symmetric gravitating dust with a saturating response, a test for the mean gravitational equation, and two cylinders with equal mean stress and distinct stress correlations. These are separate models. The field calculation requires no statement about the observed size of our universe.

Vemprala, [Hexagon 2612.09744v1](https://hexagonmath.org/pdf/2612.09744v1), already treats matching pure states, a fourth-power order estimate and a semiclassical model. See the paper for the exact distinctions and for the earlier scalar approximation results.

## Reproduction

Open the [version directory](v10/) for the full source. Open the HTML file locally. The numerical code runs separately and requires Python 3.12 and the versions in requirements.txt. The build also needs pdfLaTeX with the packages in style.tex. Run from the version directory in a fresh environment.

```sh
cd v10
sha256sum -c SHA256SUMS
python3 -m pip install -r requirements.txt
sh build.sh
```

Check the supplied files before rebuilding. Platform differences can affect PDF metadata, typography and final digits. Numerical checks illustrate the analysis. They do not prove the theorems.

## Earlier edition

[Five Spheres IX · Version 9.0](https://doi.org/10.5281/zenodo.25704376) · [Original source tree](https://github.com/Albertito-AI/five-spheres/tree/8e096783ea5665e6f66d1c309348a427f4f59752)

OpenAI Codex assisted with research, derivations, writing, illustrations, code and internal adversarial review. This working paper has not been independently peer reviewed. No historical priority is asserted.

[CC BY 4.0 for text and figures](LICENSE-CONTENT.md) · [MIT for code](LICENSE)

