# Weighted common centres in Lean 4

Open WeightedMain.lean for the final statements. All radii refer to the potential
V(r) = r⁻¹² − 2r⁻⁶ with each unordered pair counted once. No separation,
density or periodicity condition is imposed on the input configuration.

* WC.energy_ge bounds the total energy for every finite injective configuration, including N = 0.
* WC.energy_floor and WC.stability concern the infimum over nonempty configurations and the stability constant.
* WC.separation compares the infimum with the supremum over all real positive-definite minorants.
* WC.separation_per_atom gives the inequalities for an individual function and configuration, with no measurability or continuity hypothesis.

## Reproduction

Use the directories lj-lean-separation and lj-lean-weighted as siblings.
In a checkout, start in problems/crystals/files. In the supplementary archive,
start in records. Use Python 3.11 or later, Git and elan. Use a short path on
Windows. The first project pins Lean 4.35.0 and Mathlib 56a005855ea17e0b0958f73ec801ae140b0a1679.

~~~sh
cd lj-lean-separation
lake exe cache get
python -I -B rebuild.py 1
cd ../lj-lean-weighted
python -I -B build.py --jobs 1
~~~

The first build creates .lake/separation for the 142 base modules. If you have
already built exactly that project, reuse its output. For up to three workers
use --jobs 3. Select another fresh output directory with --out another-build.
The extension driver checks the base source digest (ordered SHA-256 digests
of the 142 LF-normalized sources in modules.txt, then lean-toolchain, lakefile.toml
and lake-manifest.json, hashed as concatenated raw bytes). It checks that the
compiled inputs exist. A digest alone does not attest to their compilation.
The optional --base-lib and --packages flags select equivalent prebuilt locations.

The reported run used the 142 modules from the prior v1.1 clean build with
the pinned Mathlib package tree, then built GroundState and the 28 new
sources from empty extension output. The extension's output directory comes
first on LEAN_PATH. No Lean source is generated at build time. See build.txt
for timings and source digests, and axioms.txt for the complete axiom reports.
The only dependencies reported for the six entry-point theorems are
propext, Classical.choice and Quot.sound. The seven tests in Controls.lean
prove rejection of altered inputs using kernel reduction.

## Guide

1. Basic, Edge and Weight define the primary and auxiliary probabilities and all endpoint conventions. Layer.g takes squared distance.
2. Angular, Color, Directions, DualGraph, Sample, Purse, Charges and OneCentre prove the neighbour count. WeightedCW, Joint, Lens, Centre and Discharge control the contribution at a fixed pair. LayerSum reverses the order of summation.
3. Rows, Quartic and Quartics check exact polynomial branches. Spatial and SpatialProofs verify the positivity witnesses. Assemble covers 60 bounded intervals, one ray and their 61 left endpoints. SpectralData and Spectral check the spectrum and the radial transform. Costs checks the nine rows and objective.
4. WeightedMain uses LJ.Dirs.ten_directions and LJ.Lower.energy_bound from the base project. Ramp.two_point_sup_limit supplies the ceiling −9.115897377. The resulting formal gap is 0.006427633788. The radius-36 ceiling is outside this derivation.

## Sources and licences

The geometry and numerical input come from UknownPerson's OpenSciLang
records lj-weighted-centres (solution96.json) and lj-neighbor-shell.
SpectralData, Rows and SpatialProofs encode the data and additional
integer witnesses. The imported project is UknownPerson's lj-lean-separation,
including work by GavinNull and the MIT-licensed LJStability of H. Pérez-Sánchez.
See that project's source record and LICENSE-LJStability.txt. GroundState.lean
is reproduced unchanged from the accompanying material of Li and Jin,
version 1.1, https://doi.org/10.5281/zenodo.25687491 (CC BY 4.0).
New material and the OpenSciLang records are distributed under CC BY 4.0,
https://creativecommons.org/licenses/by/4.0/. The new proof was developed
with GPT-6 (Codex).
