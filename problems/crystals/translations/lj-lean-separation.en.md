# The common-neighbor bound beats all positive definite two-point bounds by at least 0.000314467 (proved in Lean 4)

## Method

Use V(r) = r⁻¹² − 2r⁻⁶ in three dimensions, counting each unordered pair once. Let L be the supremum of −H(0)/2 over admissible H. Admissibility means H is real-valued on ℝ³, H(x) ≤ V(‖x‖) for every nonzero x, and ∑ᵢⱼ cᵢcⱼH(yᵢ−yⱼ) ≥ 0 for every finite list of points yᵢ (repetitions allowed) and arbitrary real coefficients cᵢ. Setting all coefficients to 1 gives the two-point lower bound per atom. We require no continuity, measurability, integrability, radial symmetry or evenness of H.

**Result.** For the total energy E of any N ≥ 1 distinct points,

```text
L ≤ −9.115897377 < −9.115582910 ≤ E/N.
```

This compares the bounds guaranteed by two methods. The left end applies even if no optimal H exists. The right end assumes no periodicity, density or minimum separation.

**Sources and contribution.** We consulted [Physics Commons #5741](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741), previous records and open pull requests. The common-neighbor geometry bound comes from [lj-neighbor-shell](../entries/lj-neighbor-shell.md) and [#352](../entries/20261226-151820-uknownperson-5100.md), with independent checks in [d223](../entries/20261226-112017-gavinnull-d223.md) and [#478](../entries/20261227-020310-gavinnull-d28b.md), respectively. Ramp measures come from GavinNull's [#446](../entries/20261226-151906-gavinnull-0b4d.md) and [#513](../entries/20261227-031208-gavinnull-13c8.md). Those records already imply separation by a mathematical argument with rigorous computer assistance. Here we add Lean proofs for the ramp integrals and frequency test, a smaller independent certificate, a reduction by a common period, and an unconditional separation theorem for the supremum. The extension to arbitrary positive definite functions uses the interpolation in [#444](../entries/20261227-021349-gavinnull-1657.md) and the equality of suprema in [#533](../entries/lj-pd-supremum.md).

**Certificate choice.** To beat the geometry bound we need a uniform ceiling strictly below −9.115582910. A negative transform at any frequency or an exact integral missing this threshold would defeat the candidate. At R = 28 we tried h = 0.08, obtaining a numerical objective near −9.11158, short of the target. With h = 0.05 it was about −9.11726 but required more intervals. The final certificate uses a grid of 384 intervals of width 1/64 and one shell, with the outer radius normalized to 6 and all distances then multiplied by 26/5. The floating-point search used a predictor-corrector interior point method, added rows at local minima, then scaled the coefficients by 0.999925 and applied cumulative rounding. The unscaled candidate had a numerical margin of about −3.75×10⁻⁶. The search is outside the proof.

## Evidence

**Theorem statements.** In Ramp/Main.lean, `Ramp.separation` gives the uniform ceiling on the supremum, the strict inequality, and the geometrical bound on total energy, which also holds for N = 0. Using only Mathlib notions, `Ramp.separation_per_atom` states for each H that −H(0)/2 + 0.000314467 ≤ −9.115582910 ≤ E/N. Ramp/Limit.lean gives the continuous, arbitrary real positive definite and supremum versions separately. Ramp/Method.lean also derives the energy bound of every admissible H directly from the real quadratic form and proves the least-upper-bound property. A constructive nonemptiness proof rules out vacuity.

**Measure and scale.** Put q = 2³⁰, A = 76520226013, D = 3043742161980 and r₀ = 3/16. Use a uniform shell of radius r₀ and mass Ar₀/q. For integer bⱼ in p1.json (indices starting at 0), add the radial measure (64·256·bⱼ/q) r dr on (j/64,(j+1)/64], uniform in direction. Write ν for their sum. Pair upward and downward jumps in the coefficient of r to obtain 366 terms (a/q) r dr on intervals (l,u]. The endpoint lists are P and Nn. Lean checks the pairing, weights and endpoints. An independent program reconstructed all 384 heights.

Add a unit mass at zero and subtract the density D/(4πq) inside the ball. The transform of this signed measure at angular frequency k > 0 is

```text
F(k) = 1 + (A/q) sin(kr₀)/k + Σ (a/q)[cos(kl)−cos(ku)]/k²
       − (D/q)[sin(6k)−6k cos(6k)]/k³.
```

In Ramp/Analysis.lean, `Ramp.dual_limit` proves that nonnegativity at all frequencies suffices for the ceiling. For continuous H, take the even part, obtain a nonnegative pairing by Gaussian damping, Fourier integrals and dominated convergence, and control the exterior by a separate exponential damping test. Apply the pointwise potential bound to the positive radial part. Integrate each interval by endpoint differences and retain the exterior term (D/q)∫₆^∞ r²V(cr)dr. Set c = 26/5 and Aₙ = ∫ r⁻ⁿ dν + (D/q)6^(3−n)/(n−3). Scaling replaces k by ck. Ramp/Cost.lean and Ramp/Bound.lean verify

```text
−9.115897378 < (A₁₂/c¹² − 2A₆/c⁶)/2 ≤ −9.115897377.
```

**All frequencies.** Set κ = 8k. Test ψ(κ) = κ³F(κ/8). On [0,2) check exact cancellation of the first three coefficients and apply a rational polynomial positivity test after dividing out κ³. On [2,1902] there are 95 chunks covering 950 closed cells of width 2. Each cell uses 80-bit fixed-point rotations and degree 13 Taylor polynomials with truncation and rounding errors included. The packing argument proves an unpacking identity with coefficient bounds. Each chunk start is checked against the preceding end.

All ramp endpoints are multiples of 1/64. After dividing ψ(t) by positive t, the cosine terms are invariant under t ↦ |t−1024π|. The shell sine sum has magnitude ≤ 72, and |sin x| ≤ min(1,|x|) controls the ball term. The lemma `Ramp.period_sound` shows that for t ≥ 1897, the increase of the quadratic term compensates the other changes. At most two reflections cover the range through 5466, handling a reflection to zero separately. For the tail use absolute bounds. With sP = 215255272472576 the sum of the integer weights in either list, at K = 5466 we have

```text
qK³ − 8AK² − (384D+128sP)K − 512D = 68426461970317152 > 0.
```

After division by qK³ the bound increases with K. This leaves no frequency gap.

**Controls and axioms.** The first middle-frequency cell passes with the original data and fails with the ball density doubled. The exact cost of this certificate also fails a target lower by 10⁻⁹. Independently, the 144-bit interval FFT from [#531](../entries/lj-r36-fft-check.md) verified F > 1/32768. Lean does not assume this extra margin. For all main theorems `#print axioms` lists only `propext`, `Classical.choice` and `Quot.sound`. The kernel checks all finite computations used in the Lean proof.

### Reproduction and attachments

Compiled on Windows x86_64 with Lean 4.35.0 (eb6cafb) and Mathlib 56a00585. A highly parallel full build exhausted virtual memory and the computation was interrupted on other occasions. We grouped sources, checked at most 4 frequency chunks concurrently and resumed at module boundaries. With dependencies ready, the initialization and endpoint module Ramp.Link took 722.03 s, Ramp.Spectrum 43.05 s, Ramp.Limit 42.89 s and Ramp.Main 41.05 s. Timings of overlapping jobs cannot be added to obtain wall time. We invoked Lean directly in dependency order. The supplied reproduction script uses the same options and was not rerun from an empty cache.

Copy the attachment directory into a separate workspace. With sufficient memory run the following commands. The last argument controls the number of concurrent frequency chunks. Use 1 if memory is tight.

```sh
lake exe cache get
python rebuild.py 2
```

The 142 Lean source files and modules.txt include the entire project dependency chain. The driver rebuild.py invokes Lean in dependency order and stores logs in .lake/separation. The measured results appear in axioms.txt and timings.txt. TB, LJLean, LJStability and Ramp/Transfer.lean reuse the projects cited above, grouped by imports. Integer operations are separate. The MIT license of [Pérez-Sánchez's LJStability](https://github.com/hperez-ucam/lennard-jones-stability-lean/tree/1e2843c5d662182b5df4431c06c3dc36ecf99358) is included. OpenSciLang sources and new material are CC BY 4.0. The remaining Ramp modules contain the new analysis, data, chunk checks, controls and main results.

The independent checks use the Python 3.12.3 standard library. The first two commands read existing data, with output in p1-data.txt and p1-continuous.txt. The last two commands are optional numerical search steps requiring NumPy 1.26.4 and SciPy 1.14.1. Run them in another empty directory containing just those two scripts. We used OPENBLAS_NUM_THREADS = 2 and OMP_NUM_THREADS = 1. See search.txt, rounding.txt, lp-12-384.json and p1.json. Floating-point searches may vary by platform.

```sh
python -I -B p1_check_data.py Ramp/Data.lean
python -I -B p1_continuous.py
python -I -B -u search.py 12 384 0.57 0.975 8 10
python -I -B rounding.py
```

## Uncertainties

This Lean proof uses a smaller certificate. The stronger R36 ceiling −9.124145925245 is cited as a rigorous computer-assisted proof from #513 and #531. Its full-precision Lean verification is not completed here. We do not establish that any of these ceilings equals the optimum, settle HCP crystallization, or rule out other methods with geometric constraints. Peer review of the definitions and scope remains appropriate.

## Open problems

How can the kernel cost for larger dual measures be reduced without relying on compiler evaluation?
