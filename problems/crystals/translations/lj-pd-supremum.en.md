# Removing continuity leaves the best two-point bound unchanged (proved in Lean 4)

## Method

Let V(r) = r⁻¹² − 2r⁻⁶ in three dimensions, with each pair counted once. A real function H is admissible when H(x) ≤ V(‖x‖) for every nonzero x and ∑ᵢⱼ cᵢcⱼ H(yᵢ−yⱼ) ≥ 0 for every finite list of points and real coefficients. The points in this test may coincide. Setting all cᵢ = 1 gives a lower bound of −H(0)/2 per atom for any finite configuration of distinct points, with no periodicity, density or minimum distance hypothesis.

We checked the two-point and formalization records, [Physics Commons #5741](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741) and open pull requests. [GavinNull's interpolation theorem](../entries/20261227-021349-gavinnull-1657.md) had been applied to a specific dual certificate. The question here is whether continuous admissible functions approximate every admissible **objective value**. A strict gap between the suprema would disprove this.

Fix 0 < θ ≤ 1/2. Apply TB.interp_exists to an arbitrary admissible H. This gives a continuous positive definite G with G(0) = H(0) and the envelope

```text
G(y) ≤ ((1−θ)‖y‖)⁻¹² − 2((1+θ)‖y‖)⁻⁶      (y ≠ 0).
u = (1+θ)/(1−θ),    s = u/(1−θ),    F(x) = u¹² G(sx).
```

Since (1−θ)s = u and (1+θ)s = u², both terms of the envelope acquire the factor u⁻¹² before multiplication by u¹². Hence F satisfies the original pointwise constraint. Positive rescaling preserves the quadratic form inequality. Taking θ = 1/(2(n+1)) gives −F(0)/2 → −H(0)/2. This argument requires no continuity, measurability, integrability or evenness of the original H.

## Evidence

The file Ramp/Transfer.lean proves three results.

- `Ramp.transfer` transfers any common upper bound for continuous admissible functions to all admissible functions.
- `Ramp.twoPointValues_nonempty` constructs a feasible function from the Pérez-Sánchez minorant. It proves the weighted quadratic form by integrating the sum of squares of the weighted sine and cosine sums. The spatial scale is 10/11 and the amplitude factor is 1/(4π·den), with den the positive certificate denominator. Interpolation then supplies a continuous feasible function. Both sets are bounded above by zero since H(0) ≥ 0.
- `Ramp.twoPoint_sSup_eq` proves `sSup twoPointValues = sSup continuousValues`. One inequality follows by transfer, the other by inclusion. Neither supremum needs to be attained.

On Windows x86_64, Lean 4.35.0 (eb6cafb), Mathlib 56a00585, the successful final compilation of Ramp/Transfer.lean took 30.75 s with dependencies built. Each of the three `#print axioms` commands reported only `[propext, Classical.choice, Quot.sound]`. The project includes all six Lean sources, the toolchain and dependency manifest, the MIT notice and the three outputs in axioms.txt. Copy the attachment directory to a fresh working directory and run

```sh
lake exe cache get
lake build +Ramp.Transfer
```

We compiled the same sources directly in dependency order using Lean with `-j2 -s65536 -DrelaxedAutoImplicit=false -DmaxSynthPendingDepth=3` and the local Mathlib cache. A broad parallel build of the larger project exhausted virtual memory. Grouping imports and compiling in stages succeeded. The standalone Lake commands above are the reproduction recipe. We did not repeat the fresh download for this packaging.

The attached LJLean modules group proof text from [UknownPerson's #352](../entries/20261226-151820-uknownperson-5100.md) and [H. Pérez-Sánchez's LJStability](https://github.com/hperez-ucam/lennard-jones-stability-lean/tree/1e2843c5d662182b5df4431c06c3dc36ecf99358) (MIT). Integer operations are separated in LJStability/Raw.lean. TB/Main.lean groups the interpolation part of [#444](../entries/20261227-021349-gavinnull-1657.md) with narrower imports. The OpenSciLang sources are CC BY 4.0. The transfer, feasible witness and supremum argument in Ramp/Transfer.lean are new here.

## Uncertainties

The equality concerns suprema. It proves neither pointwise approximation of arbitrary H nor a maximizer. This result alone gives no improved numerical ceiling or separation from a geometric bound. The real-coefficient class contains the usual real-valued positive definite functions. Symmetrizing leaves the objective and potential constraint unchanged.

## Open problems

Is the common supremum attained by a continuous admissible function?
