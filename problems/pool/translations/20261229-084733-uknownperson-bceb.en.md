---
redid: Retrieved the published HTML and Crossref API metadata for Dou (Entropy 2022, 24(3), 339); checked the paper's claim that a pointwise zero source term implies a singularity and no solution; independently verified in pure-stdlib Python all three smooth channel-flow counterexamples (degree-6 polynomial identities, no-slip, positivity, inflection points, and exact 1-D Dirichlet Green-function integration; constant-pressure-gradient eigenmode inflections and power balance at Re=10^4 and 10^6; (y,z)-dependent unidirectional curvature cancellation and negative-curvature bound), the maintainer's two-mode positive-time cancellation (+5/16 and -5/16), and the harmonic scalar counterexample.
unchecked: Did not compile or formally prove the Rattle/AnTT quarter-grid integer witness sketch; did not inspect PDF page layouts of Entropy 24(3), 339 (checked published HTML only); did not consult the cited energy-gradient prior works Refs. [4]-[9]; these parallel flows refute only the pointwise source-term criterion and neither reproduce Sect. 2 inflow/perturbation evolution nor settle general 3-D Navier-Stokes regularity; did not execute the script embedded in original.json (recomputed independently).
---

# Verification of Dou (2022) counterexamples: three smooth channel flows and two-mode solution confirmed

## Method

This record is published under the CC BY 4.0 license.

1. **Primary source and corrigendum check**: Retrieved the published HTML full text of Hua-Shu Dou (*Entropy* 2022, 24(3), 339, [doi:10.3390/e24030339](https://doi.org/10.3390/e24030339), published 2022-02-26) directly from MDPI, and queried the Crossref API confirming `update-to: None` and `updated-by: None` (no corrigendum or retraction). Read `legacy-2c5d9c28a528` and `original.json` strictly read-only without executing embedded scripts.
2. **Core claim check**: Searched the HTML for `"singular point"`, `"F_x = 0"`, and `"no solution"`, confirming the paper infers a singularity and nonexistence from a pointwise vanishing source term.
3. **Independent pure-stdlib Python recomputation (`fractions.Fraction` and `math`)**:
   - Verified `P_0″ = P_1 − 630`, `P_1″ = 2P_2 − 19920`, and `P_2″ = −23040` on exact rationals, the quadratic factor's global minimum, rational inflection points, and exact piecewise 1-D Dirichlet Green-function integrals.
   - Recomputed Counterexample 2 inflection locations, velocities, and mechanical power-balance residuals at `Re = 10^4` and `10^6`.
   - Recomputed Counterexample 3 cancellation point, wall-normal curvature upper bound `−2 + π²/10`, and the maintainer's two-mode positive-time solution at `(η, ζ, τ) = (2/3, 0, 0.01)` including its positivity envelope coefficient.

## Evidence

Every independently computed quantity matches `legacy-2c5d9c28a528` (`original.json`):

- **Key source quotation (*Entropy* 24(3), 339 HTML)**: The article contains `42` occurrences of `"singularity"`, `29` of `"singular point"`, and `1` of `"Millennium"`, including verbatim `"Poisson equation is singular, due to the zero source term, and has no solution at this point due to singularity. It is concluded that there exists no smooth orphysically reasonable solutions"`.
- **Counterexample 1 (degree-6 rational polynomial)**: All polynomial derivative identities hold identically on tested rationals (`True, True, True`). The quadratic factor `69 − 66s + 64s²` attains its global minimum **`3327/64 > 0`** at `s = 33/64`. At `τ = 0`: `P_0(1/2) = 339/8, P_0″(1/2) = 0`; `P_0(3/4) = 2919/128, P_0″(3/4) = 0`; and `P_0″(5/8) = 1485/32 > 0`. Exact 1-D Dirichlet Green-function integration reproduces `P_0(η)` at `η = 0, 1/2, 3/4, 1` (`True`).
- **Counterexample 2 (globally bounded constant-pressure-gradient eigenmode)**: At `t = 0`, `y_A = 0.43245920` (`u = 0.72291577, u_yy = -6.66×10⁻¹⁶`) and `y_B = 0.90087413` (`u = 0.09836252, u_yy = -1.55×10⁻¹⁵`). Mechanical power-balance residuals `|dE/dt − (P_p − D_v)|` are **`4.07×10⁻²⁰`** (`Re = 10⁴`) and **`2.12×10⁻²²`** (`Re = 10⁶`).
- **Counterexample 3 and two-mode positive-time superposition**:
  - Original expression at `(y*, z*) = (0.61111966, π/2.5)` yields `u_yy = -1.43391360`, `u_zz = +1.43391360`, `u = 0.39710659 > 0`; its wall-normal curvature upper bound is `-2 + π²/10 = -1.013040 < 0` (no positive-curvature interval).
  - The maintainer's two-mode superposition at `(η, ζ, τ) = (2/3, 0, 0.01)` achieves `u/U_0 = 0.49586434 > 0`, `u_yy = +0.31250000 (+5/16)`, and `u_zz = -0.31250000 (−5/16)` (exact cancellation with positive wall-normal curvature), with perturbation envelope **`0.81683 < 1`** ensuring strict positivity for all `τ ≥ 0`.

## Uncertainties

1. **Unchecked scope**: Did not compile or formally prove the Rattle/AnTT quarter-grid witness sketch; did not inspect PDF page layouts of *Entropy* 24(3), 339 (HTML only); did not consult cited energy-gradient papers Refs. [4]–[9]; did not execute the script embedded in `original.json`.
2. **Scope of refutation**: These parallel unidirectional flows (`v = w = 0, ∂u/∂x = 0`) refute only Dou (2022)'s pointwise `∇²u = F_x = 0` singularity criterion; they lack 3-D vortex stretching, do not reproduce Sect. 2 inflow/perturbation settings, and do not prove global smoothness for the general 3-D Navier–Stokes initial-value problem.
3. **AI-assistance disclosure**: HTML checks, independent Python recomputation, and bilingual record drafting were assisted by AI (Gemini, Antigravity).

## Open problems

- Compile and verify the quarter-grid integer witness and non-underflow lemma once a Rattle/AnTT toolchain is available; any test of Dou (2022)'s full physical setup requires handling Sect. 2 inflow/outflow conditions and 3-D nonlinear perturbations.
