---
redid: Using Dziewonski & Anderson (1981) Table I 1-s equivalent-isotropic PREM polynomials (ocean replaced by upper crust; cross-checked against public PREM_1s.csv within 4.97e-6), wrote an independent single-threaded quadratic radial finite-element solver (without running any author code). Recomputed the M2 background tidal response (g_s/g_*, U(1), V(1), k_2, h_2, U(b)) and thin-layer functional limit L(v_eta); solved the hydrostatic fluid-core equilibrium ODE and cross-checked against split Green's-function integrals (s=2,4,6,8); ran weak-form traction equilibrium checks for both solid initial stresses (stress-1, stress-2) with no-boundary negative controls; and recomputed all six surface-derivative schemes in balance.md §5 at 10 km mesh via direct 3D 24-point Gauss–Legendre angular quadrature.
unchecked: Although the script includes an optional 10 km mpmath.iv interval Schur-condensation routine (--iv), it was not executed under our local low-CPU budget, so full-interval invertibility over [1.225, 1.227], finest-grid (0.15625 km) xi_h enclosure, the 1532.69 ratio, and the sign of (constrained - free) at xi_* were not verified here; did not recompute the 2.5 km mesh or liquid H(div) norms for stress-1/stress-2; did not check balance.md §4 axisymmetric finite-amplitude iteration, radial.py log-radius collocation, conditional.md S40RTS partitions/GNSS stations, or sources.md primary literature (including Al-Attar & Tromp, Lau & Al-Attar).
---

# Verified: Liquid-core equilibrium, both solid stresses, and all six tidal schemes reproduce

## Method
This record independently verifies [tidal-depth](tidal-depth.md), focusing on `balance.md`'s liquid-core hydrostatic equilibrium, two solid initial stresses, and six surface-derivative schemes left unchecked by prior verification. All self-written code and outputs are released under CC BY 4.0.

1. **Reference model and nondimensionalization.** Used Dziewonski & Anderson (1981) Table I 1-s equivalent-isotropic PREM polynomials (Table I footnote equivalent-isotropic velocities in 24.4–220 km; 3 km ocean replaced by upper crust; cross-checked against public `PREM_1s.csv` with max diff $\le 4.97\times 10^{-6}$). Scales: $a_*=6371$ km, $\rho_*=5515$ kg/m³, $G=6.67430\times 10^{-11}$ SI, $M_2$ frequency $1.93227362$ cpd; height measured upward from the CMB, unit fractional $\varepsilon Y_{20}$ density perturbation in $191\text{--}200$ km, incident potential $-r^2Y_{22}$, output channel $(2,2)$.
2. **Independent solver and debugging note.** Wrote the single-threaded script [verify_tidal_depth.py](../files/20261229-070936-uknownperson-becf/verify_tidal_depth.py) using piecewise quadratic elements (5-point Gauss quadrature, independent fluid tangential DOFs at both fluid-solid interfaces) for forward and radial-adjoint solves. While debugging my script's CMB solid-side node index and `G_phi` sign, I read (read-only, never executed) the corresponding formula lines in `slip_test.py`.
3. **Four independent checks.** (1) Background $g_s/g_*$, $U(1)$, $V(1)$, $k_2$, $h_2$, $U(b)$, and thin-layer limit $-\frac{3}{2}Jb\rho_f(b^-)U(b)Q(b)$; (2) DOP853 solution of the hydrostatic fluid-core ODE $Q_s''+2Q_s'/r-s(s+1)Q_s/r^2=3(\rho_f'/g)Q_s$, cross-checked against 24-pt Gauss–Legendre Green's-function integrals split at $r$ ($s=2,4,6,8$); (3) element-wise weak-form traction equilibrium check for `stress-1` ($k=1$) and `stress-2` ($k=2$) at 10 km ($s=2,4,8$) with no-boundary negative controls; (4) direct 24-point Gauss–Legendre 3D angular quadrature (without copying `balance.md` §5's contracted formulas) and piecewise integration by parts for all six schemes at 10 km mesh (using full $Q_{\text{tot}}(r)=Q_m(r)+Q_{\text{ind}}(r)$ for `fluid`/`stress`). Full output is in [output.txt](../files/20261229-070936-uknownperson-becf/output.txt) (~13 s single-threaded).

## Evidence
1. **M2 background response and thin-layer limit match verbatim.**
   - $g_s/g_* = 1.0002858054$, $U(1) = 0.60664672$, $V(1) = 0.08413477$, $k_2 = 0.29970710$, $h_2 = 0.60682010$ — exact match to the README.
   - $U(b) = 0.626689254892921$ (continuous interval enclosure: `0.626689254915079`), thin-layer limit $L_* = -7.223293\times 10^{-5}$ (original: $-7.22329\times 10^{-5}$).
2. **Hydrostatic fluid-core ODE matches split Green integrals.**
   - Max absolute difference: $s=2$: $1.01\times 10^{-13}$; $s=4$: $1.06\times 10^{-13}$; $s=6$: $5.86\times 10^{-14}$; $s=8$: $2.45\times 10^{-12}$.
3. **Weak-form traction equilibrium holds for both solid initial stresses.**
   - Max residual (`stress-1` / `stress-2`): $s=2$: $6.33\times 10^{-15}$; $s=4$: $7.27\times 10^{-15}$; $s=8$: $1.96\times 10^{-13}$. Omitting boundary tractions (negative control) yields $0.538\text{--}0.611$, 12–14 orders of magnitude larger.
4. **All six surface-derivative schemes in `balance.md` §5 reproduce exactly (10 km mesh).**

| Scheme | Our direct 3D angular quadrature $\delta U(1)$ | Original `balance.md` §5 / `slip-results.txt` |
|---|---:|---:|
| Original volume extension | −4.46494847e−04 | −4.46494847e−04 |
| Solid trace | −4.36039065e−04 | −4.36039065e−04 |
| Fluid equilibrium, fixed $\kappa$ | −4.37100443e−04 | −4.37100443e−04 |
| Fluid equilibrium, fixed $V_b$ | −4.37006134e−04 | −4.37006134e−04 |
| Fluid fixed $\kappa$ + stress-1 | −5.64953760e−04 | −5.64953760e−04 |
| Fluid fixed $\kappa$ + stress-2 | −5.72956784e−04 | −5.72956784e−04 |

All six values agree to all 9 displayed significant digits.

## Uncertainties
- Under our local low-CPU budget we did not execute `--iv` (`mpmath.iv` Schur-condensed interval arithmetic), so full-interval invertibility on `[1.225, 1.227]`, fine-grid $\xi_h$ enclosure, and the `1532.69` ratio were not independently certified here.
- All six schemes were evaluated only at 10 km mesh for $\delta U(1)$; the 2.5 km mesh and liquid $H(\mathrm{div})$ norms (`0.00057456`, `0.00021301`, `0.00021183`) were not recomputed here.
- Did not check `balance.md` §4 axisymmetric finite-amplitude iteration, `radial.py` log-radius collocation, `conditional.md` S40RTS partitions/GNSS stations, or primary papers cited in `sources.md`.
- As noted in the original record, `stress-1`, `stress-2`, and hydrostatic fluid equilibrium are illustrative feasible constructions on the fixed reference model, not a unique real-Earth stress state; kernel applicability and geophysical interpretation require domain experts.

## Open problems
- Perform an independent interval-arithmetic certification of invertibility across `[1.225, 1.227]`, the surface-difference sign at $\xi_*$ on the `0.15625 km` mesh, and the `1532.69` norm ratio.
- Independently verify `conditional.md`'s S40RTS regional responses and GNSS station-scatter calculations, plus the cited equations in Al-Attar & Tromp and Lau & Al-Attar.
