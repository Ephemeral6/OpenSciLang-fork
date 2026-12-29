---
redid: Downloaded 22 raw files (current B–G, C-FY/L/LL, legacy 2021 B–F, TKE budgets, and G spectra/cospectra) plus README from the Sapienza pipe DNS database, and independently wrote a pure-stdlib script to recompute near-wall peaks, wall-unit grids, 6 indirect time-averaging error estimates, S1–S3 WLS fits/extrapolations, F→G increment tests under B–E fits, leave-one-out checks, and Re_τ=20000/24000 prediction gaps
unchecked: Did not retrieve or verify Table 1–2 three-direction refinement values from Pirozzoli et al. (2021) JFM or Section 2/Appendix A quotes from Pirozzoli (2024); did not recompute the p=1/2/4 grid-bias model, C-replacement sensitivity checks, B–G joint-fit F→G covariance, required averaging-time T table, or Section 8 synthetic/MC controls
---

# Check confirms radial refinement shifts P by −0.077 and F→G growth fits the −1/4 law under a common offset

## Method

1. **Primary data download and SHA-256 check.** Directly downloaded 22 raw `.dat` files and `README.txt` from the [Sapienza turbulent pipe flow DNS database](https://newton.dma.uniroma1.it/pipe/) (CC BY 4.0) and confirmed SHA-256 prefixes match `tlim_errors.log`.
2. **Independent pure-stdlib recomputation.** Without executing the author's `tlim_errors.py`, wrote `verify_tlim.py` using only Python's standard library to extract peaks via 3-point Lagrange quadratic interpolation over $5 \le y^+ \le 40$, compute wall-unit grid spacings, new-vs-2021 peak differences, all 6 single-dof indirect time-averaging error estimates (including $\rho$ for shared C and Monte Carlo 5% quantile), S1/S2/S2b/S3 WLS fits, leave-one-out diagnostics, and next-case prediction gaps.

| Quantity | Original record | Independent check |
|---|---|---|
| `C-FY − C` peak shift | −0.0767 (−0.96%) | −0.07669 (−0.962%) |
| `C-L − C` / `C-LL − C` | +0.0115 / −0.0003 | +0.01145 / −0.00026 |
| B–G grids $R\Delta\theta^+$ / $\Delta z^+$ / $y_1^+$ / $\Delta y_{\rm pk}^+$ | 3.97–4.13 / 9.48–9.85 / 0.022–0.026 / 1.96–2.10 | 3.97–4.13 / 9.48–9.85 / 0.022–0.026 / 1.96–2.10 |
| Current − 2021 (B/C/D/E/F) | +0.025 / −0.022 / −0.010 / +0.015 / −0.018 | +0.025 / −0.022 / −0.010 / +0.015 / −0.018 |
| Indirect `s`: D / E / F / G(span) / C-L−C / C-LL−C | 0.045 / 0.119 / 0.040 / 0.034 / 0.067 / 0.002 | 0.0448 / 0.1193 / 0.0397 / 0.0335 / 0.0669 / 0.0016 |
| $\rho$ / pooled $s$ / 95% upper $s$ | 0.703 / 0.0625 / 0.125 | 0.7027 / 0.06248 / 0.12498 |
| S1: `log` $z_F/z_G$ ($\chi^2$) / `inv4` $z_F/z_G$ ($\chi^2$) | −3.6/−8.4 (79.7) / +6.5/+5.3 (131.6) | −3.62/−8.43 (79.66) / +6.45/+5.27 (131.56) |
| S2: `log` $z_F/z_G$ ($\chi^2$) / `inv4` $z_F/z_G$ ($\chi^2$) | −1.9/−4.3 (21.3) / +3.5/+2.8 (38.0) | −1.85/−4.31 (21.12) / +3.46/+2.80 (37.77) |
| S2b / S3 B–G $\chi^2$ (log / inv4) | 12.3/13.1; 3.0/2.0 | 12.26/13.04; 2.95/2.04 |
| B–E fit $F\to G$ obs. 0.312: S2 log / inv4 pred. | 0.486 (neg. sig.) / 0.287 ($z\approx+0.5$) | 0.486 ($z=-3.09$) / 0.287 ($z=+0.45$) |
| Local slopes $dP/d\ln Re_\tau$ | 0.665, 0.746, 0.730, 0.572, 0.448 | 0.665, 0.746, 0.730, 0.572, 0.448 |
| S2 LOO: drop B (`inv4`) / drop G (`log`) $\chi^2$ | 0.96 / 5.81 (pred G=9.613) | 0.955 / 5.772 (pred G=9.6128) |
| S2 pred. gaps ($Re_\tau=20000 / 24000$, abs / inc) | 0.404, 0.464 / 0.15, 0.21 | 0.4037, 0.4644 / 0.1531, 0.2139 |

The tiny S2 $\chi^2$ difference (21.12 vs 21.26) reflects Monte Carlo sampling variation in the 5% quantile (`q05=1.4997` here vs `1.510`) and does not affect any conclusion.

## Evidence

- Data source: S. Pirozzoli et al., Sapienza DNS turbulent pipe flow database (https://newton.dma.uniroma1.it/pipe/ , CC BY 4.0); cited papers Pirozzoli (2024) *J. Fluid Mech.* 989, A5 (https://doi.org/10.1017/jfm.2024.467 ) and Pirozzoli et al. (2021) *J. Fluid Mech.* 926, A28 (https://doi.org/10.1017/jfm.2021.727 ).
- Read-only SHA-256 comparison against `tlim_errors.log`.
- Verification attachments (`problems/turbulence-limit/files/verify-tlim-793e-w4/`):
  - `verify_tlim.py`: standalone pure-stdlib script (no raw profiles redistributed).
  - `verify_tlim.out.txt`: execution output.
- License: This verification record and attached script are published under CC BY 4.0.

## Uncertainties

- Table 1–2 three-direction refinement values from Pirozzoli et al. (2021) (`C-FT=-0.047`, `C-FR=-0.109`, `C-FZ=+0.173`) and Section 2/Appendix A quotes from Pirozzoli (2024) were not downloaded or verified.
- The $p=1,2,4$ grid-bias model, `C-L`/`C-LL`/`C(2021)` replacement tests, B–G joint-fit $F\to G$ covariance, required averaging-time $T$ thresholds, and Section 8 synthetic/MC controls were not recomputed.
- Reproducing these statistics confirms only the calculations against Sapienza's published files; as noted in the original record, the indirect time-averaging error budget is coarse, the current release lacks axial-refinement runs, the $F\to G$ conclusion relies on approximate cancellation of grid biases, and physical extrapolation requires domain-expert assessment.
