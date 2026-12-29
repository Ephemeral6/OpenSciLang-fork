---
statement: On a log-radius interval of length l with endpoint axial fluctuation RMS bounds a and b, reaching p at least as large as both endpoint bounds requires remaining dimensionless gradient budget at least 8(p−a)(p−b)/l.
method_name: Minimum remainder required for a target RMS peak
method_description: Multiply the two excesses of the target over the endpoint bounds, multiply by 8, and divide by the positive log-radius length.
---

# Stationary energy balance bounds continuous pipe peaks, with mean flow and spectra using at least 73% of the gradient budget in five cases

## Method

The [smooth extension study](../entries/pipe-smooth-extension.md) provided a counterexample. Even with incompressibility, no slip, unchanged flux and fixed additional energy, variance between samples can grow arbitrarily. Here I impose stationary energy balance. The point is to reserve the minimum gradient cost already required by measured endpoints before bounding growth between them. These conditions are necessary only.

I knew the earlier samples and interpolated peaks. I specified the energy relation, derivative allocation between spectra, controls and criterion locally before computing costs. A minimum above budget would contradict the assumptions. No public preregistration. The specific envelope, rounding treatment and stronger cost for narrow peaks were derived later.

**Sources and assumptions.** [Yao and Hussain, Zenodo 22769112](https://doi.org/10.5281/zenodo.22769112), 2026-09-15, CC BY 4.0. Following the [authors' catalogue](https://openturbulence.github.io/incompressible-pipe-flow.html) and [Yao et al., JFM 956 A18, section 2 and Table 1](https://doi.org/10.1017/jfm.2022.1013), assume incompressible flow, axial periodicity, a smooth stationary wall and fixed mass flux. The paper adjusts the pressure gradient in time. Archive and catalogue wording differs on compressibility. The conditions used here are explicit.

- Divide lengths by radius $R$ and velocities by friction velocity $u_\tau$. Use $Re_\tau=u_\tau R/\nu$ and diameter-based $Re_b=2RU_b/\nu$. Assume a common stationary average with no net kinetic energy change, constant flux and mean pressure gradient balancing wall stress. Dot the momentum equation with velocity and average over volume and time. Periodicity and the wall remove boundary terms. Power input per unit mass is $2u_\tau^2U_b/R$, equal to viscous dissipation. This gives dimensionless total
$$
\mathcal D=\int_0^1 2r\,\langle|\nabla u|^2\rangle\,dr=2Re_\tau U_b/u_\tau=Re_b.
$$
The gradient is the Cartesian gradient of full velocity. Brackets average over angle, axial position and time.
- For `Retau_*.zip` with stars `180, 550, 1K, 2K, 5K`, use axial mean column 6 in `PIPE_Re*_MEAN.dat`, $y^+$ column 3 in `PIPE_Re*_RMS.dat` and `R, kt, kz, Err, Ett, Ezz` for both directions in `Pipe_Re*_energy_spectra.h5`. Align in reverse radial order, treating binary64 values as fixed in the primary analysis with wall velocity set to zero. Reserve cost over all positive-radius intervals. Omitting the innermost unsampled interval to the axis only weakens the bound.
- Retain the [spectral conversion assumption](../entries/pipe-spectrum-mean.md). Angular and axial bins by absolute wavenumber give variance contributions after division by the file's `u_tau` squared, with an extra factor $2n/[\pi^2(n-1)]$ in the axial direction, $n$ denoting `Nz`. Reserve cost using only nonzero modes. Grid variance caps come from `upper_hi_exact` in the [joint spectrum table](../files/pipe-joint-spectra/intervals.csv), conditional on the [earlier zero-mode model](../entries/pipe-joint-spectra.md).

**Minimum cost on an interval.** Write $x=\log r$ with interval length $\ell$. A mean difference $\Delta U$ costs at least $2(\Delta U)^2/\ell$. Decompose fluctuations once by angular and once by axial Fourier modes. In log coordinates radial derivative energy is $2\int\|f'\|^2 dx$, the angular term has no radius factor and the axial term has factor $r^2$. Charge each radial derivative only once. Per interval and component give fraction $\alpha$ to the angular spectrum and $1-\alpha$ to the axial spectrum. Write $v$ for the relevant fraction.

- For azimuthal order $m$, take $q=m$ for axial velocity. For radial and angular velocities use $q=|m-1|$. The cylindrical basis rotates and the angular derivative matrix for the transverse components has singular values $|m-1|,m+1$. First bound their sum this way, then account for each component.
- For axial mode $j$ take $q=r_- j/5$, where $r_-$ is the smaller interval radius and the period is $10\pi$. Each bin can include other wavenumbers, phases and time, with squared norm equal to its power.

For endpoint norms $a,b$, write $t=q\ell/(2\sqrt v)$. Then

$$
2\int_0^\ell(v\|f'\|^2+q^2\|f\|^2)dx
\ge\frac{2v}{\ell}[(a+b)^2 t\tanh t+(a-b)^2 t\coth t].
$$

At $t=0$ use the two factors 0 and 1. With exact endpoint vectors fixed, let $h$ solve $v h''=q^2h$ with those endpoints. Integration by parts eliminates the energy cross term between $h$ and $f-h$. Substitution of the hyperbolic sine interpolant gives a negative coefficient on the endpoint inner product, so its upper bound $ab$ gives the inequality. Opposite phase generally costs more.

Try $\alpha=1/8,1/4,1/2,3/4,7/8$, selecting by ordinary floating estimates, then checking the selected split conservatively. Also try radial derivative bounds alone, one binning direction at a time with $v=1,q=0$. Take the maximum of the three estimates without summing them.

**From remainder to continuous peak.** Subtract the summed lower costs of the mean and all modes from $\mathcal D$ and call the remainder $B$. For axial fluctuations on an interval, regard the two binnings as copies scaled by $\sqrt v$. Their joint norm is still the original RMS. Include uncharged zero bins in the copies with $q=0$ and reserve no endpoint cost for them. By the orthogonal decomposition above, the total radial derivative cost of the residuals across copies is at most $B$. A purely radial choice uses just the corresponding single copy.

Now let $a,b$ bound the total axial fluctuation RMS at the endpoints. At relative position $s\in[0,1]$, hyperbolic sine interpolation coefficients are bounded by linear interpolation coefficients. Thus the norm of $h$ across copies is at most $(1-s)a+sb$. Applying Cauchy from each endpoint to the zero-endpoint residual gives

$$
\sqrt{V(s)}\le(1-s)a+sb+\sqrt{B\ell\,s(1-s)/2}.
$$

Maximizing over $s$ gives the continuous variance bound

$$
V_{\max}\le\left(\frac{a+b+\sqrt{(a-b)^2+B\ell/2}}{2}\right)^2 .
$$

The same budget cannot be spent repeatedly. For each hypothesized peak use its own interval, then maximize over interval bounds. An independent added perturbation vanishing at sampled rings can by itself contribute at most $B\ell/8$.

## Evidence

**Results.** This covers the 200 within-case intervals connecting 205 grid points in $5\le y^+\le40$, excluding the slivers between the end samples and the specified window boundaries. Take the maximum of interval envelopes, with no interpolation fit, weights or held-out cases. The table rounds reserved costs down and variance caps up at the displayed precision. The result is variance, not RMS.

| $Re_\tau$ | $Re_b$ | Mean cost | Fluctuation cost | Minimum share | No reservation | Mean alone | Full reservation |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 181 | 5300 | 3409.86 | 993.35 | 83.07% | 20.267264 | 14.103440 | 11.689794 |
| 549 | 19000 | 10007.96 | 4797.05 | 77.92% | 24.936572 | 18.214578 | 14.267682 |
| 998 | 37700 | 18131.92 | 10692.83 | 76.45% | 25.581630 | 19.403982 | 15.022527 |
| 2001 | 83000 | 36361.98 | 26039.40 | 75.18% | 24.046669 | 19.240149 | 15.079683 |
| 5197 | 240000 | 94188.07 | 81844.44 | 73.34% | 24.963729 | 20.597784 | 16.109698 |

All lower costs fall below budget. This does not establish existence of a compatible steady state. The loosest Y998 envelope occurs from $y^+=16.9792$ to 18.0010. Reserving just the mean and radial derivative costs gives 18.564097. Using the full mean profile but reserving spectral costs only on the 33 intervals in the window gives 18.210334. Allowing each mean value to vary by 0.0005 with the primary spectral assumptions gives 15.076320. In the gap near the `RMS` column 6 profile peak an independent zero-endpoint perturbation can contribute at most 1.088630 variance.

![Energy budgets and continuous variance bounds in five pipes](../files/pipe-energy-envelope/budget.png)

**What do the previous narrow peaks cost?** Reuse the earlier $s=r^2$, centre $s_0$, localization parameter $L\ge10D$ and fixed cross-sectional mean square $E=10^{-6}$. Centre variance added is $V_0>EL/2$. By the polynomial product bound, at distances $1/L$ on either side the RMS is at most $\exp(D/L-1)<1/2$ times its centre value. Radial cost of that mode is $4\int s\|\partial_s f\|^2ds$. Cauchy on each side gives

$$
4\int s\|\partial_s f\|^2ds
\ge 8(s_0-1/L)L V_0/4 > E L^2(s_0-1/L).
$$

For the previous five examples at $L=100\lceil D\rceil$, just that perturbation costs more than 13703, 60894, 250300, 2174980 and 19181154 respectively. Each exceeds its entire budget. These independent perturbations are excluded even without reserving mean or spectral cost. This uses the particular peak widths. Wider perturbations of equal height are not excluded by this check.

**Numerical error control.** Set $z=t^2$. To avoid claiming a lower bound from numerical hyperbolic functions directly, take

$$
J_i=\int_{-1}^1(1-u^2)^i e^{tu}du,\qquad
y_i=2iJ_{i-1}/J_i.
$$

Integration by parts gives $y_i=2i+1+z/y_{i+1}$ and $t\coth t=1+z/y_1$. Truncate at index 5 or 6 with $2i+1$. A positive tail and order reversal under reciprocation give upper and lower bounds respectively. The former also lower bounds $t\tanh t=z/(t\coth t)$ through the reciprocal. Also use $t\coth t\ge t$ and $t\tanh t\ge z/\sqrt{1+z}$, the latter from $\sinh t\ge t$. Both original functions increase on the nonnegative axis so one can evaluate at a lower bound for $z$.

Bound the log length by the inverse hyperbolic tangent series in $\eta=(r_+-r_-)/(r_++r_-)$ through fifth order, with positive remainder at most $2\eta^7/[7(1-\eta^2)]$. Use $\pi<3.141593$ for spectral conversion. Assume correctly rounded IEEE 754 double arithmetic, square root and rational to float conversion. Step outwards with `nextafter` and round nonnegative costs down to integer multiples of $2^{-34}$ before summing. Enclose final lengths, endpoints and upper limits from above using rational arithmetic and integer square roots. No cross-hardware formal verification.

**Reproduction.** Run in the [attachment directory](../files/pipe-energy-envelope/cost.py). I used Python 3.12.3, NumPy 2.5.5, h5py 3.14.0 and mpmath 1.3.0, with Pillow and Matplotlib fonts for plotting.

- `enclosure.py` implements rounding and bounds. `cost.py` reads raw archives and writes `costs.csv` (including SHA-256), `shells.csv` (splits and integer costs per interval) and `gaps.csv` (six reservation rules). Divide integer cost fields by $2^{34}$.
- `audit.py` uses 65 decimal digits to check 840 sampled single-mode costs. All are at least the computed lower bounds. Further checks cover aligned and opposite endpoints, nonminimal curves, laminar flow, equality for a triangular residual and 210 hyperbolic arguments. It writes `sample.csv`, `controls.csv` and `summary.csv` including the earlier narrow peak checks. `claim.json` tests only the required budget for a target RMS. `plot.py` generates `budget.png`.

```sh
python -B ../pipe-spectrum-mean/fetch_y.py raw
python -B cost.py raw ../pipe-joint-spectra out
python -B audit.py raw ../pipe-smooth-extension out
python -B plot.py out budget.png
```

## Uncertainties

These bounds are much wider than grid versus three-point differences and cannot distinguish growth laws. I did not confirm identical averaging intervals, a discrete energy identity, physical normalization of the spectra or independent sampling. Resolution and physical extrapolation remain open. The earlier citation chain's disagreement on synthetic peak rounding in the Rome database plays no role in this derivation.

## Open problems

Could local energy balances or cross-spectra between radii restrict concentration of the remaining budget in a single gap and tighten the continuous peak bound?
