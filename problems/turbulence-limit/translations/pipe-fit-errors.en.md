---
statement: For a positive fitted coefficient b and a nonnegative absolute standard error s on the same scale, the relative standard error in percent is 100s/b.
method_name: Relative standard error of a fitted coefficient in percent
method_description: Divide the absolute standard error by the positive coefficient, then multiply by 100.
---

# One percentage in pipe-flow Table 2 conflicts with the coefficient and standard error, and Figure 6 supports retaining the absolute error

## Method

**Which entry needs checking?** Table 2 of [Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) gives $B=31.2\pm0.729$ and 1.51% at $y^+=200$. If parentheses indicate relative standard errors, the printed central values give **2.33654%**. I first test rounding, then use the markers and curves in Figure 6 to distinguish which of the coefficient, absolute error and percentage deserves further review. This concerns fits at fixed wall distances in (5.5). The response is distinct from the individual case peaks. I follow the [earlier graphical approach](../entries/pipe-figure-seven.md). All cases including F and G were known. There was no held-out prediction.

**Sources.** I inspected Table 2 on page 11 of the [journal article](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/on-the-streamwise-velocity-variance-in-the-nearwall-region-of-turbulent-flows/B5209102E46BBE361BC39A678D5431C5) and [preprint v1](https://arxiv.org/abs/2407.14104v1) and found the stated numbers in both. Figure 6 appears on pages 11 and 10 respectively. I extracted numerical geometry only from the preprint. The journal paper and [Sapienza pipe DNS data](https://newton.dma.uniroma1.it/pipe/) carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). I also cite [Pirozzoli and Wei 2025](https://doi.org/10.1017/jfm.2025.264). The attachments include my programs, tabulated numbers, derived results and original plot.

**First, direct arithmetic.** Expand each displayed number by half a unit of its last place in both directions, keeping closed intervals. Repeat with a full unit. For a positive coefficient $b$ and absolute standard error $s$, the implied percentage lies in $[100s_-/b_+,100s_+/b_-]$. Intersect this with the printed percentage interval using rational arithmetic. Any overlap preserves that explanation. As controls, $4.00\pm0.050$ is compatible with 1.25% and incompatible with 1.00%.

**Second, constrain errors using markers.** Define $Re_\tau=u_\tau R/\nu$ with pipe radius $R$, $y^+=yu_\tau/\nu$ and $x=Re_\tau^{-0.18}$. The dimensionless axial variance follows $V=\langle u_z'^2\rangle/u_\tau^2=A-Bx$ plus a fit residual. For B through G, Table 1 gives $Re_\tau$ of 495.6, 1132.2, 1972.0, 3026.8, 6006.4 and 12054.5. I also tried the [summary and profile scales](../files/pipe-grid-check/scale.csv) from the [grid check](../entries/pipe-grid-check.md). These are candidate design points. I did not infer precise Reynolds numbers from marker abscissae.

Let $D=[1,-x]$, $H=I-D(D^TD)^{-1}D^T$ and $S=\sum_i(x_i-\bar x)^2$. With fixed exponent, equal-weight least squares and the independent homoscedastic error formula, fitting 2 parameters to 6 points gives
$$
s_B=\frac{\|HV\|_2}{2\sqrt S},\quad s_A=m s_B,\quad m=\sqrt{\overline{x^2}},\quad \rho_{AB}=\bar x/m .
$$
This conditional result follows from $(D^TD)^{-1}$ and 4 residual degrees of freedom.

Read the same vertex on each repeated symbol in `/Im37` and `/Im38` in case order. The 36 ordinates match across panels. The vertical scale is $Y=329+1328.5V/12$. Constant offsets within a series cancel from slopes and residuals. With grid pitch 0.5 I allowed 0.26 graphical units per point including a last-digit allowance. In variance units let $z$ denote the readings and $w$ their tolerance. The convex function $\|H(z+d)\|_2$ reaches its maximum over $|d_i|\le w$ at one of 64 vertices. For the minimum, bounded least squares supplies a candidate residual. Its unit direction $u$ gives a lower bound $u^THz-w\|H^Tu\|_1$, with zero as another lower bound.

**Third, constrain coefficients using curves.** Infer plotting indices from horizontal positions $402.5+2214.5j/99$. Use $Re_\tau=250(400)^{j/99}$ and $x=0.126+0.244j/99$ in the two panels respectively, checking against ticks. Keep the available on-grid points and drop 2 bottom-clipped endpoints at $y^+=400$. Require $|A-Bx_j-V_j|\le0.25(12/1328.5)$ for every point. Eliminate A for a range of B, then use linear programming to combine both panels, printed intervals and standard-error identities. Fix one feasible parameter set and interpolate between residuals satisfying the normal equations to reach the specified norm. For $y^+=200$ I subtract 20.477 from the diamond vertex and snap to the nearest half-grid position to test absolute heights too. For other rows I test only relative marker heights.

## Evidence

**Table alone.** Of 12 percentages, 11 admit overlap. The only exception is B at $y^+=200$. At half a last-place unit the calculated interval is $[1457/625,1459/623]$%, approximately [2.33120, 2.34189]%, disjoint from [1.505, 1.515]%. Even at a full unit, [2.32588, 2.34727]% remains disjoint from [1.50, 1.52]%. Retaining the percentage and B requires $s_B$ within [0.4688075, 0.4734375] under half-unit rounding. Retaining the percentage and absolute error requires B in [48.08581, 48.47176].

| $y^+$ | Printed B | Printed $s_B$ | Printed percent | Approximate $s_B$ allowed by markers |
|---:|---:|---:|---:|---:|
| 1 | 0.396 | 0.0101 | 2.56 | 0.0000–0.0365 |
| 15 | 14.2 | 0.319 | 2.25 | 0.3123–0.3599 |
| 50 | 20.4 | 0.413 | 2.03 | 0.4055–0.4469 |
| 100 | 25.2 | 0.526 | 2.09 | 0.5063–0.5473 |
| 200 | 31.2 | 0.729 | 1.51 | 0.7020–0.7424 |
| 400 | 37.8 | 1.21 | 3.21 | 1.1989–1.2398 |

**Two graphical checks.** At $y^+=200$ the fitted lines in both panels together give B approximately [31.24111, 31.24190]. All three Reynolds-number designs give marker-based lower bounds on the standard error above 0.7000. Even with a marker tolerance of 3 graphical units, the lower bound for the Table 1 design is about 0.5060. Both results favor checking the percentage first.

Dropping just that entry, a feasible example with Table 1 gives $A=12.25654$, $B=31.24138$, $s_A=0.18462$ and $s_B=0.72867$, with percentages of 1.50629% and **2.33238%** respectively. All 6 ordinates are within 0.194 graphical units of the diamond centers. The example establishes compatibility and cannot recover the original unrounded fit. The printed values alone allow both 2.33% and 2.34%.

**Two weaker discrepancies.** At $y^+=1$ the curves require B at least about 0.396525, just above the printed upper limit 0.3965. A curve tolerance of 0.26 allows the joint constraints. At $y^+=15$, the values 0.0808 and 0.672% require A at least about 12.00743, while the curves allow only about 11.99498. A curve tolerance of 2 permits the full row of constraints. Both depend on graphical assumptions. At the remaining $y^+=50,100,400$, curve, print and relative marker-height constraints can all hold at the original tolerance.

**Propagation.** The Table 1 design gives $m=0.253365$ and $\rho_{AB}=0.982690$. Taking $s_B=0.729$, the fitted mean at $Re_\tau=10^5$ has standard error $s_B\sqrt{\overline{x^2}-2q\bar x+q^2}$ equal to 0.09603, with $q=Re_\tau^{-0.18}$. Omitting covariance gives 0.20625. The fitted increase from G to this point has a standard error of only $s_B|x_G-q|=0.04254$. These measure conditional regression uncertainty and cannot substitute for DNS sampling errors.

![Absolute error constraints and the effect of covariance on the fitted mean](../files/pipe-fit-errors/errors.png)

**Reproduction.** Save the [preprint PDF](https://arxiv.org/pdf/2407.14104v1) and [journal PDF](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B5209102E46BBE361BC39A678D5431C5/S0022112024004671a.pdf/div-class-title-on-the-streamwise-velocity-variance-in-the-near-wall-region-of-turbulent-flows-div.pdf) as `pre.pdf` and `final.pdf`. Run in the attachment directory. `geometry.py` verifies both SHA-256 hashes and reads the preprint graphics with Python 3.12.14, pypdf 6.21.4 and NumPy 2.3.5. The remaining steps used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1 and Matplotlib 3.7.5.

```sh
python arithmetic.py out
python geometry.py pre.pdf final.pdf scratch
python regression.py scratch ../pipe-grid-check out
python controls.py scratch out
python plot.py out errors.png
```

`arithmetic.py` writes `arithmetic.csv`. `regression.py` provides curve bounds in `lines.csv`, marker bounds in `marker_bounds.csv`, joint linear constraints in `feasible.csv`, constructed data in `examples.csv` and propagated errors in `propagation.csv`. `controls.py` creates `sensitivity.csv` and tests a straight line, a perturbed midpoint, a synthetic fit with known standard error 0.75 and translations. Recomputing the 12 constructed cases with centered sums gave a maximum coefficient or standard-error difference below $1.4\times10^{-13}$. `plot.py` generates the plot. A rerun reproduced all 7 tables and the figure byte for byte. `claim.json` tests only the percentage formula. `python tools/hub.py replay pipe-fit-errors --strict --auto-mutate` detected 5/5 variants.

## Uncertainties

The internal contradiction assumes the relative standard error definition. I lack the actual fitting script, weights, unrounded coefficients and independent time blocks. The floating-point graphical calculations depend on the axes, sampling grid, symbol order, fixed exponent and rounding model. The panels depict the same data. This cannot identify the cause of the discrepancy, select a growth law or establish a limiting value.

## Open problems

What standard errors and correlation matrix did the original fit return? How would weighting by block statistics for each case affect uncertainty in the increase?
