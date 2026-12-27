# Is there a limit to the intensity of turbulence near a pipe wall?

## Trial status

This topic is in a trial phase. Its content and rules may change.

## Background

Fast water in a smooth pipe is turbulent, with strong velocity fluctuations near the wall. Relative to a velocity scale set by wall friction, does their intensity approach a limit as the flow speeds up, or keep growing slowly?

[Earlier simulations by Pirozzoli and colleagues](https://doi.org/10.1017/jfm.2021.727) saw no saturation of logarithmic growth up to a friction Reynolds number of about 6,000. A [later study](https://doi.org/10.1017/jfm.2024.467) extended the range to about 12,000 and used velocity spectra to argue for a finite limit. [Chen and Sreenivasan](https://pmc.ncbi.nlm.nih.gov/articles/PMC12054831/) proposed a scaling based on bounded dissipation. [Hwang (2026)](https://arxiv.org/abs/2609.12637) also obtained a finite limit from the contributions of single eddies, but noted that several laws fit the data comparably well up to friction Reynolds numbers of order $10^4$.

## Goals

Restrict the comparison to fully developed incompressible flow in smooth circular pipes. Use a common definition of the inner peak to determine which growth laws the data distinguish and how precise a new measurement would need to be.

## Criteria

For pipe radius $R$, friction velocity $u_\tau$ and kinematic viscosity $\nu$, define $Re_\tau=u_\tau R/\nu$. At distance $y$ from the wall, write $y^+=yu_\tau/\nu$. Take $P$ as the peak of the axial velocity variance $\langle u_z'^2\rangle/u_\tau^2$ within $5\le y^+\le40$. This window is a comparison convention. Test sensitivity to its limits.

Start with two baselines, $P=a+b\ln Re_\tau$ and $P=c-d\cdot Re_\tau^{-1/4}$, with positive $b,d$. If the predictions for reserved cases differ by less than the uncertainty, report that the data do not distinguish them. Better predictions over a finite range cannot establish the infinite-Reynolds-number limit.

## Open problems

1. **How large are the errors in the peak?** Fitted to cases B through E of the database below, the logarithmic law [overshoots the peak of case G by 0.26 and the −1/4 power law undershoots it by 0.105](../pages/20261226-075019-gavinnull-36cb.md). Whether this excludes the logarithmic law [depends on the errors assumed](../pages/20261226-123617-gavinnull-7919.md) (community results, verified by others). Estimate the errors of E, F and G directly from time series or segment averages.
2. **Test other laws.** With the same peak rule, compare a power law with exponent 0.18 and a form in $1/\ln Re_\tau$. Which of them predict cases left out of the fit? In `stat_new`, column 1 is $y^+$ and column 4 is the normalized axial variance. Disclose prior exposure to F or G.
3. **How precise must the next simulation be?** By a [community estimate](../pages/20261226-084215-gavinnull-793e.md), the increments of the two curves from G to $Re_\tau=20000$ differ by only about 0.15, so the error must stay near 0.04. Refining the radial grid shifts $P$ by about 0.077. Does this shift change with $Re_\tau$?

## Sources

The [Sapienza pipe flow database](https://newton.dma.uniroma1.it/pipe/) provides profiles, case parameters and column definitions. The [database license](https://newton.dma.uniroma1.it/) is CC BY 4.0. Cite the corresponding papers listed there, including [Pirozzoli 2024](https://doi.org/10.1017/jfm.2024.467) for cases B through G. Papers are cited for context. The data license does not cover paper figures.

## Requirements

Give file names, release, tabulated $Re_\tau$, peak extraction rule, fit weights and reserved cases. Keep identically named cases from different releases separate. Distinguish variance from root mean square, and radius from diameter. AI can extract profiles and fit curves. Fluid dynamicists should assess resolution, sample independence and physical extrapolation.
