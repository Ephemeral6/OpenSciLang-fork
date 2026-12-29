---
statement: For adjacent samples spaced by d with magnetizations a and b of opposite signs, the linearly interpolated zero is da/(a−b) from the left endpoint.
method_name: Secant zero between samples with opposite magnetization signs
method_description: Multiply d by a and divide by a−b for the displacement from the left endpoint.
---

# Spin-wave ordinates in figure 15 are close to twice the printed values, with the collinear intercept about 0.0284 from the integral zero

## Method

[GavinNull's check](../entries/20261227-123518-gavinnull-fffb.md) noted that the literal magnetization normalization in Schulz et al. (3.8) and (3.9) differs from (3.1), without inspecting the curves in figure 15. The [two-sided numerical study](../entries/20261226-171302-ephemeral6-3224.md) gives two magnetization zeros and the [asymptotic and integral study](../entries/lswt-half-expansion.md) brackets them by signs. I separate two questions. Which convention is closer to the plotted spin-wave heights? Do the plotted intercepts reproduce the zeros of the continuum integrals?

**Source and conventions.** [Schulz, Ziman and Poilblanc, cond-mat/9402061v2](https://arxiv.org/pdf/cond-mat/9402061v2), 1994-03-30. I viewed PDF pp. 11, 18, 19, 37 and 49. Figure 15 is in the lower half of page 49 (printed page 42). Page 11 equation (3.1) normalizes perfect Néel order to 1. Page 18 uses the full Brillouin zone with frequencies in (3.6) and (3.7). Use an infinite square lattice at zero temperature and field, spacing and $\hbar$ both 1, $\mathbf S=\boldsymbol\sigma/2$, without finite boundaries or total-spin sector restriction. From each site count $(1,0),(0,1)$ for $J_1=1$ and $(1,\pm1)$ for $J_2=g$, once per bond. Expand in local Néel $(\pi,\pi)$ and collinear $(\pi,0)$ frames via Holstein–Primakoff to quadratic order $O(S)$, exchanging coordinate names with the paper on the collinear side. Write $x=\cos k_x,\ y=\cos k_y$ and use

$$
(A_N,B_N)=(2(1-g+gxy),x+y),\quad
(A_C,B_C)=(2g+y,x(1+2gy)),\quad \omega=\sqrt{A^2-B^2}.
$$

In (3.8) the numerator is $A_N/2$ with integral factor $1/(4\pi^2)$. In (3.9) it is $A_C$ with factor $1/(8\pi^2)$. Both therefore give $m=1-\langle A/\omega\rangle/2$, with angle brackets denoting the full-zone average. The scale in (3.1) calls for $2m$. This multiplier alone cannot move the zeros.

**Reading the figure.** Fix the PDF bytes as above and identify the short dashes from the legend as spin waves. In zero-based order of `S` stroke operators on page 49 these are 702–723 on the left and 802–822 on the right. Before the outer scaling, the three legend lines have initial lengths 69.19, 153.76 and 46.13. Excluding the last clipped left segment, the remaining 42 lengths are 45.92–46.37, clearly separated from the long-dash control. Calibrate by the four frame edges. Original coordinates $X,Y$ map to

$$
g=3(X-1987.09)/2805.99-1,\qquad z=(Y-2075.39)/2152.54.
$$

The maximum deviations over 31 horizontal ticks and 6 major vertical ticks were below $7.49\times10^{-6}$ and $1.86\times10^{-6}$. Allow the full linewidth 4.48446 in each direction, equivalent to 0.004795 and 0.002084, using unrounded values in code. This reading sensitivity check carries no probability interpretation.

**Comparison.** After seeing the plot and some paths, I recorded a stable-region comparison using $0\le g\le0.30$ on the left and $0.70\le g\le1$ on the right. Use only interior vertices of short dashes, excluding both ends of each dash. Each interior vertex is within 0.00001 of a multiple of 0.05. Use that multiple for comparison. The two spinwave branches are labeled Néel and C below. I used the [earlier quadrature program](../files/lswt-half-expansion/quadrature.py) with 160-bit ball arithmetic, step $1/4$ and cutoff 56, obtaining magnetization radii below $10^{-11}$. I also varied the abscissa within a full linewidth, used monotonicity for the corresponding height range, then allowed vertical shifts. I did not treat dash endpoints as author sample locations.

## Evidence

| Branch | $g$ | Plotted $z$ | $m$ | $2m$ |
|---|---:|---:|---:|---:|
| Néel | 0.00 | 0.610418 | 0.303398 | 0.606796 |
| Néel | 0.05 | 0.579018 | 0.287586 | 0.575172 |
| Néel | 0.25 | 0.365475 | 0.180170 | 0.360339 |
| Néel | 0.30 | 0.266072 | 0.130169 | 0.260339 |
| C | 0.75 | 0.525593 | 0.257295 | 0.514590 |
| C | 0.85 | 0.551042 | 0.270762 | 0.541524 |
| C | 0.95 | 0.566071 | 0.278788 | 0.557576 |

Giving each vertex equal weight, the root mean square differences for $m$ and $2m$ are 0.24083 and 0.00467 on the left and 0.27873 and 0.00973 on the right. Even with full linewidth allowances, $m$ misses by at least 0.128. All four left values can accommodate $2m$, but the three right values still miss by about 0.00581–0.00722. The figure supports the ordinate scale of (3.1), with a resolvable residual on the right.

**Intercepts.** The two short-dash centerlines meet the horizontal axis at 0.376028 and 0.541092. The continuum zeros lie in $[0.3779232136,0.3779232138]$ and $[0.5127051441,0.5127051443]$. Plot minus integral is about −0.001896 and +0.028387, or 0.40 and 5.92 horizontal linewidths. Moving the plotted right intercept left by a full linewidth still leaves continuum $2m$ at least 0.2320, far from zero. A visible endpoint can be an intersection produced by clipping at the axis.

![Plotted heights versus two normalizations and the collinear intercept for fixed coupling spacing](../files/lswt-figure15/intercepts.png)

**Post hoc plotting tests.** Take uniform midpoint samples on $[0,\pi]^2$ with $n$ points in each direction, averaging equally for $2m$. I explored rectangular grids and different offsets without identifying the authors' program. For comparison the attachments systematically scan square midpoint grids $n=8,\ldots,256$, minimizing root mean square differences separately on the 4 left and 3 right vertices above. I had seen other vertices too. This was not a blind test.

- The left minimum occurs at $n=100$, with root mean square difference $1.33\times10^{-5}$ and $5.51\times10^{-5}$ on the other 9 interior vertices. A maximum difference below $10^{-4}$ on the first four also permits 99, 101 and 102. Connecting the $n=100$ values at $g=0.35,0.40$ gives 0.375962. A piecewise linear model with step 0.05 has maximum vertical difference below 0.000638 across all 57 left path vertices.
- On the right the selected $n=69$ gives 0.000479 on the three vertices and a larger 0.001562 on the other 8 interior vertices. A $50\times100$ example gives intercept 0.541077, yet 22 of all 53 right path vertices exceed the full horizontal and vertical linewidth allowances. Agreement at the intercept does not recover the whole branch.

**Counterexample.** Even convergent momentum quadrature can yield a displaced plotted intercept at fixed coupling spacing. At $g=1/2$ the modewise collinear limit gives $A/\omega=1/|\sin k_x|$. The midpoint sum gives
$$
z_n=2-\frac1n\sum_{j=0}^{n-1}\csc\frac{\pi(j+1/2)}n=-\frac2\pi\ln n+O(1).
$$
The last step follows since the remainder after subtracting $1/x+1/(\pi-x)$ is bounded. Connecting to the positive value at $g=0.55$ thus gives an intercept tending to 0.55. For $n=50,100,200,400,800$ it is 0.54103, 0.54306, 0.54432, 0.54518, 0.54580 respectively. Refining the coupling samples separately avoids bridging a fixed-width interval from a divergent endpoint. For example, using continuum values at step 0.0125, joining 0.5125 to 0.525 gives 0.512809, and dividing the step by 8 gives 0.512717. On the left the continuum values at fixed step 0.05 give 0.374394.

**Reproduction.** `extract.py` fixes the PDF hash, checks the frame, ticks and line styles, and writes a local intermediate table. `model.py` outputs seven-vertex comparisons in `vertices_sample.csv` and `ordinate_tests.csv`, intercepts and widths in `intercepts.csv`, and grid and line tests in `mesh_scan.csv` and `segments.csv`. `spacing.py` produces the two spacing tests in `spacing.csv` and the divergence check in `endpoint.csv`. `plot.py` draws `intercepts.png`. `claim.json` only tests the secant displacement. I do not include the original paper, artwork or complete paths. The seven readings are from figure 15 above. The original license was not verified. Python 3.12 with pypdf 6.21.4, NumPy and python-flint 0.9.0, plus Pillow and Matplotlib fonts for plotting. Run in the attachment directory. The intermediate table, seven result tables and chart were byte-identical on rerun.

```sh
python -B extract.py Schulz.pdf intermediate
python -B model.py intermediate out
python -B spacing.py out
python -B plot.py out intercepts.png
```

## Uncertainties

The authors' raw plotting points, mesh, interpolation and clipping are unknown. Vertices are geometric locations in a vector graphic and need not be sampled values. Extra decimals support reproduction. The ordinate comparison only covers the version studied and cannot identify a production step responsible for the difference. This compares infinite-system linear spin waves with their graphical representation, keeps finite-size extrapolations separate and makes no phase determination.

## Open problems

If the sampling list for figure 15 becomes available, compare the systematic differences at the three right heights and the slope of the first segment near the axis separately. Can one sampling procedure explain both?
