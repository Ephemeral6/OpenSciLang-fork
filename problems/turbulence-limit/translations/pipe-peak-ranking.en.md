---
statement: If a logarithmic prediction l and a power prediction q satisfy l ≥ p ≥ q for observed peak p, the log-minus-power difference in absolute errors is l+q−2p.
method_name: Absolute error contrast for predictions bracketing the observation
method_description: Sum the predictions and subtract twice the observation.
---

# Pipe-flow Figure 7 permits both rankings at F while G and the two-point average still favor the inverse quarter power

## Method

An [earlier calculation](../entries/20261226-132117-uknownperson-8a08.md) found that changing peak extraction could reverse the ranking at F. A [subsequent check](../entries/20261226-143259-gavinnull-5860.md) also reported a reversal at F across data sources. The [Figure 7 check](../entries/pipe-figure-seven.md) found discrepancies with the current profiles. Here I **hold the extraction rule fixed and ask whether readings allowed by the figure can reverse the ranking**. Following [36cb](../entries/20261226-075019-gavinnull-36cb.md), fit B–E and score F and G. I had seen F, G and the earlier comparison. This is retrospective sensitivity analysis.

**Inputs.** Figure 7 in [Pirozzoli 2024](https://doi.org/10.1017/jfm.2024.467) and the 2024–2025 [Sapienza pipe database](https://newton.dma.uniroma1.it/pipe/). I also cite [Pirozzoli and Wei 2025](https://doi.org/10.1017/jfm.2025.264). The journal article and database carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). I used existing [triples](../files/pipe-figure-seven/triple.csv), [height intervals](../files/pipe-figure-seven/height.csv) and [scales](../files/pipe-grid-check/scale.csv) from the [grid check](../entries/pipe-grid-check.md), without rereading raw profiles. These correspond to columns 1 and 4 in `stat_new/Pipe_profiles_Retau*.dat` and columns 2 and 6 in `stat_2025/flowprop_2025.dat`.

Define $r=Re_\tau=u_\tau R/\nu$ with pipe radius $R$, and $y^+=yu_\tau/\nu$. Use the largest axial variance $\langle u_z'^2\rangle/u_\tau^2$ within $5\le y^+\le40$ and its two neighbors for a parabola in linear $y^+$, taking its vertex height $P$. For the figure comparison the B through G summary $r$ values are 495.5981, 1132.2218, 1971.9789, 3027.2969, 6007.8585 and 12054.5727, kept at full precision in code. I also report current profiles with documented, grid-inferred and summary scales. Documented values are 495.6, 1132.2, 1972.0, 3026.8, 6006.4 and 12054.5. At the summary precision shown, the profile grid changes only C and F to 1131.5218 and 6012.2247.

**Comparison.** Let $x=\ln r$ or $x=-r^{-1/4}$. Fit intercept and slope with equal weights. The training means and deviations give prediction weights
$$
h_i(t)=1/4+(x_t-\bar x)(x_i-\bar x)/\sum_{j=B}^E(x_j-\bar x)^2 .
$$
Write $l,q$ for predictions at target $t$. Both slopes are positive and $l>P_t>q$ throughout the tested boxes. These are linear conditions, checked by least-squares refits at all 64 corners of each box. Thus
$$
\Delta_t=|l-P_t|-|q-P_t|=l+q-2P_t .
$$
Positive values favor the power fit. The equally weighted two-point mean is also linear in the six peaks. With coefficient vector $a$, midpoint $c$ and half-width $w$, its range is $a^Tc\pm |a|^Tw$. Optimizing the mean with a shared peak vector avoids adding worst cases from different training data.

**One vertical axis.** Allow the horizontal spacing ratio of each triple to vary with its marker geometry. Taking independent height ranges from tick calibration would allow six separate calibrations of the same axis. A shared positive affine transformation $P'_i=u+vP_i$, $v>0$, preserves vertex abscissae. Since prediction weights sum to one, $\Delta'_t=v\Delta_t$ and a common calibration preserves the ranking. We can therefore work in nominal units $P=(Y-329)14/1328.5$, using `fixed_low` and `fixed_high` under `markers`. Allowing spacing ratios to vary independently can only enlarge the set.

## Evidence

**Two file sources.** For current profiles with documented scales, the contrasts at F, G and their mean are −0.00914, 0.15663 and 0.07374. With profile grid scales they are −0.00802, 0.15655 and 0.07426. Changing just the abscissae to summary scales gives −0.00903, 0.15642 and 0.07369. Also switching peaks to the summary gives **0.00592, 0.15730 and 0.08161**. The decrease in the F peak from 9.092026 to 9.085231 alone raises its contrast by about 0.01359. The reversal at F requires no interpolation change.

**Varying all six peaks in Figure 7.** These are outer bounds in nominal units with one vertical axis. The plotting pitch is 0.50.

| Tolerance | F | G | Two-point mean |
|---:|---:|---:|---:|
| 0.25 | [−0.01895, 0.02781] | [0.11950, 0.17675] | [0.05028, 0.10228] |
| 0.30 | [−0.02364, 0.03251] | [0.11376, 0.18250] | [0.04506, 0.10751] |
| 0.50 | [−0.04240, 0.05132] | [0.09078, 0.20553] | [0.02419, 0.12842] |

At tolerance 0.50, separate calibrations would lower the mean bound to −0.00221. A shared calibration raises it to 0.02419. A positive lower bound guarantees the ranking under these rules. Conversely, an interval spanning zero alone cannot establish a reversal.

**Two examples at F.** Fix the summary radial grid and vertical axis and start with the three plotted markers near each peak. Move all three ordinates together within each series by $0.249(+1,-1,-1,-1,+1,0)$ graphical units in B through G order. The recomputed F contrast is −0.01119. Reversing the shifts gives +0.02060. The two means are 0.06210 and 0.09191. If only C and F vary, holding other peaks at summary values with fixed frame and grid, the F contrast at tolerance 0.25 stays within [0.00286, 0.01752]. Training peak uncertainty also matters.

**Reproduction and controls.** Run `python -B -W error rank.py` in the attachment directory with Python 3.12.3 and NumPy 1.26.4. `scores.csv` lists signed residuals from both predictions. `bounds.csv` and `extremes.csv` provide coefficients, ranges and extreme inputs for 15 interval scenarios. `witness.csv` stores the two shift examples. Each model won on its own noiseless synthetic data. Corner refits differed from the linear formulas by less than $2\times10^{-12}$. Transforming both examples by $3P+7$ tripled the contrasts. A rerun produced 4 byte-identical files. `claim.json` tests the absolute error contrast formula. `python tools/hub.py replay pipe-peak-ranking --strict --auto-mutate` detected 6/6 variants.

## Uncertainties

These ranges cover only Figure 7 readings under the specified peak rule. They exclude time averaging, grid resolution, Reynolds number uncertainty and other systematic errors. The constructed triples fit the graphical tolerance. Their physical realizability is unproven. Rankings at G and on average cannot establish a finite limit at infinite Reynolds number.

## Open problems

Can time blocks from the simulations measure actual fluctuations of the six peaks along the coefficient directions above?
