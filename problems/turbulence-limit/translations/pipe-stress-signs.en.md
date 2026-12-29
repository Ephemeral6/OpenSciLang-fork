---
statement: For a purely axial mean, the ratio of axial to radial-axial stress production times half the radial variance gives the radial-axial covariance for outward-positive radius.
method_name: Eliminating shear with two stress production terms
method_description: Multiply radial variance by axial stress production and divide by twice radial-axial stress production.
---

# Momentum and production select pipe column 8 with three sign changes, but even two constant scales cannot reproduce Figure 1

## Method

The [snapshot study](../entries/pipe-y998-fields.md) found anomalous `RMS` column 7 in Y998. Exchanging columns 7 and 9 passed covariance tests but was hard to reconcile with public velocities. I ask which quantity actually enters axial momentum balance as Reynolds shear stress. The [spectral difference study](../entries/pipe-spectrum-mean.md) checked the cross-spectrum. This time I select columns without spectra.

I had seen those results, the budget headers and one example. I wrote down checks of momentum, production ratios, directions and possible explanations of column 7 locally before comparing columns. No public preregistration. Paper trace comparisons, tolerances, subdomains and the three-point proof are post hoc.

**Data.** Yao and Hussain's [Zenodo 22769112](https://doi.org/10.5281/zenodo.22769112), 2026-09-15, CC BY 4.0. Match the [authors' catalogue](https://openturbulence.github.io/incompressible-pipe-flow.html) and [Yao et al., JFM 956 A18](https://doi.org/10.1017/jfm.2022.1013), Table 1, assuming incompressible, fully developed, fixed mass flux flow. The archive description is ambiguous on compressibility. $Re_\tau=u_\tau R/\nu$ uses radius, $Re_b=2RU_b/\nu$ diameter.

Use `PIPE_Re*_MEAN.dat` and its `RMS`, `RSTE_uzuz`, `RSTE_uruz`, `RSTE_k`, `RMS_stdev` and `MEAN_stdev` counterparts in `Retau_*.zip`, with stars `180, 550, 1K, 2K, 5K`. Match by row from wall to axis and check nearest radii. Budget and profile radii differ by less than `5e-8`. Do not force matching by displayed $y^+$. Primary range is profile $5\le y^+\le40$. Locate controls at the grid maximum of axial **variance** in `RMS` column 6 in this window without square root or interpolation. Take the shear peak across the full table. No growth law fitting or holdout.

**Three criteria.** Fix outward-positive radial velocity. Write $s=r/R,\ y=R-r$, $D=\partial U_z^+/\partial y^+$ and $T=\langle u'_r u'_z\rangle^+$. Integrating axial momentum in radius gives $D+T=s$. The pressure gradient is axial, so radial transport of axial momentum involves the radial-axial term. For purely axial mean flow, the fluctuation times mean-gradient terms in the stress equations give

$$
P_{zz}=2TD,\qquad P_{rz}=R_{rr}D,\qquad T=R_{rr}P_{zz}/(2P_{rz}).
$$

The last identity needs a nonzero denominator, consistent scales and averaging. Use the radial variance $R_{rr}$ in `RMS` column 4 and production in column 4 of each stress budget. Test three proxy targets.

1. Differentiation shows that `MEAN` column 7, $g$, is close to $-D$. Use $s+g$.
2. Differentiate `MEAN` column 6 against $y^+$ locally on seven unevenly spaced points, use $s-D$ and check with five points.
3. Use the production ratio above, excluding $|P_{rz}|\le10^{-8}$. This removes no primary-window point.

For each proxy compare `RMS` columns 7, 8 and 9 and their negatives, minimizing mean absolute discrepancy with equal row weights. Also examine all rows passing the denominator cutoff and the subset with $y^+\ge5,\ s\ge0.02$. These are correlated diagnostics, not independent replications.

## Evidence

**Column 8 wins all 45 comparisons across five cases, three methods and three domains.** With outward-positive radius the first two cases retain the sign and the last three reverse it. In the primary window all runner-up mean absolute discrepancies exceed 0.524 and all winners are below 0.00062. Errors in the table are maximum absolute discrepancies. The final column is the shear peak in the chosen direction.

| $Re_\tau$ | $Re_b$ | Points | Column | Momentum | Seven-point derivative | Production | Shear peak |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 181 | 5300 | 42 | +8 | 0.0001921 | 0.0002635 | 0.0000817 | 0.718699 |
| 549 | 19000 | 31 | +8 | 0.0007070 | 0.0007083 | 0.0000645 | 0.861388 |
| 998 | 37700 | 34 | −8 | 0.0007459 | 0.0002549 | 0.0007034 | 0.902360 |
| 2001 | 83000 | 46 | −8 | 0.0003500 | 0.0000566 | 0.0010156 | 0.932080 |
| 5197 | 240000 | 52 | −8 | 0.0002594 | 0.0001157 | < `4e-15` | 0.957010 |

- All peaks agree to three decimals with journal Table 3, which explicitly gives the radial-axial component. Seven- and five-point derivatives differ by less than 0.000016. The seven-point derivative differs from $-g$ by less than 0.00066, while comparing with $g$ directly gives a maximum over 1.74 in every case. Axial production differs from twice turbulent kinetic energy production by less than `2e-15` in all five.
- At the Y998 axial variance peak, column 8 is −0.648192. The outward-positive momentum and production estimates are 0.647464 and 0.647895. The Y998 ratios $y^+/(1-r/R)$ are about 997.469 and 998.628 in mean and budget files respectively, though both headers give friction velocity 0.0264811. Y5197 gives 5193.306 in both. These ratios diagnose file coordinates only.
- At 383 off-wall Y998 points column 7 minus column 5 has 221 positive and 162 negative differences ranging from −0.00000690 to +0.00002834. Exact copying and merely omitting subtraction of squared mean angular velocity both fail. Also centring by the radial and angular mean product still leaves maximum discrepancy over 0.000028. I did not locate the code generating column 7. Swapping columns 7 and 9 as previously considered leaves column 8 unchanged, so these checks cannot verify that swap.

**Printed subscript and figure.** [Journal equation (2.1)](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/direct-numerical-simulations-of-turbulent-pipe-flow-up-to-retau-approx-5200/FEC0468DEA81E466517EAE9FE43F6CEA) and its preceding text use $u'_r u'_\theta$. I inspected the [typeset PDF on page 6](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/FEC0468DEA81E466517EAE9FE43F6CEA/S0022112022010138a.pdf/direct_numerical_simulations_of_turbulent_pipe_flow_up_to_retau_approx_5200.pdf#page=6) and [preprint on page 4](https://arxiv.org/pdf/2207.06289#page=4). They agree. The physical component to check is $u'_r u'_z$, with sign also dependent on radial orientation. In Y5197, treating column 7 as the shear term by the file header gives mean absolute error over 0.53 against the figure for either sign. The closest residual is $e=s-D-T=s+g+\mathrm{RMS}_8$.

Extract the vector polyline for the starred black curve of Figure 1 in each edition. The horizontal axis $y/R$ runs from 0 to 1, the vertical from −0.003 to 0.004. Match vertices to the nearest profile rows. All 1024 preprint points map one to one. The 1014 journal points map to distinct rows with 10 missing. Maximum horizontal mismatch is below `7e-6` for both. Vertical differences at shared vertices are below `6.3e-8`. Full vertical stroke width is about 0.00002974 in the journal.

| Y5197 residual | Minimum | Maximum |
|---|---:|---:|
| Preprint curve | −0.00026150 | 0.00177198 |
| Journal curve | −0.00026147 | 0.00177199 |
| Archive reconstruction | −0.00057804 | 0.00136401 |

Both curves and the reconstruction satisfy the paper's absolute bound of 0.002 for this case. Yet only 285 journal vertices fall within one line width of the reconstruction, with maximum absolute error 0.00053113. Five- and seven-point differentiation still give maxima over 0.000531. In contrast, the full-radius Y998 archive residual reaches 0.004322 in absolute value. The paper's Y5197 threshold cannot simply be extrapolated.

![Signs and mean discrepancies in Y5197 bands](../files/pipe-stress-signs/stress.png)

**Even two constant scales are insufficient.** Allow $s-aD-bT$ with arbitrary real $a,b$. Select zero-based rows 0, 151 and 755 from the wall post hoc. Normalize the cross product of the corresponding three-component $D,T$ vectors by its absolute sum, giving $w\approx(0.002583,-0.206266,0.791151)$. Fractions eliminate both columns exactly for parsed values. For the three figure ordinates $z$,

$$
\|s-aD-bT-z\|_\infty \ge |w\cdot(s-z)|.
$$

The journal right-hand side is 0.00041577. Allow horizontal movement of 0.003 from each grid point. Bound each segment by the extrema of included vertices and a bracketing vertex at each end, then subtract the sum of maximum vertical movements weighted by $|w_i|$. After also subtracting 0.000030 for a full line width and an extra 0.000001, the result still exceeds 0.000358. Reversing the residual sign still gives over 0.000258 by the same test. The preprint passes both lower bounds too. Thus neither a common constant scale nor separate constant scales on the two terms can account for the pointwise discrepancies.

**Reproduction.** Run in the [attachment directory](../files/pipe-stress-signs/columns.py) after saving the linked journal and preprint PDFs as `journal.pdf` and `early.pdf` respectively. I used Python 3.12 and NumPy 2.5.5. PDF reading uses pypdf 6.21.4. The plot requires Pillow and Matplotlib fonts.

- `columns.py` checks synthetic shear and polynomial derivatives and writes `sources.csv` (35 file SHA-256 hashes, headers and coordinate scales), `checks.csv` (cases), `scores.csv` (column rankings) and `seventh.csv` (column 7 controls).
- `trace.py` checks SHA-256 hashes of both PDFs before parsing journal page translations and the preprint figure object. I do not upload the paper artwork or full trace coordinates. `compare.py` produces `versions.csv` (edition comparison), `residuals.csv` (match errors), `witness.csv` (three-point bounds) and `bands.csv` (band means). `plot.py` produces `stress.png`. `claim.json` checks only the elimination of shear from the production terms.

```sh
python -B ../pipe-spectrum-mean/fetch_y.py raw
python -B columns.py raw out
python -B trace.py journal.pdf early.pdf scratch
python -B compare.py raw scratch out
python -B plot.py out stress.png
```

## Uncertainties

Headers do not fully explain the changing component direction. Production terms may come from the same statistics as the profiles and need not be independent measurements. The plotting interval, code version, discrete operator and statistical samples may differ from the archive. The standard deviation files only check scale, without significance testing. The figure discrepancy does not imply a simulation violating momentum balance or show contamination of axial variance by any particular column. I make no resolution or high Reynolds number extrapolation judgment.

## Open problems

Could the original mean gradient and signed shear stress underlying Figure 1 localize the discrepancy to a specific term? At which step did the radial direction or output sign change between cases?
