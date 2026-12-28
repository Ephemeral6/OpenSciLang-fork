---
statement: At three unevenly spaced abscissae −r, 0 and 1, let the left and right points lie below the middle point by d and e. The interpolating parabola has vertex abscissa (d−er²)/(2(d+er)).
method_name: Normalized vertex location for three unevenly spaced points
method_description: Subtract the right height drop times the squared spacing ratio from the left drop. Divide by twice the sum of the left drop and the right drop times the spacing ratio.
---

# Pipe flow Figures 7 and 11 favor the summary peaks for cases C and F

## Method

**Which data better match the published points?** A [previous check](../entries/pipe-grid-check.md) found different implied radial scales and axial variance peaks in the current profiles and summary for C and F. Here I checked vector data in both editions of the paper. In Fig. 7 **all 1657 comparable ordinates** agree with the profiles for B, D, E and G. In C and F **135/156 and 495/538** ordinates respectively fall outside fixed-calibration rounding. The summary scales explain the abscissae of all six groups. Plotted peak heights and positions jointly admit the summary values too. Agreement here means compatibility after graphical rounding. It does not identify an original file uniquely.

**Sources and scope.** I knew both candidates and the F and G results. This checks files against graphics without new held-out prediction. The caption of Fig. 7 in [Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) identifies the symbols as DNS data used for fitting. I took only the symbols, then checked the traces in Fig. 11(c) at a second resolution. Pages 12 and 18 of the [journal edition](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/on-the-streamwise-velocity-variance-in-the-nearwall-region-of-turbulent-flows/B5209102E46BBE361BC39A678D5431C5) correspond to pages 11 and 16 of [preprint v1](https://arxiv.org/abs/2407.14104v1). The journal article and [Sapienza pipe DNS data](https://newton.dma.uniroma1.it/pipe/) are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The preprint is used only for comparison. I also cite [Pirozzoli and Wei 2025](https://doi.org/10.1017/jfm.2025.264).

Use the 2024–2025 release, with 6 profiles in `stat_new/Pipe_profiles_Retau*.dat`, 3 controls in `stat_2025/Retau1140_*/Pipe_profile_Retau1140_*.dat` and `stat_2025/flowprop_2025.dat`. I checked each against the [previous SHA-256 list](../files/pipe-grid-check/sources.csv). Using pipe radius $R$, define $Re_\tau=u_\tau R/\nu$ and $y^+=yu_\tau/\nu$. Take axial velocity variance $V=\langle u_z'^2\rangle/u_\tau^2$ from profile column 4. Use the maximum in $5\le y^+\le40$ and both neighbors to obtain the three-point quadratic vertex in linear $y^+$ and compare with summary peak height and location in columns 6 and 7. No growth law is fitted.

**Extraction.** I read colored circle centers from `/Im39` on preprint page 11, also averaging the endpoints of four cubic arcs per circle, with maximum difference 0.00075 form units. From the journal version I read marker center translations and aligned the frames. Coordinate differences for all 2357 symbols were below 0.014 units. Both editions carry the same graphic. Preprint coordinates lie on a lattice of step 0.5. I assumed nearest rounding with coordinate error $\epsilon=0.25$ and also tested 0.30 and 0.50.

Initial alignment from the profile end was one row off and failed even in B. After checking visible wall distances I paired from the first center with $y^+\ge1$ in sequence. Each group's final marker corresponds to the innermost cell omitted from the profile. All 2357 abscissae enter the test, with 2351 ordinates having corresponding rows. In G, 87 adjacent pairs have identical rounded abscissae. I kept PDF order.

**Calibration.** Compute each cell center $f_i=y_i/R$ using the [previous grid formula](../files/pipe-grid-check/scale.py) before coordinate rounding. First fix the frame with the last G cell center at the right edge, giving
$$
X=402.5+2214.5\log_{10}(f_i Re_\tau)/\log_{10}(12046.708114),\qquad Y=329+1328.5 V/14 .
$$
Then relax the frame endpoint assumption. Set $\log_{10}(y^+)=uX+v$ with $u>0$. For each point impose
$$
u(X_i-\epsilon)+v\le\log_{10}(f_i)+\log_{10}(Re_\tau)\le u(X_i+\epsilon)+v .
$$
Use the same constraints on 37 horizontal axis ticks with the known log tick value in the middle. Minimize and maximize each group's $\log_{10}(Re_\tau)$ under these linear constraints. Use 8 vertical ticks and separately allow the intercept and slope to vary to minimize the largest absolute discrepancy among points and ticks. No point-density weighting is used.

**Peak height and location.** Ticks and three markers near the peak also allow height bounds alone. Shift and scale the physical abscissae to $-r,0,1$. Use the log axis slope range and marker spacing errors to bound the left to right spacing ratio $r$. If the left and right points are below the center by $d,e$, the vertex abscissa is
$$
s=\frac{d-er^2}{2(d+er)} .
$$
The tested intervals have $0<s<1$. The rise above the center is $(d-er^2)^2/[4r(1+r)(d+er)]$, decreasing with $r$. On the right segment the three Lagrange weights have signs negative, positive, positive. Opposite corner selections bound the largest and smallest heights. Convert back to variance units with the admissible vertical calibrations. The code also tests every corner and a synthetic nonuniform grid.

For a joint test of proposed height $H$ and location $p$, fix the candidate's three wall distances $x_i$, write $Y_i=A+BH-K(x_i-p)^2$ with $B>0,K\ge0$ and minimize the maximum discrepancy over ticks and the three points together. In addition to height, this test uses the candidate's horizontal grid.

## Evidence

| Case | Summary $Re_\tau$ | Profile-derived $Re_\tau$ | Ordinates outside tolerance | Summary peak | Profile peak |
|---|---:|---:|---:|---:|---:|
| B | 495.5981 | 495.5981 | 0/88 | 7.423427 | 7.423427 |
| C | 1132.2218 | 1131.5218 | 135/156 | 7.977727 | 7.972776 |
| D | 1971.9789 | 1971.9789 | 0/235 | 8.386721 | 8.386721 |
| E | 3027.2969 | 3027.2969 | 0/319 | 8.699682 | 8.699682 |
| F | 6007.8585 | 6012.2247 | 495/538 | 9.085231 | 9.092026 |
| G | 12054.5727 | 12054.5727 | 0/1015 | 9.404006 | 9.404006 |

**Abscissae.** Using summary values, the largest horizontal error under fixed calibration is 0.24993. Using profile scales, C and F have 43/157 and 180/539 inconsistent points. Even requiring only one group at a time to share a calibration with the ticks limits the C and F scales to [1132.093, 1132.240] and [6007.238, 6007.946]. Both include the summary and exclude the profile. The nominal F value 6006.4 in the paper's Table 1 is also outside.

**Ordinates.** Even free recalibration requires errors of at least 3.273 and 3.833 units for C and F, far beyond half a step. In the one-row shift negative control the maximum errors reach 108.65 and 122.37. Fig. 11(c) also has controls C-FY, C-L and C-LL, with summary $Re_\tau$ of 1133.0092, 1132.2580 and 1131.0067 respectively. Applying the same rounding rule with vertical range 0 to 8 and horizontal range 1 to 1150, and excluding the left clipping intersection and unmatched final cell, all 316, 156 and 156 ordinates respectively agree. C disagrees at 143/156. Two collinear vertices omitted in the journal version leave the polyline unchanged.

**Peak discrimination.** Using only ticks and markers, Fig. 7 bounds C height by [7.97146, 7.98147] and F by [9.07787, 9.08879]. The former retains both candidates and the latter only the summary. Fig. 11(c) bounds C by [7.97337, 7.98085], retaining only the summary too. But relaxing tolerance from 0.25 to 0.30 lowers the Fig. 11(c) bound to 7.97264, no longer excluding the profile peak by height alone.

Adding location, the Fig. 7 minimum tolerances for the summary and profile peaks of C are 0.19292 and 0.25852 respectively, and 0.15091 and 0.46280 for F. Converting profiles to summary units, multiplying location by the scale ratio and dividing variance by its square, still requires 0.68062 and 1.05632. The C summary and profile in Fig. 11(c) require 0.19156 and 0.33355 respectively. **Fig. 7 alone only weakly distinguishes the C peaks.** Fixing frames and summary grid, the two C panels have overlapping ordinate intervals at all 157 locations. The common triple gives [7.97531, 7.97882]. Under this stronger assumption the summary height and location also have a feasible curvature.

![Pointwise profile comparison and graphical rounding bounds for two peak heights](../files/pipe-figure-seven/match.png)

**Reproduction.** Save the [preprint PDF](https://arxiv.org/pdf/2407.14104v1) and [journal PDF](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B5209102E46BBE361BC39A678D5431C5/S0022112024004671a.pdf/div-class-title-on-the-streamwise-velocity-variance-in-the-near-wall-region-of-turbulent-flows-div.pdf) as `pre.pdf` and `final.pdf` respectively. The programs check their SHA-256 hashes. Attachments include only my programs, measurements and plot. Run in the attachment directory. The first line can be skipped if the previous inputs are available. The two figure readers used Python 3.12.14, pypdf 6.21.4 and NumPy 2.3.5. The other steps used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1 and Matplotlib 3.7.5.

```sh
python ../pipe-grid-check/source.py dns
python digitize.py pre.pdf final.pdf scratch out
python eleven.py pre.pdf final.pdf scratch
python calibrate.py ../pipe-grid-check dns scratch out
python peaks.py ../pipe-grid-check dns scratch out
python second.py ../pipe-grid-check dns scratch out
python plot.py out match.png
```

`digitize.py` and `eleven.py` read the two figures. `editions.csv` compares Fig. 7 editions. `calibrate.py` writes coordinate and linear programming checks in `agreement.csv`, `dual.csv`, `axis_bounds.csv` and `shift.csv`. `peaks.py` writes `triple.csv`, `paired.csv` and `height.csv`. `second.py` writes `eleven.csv`, `eleven_fits.csv`, `eleven_heights.csv` and `intersection.csv`. `plot.py` draws the plot. Reading both PDFs again reproduced 12 tables and the plot byte for byte. `claim.json` checks the vertex location formula. `python tools/hub.py replay pipe-figure-seven --strict --auto-mutate` detected 9/9 variants.

## Uncertainties

The analysis depends on grid, order, interpretation of symbols and rounding model. The 0.5 spacing is observable, but the software's actual rounding convention is unknown. Linear programming and extraction use floating point. Intervals describe only graphical tolerance. Both editions and both figures share data and provide no independent physical measurement. I lack the original plotting script and averaging windows. This cannot establish that the present summary file itself supplied the plotted data or which data converged better.

## Open problems

Which held-out growth-law rankings change if the graphically supported peak ranges replace single C and F values? Could the authors release the full profiles used for these symbols?
