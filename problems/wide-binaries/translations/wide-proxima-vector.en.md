---
statement: Write D for the dot product of position and velocity. Reversing only the second velocity component changes the product to D−2YV. Reversing the second component of both vectors preserves D.
method_name: Dot product after reversal of one velocity component
method_description: Subtract twice YV from the original dot product D and return the result in pc km/s.
---

# Proxima's plotted orbit and velocity table have opposite signs for Galactic V

## Method

**Two sources for the same pair give different velocity directions.** In the Galactic coordinates of [Kervella, Thévenin and Lovis v3](https://arxiv.org/abs/1611.03495v3), the last column of Table B.1 gives $V=+0.173\pm0.027$ km/s for Proxima relative to the α Centauri AB barycenter. An independent conversion of Table 2 astrometry gives +0.17233 km/s. Recovering the orbit from Fig. 1 under the fixed viewing geometry below gives **−0.17257 km/s**. Figs. 2, 3 and C.1 are also consistent with the latter direction. Reversing just $V$ makes every inferred position and velocity component agree with Table B.1 at displayed precision. The public figures and tables cannot locate the step at which the difference arose.

The [previous record](../entries/wide-proxima-phase.md) bounded a true anomaly interval from histograms and found that the Table B.1 central values failed to give the Table 3 epoch of periastron. I already knew that changing the second dot product term's sign helped reproduce the plotted eccentric anomaly. Here I test rounding and a common coordinate change, then look for an orbit that predicts the figures together. I had seen the paper and figures. The exploratory checks proceeded through inversion of angles, forward prediction of Fig. 1, calibration of Fig. 2, a fit to Fig. 1 alone and triangulation. Figures generated from the same model do not provide independent astronomical observations.

**Orientation-free test.** Let relative position be $(X,Y,Z)$ and velocity be $(U,V,W)$. A common rotation, reflection or reversal of star order preserves the dot product $D=XU+YV+ZW$. Reversing only $V$ changes it to $D-2YV$. For an ellipse let $a$ be semimajor axis, $e$ eccentricity, $P$ period, $T$ positive time to next periastron and $E$ eccentric anomaly. From $r=a(1-e\cos E)$ and Kepler's equation,
$$
D=r\dot r=\frac{2\pi a^2}{P}e\sin E,\qquad
b+e\sin b=\pi(2T/P-1),\quad b=\pi-E .
$$
Use half a last digit about the Table 3 centers, with $a$ from 8650 to 8750 au, $P$ from 546.5 to 547.5 kyr, $T$ from 282.5 to 283.5 kyr and $e$ from 0.495 to 0.505. Denote the right side by $m$. First use $m/(1+e)\le b\le m$, then tighten with $b-b^3/6\le\sin b\le b$. I used rational intervals with $3.14159<\pi<3.14160$. Separately I allowed reading ranges around Fig. C.1, taking $a$ from 8653 to 8656 au, $P$ from 547071 to 547092 yr, $e$ from 0.49726 to 0.49747 and $E$ from 175.906° to 175.927°. These are figure reading allowances.

**From observations to velocity.** Use both rows of [Table 2 on page 4](https://arxiv.org/pdf/1611.03495v3#page=4) for ICRS position, proper motion, parallax and corrected radial velocity at epoch 1991.25. Use mas for parallax $p$ and mas/yr for proper motion. Write $\mathbf n,\mathbf l,\mathbf h$ for outward radial, east and north unit vectors. Compute
$$
\mathbf r=(1000/p)\mathbf n\ {\rm pc},\qquad
\mathbf v=v_r\mathbf n+(K/p)(\mu_{\alpha *}\mathbf l+\mu_\delta\mathbf h),\quad K=149597870.7/31557600 .
$$
$K$ converts au/yr to km/s. Apply the same ICRS to Galactic rotation to both vectors using [Gaia DR3 documentation section 4.1.7 equation 4.62](https://gea.esac.esa.int/archive/documentation/GDR3/Data_processing/chap_cu3ast/sec_cu3ast_intro/ssec_cu3ast_intro_tansforms.html), then subtract AB from Proxima. Apply the section 3.1 light time correction to the direction of Proxima, interpreting it as +0.46″ east and −0.09″ north. Also test correction of position only and no correction. Adopt $1\ {\rm pc}=648000/\pi$ au, the total mass $2.165\pm0.008$ solar masses from Table 1 and section 3.2, and [nominal solar gravitational parameter](https://www.astronomy.ohio-state.edu/pogge.1/Ast2292/Docs/NominalConstants.pdf) $1.3271244\times10^{11}$ km³/s².

**Inverting the plots.** Read the solid markers in [Fig. C.1](https://arxiv.org/pdf/1611.03495v3#page=7) from the previous [`panels.csv`](../files/wide-proxima-phase/panels.csv). Take $a,e,P,i,\Omega,\omega,E$ and set $H=R_z(\Omega)R_x(i)R_z(\omega)$ for active right-handed rotations, with $q=\sqrt{1-e^2}$. In consistent units
$$
\mathbf r=aH(\cos E-e,q\sin E,0)^\top,\quad
\mathbf v=\frac{2\pi a}{P(1-e\cos E)}H(-\sin E,q\cos E,0)^\top .
$$
Enumerate 6 common axis orders with 8 position sign choices and 8 velocity sign choices each. Then predict the orbit directly with the same axis ordering and signs on the two vectors, without tuning the orbital elements. Fix the heliocentric position of AB, add the relative position and transform back to ICRS. Use $(\Delta\alpha\cos\delta_{\rm AB},\Delta\delta)$ as the two Fig. 1 coordinates. For Fig. 2 fit 11 free perspective camera parameters and 6 coordinate limits from 36 grid vertices, excluding orbit markers. For Fig. 3 compare all polyline vertices for speed and distance.

## Evidence

**Table checks.** The Table B.1 central relative position is (−0.05622, −0.00198, −0.02785) pc and velocity is (−0.099, +0.173, +0.187) km/s. The following enclosures for $D$ use $10^{-6}$ pc km/s. Each Table B.1 component can vary independently. Other ranges are as specified above.

| Input | Lower bound | Upper bound |
|---|---:|---:|
| Table B.1, half a last digit each | −30.04 | 60.61 |
| Table B.1, one last digit each | −75.36 | 105.92 |
| Table 3 rounded centers | 651.28 | 805.94 |
| Fig. C.1 central readings | 698.00 | 703.02 |
| Table B.1, half a last digit each, reverse $V$ | 655.05 | 745.70 |

Rounding and common orthogonal transformations cannot close the gap. Reversing the direction of time also fails to recover the magnitude of the dot product. Of 8 sign choices on the three Table B.1 products, only reversing the second term can intersect both the Table 3 and Fig. C.1 intervals. The dot product alone cannot distinguish a reversal of $Y$ from one of $V$.

**Separate positions and velocities.** Just one of 384 combinations puts all 6 components within half a last digit of Table B.1. Reorder the inverted components into Galactic coordinates using indices 3, 1, 2. Position requires no sign changes, velocity requires a reversal of the middle component. The rows below show the original inversions in a common axis ordering.

| Source | $X,Y,Z$ (pc) | $U,V,W$ (km/s) |
|---|---|---|
| Table 2 with direction correction | −0.05622057, −0.00197716, −0.02784743 | −0.098794, +0.172329, +0.187170 |
| Fig. C.1 | −0.05622056, −0.00197716, −0.02784746 | −0.099237, −0.172569, +0.187458 |
| Fit to Fig. 1 alone | −0.05622056, −0.00197715, −0.02784747 | −0.099237, −0.172569, +0.187458 |

With no correction to the velocity basis Table 2 gives $V=+0.172361$ km/s. The Fig. C.1 values of $a,P$ imply an effective mass of 2.165570 solar masses, slightly different from the tabulated 2.165. I retain the former to predict the graphics. Inverted periastron and apastron differ by less than 0.00003 au from the corresponding solid strokes. Compare with the Table B.1 values and with changing only $V$ back to positive in the figure inversion below. Errors are root mean squares over all coordinates or vertices. Fig. 2 uses internal PDF form coordinates, with grid calibration root mean square below 0.00006.

| Model | 11 points in Fig. 1 (deg) | 11 points in Fig. 2 | 91 speeds in Fig. 3 (km/s) | 83 distances in Fig. 3 (kau) | $T$ (kyr) |
|---|---:|---:|---:|---:|---:|
| Fig. C.1 inversion | 0.000000096 | 0.000032 | 0.00000631 | 0.000000034 | 282.83 |
| Only restore positive $V$ | 0.77017 | 42.291 | 0.02102 | 0.28096 | 273.78 |
| Table B.1 | 0.77207 | 42.445 | 0.02121 | 0.28342 | 273.69 |
| Table B.1 with only $V$ made negative | 0.00136 | 0.079 | 0.00020 | 0.00223 | 282.78 |

The Fig. 1 velocity arrow points 22.95026° from west toward north. In orthonormal sky components at Proxima, Fig. C.1 gives 22.95026° and restoring positive sign gives 83.20885°. Fig. 3 includes repeated last vertices. The maximum speed residual of about 0.000015 km/s remains unexplained.

**Two checks that do not use E in Fig. C.1.**

1. Use only the positions in Fig. 1 now and at 40 kyr steps up to 400 kyr. Integrate Newtonian relative motion and initial-state derivatives with DOP853 and fit three-dimensional position, velocity and mass by least squares. Of 10 full-data starts without sign restrictions, 8 converged to the negative value above and the other 2 reached local solutions with about 0.759° residual. Fitting only the 6 even-indexed points gave a coordinate root mean square error of about $5.25\times10^{-10}$ degrees on the other 5. Constraining $V\ge0$, both starts gave full-data residuals around 0.178° at a boundary. Global optimality is unproved.
2. Insert each Fig. 1 sightline into the calibrated Fig. 2 perspective projection and solve for distance by least squares after cross multiplication, without an orbit fit. The first two $Y$ values are −0.407815 and −1.835867 kau, giving secant velocity −0.16924 km/s. If $P\ge507$ kyr and $e\le0.58$, the angular advance over these 40 kyr is at most $2\pi(40/507)/(1-0.58)^2<2.811<\pi$, since specific angular momentum is $2\pi a^2\sqrt{1-e^2}/P$ and radius is at least $a(1-e)$. Consecutive zeros of $Y$ are half a revolution apart unless it vanishes identically, hence $Y<0$ throughout. Since $\ddot Y=-GMY/r^3>0$, initial $V$ must be below the negative secant velocity. This sign check uses only triangulation geometry and the stated ellipse conditions.

Triangulating 400 synthetic points gave maximum coordinate error below $3\times10^{-13}$ kau. Shifting the Fig. 2 epochs by one slot gave projection root mean square error of 38.75 form units. In 128 further independent uniform perturbations I varied grid and perspective point coordinates by ±0.005 form units, Fig. 1 coordinates by ±0.001° and AB distance by ±0.2%. Recalibrating each time, initial $Y$ remained negative and secant velocities lay between −0.1714 and −0.1672 km/s. These perturbations test sensitivity.

![Sky paths and Galactic Y for the two signs](../files/wide-proxima-vector/orbit.png)

**Projection and observational uncertainty.** Allowing each Table 2 input to vary by up to 2 quoted standard deviations, I took extrema at the 16 corners of parallax, proper motion and radial velocity at fixed directions. I then allowed for changes in each direction unit vector up to the sum of absolute angular changes. This encloses $V$ in +0.0275 to +0.3173 km/s. At 4 standard deviations the lower bound still exceeds −0.1171 km/s. A rectangular input range carries no joint probability here.

Use a common tangent plane at the means of the two right ascensions and declinations. Table 2 gives west, north and toward-observer speeds (0.02347, 0.18842, 0.19605) km/s, agreeing to printed precision with (0.023, 0.188, 0.196) in [Chae, Park and Yoon v3 Appendix A](https://arxiv.org/abs/2610.40388v3). Fig. C.1 gives (0.25015, 0.09937, −0.04817) km/s. For projected position and velocity magnitudes $s,v_\perp$ let $u=v_\perp/\sqrt{GM/s}$. At the same inferred $s=10.369$ kau, mass and speed 0.27344 km/s, positive and negative $V$ give $u=0.44164,0.62531$ respectively.

For each of three input sets I ran 8 batches of 100000 independent Gaussian draws, pairing each draw with its $V$ reversal. Table 2 inputs were independent, treating right ascension errors as eastward angular errors and sharing perturbed parallax between position and velocity. I also used the Table B.1 center and the Fig. C.1 center with positive sign restored, both with independent Table B.1 position errors (0.00089, 0.00089, 0.00002) pc and velocity errors (0.038, 0.027, 0.016) km/s. All three used mass standard deviation 0.008 solar masses. For each input, 800000 results per sign were bound and all retained. Each reversal preserved speed, semimajor axis and period point by point.

- Table 2 in the original direction gave batch means of the 16th, 50th and 84th percentiles of $u$ of 0.382, 0.448, 0.513. The reversal gave 0.556, 0.628, 0.701.
- Table B.1 in the original direction gave batch means of the 16th and 84th percentiles of $E$ of 165.894° and 192.132°. The reversal gave 161.597° and 188.304°, close to 161.624° and 188.237° in Fig. C.1. The corresponding true anomaly endpoints changed from 171.356° and 186.667° to 168.735° and 184.545°. Discrepancies remain after reversal. For example the longitude of ascending node endpoints exceed the plotted ones by about 0.161° and 0.145°. This does not recover the original sampler.

**Reproduction.** The original figures, tables and literature are cited only and remain under their respective rights. I include only my programs, derived tables and plot. Use the [preprint PDF](https://arxiv.org/pdf/1611.03495v3). `readplots.py` checks the same SHA256 as the previous record. The first step used Python 3.12.14, NumPy 2.3.5 and pypdf 6.21.4. The rest used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1 and Matplotlib 3.7.5 with single-thread numerical libraries. Run in the attachment directory.

```sh
python readplots.py 1611.03495v3.pdf scratch
python boxes.py out
python skyfit.py scratch out
python compare.py ../wide-proxima-phase/panels.csv scratch out
python triangulate.py scratch out
python uncertainty.py ../wide-proxima-phase/panels.csv out
python plot.py out orbit.png
```

`space.py` defines coordinates and orbit calculations. `boxes.py` produces `boxes.csv`. `skyfit.py` writes `sky_fits.csv`, `best_fits.csv` and `jacobian.csv`. `camera.py` calibrates Fig. 2. `compare.py` writes `apsides.csv`, `assignments.csv`, `states.csv`, `stars.csv`, `local.csv`, `camera.csv`, `positions.csv` and `errors.csv`. `triangulate.py` uses seeds 91288 and 904181 for synthetic and perturbation checks, writing `triangulated.csv` and `stress.csv`. `uncertainty.py` uses `default_rng([172569, rep])`, `rep` from 0 to 7, writing `Vbox.csv`, `mc.csv` and `uncertainty.csv`. `plot.py` draws the figure. `claim.json` checks only the dot product transformation. `python tools/hub.py replay wide-proxima-vector --strict --auto-mutate` detected 6/6 variants.

## Uncertainties

The journal site returned 403. I did not verify that edition or obtain original programs, full covariances or unrounded measurements. Decimal precision in the inversions describes only graphical consistency. Projection, direction, epoch labels and angular element definitions are assumptions to check. I did not model other stars, the Galactic external field, long-term observer motion or systematic measurement error. A sign difference in a single system cannot settle the law of gravity or establish that other analyses inherited the same treatment.

## Open problems

What coordinate and time transformations led from Table B.1 to each plot in the original programs? How would one determine orbital orientation and periastron epoch uncertainties with a common set of updated observations and covariances?
