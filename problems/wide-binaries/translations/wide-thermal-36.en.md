---
statement: With thermal eccentricities, uniform phase in time and isotropic orientations, the dependence of the spatial orbital velocity density on the gravity multiplier at fixed true separation and mass has an explicit form. I check the squared density ratio at two gravity values.
method_name: Squared thermal velocity density ratio at fixed separation
method_description: Divide the spatial velocity density at gravity multiplier g by the density at the same velocity under Newtonian gravity and square the ratio. The variable u is speed squared divided by Newtonian circular speed squared.
---

# With a single thermal eccentricity model, switching lists of 36 binaries raises the median gravity multiplier from 1.56 to 1.92

## Method

[wide-36-members](../entries/wide-36-members.md) checked lists by ordered integer Gaia DR3 source IDs. Here I change membership with observations and model held fixed. I also ask whether the public likelihood associated with [Chae et al. v5](https://arxiv.org/abs/2601.21728v5) recovers Table 2 and figure 16. I knew the paper, code, membership discrepancies and preceding kinematic results before specifying comparisons, deletion controls and a joint median accuracy target locally. There was no public preregistration. I later added separate replacements of inputs from the two tables.

**Data and coordinates.** I wrote an integrator following `jobMCMCfit_wb3Dany_basic.py` and the `log_likelihood` and `log_prior` functions of `MCMCwb3D_general.py` in the [2026-09-17 archive](https://doi.org/10.5281/zenodo.22803893). I did not run the authors' sampler. The primary table is `gaia_purewb_3D_valueadded_basic75_corrected.csv` and the alternative is `gaia_purewb_3D_valueadded_basic75.csv`. Check each row against `membership.csv` in the preceding study. Compute all 75 individual results and select lists by existing flags. The v5 and [v2](https://arxiv.org/abs/2601.21728v2) lists use Table 2 inclusions. ST denotes only the [public Saad and Ting membership](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/chae_2026_data.csv) with the same Chae inputs and algorithm. All three lists have 36 pairs. ST and v5 share 32. Retain full samples and separately drop 3 and 59 as in figure 16.

Take the inverse-variance weighted distance $d$ in pc. Use west and north angular differences $(-\Delta\alpha\cos\bar\delta,\Delta\delta)$ with differences B minus A. Multiply radians by $648000d/\pi$ for the projected vector in au, of length $s$ and unit direction $u$. This differs from using the printed separation by up to about 56.61 au. Give proper-motion differences the same west and north signs and multiply mas/yr by $d$ and the code's conversion factor. Take radial velocity A minus B in km/s times 1000 for velocities in m/s. Depth is positive toward the observer, $(d_A-d_B)648000/\pi$ au. Combine errors of depth and proper-motion differences in quadrature, take `vr_err[km/s]` directly for radial error and use independent normal likelihoods on these four quantities. Use tabulated total stellar mass $M$ with $G_{\rm N}=6.6743\times10^{-11}$, solar mass $1.9884\times10^{30}$ and au $1.496\times10^{11}$ in SI units. Multiply mass by $10^b$ for centered normal $b$ of standard deviation 0.021, restricted to $|b|<1$ in the code. The common parameter $\Gamma$ is uniform on $(-1,1)$ with $\gamma=G/G_{\rm N}=10^{2\Gamma}$.

**Eliminating phase and orbit angles.** Begin without eccentricity truncation. Thermal eccentricity $e$ has density $2e$ and mean anomaly is uniform. With eccentric anomaly $E$ take $x=e\cos E,\ y=e\sin E$. Kepler's equation gives the mean anomaly differential $(1-x)dE$. Polar change of variables gives joint density $(1-x)/\pi$ on the unit disk. Write $F=1+x$. Radius divided by semimajor axis is $2-F$ and the cosine between velocity and radius is $c=y/\sqrt{1-x^2}$. Thus

$$p(F)=\frac{2}{\pi}\sqrt{F}(2-F)^{3/2},\quad 0<F<2,\qquad c\mid F\sim U(-1,1).$$

**Projected direction.** Let $Z$ be the sight-line component of the unit radius and $P=\sqrt{1-Z^2}$. The code weights signed inclination $i$ by $|\sin i|$ and takes a uniform periapsis angle. At fixed phase the in-plane position angle $\phi$ stays uniform. Adding an independent uniform node angle first gives a uniform spatial rotation. Rotating about the sight line to align the projection to $u$ then cancels the added angle. Thus in this directed version $Z$ is uniform on $(-1,1)$ and the tangent has uniform azimuth around the radius. The code's final likelihood uses principal arctangent of a slope so it fixes direction modulo $\pi$. Under $(i,\phi)\mapsto(-i,\phi+\pi)$ both the radius and tangent before rotation reverse sky components but retain sight-line components. The two inputs give identical directed solutions and opposite sky signs in the principal solution, at equal prior weight. Thus average the two signs $\hat r=(\pm Pu,Z)$ equally for each directed solution. The initialization grid penalty is treated separately from the final likelihood.

At fixed $Z,b,\Gamma$, true separation is $s/P$ and depth is $sZ/P$. Define $Q=\gamma G_{\rm N}M10^b P/s$ in consistent units. Vis-viva gives $|v|^2=QF$. With uniform $c$ and azimuth, the untrimmed velocity direction remains isotropic conditional on radius direction and $F$. Divide $p(F)dF$ by $4\pi |v|^2d|v|$ for the density per unit spatial velocity volume

$$k(v\mid Q)=\frac{(2-|v|^2/Q)_+^{3/2}}{\pi^2 Q^{3/2}}.$$

To restore the published prior $0.001<e<0.999$, compute $e^2=1-F(2-F)(1-c^2)$ with $c=\hat r\cdot\hat v$. Set out-of-range density to zero and divide the rest by $0.999^2-0.001^2$. Thus one can draw true velocity from normal errors centered on its observation, average the two signs and integrate with the depth likelihood. Constants independent of $\Gamma$ cancel on posterior normalization.

**Calculation.** Mass perturbations shift $\Gamma$ by $b/2$ and give a Gaussian convolution with standard deviation 0.0105, truncated at 8 standard deviations. For each pair the main calculation uses 8 independently scrambled Sobol batches of $2^{17}$ points and $\Gamma$ spacing 0.00125. Use `SeedSequence([1800, i, index])` with row number `i` and main `index` starting at 100. Pool batch likelihoods per system, multiply across systems in $\Gamma$ and normalize as in [Chae 2025, equation 30](https://doi.org/10.3847/1538-4357/adce09). Check by multiplying the saved individual densities directly.

## Evidence

| Corrected list | Pairs | Median $\Gamma$ | 16% and 84% quantiles of $\Gamma$ | Median $\gamma$ |
|---|---:|---:|---:|---:|
| v5 | 36 | 0.0962 | 0.0731, 0.1215 | 1.557 |
| ST | 36 | 0.1416 | 0.1179, 0.1670 | 1.920 |
| v2 | 36 | 0.0999 | 0.0768, 0.1252 | 1.584 |
| ST ∩ v5 | 32 | 0.0994 | 0.0751, 0.1262 | 1.581 |
| v5 − {3,59} | 34 | 0.0264 | 0.0028, 0.0526 | 1.129 |
| ST − {3,59} | 34 | 0.1038 | 0.0781, 0.1306 | 1.613 |
| v2 − {3,59} | 34 | 0.0348 | 0.0109, 0.0610 | 1.174 |
| (ST ∩ v5) − {3,59} | 30 | 0.0215 | −0.0031, 0.0491 | 1.104 |

![Combined densities and individual comparisons with the paper for all 75 pairs](../files/wide-thermal-36/thermal.png)

- Replacing only v5 membership with ST raises median $\Gamma$ by 0.04544 and median $\gamma$ by 23.28%. Switching to the 32 shared pairs raises it by only 0.00324. Removing 59 and 3 separately in v5 lowers $\Gamma$ by 0.03319 and 0.02405. Removing 3, 6, 4 and 59 separately in ST lowers it by 0.02114, 0.01954, 0.01857 and 0.01102. These single deletions are not additive.
- Following pages 25–26, take half the distances from the median to the ends of the central 95.4% interval. For v5 I get $0.0962^{+0.0266}_{-0.0223}$ versus $0.102^{+0.028}_{-0.021}$ in the paper. Dropping 3 and 59 gives $0.0264^{+0.0275}_{-0.0223}$ versus $0.042^{+0.027}_{-0.024}$. In v5 using only the directed projection changes the median by about 0.000005. Removing eccentricity truncation raises it by 0.00010 and removing the depth likelihood raises it by 0.00336. None alone closes the gap.
- For Table 2, text order and word positions give identical triples on all 75 rows. The median absolute difference in medians is 0.01043 for the parent and 0.01080 for v5. Within v5, 22/36 have absolute differences below 0.02 and pairs 20, 27, 53, 57 and 72 exceed 0.05. **Pair 53** has the largest discrepancy, 0.09450 here versus 0.314 in the table. The table note specifies 95%. Attachments report width differences using half-displacements for both 95% and 95.4%. Similar combined curves cannot establish individual agreement.
- Switching to the alternative table gives v5 and ST medians of 0.1300 and 0.1516. The differing inputs are sky velocity, radial velocity and radial uncertainty. Evaluate all 8 combinations using 8 batches of $2^{14}$ points each. Average the incremental median shifts equally over all 6 orders of replacing the alternative inputs with corrected ones. In v5 these are −0.00180, +0.00821 and −0.04026 respectively. Over orders the radial velocity contribution ranges from −0.01070 to +0.02747 and radial uncertainty from −0.05916 to −0.02132. The former changes sign while the latter retains its direction.

**Independent calculations and controls.**

1. With $2^{16}$ points per pair per batch and grid spacing 0.0025, all joint medians differ from the fine calculation by less than 0.000103. Fine single-batch ranges for the 8 selections in the primary model are all below 0.00082. The v5 median has a delete-batch jackknife SE of about 0.00010. The alternative table used 6 batches of $2^{15}$ points. Multiplying the 75 saved individual densities according to each list and normalizing reproduces corresponding curves with maximum density discrepancy below $5\times10^{-10}$.
2. Separately draw masses explicitly and propose normal velocity and mass errors with mixture shifts along the direction of decreasing $|v|^2/10^b$. Propose depth equally from uniform sight-line cosine and the observed depth normal, applying density ratios throughout. Recompute pointwise joint curves on $[-0.20,0.50]$ with 8 batches of $2^{15}$ points. Estimated mass beyond this interval on the original grid is below $10^{-20}$. The maximum discrepancy among the 8 combined medians is below 0.000072. These comparisons meet the advance target of 0.001.
3. Check individual quantiles separately. At a velocity, depth and mass draw, $d\Gamma=-dF/(2\ln(10)F)$ gives integration weight proportional to $|v|^{-3}\sqrt{F}(2-F)^{3/2}dF$. The cuts leave at most two intervals in $F$, allowing direct integration with the Beta$(3/2,5/2)$ CDF of $F/2$. At the fine 16%, 50% and 84% quantiles, maximum cumulative probability discrepancy is below 0.000235 in v5. The full-table maximum of 0.00414 is for 7. The median for 53 maps to 0.500012.
4. A separate program draws uniform mean anomalies, uses bisection for Kepler's equation and differentiates ellipse positions to get velocities. Check 4 synthetic settings of velocities, measurement errors, depth and gravity under the full thermal distribution, the public cuts and $0.35<e<0.80$, testing both principal and directed solutions. With 8 batches of $2^{17}$ points the largest relative likelihood difference is below 0.00365. Without cuts the predictions $E[F]=3/4$, $E[c^2]=1/3$ and $E[FP]=3\pi/16$ give observed values 0.750000, 0.333335 and 0.589073. Deliberately using uniform eccentric anomaly changes the simulated $E[F]$ to 1.000000. Density normalization error is below $10^{-11}$ at 5 additional values of $Q$.

**Reproduction.** Keep `wide-36-members` beside the [program directory](../files/wide-thermal-36/fit.py). Put both 75-row tables in `inputs` and supply the paper as `2601.21728v5.pdf`. Use fresh output directories. Computations used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1, Numba 0.61.2 and Matplotlib 3.7.5. PDF extraction used Python 3.12.14, pypdf 6.21.4 and pdfplumber 0.11.9.

```sh
python orbit_data.py inputs
python fit.py inputs main
python fit.py inputs fine --power 17 --grid 800 --start 100
python fit.py inputs other --other --power 15 --grid 400 --batches 6 --start 200
python synthetic.py checks
python printed.py 2601.21728v5.pdf fine checks
python conditional.py inputs fine checks
python factorial.py inputs checks
python collect.py inputs main fine other checks out
python plot.py out thermal.png
```

`orbit_data.py` reconstructs observations and `thermal.py` computes densities. `fit.py` integrates by batch, `synthetic.py` specifies simulations and controls, `printed.py` checks the paper, `conditional.py` checks the integral independently, `factorial.py` varies all combinations, `collect.py` checks products and assembles results and `plot.py` makes the figure.

`components.csv` gives observations. `individual.csv` and `density.csv` give individual and combined densities. `local_summary.csv`, `joint.csv`, `difference.csv` and `delete.csv` provide quantiles, joint results, contrasts and deletion checks. `table2.csv` gives estimates here minus printed values. `batch.csv`, `grid.csv`, `pointwise.csv` and `conditional.csv` are numerical checks. `moments.csv` and `synthetic.csv` give simulation checks. `factorial.csv` and `attribution.csv` give input replacements. `claim.json` tests only the squared velocity density ratio under the untrimmed thermal prior. `python tools/hub.py replay wide-thermal-36 --strict --auto-mutate` detected 9/9 mutants. Inputs came from the cited CC BY 4.0 archive. Attachments are my programs and derived quantities.

## Uncertainties

These posteriors condition on specified priors, observations and lists. Selection normalization, shared calibration errors, multiplicity and environment remain unaddressed. I did not duplicate the original Markov chains draw by draw. Data, discretization and sampling coverage for the published plots may differ. Very small tail probabilities are numerically sensitive. Printed precision cannot be converted into physical significance. Expert review is needed for physical attribution.

## Open problems

Does the discrepancy for 53 also appear in the earlier HARPS archive? At fixed inputs do depth, phase and eccentricity distributions of the archived draws agree with integration?
