---
statement: At exact projected separation with aligned sight lines and both roots within the prior range, the public script’s smooth semimajor-axis weight still changes the relative weights of two orbits after elimination. I give a rational check of the fifth power of that ratio.
method_name: Prior weight ratio for two orbits after eliminating semimajor axis
method_description: Substitute a=s/g and a=s/h and return the fifth power of the first weight divided by the second.
---

# Tightening separation errors moves two gravity estimates in opposite directions in the same 36 wide binaries

## Method

[wide-36-geometry](../entries/wide-36-geometry.md) identified two differences. The public script uses distance uncertainty in setting the projected-separation error, and the geometric option deprojects about the celestial pole but projects back along the primary's sight line. I restore the same velocity data and vary errors, semimajor-axis prior and projection axis separately. Compare [Saad and Ting (2026)](https://arxiv.org/abs/2603.11015v2), section 3 and Appendix A, with [Chae, Park and Yoon (2026)](https://arxiv.org/abs/2610.40388v3), section 3.1 and figure 6. The latter already identified the error-scale issue and repeated the fits, noting a remaining difference between methods after tightening the errors. I derive the exact-separation limit and perform paired comparisons with independent code.

**Sample.** All primary comparisons fix the 36 pairs in Saad and Ting's [revision 4333e9f](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/run_gamma_analysis.py), joining [`chae_2026_data.csv`](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/chae_2026_data.csv) and [`chae_2026_gaia.csv`](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/chae_2026_gaia.csv) on ordered integer Gaia DR3 source IDs. Using `tables.py` and `match.csv` from the preceding study, all 36 rows matched in both tables, retaining all 72 stars. Two additional [Zenodo tables](https://doi.org/10.5281/zenodo.22803893) of 75 pairs each serve only as identity checks. I did not replace masses, velocities or membership with these. **Equal sample sizes do not guarantee identical membership to the published Chae sample.** Comparing to the inclusion flags in [published Table 2](https://arxiv.org/abs/2601.21728v5) gives 32 pairs in common. I investigate membership separately. I knew the literature, source code, inputs and previous findings before locally specifying comparisons, precision target and controls. There was no public preregistration.

**When does integrating over semimajor axis agree with eliminating it?** Write $s$ for observed projected separation, $a$ for true semimajor axis, $e$ for eccentricity, $E$ for eccentric anomaly, $R=1-e\cos E$ and $F=2-R$. For unit radius $\hat r$, the projection factor for sight line $j$ is $P_j=\sqrt{1-(j\cdot\hat r)^2}$. Denote A's sight line by $n$ and the celestial north pole by $z$. Exact separation gives $s=aRP_n$. With semimajor-axis weight $W$ relative to $d\ln a$ and any velocity likelihood $L$,

$$\int W(a)L(a)\delta(s-aRP_n)\,d\ln a=\frac{W(a_*)L(a_*)}{s},\qquad a_*=\frac{s}{RP_n}.$$

This requires nonzero projection. Endpoints do not affect the continuous integral. The absolute derivative at the root is $s$. Thus with the same axis, same support and a flat log prior, substitution is proportional to integration. For nonconstant $W$, substitution must retain $W(a_*)$. The script's `bpl` weight is

$$W(a)=(1+a/(5000\,{\rm au}))^{-0.6}\,\mathbf1_{-1\le\ln(a/s)\le2.5}.$$

It has a smooth break. Tightening the separation error to zero does not remove this weight. The finite-error likelihood is Gaussian with standard deviation $fs$. The geometric branch substitutes $s/P_z$ for true separation and, if retaining the separation likelihood, multiplies by $\exp[-(P_n/P_z-1)^2/(2f^2)]$, with $P_z$ floored at $10^{-6}$ as in the code. For $s/P_n$ this term is constant.

**Independent integration.** The common multiplier $\gamma=G_{\rm eff}/G_{\rm N}$ is uniform in natural log on $[\ln 0.01,\ln100]$. Each component mass has its own lognormal prior centered in log on the tabulated solar mass, using 1 for missing values as in the script, with log standard deviation 0.05. Invert parallaxes for distances in pc and multiply their mean by angular separation in radians. Use local east, north and sight-line bases, retaining distinct distances and the script's right-ascension sign. Multiply proper-motion differences in mas/yr by $4.74047d$ for m/s with $d$ in pc, and convert radial velocities from km/s to m/s.

Let the three observed components be $y=L_v v+T V+\epsilon$ where $v$ is relative orbital velocity and $V$ systemic velocity. Rebuild the matrices from [public lines 283–369](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/run_gamma_analysis.py#L283-L369), draw $V,\epsilon$ from their prior and error laws, then solve for $v$. At fixed phase, velocity direction is uniform and the radius is uniform around the cone at its fixed angle to velocity. From $|v|^2=\gamma G_{\rm N} M F/(aR)$ put $H=|v|^2s/(G_{\rm N} M F)$, so $\gamma=H R a/s$. Accumulate each likelihood as a function on a grid of $\ln\gamma$. For fixed semimajor axis $d\ln\gamma=2\,d\ln|v|$, so the change from velocity errors requires $2/(4\pi|\det L_v||v|^3)$. Uniform sampling of $E$ requires a further factor $R$. Only constants independent of both gravity and shared parameters are dropped.

- At the public widths draw $\ln(a/s)$ uniformly and multiply by axis and separation weights. For 5% and 0.5%, draw $t\sim N(1,f^2)$, substitute $a/s=t/(RP_n)$ and weight by $W(a)/t$ using only positive values within support. The limit sets $t=1$. Aligned geometry directly uses $\gamma=H/P_n$. Swapping axes uses $\gamma=H/P_z$.
- Split the two log-mass perturbations into independent common and contrast terms of standard deviation $0.05/\sqrt{2}$ each. The common term shifts only $\ln\gamma$ and is integrated by Gaussian convolution in the main calculation. There are 160 grid intervals per $\ln 10$. Use linear deposition and approximately subtract $1/6$ of the squared step for deposition variance, also checking without subtraction.
- Eccentricities are first drawn on the unit interval with density proportional to $e^\alpha$. Set those above 0.98 to 0.98, retaining the atom. By separation, pair 5 is in a bin by itself, the other 35 in another bin. The normal prior on $\alpha$ has means 1.0 and 1.2 respectively and standard deviation 0.2, with floor −0.9. Independent systemic velocity components are normal with standard deviation 30 km/s. Proper-motion errors follow the preceding record and share an extra half-normal width with scale 0.05 mas/yr. Radial velocity uses a Student law with 5 degrees of freedom, combining the tabulated uncertainty, 40 m/s and an additional half-normal term with scale 10 m/s in quadrature.
- Multiply likelihoods at common parameter values before integrating the shared parameters. The main calculation uses 5, 8 and 3 quadrature nodes for exponent, extra proper-motion width and extra radial width respectively and integrates the singleton exponent independently. The extra proper-motion integration extends to 5 prior scales. Mixture-normal and reference Student proposals are corrected by density ratios. Use 8 independent scrambled Sobol nets of $2^{19}$ points per pair, each seeded by `SeedSequence([4317, index, pair])`. The main `index` starts at 300 and `pair` is the table number.

## Evidence

Holding all 36 pairs and their velocity and mass inputs fixed, changing separation uncertainty has the largest effect. With exact separation, **the smooth weight accounts for most of the difference between retaining the axis prior and deprojecting directly along the sight line**. Within the geometric method, switching axes and retaining the separation likelihood introduces a further effect. These are ordered comparisons. Their shifts cannot be added as independent error variances.

Below, `code` denotes the public relative widths, with median 187.61%. The suffixes `05` and `005` indicate 5% and 0.5%. The `limit` cases use exact separation. The `box` case retains only the original log range. Both `geo_n` and `geo_z` omit the separation likelihood. The last three rows restore it. Intervals use the 16% and 84% posterior quantiles. Estimate numerical standard errors by deleting each entire batch in turn and repeating the product and shared parameter integration in a jackknife. The final column omits pair 59.

| Model | Median $\gamma$ | Central 68% | Numerical SE | Without 59 |
|---|---:|---:|---:|---:|
| `bpl_code` | 1.010 | 0.822–1.260 | 0.0052 | 0.965 |
| `bpl_05` | 1.704 | 1.487–1.947 | 0.0046 | 1.459 |
| `bpl_005` | 1.722 | 1.510–1.961 | 0.0038 | 1.472 |
| `bpl_limit` | 1.722 | 1.510–1.961 | 0.0038 | 1.472 |
| `box_limit` | 1.641 | 1.438–1.865 | 0.0044 | 1.397 |
| `geo_n` | 1.640 | 1.436–1.865 | 0.0044 | 1.397 |
| `geo_z` | 1.641 | 1.445–1.859 | 0.0050 | 1.404 |
| `geo_z_code` | 1.584 | 1.392–1.795 | 0.0037 | 1.340 |
| `geo_z_05` | 1.438 | 1.253–1.636 | 0.0023 | 1.198 |
| `geo_z_005` | 1.418 | 1.247–1.604 | 0.0159 | 1.168 |

![Gravity posteriors and single-pair deletions at fixed velocity inputs](../files/wide-36-marginal/marginal.png)

- With the smooth prior, changing from public widths to 5% raises the median by 0.694 with paired numerical SE 0.0059. Exact separation adds only 0.018 more. The absolute difference between 0.5% and the exact limit is about 0.00011.
- At exact separation, removing the smooth weight lowers the median by 0.0803 with paired numerical SE 0.0018. Removing the range restriction lowers it by another 0.0014 with paired numerical SE 0.00034. For example, take $s=2500$ au with $RP_n$ of $3/4$ and $1/4$ for two orbits. Both roots are in range. The smooth prior multiplies the weight of the first relative to the second by $(9/5)^{3/5}$, whose fifth power is $729/125$. Equal projections give a ratio of 1.
- Without a separation likelihood, switching from local sight line to pole raises the median by 0.0012 with paired numerical SE 0.0065. A change this small is unresolved. Restoring the public-width likelihood in the pole branch lowers the median by 0.0571 with paired numerical SE 0.0023. Tightening it to 5% lowers the median by another 0.1462, reversing the direction seen with a semimajor axis. Aligned axes remove this orientation selection.
- Omitting 59 gives the largest decrease in all 10 settings. For the exact limit with smooth prior, the 36 deletion medians range from 1.472 to 1.756. Pair 59 is among the systems with missing masses. Influence alone does not diagnose a bad system. I retained the primary sample.

**Accuracy and cross-checks.**

1. I aimed in advance for median differences below 0.03 both between independent batches and on halving the bandwidth. Using full batch spans, only `geo_z_code` and `geo_z_05` met the first target in the main calculation. The 10 spans were 0.0202 to 0.1209. An auxiliary calculation explicitly drawing both masses used 8 batches of $2^{17}$ points with 3, 6 and 2 quadrature nodes. Halving the kernel width from 0.04 to 0.02 changed medians by at most 0.00782. With common-mass convolution in the main calculation, restoring the unadjusted width changed medians by less than 0.00018. Another convolution run with the main quadrature counts and $2^{17}$ points differed from the main results by at most 0.0193 in absolute value.
2. For the last 3 rows I additionally proposed the azimuth around the velocity from a mixture of 20% uniform and 80% equally divided across 4 wrapped Cauchy distributions centered on roots or closest extrema of $\hat r\cdot(n\pm z)=0$, correcting by density ratios. Errors for the constant and harmonics 1, 2, 3 and 6 were below 0.000052 in both settings. With 8 batches of $2^{19}$ points, medians were 1.584, 1.453 and 1.402 with numerical SEs 0.0049, 0.0056 and 0.0061. At the narrowest width the ordinary proposal gave a batch range of 1.348 to 1.469 and the targeted one still gave 1.374 to 1.425. Last digits are unresolved.
3. Consider a dimensionless control with speed $\sqrt{\gamma}$, isotropic direction, observation $(1,0,0)$ and independent normal errors of standard deviation 0.16 per coordinate. Direct integration over polar cosine predicts median 0.89224. The transform gives 0.89216 and deliberately omitting its Jacobian gives 1.05128. Maximum CDF discrepancies are 0.00055 and 0.19790 respectively. Also passed 540 spatial velocity inversions and 184320 mass scaling and phase reflection checks. Testing the original 7 iterations on a finite grid of 99 eccentricities with 20001 mean anomalies each gave maximum Kepler residual below $5\times10^{-13}$.
4. Fix extra widths at 0.05 mas/yr and 10 m/s and exponents at their respective means. A separate pointwise calculation integrated systemic velocity into a covariance, represented radial errors as a normal scale mixture, drew uniform mean anomaly and used bisection for the orbit, without histograms. With 4 batches of $2^{17}$ points per method across 7 cases, maximum median difference was 0.0182 and maximum CDF difference 0.0586. The two methods share inputs and change-of-variable principles.
5. The [public draws](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/posterior_samples.npz) for `baseline`, `geometric_deprojection` and `geometric_rperp_exact` have 12000 values each with medians 0.9984, 1.5570 and 1.5940. The corresponding `bpl_code`, `geo_z_code` and `geo_z` estimates here are higher by 0.0115, 0.0271 and 0.0472 with maximum CDF differences of 0.0281, 0.0555 and 0.0927. Adjacent correlations in saved order are 0.739 to 0.811. Resampling consecutive blocks of 300 values 2000 times gives median standard deviations of 0.0095, 0.0098 and 0.0105. This describes sensitivity to ordering. These vectors cannot recover chain diagnostics. The public entry point lacks complete steps for making the third array. I followed Appendix A in dropping the separation likelihood. **The archive is not exactly reproduced and the residual differences remain unexplained.**

**Reproduction.** From the [program directory](../files/wide-36-marginal/integrate.py), keep the sibling `wide-36-geometry` directory. Place the above two 36-row files, `gaia_purewb_3D_valueadded_basic75.csv`, `gaia_purewb_3D_valueadded_basic75_corrected.csv` and `posterior_samples.npz` in `inputs`. Use new output directories. I used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1, Numba 0.61.2 and Matplotlib 3.7.5. Numerical libraries can be set to a single thread.

```sh
python controls.py inputs
python integrate.py inputs primary --power 19 --count 8 --grid 5 8 3 --start 300 --mass-mode
python integrate.py inputs drawn
python integrate.py inputs lower --grid 5 8 3 --start 40 --mass-mode
python focus.py inputs targeted --power 19 --count 8 --grid 5 8 3 --start 400 --width .007
python focus.py inputs targeted_small
python direct.py inputs direct --power 17 --count 4
python collect.py primary drawn lower targeted targeted_small direct inputs/posterior_samples.npz collected
python plot.py collected marginal.png
```

`latent.py` generates latent variables, `density.py` computes likelihoods and `integrate.py` integrates by batches. `controls.py`, `focus.py` and `direct.py` respectively check transformations, targeted proposals and pointwise calculations. `collect.py` checks normalization, quantiles and jackknife errors and calls `published.py` and `blocks.py` for the archive comparison. `plot.py` draws the figure.

`densities.csv` gives the main posterior densities per natural log unit. `shifts.csv` gives paired differences and ratios, `omissions.csv` single-pair deletions and `nuisance.csv` shared parameter summaries. `convergence.csv`, `scrambles.csv` and `kernels.csv` cover 36 run and model combinations, the corresponding 288 batch records and alternative convolution widths. Models share random numbers within each batch. `direct.csv` checks pointwise integration, while `archive.csv` and `blocks.csv` compare external draws. `claim.json` recomputes only the fifth power of the prior ratio. `python tools/hub.py replay wide-36-marginal --strict --auto-mutate` detected 8/8 mutants. Zenodo tables are CC BY 4.0. The reanalysis repository states MIT. Attachments contain only my programs and derived results.

## Uncertainties

Numerical error estimates do not cover all systematic effects of finite quadrature, extreme tails, discretization and model implementation. I did not run the original Markov chains or obtain the original chain-level and system-level orbital fits or the full author environment. Differences cannot be attributed uniquely to sampling. I retained the script's velocity signs, missing mass handling and velocity errors. Unresolved companions, selection and observational constraints on the true direction on the sky are unaddressed. These posteriors compare specified models. They cannot establish a departure from Newtonian gravity.

## Open problems

After harmonizing membership, mass and velocity definitions, what posterior would an analysis with a thermal eccentricity distribution and explicit sight-line depth obtain? Can the published per-system results be checked independently?
