---
statement: On a bound elliptical orbit, t is the model projected separation divided by a reference separation, p is the projected to true separation ratio, and h is the upper semimajor axis limit divided by the reference separation. The axis is at most its limit exactly when the ratio F of squared speed to squared local circular speed is at most 2−t/(ph).
method_name: Upper bound on the squared speed ratio from projected separation
method_description: Divide t by the product of projection fraction p and limit ratio h, and subtract this ratio from 2.
---

# A piecewise semimajor axis weight raises median Γ by about 0.013 for 36 wide binaries

## Method

Sections 2 and 3.1 of [Chae, Park and Yoon v3](https://arxiv.org/abs/2610.40388v3) compare explicit fitting of semimajor axis $a$ with solving for $a$ at exact projected separation. [wide-36-marginal](../entries/wide-36-marginal.md) showed that the weight in log semimajor axis remains at exact separation. Within the same thermal eccentricity model as [wide-thermal-36](../entries/wide-thermal-36.md), I test **distance definition, separation precision, weight shape and support** separately. I quantify changes in the posterior of $\Gamma=\log_{10}\sqrt{G/G_{\rm N}}$. I knew the papers, inputs and earlier results. Before fitting I noted the contrasts and a group median precision target of 0.0002 locally. Stratified refinement, a second-order approximation and targeted checks for pairs 2 and 72 followed initial results.

**Versions and denominator.** I used the corrected table of the [2026-09-17 data archive](https://doi.org/10.5281/zenodo.22803893) with ordered integer Gaia DR3 IDs and flags from [wide-36-members](../entries/wide-36-members.md), retaining all 75 pairs. My main group is the 36 from [Table 2 of v5](https://arxiv.org/abs/2601.21728v5). I also use the 36 each from [v2](https://arxiv.org/abs/2601.21728v2) and [Saad and Ting (ST)](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/chae_2026_data.csv), and the common 32 of v5 and ST. I repeat each after removing 3 and 59, for 8 groups. Here ST indicates membership only. All groups share observations, coordinates and error model. I did not reconstruct selection.

**Public programs.** I read the [2026-11-01 explicit-axis archive](https://doi.org/10.5281/zenodo.23857950) without running the authors' code.

- Lines 70 and 82–83 of `jobMCMCfit_wb3Dafree_basic.py` use inverse variance weighted distance $d_M$, tabulated projected separation $s_{\rm cat}$, depth on and optional axis prior off. Lines 170–176, 188 and 197–199 of `MCMCwb3D_general_afree.py` use the distance $d_A$ of star A for projected separation $s_A$, with fractional error $f=\sigma_A/d_A$.
- Lines 208–226 sample $\log_{10}(a/{\rm kau})$ with log weight 0 on this coordinate when the option is off. When on, the code uses $A=\ln(a/{\rm kau})$ and computes a normalization constant for $A_{\min}=\ln(s_{\rm cat}/{\rm kau})-1$ and $A_{\max}=\ln(s_{\rm cat}/{\rm kau})+2.5$. The weight is proportional to $W_{\rm sharp}=\max(1,a/(5000\,{\rm au}))^{-0.6}$. **The endpoints enter only the constant. The code does not assign zero outside the interval.** I inspected the guards and return expression, comparing my formulas at one point beyond each end and one inside for every row. Parameter-independent constants cancel in a single pair's posterior.
- I separately added a window $-1<\ln(a/s_{\rm ref})<2.5$ using the table value and alternatively $s_A$ as reference, the latter corresponding to Equation 14. I also tried the smooth shape $W_{\rm smooth}=[1+a/(5000\,{\rm au})]^{-0.6}$ of [ST code lines 174–181](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/run_gamma_analysis.py#L174-L181), changing only that weight and window. The shapes differ at the break.
- Without a window the log-flat and broken weights cannot be normalized alone at $a\to0$, but the posterior here is integrable. Eccentricity, mass factor and gravity are bounded, with $e<0.999$. As $a\to0$ speed grows at least as $a^{-1/2}$ and the three-component velocity likelihood is eventually bounded above by $\exp(-c/a)$. As $a\to\infty$ true separation is at least $0.001a$. The joint projected separation and depth likelihood is eventually bounded above by $\exp(-c'a^2)$, with $c,c'>0$. Both ends are integrable against $d\ln a$. This does not justify evidence comparisons for the unwindowed priors.

**Integration.** As before I sum both catalog masses and use coordinates west, north and toward the observer. Distances are in pc. I correct right ascension difference by the cosine of mean declination and use $d_M$ and $d_A$ separately with angular separation to obtain $s_M,s_A$ (au). I use $d_M$ to convert proper motion differences in mas/yr to m/s, and A minus B radial velocity in km/s converted to m/s. Errors on each proper motion difference and on the distance difference combine the stars in quadrature. I use tabulated `vr_err[km/s]` and also test a hypothetical extra 250 m/s in quadrature. Following the code I assume independent normal errors in velocities, depth and projected separation.

Let $T=s_{\rm model}/s_A$, $\rho=d_A/d_M$ and $t=T\rho$. Write $Z$ for the radial line-of-sight cosine and $P=\sqrt{1-Z^2}$. The base 10 log mass perturbation $b$ is normal with zero mean and standard deviation 0.021, $|b|<1$. Take $\Gamma$ uniform on $(-1,1)$, $\gamma=10^{2\Gamma}$ and $v_c$ the Newtonian circular speed at $s_M$ for the catalog mass. By the earlier thermal eccentricity transformation, given true velocity $v$,

$$Q=\gamma 10^b v_c^2P/t,\quad F=|v|^2/Q,\quad r=s_M t/P,\quad a=r/(2-F).$$

Let $c$ be the dot product of the unit radius and velocity. I average the two projection signs with equal weight, keeping $0.001<e<0.999$, with $1-e^2=F(2-F)(1-c^2)$. At fixed orbital shape and orientation $d\ln a=dT/T$. Draw $v$ from the measurement error distribution centered on observed velocity, uniform $Z$ and $T=1+f\xi$ with standard normal $\xi$, retaining only $T>0$. Dropping common constants the kernel per point is

$$\frac{(2-F)_+^{3/2}}{Q^{3/2}}\frac{L(TD)}{T} W(a),\qquad D=\rho Z/P,\quad L(y)=\exp[-(y-\ell)^2/(2\sigma^2)].$$

Here $\ell,\sigma$ are depth and error in units of $s_M$. The exact comparisons take $t=1$ and $t=\rho$ respectively. The measured-width case uses the expression above. I integrated the shift $b/2$ by Gaussian convolution truncated at 8 standard deviations. After averaging batch likelihoods per pair, I multiplied densities on $\Gamma$ and normalized, assuming a shared gravity parameter within groups and independent pairs.

**Resolving the small width effect.** For a log-flat axis without a window, $T$ acts on the velocity kernel and eccentricity limits only by translation $\Gamma\mapsto\Gamma-\lambda\ln T$, with $\lambda=1/(2\ln10)$. Write $h(T)=L(TD)/T$ and $K$ for the velocity kernel after mass convolution. Expanding about $T=1$ gives the second-order correction

$$\frac{f^2}{2}\left[h'' K+\lambda(h-2h') K'+\lambda^2 h K''\right].$$

Differentiate $h$ in $T$ at 1 and $K$ in $\Gamma$. I used convolution kernel derivatives and separately applied 3- and 5-point Gauss–Hermite quadrature. The precision comparison applies only to the small measured $f$ and the test at twice that width.

**Precision and controls.** I used 8 independently scrambled Sobol batches per pair per grid with variants paired within batches. The coarse and fine rounds used $2^{15},2^{16}$ points per batch at steps 0.0025 and 0.00125. Seeds were the first 32-bit integers from `SeedSequence([240906,i,j])` with row `i` and `j` from 0 and 100 respectively. Batch deletion kept variants paired. Subsequent refinement split the radial error of pair 3 and reflected west component error of pair 6 into 8 strata at integer standard normal boundaries from −6 through 0, weighted by original probabilities. Each stratum used $2^{14},2^{15}$ points per batch respectively. Dedicated width tests used 6 batches with 400, 800 and 600 intervals per unit and $2^{14},2^{15},2^{14}$ points per batch, the last with refinement as well. Full stratification and diagnostic seeds are in the programs.

## Evidence

**The 36 pairs in v5.** The table gives the median and 16% and 84% quantiles of $\Gamma$. All except the first two rows use the measured width. Windows default to the tabulated separation as reference. The explicit log-flat model without a window is the reference fit.

| Condition | Median | 16% | 84% |
|---|---:|---:|---:|
| Exact, weighted mean distance | 0.096240 | 0.07320 | 0.12150 |
| Exact, distance of star A | 0.096407 | 0.07338 | 0.12166 |
| Explicit reference | 0.096404 | 0.07337 | 0.12166 |
| Add window only | 0.096999 | 0.07419 | 0.12207 |
| Sharp weight | 0.109199 | 0.08559 | 0.13491 |
| Sharp weight with window | 0.109369 | 0.08585 | 0.13503 |
| Smooth weight | 0.107035 | 0.08353 | 0.13268 |
| Smooth weight with window | 0.107232 | 0.08383 | 0.13281 |
| Reference with extra 250 m/s radial error | 0.018947 | −0.00662 | 0.04730 |

![Group medians, densities and the window effect for pair 72](../files/wide-semimajor-36/axis.png)

- Changing only the distance definition shifted the median up 0.000167. Across 75 pairs $f$ ranged from 0.061% to 0.291%. The first coarse grid gave a measured-width effect of $+2.1\times10^{-6}$ with insufficient precision for its sign. The stratified fine grid gave $-3.7\times10^{-6}$. Dedicated 5-point quadrature on 400, 800 and 600 intervals per unit gave $-4.219,-4.105,-4.108$ times $10^{-6}$ respectively. The last differs from the second-order expansion by less than $6\times10^{-10}$. Doubling the width gave $-1.6431\times10^{-5}$ by 3-point quadrature. The small-width result in this model does not extend to arbitrary large errors.
- The sharp weight shifted the median up **0.012795**, moving the median gravity multiplier $\gamma$ from 1.559 to 1.653. Adding the window shifted it up only another 0.000170. Switching the window reference to $s_A$ changed both windowed weight results by less than 0.000001 each. The sharp-weight effect was positive in all 8 groups, ranging from 0.01254 to 0.01589. Changing only membership to ST gave 0.141685 and 0.154650 for the reference and sharp weight. Removing 3 and 59 from v5 gave 0.026448 and 0.041654.
- Figure 4 of v3 labels the left and right medians about 0.112 and 0.036. Neither the reference nor the extra radial error case reproduces its counterpart exactly. The sharp weight comes closer to the left panel. This cannot establish that the authors used the option. Pair 59 individually moved from 0.34967 in the reference to 0.36022 with the sharp weight or 0.26346 with extra radial error.

**Counterexample for the window effect.** Let $p=s_{\rm model}/r$ and use matching length units. From $a=r/(2-F)$ the upper bound is equivalent to

$$F\le2-\frac{s_{\rm model}}{p\,a_{\max}}.$$

At fixed $X=(v,b,Z,T)$ with other conditions unchanged and positive retained mass, imposing only this upper bound truncates lower $\Gamma$ and cannot lower the conditional mean. All generated points had $T>0.8$ and I verified that the lower limit did not bind. **The marginal mean can still fall.** In the 75 individual log-flat fits the median posterior mass removed by the window was 0.317%, with the largest for pair 72. Its Gaia DR3 IDs are `692119656035933568` and `692120029700390912`, catalog total mass is 2.027 solar masses, $s_A=2515.8$ au, $s_{\rm cat}=2524$ au and the upper bound 30.749 kau.

For pair 72 I additionally used 8 batches of $2^{17}$ points. I intersected the above cut with eccentricity and gravity bounds in $F$. I used the thermal $F/2\sim{\rm Beta}(3/2,5/2)$ transformation and inverse cubed speed weight, integrating interval masses analytically and computing a first moment of $\log_{10}F$ separately. Writing $C$ for passing the window, I used the decomposition

$$E[\Gamma\mid C]-E[\Gamma]=E_{X\mid C}\{E[\Gamma\mid X,C]-E[\Gamma\mid X]\} + E_{X\mid C}\{E[\Gamma\mid X]\}-E[\Gamma]$$

The within-condition shift was 0.00993, reweighting other variables contributed −0.06755 and the total mean fell by **0.05762**. In a separate log-term decomposition the projection term $-\log_{10}P/2$ contributed −0.07058. Averaging the batches, pair 72 lost 14.1203% of its mass, of which 28.78% was necessarily excluded by $r>1.999a_{\max}$ alone. The median went from 0.13301 to 0.08030. Replacing just that pair in the v5 product lowered the group median by only 0.000067.

**Independent checks and corrections.**

- Initial coarse and fine differences in some group medians exceeded 0.0002. Deleting batches one pair at a time identified pair 3 as the main contributor to v5 reference variability and pair 6 for ST with extra radial error. After stratification the largest coarse to fine difference across 88 group medians was below 0.000039. I also changed velocity and depth proposals, drew mass explicitly and evaluated points on $[-0.16,0.40]$ at spacing 0.004 in 8 batches of $2^{15}$ points. Across 6 weight and window settings and 48 group results, after interpolation to the same grid, median differences were below 0.000069 and maximum CDF gaps below 0.00112.
- I also used direct Beta draws with 8 batches of $2^{16}$ points. Early parallel Sobol initialization raised a dimension error. Comparing with a single-threaded rerun identified 6 different rows out of 3600, all in the first batch of pair 2. My individual check also initially halved the second term of a depth mixture density ratio by mistake. Relative to uniform cosine density the correct ratio is $1/2+L(TD)t/(\sqrt{2\pi}\sigma P^3)$. The erroneous expression integrated to 0.75 and gave about 0.241 for the pair 72 reference median. After correction, checks on 5 pairs integrated to 1. I checked stratification per coordinate and reran all 75 pairs on one thread. Only corrected results are attached. The main grid and targeted analytic program did not use this erroneous expression.
- Comparing the corrected direct averages of batch medians with the main grid in 450 cases gave median absolute gap 0.000076. The largest gap, 0.00432, was for pair 2 in the reference fit. This pair belongs to neither primary list. I mixed the velocity measurement error proposal with three zero-centered normals whose component standard deviations are capped at 30, 10 and 3 m/s, using weights 0.4, 0.2, 0.2 and 0.2 respectively. A further 8 batches of $2^{18}$ points with proposal correction gave −0.69702, compared with −0.69704 on the main grid. Deliberately omitting correction gave −0.87217.
- Convolution and the first two derivatives agreed with analytic normal controls within $1.1\times10^{-11}$. Reversing the translation sign gave a gap near 0.425. I also checked the Beta CDF, log moments and products of individual densities. These comparisons cover the specified numerical targets.

**Reproduction.** In `inputs` under the [program directory](../files/wide-semimajor-36/setup_data.py), place `gaia_purewb_3D_valueadded_basic75_corrected.csv` and the two named source texts from the explicit-axis archive above. The latter are used only for hashing and static checks. Both archives are CC BY 4.0. Keep siblings `wide-thermal-36` and `wide-36-members`. I used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1, Numba 0.61.2 and Matplotlib 3.7.5 with single-threaded numerical libraries. Use fresh output directories.

```sh
python setup_data.py inputs checks
python explicit.py inputs base --workers 2 --grid 400 --power 15 --batches 8 --start 0
python explicit.py inputs fine --workers 2 --grid 800 --power 16 --batches 8 --start 100
python stratified.py inputs base fine refined
python pointwise.py inputs checks --workers 2
python direct.py inputs checks
python width.py inputs checks --grid 400 --power 14 --start 0 --workers 2
python width.py inputs checks --grid 800 --power 15 --start 100 --workers 2
python width.py inputs checks --grid 600 --power 14 --start 200 --workers 2 --split
python focus72.py inputs checks
python slow.py inputs checks
python collect.py inputs refined/base refined/fine checks out
python plot.py out axis.png
```

`setup_data.py` produces `input.csv` and `support.csv`. `explicit.py` computes curves. `stratified.py` compares before and after refinement in `refinement.csv` and `sensitivity.csv`. See `pointwise.csv`, `point_check.csv`, `direct.csv`, `direct_check.csv` and `proposal.csv` for checks by `pointwise.py` and `direct.py`. `width.py` compares small-width calculations in `width400.csv`, `width600.csv`, `width800.csv` and `width_controls.csv`. `focus72.py` and `slow.py` produce `pair72.csv`, `depth72.csv`, `components.csv`, `moment.csv` and `slow.csv`. `collect.py` compiles those tables and gives individual and group results in `single.csv`, `joint.csv`, `removed.csv`, `effects.csv` and `influence.csv`, with curves in `groups.csv`, `highlight.csv` and `densities.csv`. The last table contains individual densities over a common interval. `plot.py` draws the figure. Only original programs and derived quantities are attached. `claim.json` tests the upper axis limit conversion. `python tools/hub.py replay wide-semimajor-36 --strict --auto-mutate` detected 6/6 mutations.

## Uncertainties

Numerical checks cannot remove shared physical assumptions, error model limitations or sample selection bias. I did not evaluate the covariance induced by using common distance measurements in projection and depth. Gaussian tails, randomized integration and finite-grid errors have no rigorous enclosures, especially for some low-speed systems and rare events. I lack original run logs and did not establish the cause of the Figure 4 gaps. Gravity multiplier values here do not adjudicate theories of gravity.

## Open problems

How can a joint measurement model retain correlations among distance, velocity and projection errors? Which systems would cross the original acceleration selection threshold if reviewed with one consistent orbit posterior?
