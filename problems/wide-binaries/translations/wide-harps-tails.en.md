---
statement: Let F be speed squared divided by local circular speed squared, z and q the line-of-sight components of the unit radius and velocity, and c their dot product. The line-of-sight component of the Keplerian eccentricity vector is F(z−cq)−z.
method_name: Line-of-sight component of the eccentricity vector
method_description: Subtract the dot product times the line-of-sight component of the velocity direction from that of the radius direction, multiply by the squared speed ratio and subtract the line-of-sight component of the radius direction.
---

# Within inclination sectors, the archive for pair 17 matches an angular subset and nonnegative draws for pair 22 occupy two columns

## Method

[wide-harps-32](../entries/wide-harps-32.md) found that the sparse tails for pairs 17 and 22 among 32 pilot binaries influence the density product of the 24 high-acceleration pairs. I ask whether restricting inclination or orbital angles reproduces their archived distributions. I knew both $\Gamma$ series and wrote a local plan to compare inclination, phase, projection and speed factors before obtaining the remaining parameters. The specific angular conditions, column influence and conservative bounds below were exploratory after inspecting the joint draws.

**Data.** Numbers follow Table 2 of [Chae's HARPS paper v6](https://arxiv.org/abs/2508.11996v6). I study only the generalized gravity solution with thermal eccentricity. The discussion of bimodal phase for pair 17 on page 7 and of differences from other orbital solutions for pair 22 on page 10 concerns fixed Newtonian gravity and does not transfer directly. I used the perspective-corrected catalog, corresponding grid solution and six `general_run2` parameter arrays per pair in `HARPS.zip` from [Zenodo v2](https://doi.org/10.5281/zenodo.17113129), retaining all 2000000 rows per pair. I read byte ranges per member, checked CRCs, offsets and sizes and recorded decompressed SHA-256 hashes. The full archive MD5 was unchecked. I read `log_prior`, `log_likelihood` and `run_emcee` in `MCMCwb3D_general.py` without executing the author's code.

| Pilot ID | Gaia DR3 A | Gaia DR3 B | Catalog total mass (solar masses) | Projected separation (au) |
|---:|---:|---:|---:|---:|
| 17 | 6224633983987511552 | 6224633983987510528 | 1.73 | 379.320 |
| 22 | 4109030160308317312 | 4109030160308320128 | 1.44 | 30.177 |

I use the target and units of [wide-harps-53](../entries/wide-harps-53.md). Inverse variance weighted distance in pc converts proper motion differences to m/s in coordinates west, north and toward the observer. Component and distance difference errors combine both stars in quadrature, with an extra 40 m/s in quadrature for the radial component and independent normal errors on all four quantities. Let $s$ denote projected separation, $P=s/r=\sqrt{1-Z^2}$, $Z$ the line-of-sight component of the unit radius, and $\ell=Z/P$. With observed sky unit direction $u$, use $\hat r=(\epsilon P u_x,\epsilon P u_y,Z)$ with equal prior weight for both $\epsilon$. Define $v_c$ as Newtonian circular speed at $s$ using the catalog mass, $b=\log_{10} f_M$, $\Gamma=\log_{10}\sqrt{G/G_{\rm N}}$, $S=|v|^2/v_c^2$, $R=S10^{-b}$ and $F=R/(P10^{2\Gamma})$.

**How angles restrict speed.** Use inclination $i$, periapsis direction $\omega$ and true anomaly $\nu$ in degrees. The prior allows $|i|<180$, $|\omega|,|\nu|<360$. Off null boundaries, either positive angle can be reduced by 360, giving 4 equally weighted representations of the two angles. The rotation in [wide-harps-starts](../entries/wide-harps-starts.md) gives the projection sign as that of $u_x\cos(\omega+\nu)+u_y\cos i\sin(\omega+\nu)$. Define

$$\eta=\operatorname{atan2}(u_y\cos i,u_x),\qquad k=\operatorname{round}[(\omega+\nu-\eta)/360].$$

When $\epsilon=+1$ the sum lies within 90 degrees of $\eta+360k$. Take $-90<i<0$ for pair 17 and $-180<i<-90$ for pair 22. Further restrict to $\epsilon=+1,\ Z<0$. Then $Z=-\sin i\sin(\omega+\nu)$ places the positive principal value of the sum between 180 and 360. Since $u_x>0$ and the projection is positive, this principal value gives $k=1$. With both angles positive an extra turn in the sum gives $k=2$.

Write $c=\hat r\cdot\hat v$ and $q=\hat v_z$. The eccentricity vector $\mathbf E=v\times(\mathbf r\times v)/(GM)-\hat r$ gives

$$E_z=(F-1)Z-Fcq=-e\sin i\sin\omega.$$

- For pair 17, $k=2$ requires both angles above 180 degrees, and the converse holds. Since $e\sin\nu=F c\sqrt{1-c^2}$, this is equivalent to $c<0$ and $E_z<0$ for the positive representation. It requires $Z-cq<0$ and $F>Z/(Z-cq)$, directly excluding some small-$F$, large-$\Gamma$ orbits.
- Pair 22 has $k=1$ with both angles positive and $\nu<180$ in the archive. Under the above conditions this is equivalent to $c>0$ for the positive representation. Then $\nu$ is below the positive principal value of the sum, and positive $\omega$ is their difference. This adds no threshold on $F$. I separately tested requiring just the specified $k$ on the same slice using multiplicities among all 4 representations.

**Two calculations.**

1. I sampled from velocity errors, the mass prior, uniform $Z$ and sign, and $F/2\sim{\rm Beta}(3/2,5/2)$ with weight $S^{-3/2}L(Z)$. Here $L$ is the depth likelihood with peak 1. I imposed $0.001<e<0.999$, $|\Gamma|<1$ and $|b|<1$, drawing $b$ from a zero-mean normal of standard deviation 0.021. I inverted the angles and enumerated 4 representations to check multiplicities. Each pair used 8 batches of $2^{18}$ scrambled Sobol points seeded from `SeedSequence([22171, i, batch])` with pilot number `i` and batches from 0.
2. I used cross products and the geometric inequalities directly without solving for either orbital angle. I solved $1-e^2=F(2-F)(1-c^2)$ for the allowed intervals and intersected them with the $\Gamma$ and geometry limits. With $F=1-\cos\theta$ and $\theta$ here in radians, the base density $2\sqrt F(2-F)^{3/2}/\pi$ gives cumulative probability $(\theta-\sin\theta\cos\theta+2\sin^3\theta/3)/\pi$. I integrated out $F$ analytically and summed both signs. I mixed uniform $Z$ and uniform $\sqrt{1-|Z|}$ with random sign in equal proportions, dividing by the proposal density ratio. Each pair used 12 batches of $2^{17}$ points with `SeedSequence([24032, batch, i])`.

**Conditional lower bound for pair 22.** I used the previous 8 standard deviation box and its exterior bound. Within the box $S<1$, $0.0132<R<0.0453$ and $1-c^2>0.49$. Rational intervals from the public decimal table also give $0.632<u_x<0.634$, $0<u_y<0.775$, and in m/s, $v_x>885$, $-252<v_y<0$ and $-561<v_z<80$.

- Negative obtuse inclination requires $\epsilon=+1$ and $\ell<u_xv_z/v_x<0.06$. Taking $-0.96\le Z\le-0.40$ ensures this, with $P\ge0.28$. For $-0.96\le Z<0$, $u_xv_x+u_yv_y>(24/7)80$ and $|\ell|\le24/7$, so $c>0$ and exactly one representation gives $k=1$. The remaining length 0.04 allows at most two. For inclination alone, the allowed $Z$ length is at most 1.06. Adding negative depth and the specified $k$ gives total length at most 1.04 counting per representation. Requiring both angles positive and outward motion also satisfies this bound.
- The measured depth $d$ and error $\sigma$ are in units of $s$. We have $d<-30$, $|d|/\sigma<0.75$ and $L(Z)\ge L(0)>0.75$ on the selected segment. The common in-box factor includes the integral of $S^{-3/2}$ over mass and velocity, exceeding 0.99. With projection sign, uniform cosine and angle copies the common factor is at least $0.99/16$. The exterior scaled contribution is below $1.2\times10^{-8}$. Hence a conservative coefficient is $0.70<0.75/(1.06+16\times1.2\times10^{-8}/0.99)$.
- Split selected $|Z|$ into 56 cells of width 0.01. At each left endpoint $a$ take $l=0.0022$ and $h=0.0132\,10^{-2t}/\sqrt{1-a^2}$. Then $l\le F\le h$ ensures both eccentricity limits and $t\le\Gamma<1$ for $t$ equal to 0, 0.02 and 0.10. Sum $0.01\times4(2-h)^{3/2}(h^{3/2}-l^{3/2})/(3\pi)$ over the cells and multiply by 0.70 to give a common conditional probability lower bound for the three restrictions.

## Evidence

**Angular selection brings pair 17 close to the archive. A tail gap remains for pair 22.** All draws of both pairs meet the angular conditions above. The angle sums range from 582.60 to 620.41 degrees and from 219.52 to 287.20 degrees respectively. Each $k$ matches its public grid solution. Medians below use direct draws and model tail probabilities use the analytic integral over $F$. The last column is the maximum absolute $\Gamma$ CDF gap from the archive.

| Pilot ID | Condition | Median | $\Pr(\Gamma\ge0)$ | $\Pr(\Gamma\ge0.02)$ | Max gap |
|---:|---|---:|---:|---:|---:|
| 17 | Archive | −0.11458 | 0.003721 | 0.000531 | 0 |
| 17 | Full model | 0.02044 | 0.546017 | 0.500884 | 0.59407 |
| 17 | Inclination only | 0.05139 | 0.616896 | 0.570218 | 0.66515 |
| 17 | Add depth, projection and angles | −0.11490 | 0.003679 | 0.000538 | 0.00324 |
| 22 | Archive | −0.67552 | 0.001261 | 0.000085 | 0 |
| 22 | Full model | −0.68004 | 0.009055 | 0.007922 | 0.01852 |
| 22 | Inclination only | −0.66544 | 0.010634 | 0.009319 | 0.02267 |
| 22 | Add depth, projection and angles | −0.66544 | 0.010634 | 0.009319 | 0.02267 |

![Cumulative distribution, upper tail and column influence in the archive](../files/wide-harps-tails/tails.png)

- For pair 17 under the last restriction, all 13 marginal distributions have maximum CDF gaps below 0.0047. Including the angle copy probability, this region accounts for only about 0.998% of the full posterior. Both algorithms give $\Gamma\ge0$ probabilities in the region of 0.003809 and 0.003679, with batch standard errors 0.000132 and 0.000013 respectively. The full model minus archive gap in mean $\Gamma$ is 0.17590, of which the $-\log_{10} F/2$ term contributes 0.15910. Requiring just $k$ along with inclination, negative depth and positive projection gave the same results as the full angular selection for both pairs in these samples.
- The three lower bounds for pair 22 are **0.00134248, 0.00116493 and 0.00065333**, versus archived frequencies 0.0012605, 0.000085 and 0. Among draws with $\Gamma\ge0$, the fraction with $P<0.2$ is 96.15% in the archive and 29.26% in the restricted model. The fractions with $F<0.10$ are 3.85% and 79.53%. These events may overlap.
- Exact-repeat locations at lags 199, 200 and 201 agree across all six parameters. Lag 200 gives 29606 and 613617 repeats respectively in 1999800 comparisons per pair. Both adjacent lags give 0. Guided by the program default of 200 walkers I reshaped in stored order to 10000 rows by 200 columns. For pair 17 the 7441 nonnegative values span every column, with a maximum of 89 in one. Of 2521 for pair 22, 2424 are in column 35 and 97 in column 197 (counting from 0), with only 217 and 15 distinct values respectively. All 170 entries at or above 0.02 occur in the former column with just 13 distinct values.
- I held the other 23 high-group archive curves fixed and used the original 0.001 bins and Gaussian standard deviation 0.0025. Omitting one column at a time from the target pair shifts the combined median by at most 0.000062 in absolute value for pair 17. Omitting column 35 for pair 22 moves it from −0.00334 to −0.02302 and additionally omitting column 197 gives −0.04322. Varying only the target curve's smoothing standard deviation across 6 settings from 0 to 0.020, omitting its highest-count column always lowered the group median for pair 22. This is a sensitivity diagnostic. I do not recommend deleting samples.
- Taking every 17th entry gives 117648 velocity residual checks per pair. Cyclically offsetting only $\Gamma$ by one increases median velocity chi-square from 2.36 and 2.36 to 158.33 and 5533.63. Taking every 7th of those gives 16807 per pair. Reducing $\omega$ by 360 degrees lowers every $k$ by 1 with all log-target changes below $6\times10^{-12}$. The analytic CDF agrees with the incomplete Beta function to within $7\times10^{-16}$ on 8193 points. Incorrect symmetry gives a discrepancy of 0.424.

**Reproduction.** Under `inputs` in the [attachment directory](../files/wide-harps-tails/states.py), place `gaia_purewb_3D_valueadded_harpscorr_perspective.csv`, `gaia_purewb_3D_valueadded_harpscorr_perspective_gridsol_general.csv` and 12 arrays named according to `file` in `members.csv`. One may substitute `HARPS.zip` for the arrays. I used the former, with 0-based inclusive byte ranges including local headers. The source data are CC BY 4.0. Only original programs and derived results are attached. Keep siblings `wide-harps-32`, `wide-harps-starts`, `wide-harps-53`, `wide-thermal-36` and `wide-36-members`. I used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1, Numba 0.61.2 and Matplotlib 3.7.5.

```sh
python compare.py inputs out
python integral.py inputs out
python columns.py inputs out
python certify.py inputs out
python plot.py out tails.png
```

`states.py` checks inputs and calculates angles and orbital quantities. `compare.py` outputs `diagnostics.csv`, `summary.csv`, `batches.csv`, `marginals.csv`, `terms.csv`, `tails.csv` and `curves.csv` covering controls, distributions, batches, decomposition and tails. `integral.py` outputs the analytic reduction in `integrated.csv`, `quadrature.csv` and `integral_tests.csv`. See `lags.csv`, `occupancy.csv`, `columns.csv`, `delete.csv` and `leverage.csv` for repeats, concentration and column omissions from `columns.py`. `certify.py` produces `intervals.csv` and `certified.csv` with integer scales in the headers. `plot.py` produces the plot. `claim.json` checks only the eccentricity vector identity. `python tools/hub.py replay wide-harps-tails --strict --auto-mutate` detected 7/7 mutations.

## Uncertainties

I selected the two pairs based on the earlier discrepancies. Agreement within an angular subset cannot uniquely identify a sampling mechanism. Column numbers identify storage positions only and cannot guarantee actual walker identities. Draws are dependent. Column and batch diagnostics give no independent binomial significance. Both integration and conservative bounds are conditional on the chosen model, errors and inputs, with no formal verification of the programs. I lack the exact historical configuration and initial ensemble and have not adjudicated astrophysical explanations.

## Open problems

With the initial physical orbits fixed, could rewriting either or both angles as equivalent negative angles change the long-run angular coverage, nonnegative tail and high-group product?
