---
statement: In a thermal eccentricity orbit model, an independent proposal from the measurement errors and orbit variables gives a Metropolis ratio equal to the cube of the current-to-proposed speed ratio when both states lie inside support with equal depth likelihoods.
method_name: Independence proposal ratio at equal depth likelihood
method_description: Cube the ratio of current speed v to proposed speed w to obtain the acceptance ratio before comparing it with 1.
---

# A binary fit retains starting effects after 400000 sweeps and one extra proposal per sweep recovers two target summaries

## Method

[wide-harps-53](../entries/wide-harps-53.md) found large discrepancies in weights on inclination ranges between the public draws of the first HARPS binary and the posterior calculated from the published model. Here I run a controlled experiment with an independent implementation. If 400000 sweeps suffice to forget initialization, second halves from different starting regions should give similar results. If walkers move well within just one range, acceptance or chain length alone may fail to flag the problem.

Knowing the preceding results, I specified starting comparisons, run lengths and controls locally before simulation. A short test of 20000 sweeps preceded formal comparisons with 8 sets of seeds. After the first 8 long runs I specified an additional proposal experiment, initially for the grid start and later extended to the other two starts. There was no public preregistration. The 80 formal runs include 48 ordinary runs, 24 using the corrected new proposal and 8 deliberately omitting its correction. All use just one binary.

**Fixed target.** Follow section 2 of [Chae's pilot paper v6](https://arxiv.org/abs/2508.11996v6) and `MCMCwb3D_general.py` and `jobMCMCfit_wb3Dany_one.py` in the [associated archive v2](https://doi.org/10.5281/zenodo.17113129). Use the previous 32-row perspective-corrected table, selecting pilot pair 1, later 53, by integer Gaia DR3 IDs `2776055105362407680` and `2776054899203977728`. Tabulated masses sum to 2.18 solar masses. The inverse-variance weighted distance in pc gives projected separation 4829.096 au. Use three relative velocities in m/s toward west, north and observer. Combine component errors for proper-motion and depth differences in quadrature, adding 40 m/s in quadrature for radial velocity difference. All four likelihoods are independent normals.

The six coordinates are eccentricity $e$, signed inclination $i$, periapsis direction $\omega$, true anomaly $\nu$, decimal log mass multiplier $b$ and gravity parameter $\Gamma=\log_{10}\sqrt{G/G_{\rm N}}$. Angles are stored in degrees and converted to radians for trigonometry. Use principal arctangent for rotation about the sight line. With $\chi^2$ the sum of squared standardized residuals on the four measurements, log target density up to a constant is

$$-\tfrac12[\chi^2+(b/0.021)^2]+\ln e+\ln|\sin i|+\tfrac32\ln(1-e^2)-2\ln(1+e\cos\nu).$$

Take $0.001<e<0.999$, $|i|<180^\circ$, $|\omega|,|\nu|<360^\circ$ and $|b|,|\Gamma|<1$. The preceding work bounds the $\Gamma$ median between 0.088 and 0.100 and posterior weight of positive acute inclination $0<i<90^\circ$ between 4.11% and 5.25%. Use both checks. Sector boundaries are −90, 0 and 90 degrees. These intervals enclose exact target summaries. Finite-chain estimates fluctuate.

**Ordinary experiment.** I implemented the stretch update following [Foreman-Mackey et al. equations 8–10 and algorithm 3](https://doi.org/10.1086/670067) and the [emcee move description](https://emcee.readthedocs.io/en/v3.1.2/user/moves/). Each sweep randomly splits 200 walkers into two equal groups, updates one then the other, and uses a uniform partner $Y$ from the complementary group for each walker. At $X$ propose $Y+z(X-Y)$ with $z=(1+U)^2/2$ for uniform $U$ on the unit interval. Multiply the target density ratio by $z^5$ and cap acceptance probability at 1. I did not run emcee or the authors' programs.

- The grid start uses the public free-gravity solution $(0.925,87.5,22.5,247.5,0,0.5)$. A different local start uses measured velocity, depth 0, positive sky sign and $F=0.75$, giving $i\approx-53.58^\circ$ by inversion. Add independent normal perturbations with standard deviation 0.01 to each coordinate at both starts.
- For dispersed starts, generate 65536 candidates by the previous change of variables, resample 200 without replacement by weight, invert to orbital coordinates and choose a random equivalent copy of each periodic angle. These starts exploit an approximate posterior already available and cannot evaluate blind initialization.
- Warm up for 10000 sweeps per group, discard 5000 and retain every 15th sweep thereafter. Compare continuing from the endpoint with restarting near coordinate medians using standard deviation 0.001 as in the public code. Each main run uses 400000 sweeps, discards 200000 and keeps every 20th, giving 2000000 correlated samples. Summarize every 10000 sweeps. Replicates run from 0 to 7 and grid, dispersed and other starts use indices 0, 1 and 2. `SeedSequence([78123, index, replicate])` gives initialization, warmup, restart and main seeds. Paired runs share random numbers for main updates.

**Additional proposal.** After each ordinary sweep of a restarted ensemble choose one uniform walker and attempt an orbit independent of its old position. Let $P=s/r$ be projected over true separation and $\ell$ depth in units of $s$. As in the preceding study, draw velocity $v$ from the measurement errors, $b$ from its prior, uniform sight-line cosine, equiprobable sky signs and $F/2\sim\mathrm{Beta}(3/2,5/2)$. Infer $\Gamma$ from $F=|v|^2/(v_c^2 P10^{2\Gamma+b})$ with Newtonian circular speed $v_c$ at projected separation. The angular momentum normal determines signed inclination and the node rotation. Invert for the remaining angles. Reject outside the prior bounds.

With proposal density $q$ and target $\pi$, the previous change of variables gives $\pi/q$ proportional to $w=L(\ell)(|v|/v_c)^{-3}$ with depth likelihood $L$. Thus acceptance with $\min(1,w_{\rm new}/w_{\rm old})$ equates forward and reverse probability flows. This adds 1 candidate per 200 ordinary proposals. I did not equalize runtime. Additional seeds use `SeedSequence([100220, index, replicate])`. For the grid case I also deliberately accept every in-range candidate using identical proposals.

## Evidence

Each row gives minima to maxima across 8 runs. The last column counts runs with both summaries inside the earlier bounds.

| Start | Update | Median $\Gamma$ | Positive acute share (%) | Both inside |
|---|---|---:|---:|---:|
| Grid | Continue | 0.30676–0.32099 | 91.18–98.33 | 0/8 |
| Grid | Restart | 0.31215–0.31778 | 94.53–97.83 | 0/8 |
| Other | Continue | 0.07095–0.07548 | 0–0 | 0/8 |
| Other | Restart | 0.07002–0.07703 | 0–0 | 0/8 |
| Dispersed | Continue | 0.08827–0.10072 | 4.08–6.67 | 2/8 |
| Dispersed | Restart | 0.07551–0.10041 | 0–6.95 | 0/8 |
| Grid | Weighted | 0.09241–0.09588 | 4.57–5.05 | 8/8 |
| Other | Weighted | 0.09376–0.09583 | 4.74–5.01 | 8/8 |
| Dispersed | Weighted | 0.09404–0.09585 | 4.62–4.96 | 8/8 |
| Grid | Unweighted | 0.09327–0.09602 | 2.75–2.90 | 0/8 |

![Medians and inclination shares by run with expanded axes for the additional proposals](../files/wide-harps-starts/starts.png)

- Grid restart ranges for median and acute share cover the archived 0.31717 and 96.75% respectively. Among 40000000 ordinary updates in each retained half, only 16 to 24 changed sectors, with only 12 to 14 walkers changing sector despite acceptance from 24.40% to 25.81%. All 16 runs from the other local start had zero retained sector changes. Results cluster tightly and separately by start.
- Dispersed starts ended warmup with positive acute shares of 3% to 8.5%. After recentering, this share at main initialization was either 0 or 100%. Even direct continuation after dispersed starts put only 2/8 inside both bounds. The ordinary protocols totaled 2/48.
- In the 24 weighted runs, of 200000 additional attempts per retained half, 167588 to 168238 were accepted and 91714 to 92652 changed sector. In each run all 200 walkers changed sector through the new move. Median ranges were 0.09241 to 0.09588 and positive acute shares were 4.57% to 5.05%. All 8 unweighted runs put the median inside the reference range but had deficient acute shares. More transitions alone cannot ensure the correct target.

**Implementation checks.** Against a separate direct inverse-trigonometric calculation at 12290 points, prediction and log density discrepancies scaled by $1+|x|$ were each below $10^{-11}$. Inverting and projecting 4096 states recovered velocity and depth ratio to within $5\times10^{-11}$ numerically. A vectorized comparison over 64 single sweeps and 12800 updates gave identical coordinates. Omitting $z^5$ changed 105 final positions. A standard six-dimensional normal control initialized with normal mean 4 and standard deviation 1.5 used 30000 sweeps with 10000 discarded. Maximal element discrepancies from a zero mean vector and identity covariance were within 0.00853 and 0.00566 respectively.

At 4096 points use complex step $10^{-20}$ for the six-dimensional Jacobian from native coordinates to $(v/v_c,Z,F,b)$ with sight-line cosine $Z$. Under the constants dropped in `balance.py`, $\ln(\pi/q)-\ln w$ should be $-\ln[(\ln10)(\pi_{\rm circ}/180)^3]$, with $\pi_{\rm circ}$ the circle constant. Its maximum error and the largest paired forward versus reverse log flow gap were below $3.3\times10^{-12}$. Dropping the speed term or all corrections gave median absolute log flow differences 0.179 and 0.253. Forcing rejection of the extra proposal recovered identical controls for 1000000 ordinary updates. I reran all four grid protocols at replicate 0 with one worker and obtained identical segment results and summaries.

**Reproduction.** Keep `wide-harps-53`, `wide-thermal-36` and `wide-36-members` beside the [program directory](../files/wide-harps-starts/runs.py). Place `gaia_purewb_3D_valueadded_harpscorr_perspective.csv` and `gaia_purewb_3D_valueadded_harpscorr_perspective_gridsol_general.csv` in `inputs`. Use new output directories. Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1, Numba 0.61.2 and Matplotlib 3.7.5.

```sh
python controls.py inputs tests
python balance.py inputs tests
python runs.py inputs main --rep 8 --workers 2
python refresh.py inputs extra --workers 1
python refresh.py inputs alts --workers 2 --configs other dispersed --version 1
python collect.py main extra alts tests out
python plot.py out starts.png
```

`pilot.py` defines observations, density and inversion. `stretch.py` implements the ordinary move. `runs.py` outputs `runs.csv`, `initial.csv`, `trajectory.csv` and `transitions.csv` for run summaries, starts and seeds, paths and sector transitions. `refresh.py` adds the independent proposal with results in `extra.csv`, `extra_trajectory.csv` and `extra_flow.csv`. `controls.py` and `balance.py` output `controls.csv` and `balance.csv`. `collect.py` checks counts, pairing and blocks and provides `check.csv`, `summary.csv` and `paired.csv`. `plot.py` draws the figure. `claim.json` recomputes only the independence ratio at equal depth likelihoods. `python tools/hub.py replay wide-harps-starts --strict --auto-mutate` detected 4/4 mutants. Source archive CC BY 4.0. Only my programs and derived quantities are attached.

## Uncertainties

These finite experiments show that initialization can produce a shift similar to the archived one in this implementation. Actual starting states, versions, seeds and complete logs of the original work are unavailable to me. Historical attribution remains open. Agreement on two summaries cannot establish full convergence. The independence proposal exploits a special simplification of the thermal distribution. Other eccentricity priors, strong depth constraints or different measurement errors may require new derivations or make the method inefficient. This example alone cannot serve as evidence about gravitation.

## Open problems

In the pilot's high- and low-acceleration samples, how close are combined posteriors from independent integration and archived draws?
