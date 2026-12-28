---
statement: Normalize the angle sums of two walkers in the same half-turn interval to positions p and q. For stretch factors between 1/2 and 2 the proposed normalized position is q+z(p−q), strictly between −1 and 2.
method_name: Stretch proposal inside a common half turn
method_description: Multiply the difference of the current value p and the reference q by the stretch factor z and add the reference value.
---

# Rewriting starting angles by full turns spans about 0.19 in the median gravity parameter for pair 17

## Method

[wide-harps-tails](../entries/wide-harps-tails.md) found that the archive for pair 17 resembled an angular subset of the model. That explanation left the sparse tail of pair 22 unresolved. Here I hold physical starting orbits and all measurements fixed and **change only equivalent angle representations** to test finite-run sensitivity to angle boundaries. Two additional moves test whether both individual distributions and group products can be recovered. I had seen the archives, grids and previous initialization tests. Before running new chains I recorded the comparisons, repetitions and directional predictions locally. I expected strong median sensitivity for pair 17 and smaller median differences but unstable tails for pair 22. There was no public preregistration. Long runs with common numerical coordinates, the half-turn bound and transition-by-transition replay followed initial discrepancies.

**Observations and model.** I use the numbering of [Chae's HARPS pilot paper](https://arxiv.org/abs/2508.11996v6). Among 32 binaries I chose the two above plus pair 1 as a control with integration bounds in [wide-harps-53](../entries/wide-harps-53.md). All three use the perspective-corrected table and generalized gravity grid of the [2025-09-13 archive v2](https://doi.org/10.5281/zenodo.17113129). The table gives ordered Gaia DR3 keys, summed catalog masses and grid starts $(e,i,\omega,\nu,b,\Gamma)$. Here $i$ is signed inclination, $\omega$ the periapsis direction and $\nu$ true anomaly, in degrees.

| Pilot ID | A | B | Solar masses | Start |
|---:|---:|---:|---:|---|
| 17 | 6224633983987511552 | 6224633983987510528 | 1.73 | (0.925, −47.5, 257.5, 347.5, 0, −0.2) |
| 22 | 4109030160308317312 | 4109030160308320128 | 1.44 | (0.925, −157.5, 87.5, 177.5, 0, −0.3) |
| 1 | 2776055105362407680 | 2776054899203977728 | 2.18 | (0.925, 87.5, 22.5, 247.5, 0, 0.5) |

I use the six-dimensional target and my implementation from [wide-harps-starts](../entries/wide-harps-starts.md). Inverse variance weighted distance (pc) gives projected separation (au) and velocities from proper motion differences (m/s). Coordinates point west, north and toward the observer. The three velocity errors and depth error are independent normals with the two stars' errors combined in quadrature and an extra 40 m/s in quadrature in the radial component. Priors are thermal on $0.001<e<0.999$, weighted by $|\sin i|$ for $|i|<180$, uniform in periapsis direction and time phase, with $|\omega|,|\nu|<360$. Total mass is multiplied by $10^b$ where $b$ is a zero-mean normal of standard deviation 0.021 with $|b|<1$. The common quantity of interest $\Gamma=\log_{10}\sqrt{G/G_{\rm N}}$ is uniform on $(-1,1)$. I did not run the paper authors' code.

**Paired experiment.** For each pair I used 8 seed sets from `SeedSequence([230728,i,r]).generate_state(6)` with `i` the pilot ID and `r` the replicate from 0. The 6 integers drive initial perturbations, pilot, restart perturbations, main stretch steps, independent orbits and extra move selections respectively. Each set shares a pilot. I perturbed every grid coordinate of 200 walkers with independent normals of standard deviation 0.01. Following [Foreman-Mackey et al., Equations 8–10 and Algorithm 3](https://doi.org/10.1086/670067) I randomly partitioned walkers in equal halves, updating each against the other in turn with stretch parameter 2. After 10000 pilot sweeps I discarded 5000 and took every 15th, restarting around coordinate medians with independent perturbations of standard deviation 0.001.

Before the main run I used original angles, subtracted 360 from $\omega$ alone, subtracted 360 from $\nu$ alone, or subtracted 360 from both. These represent identical orbits per walker and all satisfy prior bounds. I compared three methods per representation, giving $3\times8\times4\times3=288$ runs. Each ran for 400000 sweeps and saved all walkers every 20th sweep in the last 200000, giving 2000000 $\Gamma$ values. All runs use stretch updates and share proposal randomness within matched sets. I excluded 9 short trials of 40000 sweeps (replicate 100, original angles) from the results.

1. **Stretch.** Each sweep updates only the two halves above.
2. **Add a copy move.** After each sweep choose one random walker and independently change either angle to its other legal representation 360 degrees away with probability $1/2$. The 4 equiprobable combinations preserve the conditional distribution almost everywhere.
3. **Add an orbit proposal.** After each sweep choose one random walker for the earlier independent Metropolis update of a whole orbit. Draw velocities and mass using measurement errors and the mass prior, a uniform radial line-of-sight cosine $Z$ and equiprobable projection sign. With $F$ the ratio of squared speed to squared local circular speed, propose $F/2\sim{\rm Beta}(3/2,5/2)$. Invert the angles and choose copies uniformly. Reject outside support. Otherwise accept with the smaller of the new-to-old $L(Z)/|v|^3$ ratio and 1, where $L$ is the depth likelihood.

**Half-turn restriction.** Write $s=\omega+\nu$. When all walkers have $s$ in the same open interval $(180j,180(j+1))$, let $p=s/180-j$ for the current walker and $q$ for its partner. Since the same stretch factor $z$ acts on both angles, the proposed normalized position is

$$p'=q+z(p-q),\qquad z=(1+U)^2/2,\quad 0<U<1.$$

For $z\le1$ this is a convex combination. For $1<z\le2$ we have $1-z<p'<z$. Hence $-1<p'<2$, reaching at most an adjacent half turn. **If no walker accepts a state with opposite or zero $\sin s$, all walkers stay in the original half turn**, by induction over updates. The stretch range matters. Taking $p=31/32,\ q=1/32,\ z=9/4$ gives $137/64>2$. I also tested both positions from $1/32$ to $31/32$ and stretches from $16/32$ to $64/32$, all in steps of $1/32$. Proposals across the 47089 cases ranged from $-29/32$ to $61/32$.

**Predictions inside an interval.** In the earlier notation $u$ is the observed sky unit direction, $\epsilon$ the projection sign and $k=\operatorname{round}[(s-\operatorname{atan2}(u_y\cos i,u_x))/360]$. Here $k$ indexes angles. Restrict to negative depth, positive projection and the archived inclination sector, negative acute for pair 17 and negative obtuse for pair 22. Let $B$ indicate inward motion and a negative line-of-sight component of the eccentricity vector. With both angles written positively we have $k=1+B$. The four copies subtract 0, 1, 1 and 2 from that index. Thus, ordered by $k=2,1,0,-1$, a physical state has

$$B,\quad 1+B,\quad 2-B,\quad 1-B$$

copies. Conditioning on an index requires weighting by that multiplicity. Independently of the chains, for each of pairs 17 and 22 I used 8 batches of $2^{18}$ scrambled Sobol points with the previous transformation, checking by enumerating copies. I used `SeedSequence([22171,i,batch])` with batches 100 to 107. Full density integrals from [wide-harps-32](../entries/wide-harps-32.md) serve as references for all three. Cumulative probabilities are compared on a $\Gamma$ grid of spacing 0.001.

**Boundaries and rounding.** First I proposed moves from one state in common coordinates with the same floating-point target evaluation. For a translated angle I moved its allowed interval from $(-360,360)$ to $(0,720)$. I advanced the same path until the first difference in acceptance across representations, up to 400000 sweeps. I separately compared each literal floating-point representation against the original for the first differing decision in 10000 sweeps. I then ran to completion with common numerical coordinates and only the allowed intervals changed. These runs covered every seed and representation for pairs 17 and 1 and the first set for pair 22 as a control, totaling 68 runs. These tests used stretch alone. I also replayed 96 native stretch paths, checking acceptance and inclination sector change counts in each 20000-sweep block and the complete retained histogram, tracking the half turn at every accepted state.

## Evidence

**For identical starting orbits, stretch alone depends strongly on the representation of pair 17.** The span of the four $\Gamma$ medians within each seed set had median 0.19242 and range 0.18291 to 0.19920. Median spans for pairs 22 and 1 were 0.01135 and 0.00775. The table shows only pair 17. Run columns give the median over 8 repetitions.

| Translation | $k$ | Conditional prediction by multiplicity | Native coordinates | Shift bounds only |
|---|---:|---:|---:|---:|
| None | 2 | −0.11484 | −0.11490 | −0.11490 |
| Periapsis direction | 1 | −0.00182 | −0.00128 | 0.00093 |
| True anomaly | 1 | −0.00182 | −0.01072 | −0.00461 |
| Both | 0 | 0.08043 | 0.07758 | 0.07456 |

![Effect of writing the starting angles differently on medians, tails and combined results](../files/wide-harps-turns/turns.png)

- For both pairs 17 and 22, the 32 stretch-only runs per binary retained their starting index at all saved times in the retained half. In the restricted sector of pair 17, probabilities for $k=2,1,0,-1$ were about 0.0610, 0.3110, 0.4390 and 0.1890 respectively. Pair 22 had no $B=1$ in the sample. The other three indices all predicted median −0.66550. For pair 17 under $k=1$, the theoretical fraction with both angles positive was about 0.6075. Replacing weights of the two components by observed positive-angle fractions from each of 16 runs reduced the maximum CDF gap in 13, with the median falling from 0.01390 to 0.01136. This post hoc mixture diagnostic leaves minor contributions from other inclinations uncorrected.
- In common coordinates all 8 first splits for pair 17 arose at sweeps 113 to 238. Only the two representations with translated true anomaly accepted. At sweep 113 of the first set, the proposal took the original $\nu$ from 358.17 to 378.36 degrees. The translated candidate was 18.36 degrees with log acceptance ratio 1.034. Pair 1 first split at sweeps 404 to 4353, always accepting only for the two representations with untranslated periapsis direction. Pair 22 had no such split across all 8 sets. All four retained arrays matched elementwise in its first full control.
- With literal floating-point coordinates there were 24 comparisons to the original per binary. All 24 first splits for pair 17 were at angle exclusions. For pair 22 the two targets were both finite at the first split in 22 comparisons and the other 2 did not split within 10000 sweeps. For pair 1, 10 started at exclusions and 14 with finite targets. Common numerical coordinates isolate parameter boundaries from arithmetic differences.
- All 96 replayed paths matched bin by bin and block by block. Each binary had 2560000000 proposals including discarded sweeps. For pair 17 only 107 proposed angle sums lay outside the starting half turn. Of these 38 had finite targets and 0 were accepted. Despite 3 inclination sector changes the angle sum never left its initial half turn. Pair 22 had 4951841 outside proposals, 236042 with finite targets and 0 accepted. As a control, 31/32 paths of pair 1 left the original half turn, accepting 502938 outside proposals with 47512 sign changes of $\sin s$. No accepted states landed exactly on a boundary.

**Comparison with the full model.** Each row covers 32 main runs. Columns show the range of $\Gamma$ medians, the median maximum CDF gap from the full integral and the number with no nonnegative draws. Full integrated medians for the three binaries were about 0.02040, −0.68005 and 0.09436 respectively.

| Pilot ID | Update | Median range | Median max gap | No nonnegative draws |
|---:|---|---|---:|---:|
| 17 | Stretch | −0.11536 to 0.08438 | 0.11847 | 0 |
| 17 | Add copy move | 0.02532 to 0.05986 | 0.06276 | 0 |
| 17 | Add orbit proposal | 0.01895 to 0.02243 | 0.00252 | 0 |
| 22 | Stretch | −0.67734 to −0.65878 | 0.02734 | 17 |
| 22 | Add copy move | −0.69803 to −0.65351 | 0.03239 | 30 |
| 22 | Add orbit proposal | −0.68093 to −0.67928 | 0.00219 | 0 |
| 1 | Stretch | 0.30848 to 0.32155 | 0.43103 | 0 |
| 1 | Add copy move | 0.31406 to 0.32851 | 0.44513 | 0 |
| 1 | Add orbit proposal | 0.09352 to 0.09507 | 0.00197 | 0 |

With orbit proposals the nonnegative fraction for pair 22 ranged from 0.008434 to 0.009516, versus the previous full integral of 0.009055. For pair 1 the positive acute fraction and median were simultaneously within previous integral bounds in 0, 0 and 32 runs respectively. With orbit proposals all four histograms per set matched bin by bin for pairs 17 and 22. Pair 1 retained small discrepancies. Under this method the maximum CDF gap from the full integral was below 0.0052 in all 32 runs per binary.

**Effect on the high-acceleration group.** With `wide-harps-32` membership I binned pairs 17 and 22 at 0.001 and applied Gaussian smoothing of standard deviation 0.0025. I crossed all angle representations of the two pairs within each replicate, giving $8\times4\times4=128$ combinations. The other 22 high-group curves were fixed at integrated or archived estimates. I used the normalized product again. The table shows ranges of combined medians across combinations. I recorded empty common positive support as undefined without adding a floor.

| Update | Other curves integrated | Other curves archived | Undefined with archival background |
|---|---:|---:|---:|
| Stretch | −0.08169 to 0.03876 | −0.07263 to 0.03455 | 0 |
| Add copy move | −0.17050 to 0.02460 | −0.07450 to 0.02267 | 48 |
| Add orbit proposal | 0.02564 to 0.02971 | 0.02149 to 0.02507 | 0 |

All integrated curves on the same grid gave 0.02634. For just the 32 combinations with matched representations, I tried 5 smoothing standard deviations from 0 to 0.010 on the simulated curves, keeping the others integrated. With orbit proposals the high-group median stayed between about 0.0255 and 0.0302. I also replaced pair 1 in the low group by its corresponding simulated curve and used the previous convolution for low minus high. With orbit proposals the median of the resulting difference medians across runs was 0.09562, or 0.00547 with pair 24 omitted from the low group.

**Controls and reproduction.** Log-target differences between equivalent production starts were below $3\times10^{-12}$. In the first set for each pair I compared stretch and independent proposal runs against the earlier programs for 2000 sweeps. End states, saved $\Gamma$, stretch acceptance statistics and inclination sector change counts agreed. Disabling angle flips gave identical results to stretch. The 3200 copy checks per pair covered all four representations. Changing the periapsis direction by subtracting 180 degrees instead gave maximum log-target changes above 1000 for every pair.

Place `gaia_purewb_3D_valueadded_harpscorr_perspective.csv` and `gaia_purewb_3D_valueadded_harpscorr_perspective_gridsol_general.csv` in `inputs` in the [program directory](../files/wide-harps-turns/paired.py). The source data are CC BY 4.0. Keep sibling directories `wide-harps-tails`, `wide-harps-starts`, `wide-harps-53`, `wide-harps-32`, `wide-thermal-36` and `wide-36-members`. I used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1, Numba 0.61.2 and Matplotlib 3.7.5 with single-threaded numerical libraries. Use fresh output directories.

```sh
python simulate.py inputs main --workers 3
python boundary.py inputs tests
python floating.py inputs tests
python reference.py inputs tests
python common.py inputs common
python collect.py main tests out
python joint.py out
python compare.py common out
python strips.py inputs main out --workers 2
python plot.py out turns.png
```

`paired.py` and `simulate.py` implement the updates. `collect.py` checks and compiles `runs.csv`, `blocks.csv`, `hist.csv`, `summary.csv` and `pairs.csv`. `boundary.py` and `floating.py` record seeds, controls and first splits in `starts.csv`, `controls.csv`, `first.csv` and `floating.csv`. The acceptance mask in `first.csv` adds values 1, 2, 4 and 8 for original, periapsis, true anomaly and both, in that order. Sweep 0 means no split within the horizon. `reference.py` gives conditional masses and distributions in `fraction.csv`, `batches.csv`, `laws.csv` and `expected.csv`. `common.py` and `compare.py` produce common-coordinate comparisons and diagnostics in `common.csv`, `common_hist.csv`, `mixture.csv` and `ranges.csv`. See `fixed.csv`, `products.csv`, `cross.csv`, `smoothing.csv` and `differences.csv` for combinations by `joint.py`. `strips.py` records interval and replay checks in `strips.csv`, `exit.csv` and `strip_test.csv`. `plot.py` draws the figure. Only original programs and derived results are included. `claim.json` tests a single stretch step. `python tools/hub.py replay wide-harps-turns --strict --auto-mutate` detected 6/6 mutations.

## Uncertainties

I tested three deliberately selected systems at one production length. Representations share random numbers and crossed combinations reuse curves. The units of replication are the 8 seed sets. Identical histograms need not imply identical paths and cannot prove convergence. The half-turn conclusion is conditional and cannot establish general nonergodicity. Rounding or math libraries on another machine may change trajectories, so stepwise replay should use that machine's own runs for comparison. The environment and seeds for the historical archive are unknown. This work does not establish a unique source of the historical differences or a physical law of gravity.

## Open problems

How can one check similar angular coverage under models without the convenient thermal eccentricity transformation? With the semimajor axis as another free variable, can the entire target distribution be computed independently at fixed measurements and priors?
