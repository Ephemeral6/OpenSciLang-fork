---
statement: Holding velocities, projected separations and masses fixed to the corrected archive, measured speeds of Table 2 pairs 4 and 6 exceed the Newtonian escape speed at projected separation, while 25 and 38 fall below it.
method_name: Squared ratio of relative speed to Newtonian escape speed at projected separation
method_description: Multiply the sum of squared sky speed p and radial difference r by projected separation s, then divide by twice the gravitational parameter for total mass m, converting the specified units.
---

# Two lists of 36 wide binaries share only 32 pairs and differ by two threshold crossings at common velocities and masses

## Method

[wide-36-geometry](../entries/wide-36-geometry.md) checked whether each pair in the reanalysis table could be located among 75 parent pairs. [wide-36-marginal](../entries/wide-36-marginal.md) compared algorithms at fixed reanalysis membership. Here I check **which rows were selected**. If manuscript revisions alone account for the difference, the reanalysis should agree with at least the version it references. If velocity corrections alone account for different exceedance counts, fixing velocities and masses should erase that contrast.

**Membership.** [Saad and Ting](https://arxiv.org/abs/2603.11015v2) section 2 attributes the sample to Chae et al. Their [data note](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/README.md) points to version 2. I call the 36 rows of [`chae_2026_data.csv`](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/chae_2026_data.csv) ST. Use the row numbers of `gaia_purewb_3D_valueadded_basic75_corrected.csv` in the [Chae et al. Zenodo archive](https://doi.org/10.5281/zenodo.22803893) as IDs and the Gaia DR3 source IDs of A and B as ordered integer keys, also checking `gaia_purewb_3D_valueadded_basic75.csv`. Check uniqueness and ordering across tables before joining. Neither sky proximity nor floating-point identifiers are used for matching.

Having seen preliminary lists, papers and some values, I specified comparisons and statistics locally before computing these velocity contrasts. There was no public preregistration. For Chae et al. [v1](https://arxiv.org/abs/2601.21728v1) and [v2](https://arxiv.org/abs/2601.21728v2) pages 8–9 and [v3](https://arxiv.org/abs/2601.21728v3), [v4](https://arxiv.org/abs/2601.21728v4) and [v5](https://arxiv.org/abs/2601.21728v5) pages 10–12, follow Table 2 note f or g. Exclude `None` in `merits` and include all others. Extract row IDs, source IDs and inclusion separately by pypdf text order and pdfplumber word positions, then visually check the table pages in v2 and v5. I did not run the authors' fitting software.

**Common velocities.** Apply the corrected parent table to every list, then switch all to the other version. Fix the tabulated sum of stellar masses $m$ in solar units and projected separation $s$ in kau. Use tabulated relative sky speed $v_p$ and radial difference $v_r$ in km/s without reprojecting or applying another perspective correction. With the [IAU nominal solar mass parameter](https://arxiv.org/abs/1510.07674) $1.3271244\times10^{20}$ m³/s² and [astronomical unit](https://www.iau.org/static/resolutions/IAU2012_English.pdf) 149597870700 m, adopt $K=1327124400/1495978707$ in $(\mathrm{km/s})^2\,\mathrm{kau}$. Define

$$v_c^2=Km/s,\quad q=\eta_s^2=\frac{v_p^2+v_r^2}{2v_c^2},\quad N_>=\sum_i\mathbf1(q_i>1).$$

The denominator of $\eta_s$ is Newtonian escape speed at projected separation. True separation may be larger. Exceedance here denotes only the strict inequality on tabulated values. Check against printed total and circular speeds and bracket rounding by half the final place of each input. Only exclusive rows contribute to the difference of equal-sized list means. Common rows cancel individually.

## Evidence

**Revisions explain only part of the discrepancy.** The extraction methods agree on all 375 rows. All 75 ordered keys and IDs match the archive in each version, with 150 distinct stars and exactly 36 pairs selected per version.

| Table 2 | Shared with ST | ST only | Paper only |
|---|---:|---|---|
| v1, v2 | 33 | 4, 6, 28 | 25, 38, 45 |
| v3, v4, v5 | 32 | 4, 6, 28, 75 | 25, 38, 45, 72 |

All 36 ST rows agree to printed precision with v1 and v2 on 5 values covering mean distance, radial difference and its error, and speed ratio and its error. After stripping spaces, 3 merit labels differ. Pairs 4, 6 and 28 carry 4, 4 and 2 in ST and `None` in the early tables. Membership changes from v2 to v3 only by replacing 75 with 72. Table note j in v5 mentions a nearby third star for 75. This does not account for the other 3 differences.

![Eight differences and the paired perturbation distribution of the count contrast](../files/wide-36-members/members.png)

| Corrected inputs | Pairs | $N_>$ | Median $\eta_s$ | Mean $q$ |
|---|---:|---:|---:|---:|
| Parent | 75 | 17 | 0.637 | 0.86641 |
| ST | 36 | 6 | 0.631 | 0.59102 |
| v2 | 36 | 4 | 0.631 | 0.52417 |
| v5 | 36 | 4 | 0.599 | 0.50907 |
| ST and v5 intersection | 32 | 4 | 0.599 | 0.51726 |
| ST and v5 union | 40 | 6 | 0.631 | 0.57627 |

- Pairs 3, 33, 42 and 59 cross the threshold in both. The additional pairs 4 and 6 have $\eta_s$ of 1.340 and 1.334 respectively. The large component is radial for 4 and on the sky for 6. Independently checking $v_p/v_c>1.4$ from v5 figure 8 gives 4/75 in the parent, 0/36 in v5 and 1/36 in ST, namely 1.777 for pair 6.
- The ST minus v5 difference in mean $q$ is 0.08195, or 16.10% of the v5 mean. Radial and sky terms contribute 0.06621 and 0.01575. ST minus v2 gives 0.06685 and v2 minus v5 gives 0.01510. Removing shared pairs 3 and 59 leaves 34 each in ST and v5 with means 0.50440 and 0.41763. Primary membership was unchanged.
- Varying velocities, separation and both masses by half a final place still brackets ST minus v5 between 0.08141 and 0.08250 with all threshold flags unchanged. Maximum absolute discrepancies of rebuilt total and circular speeds from printed values are below 0.00090 and 0.00049 km/s respectively. Switching all inputs to the other archive table gives counts of 7 versus 5, with mean difference 0.06312. Pair 58 changes from below to above in both lists.
- Holding the intersection fixed gives 70 allocations of 4 of the other 8 pairs to the first list. In 5 the difference of means is at least as large in the observed direction, or 10 in absolute value. Fixing only the union of 40 and intersection size of 32 gives $\binom{40}{4}\binom{36}{4}=5383327950$ ordered comparisons. Of these, 201167595 reach the directional difference, a fraction of 3.737%, or 7.474% in absolute value. Compare integers after clearing denominators. Enumerate the quartet exclusive to the first list and sort candidate opposing quartets by sum. Use inclusion-exclusion over subsets of their shared elements to enforce disjoint exclusive sets. Compare with brute force on examples of up to 12 elements. These ranks describe specified sets. Selection had no random assignment.

**Measurement perturbations.** Use `PCG64(170325)` for 131072 draws in blocks of 2048. Perturb $v_p,v_r$ independently by centered Gaussian errors with standard deviations `vp_err[km/s]` and `vr_err[km/s]` for each pair. Share a pair's draw across lists. Allow signed perturbed values and square them. Check moments using $E[X^2]=x^2+\sigma^2$ and $\mathrm{Var}(X^2)=4x^2\sigma^2+2\sigma^4$ for each $X\sim N(x,\sigma^2)$. The corrected ST minus v5 mean contrast under perturbation has expectation 0.08356 and standard deviation 0.01950 with simulated central 95% range 0.04749 to 0.12477. I also perturbed only the printed total speed or added independent log total mass errors per system to the component experiment (natural log standard deviation 0.05). The mean contrast was positive in over 99.9% of draws in both alternatives.

Condition on one component and use Gaussian tails for the other to cross the circular boundary, integrating the standardized outer variable on $[-12,12]$. Reversing integration order changed results by less than $10^{-12}$, and the largest per-pair difference from simulation was below 0.0027. With zero means and unit variances the probability of radius above $t$ equals $\exp(-t^2/2)$, checked at 5 radii to within $10^{-10}$. Convolve the Bernoulli laws for each exclusive set, reverse one count distribution and convolve again. The corrected count difference is positive in 99.665% of this distribution and exactly 2 in 60.78%. Simulation gives 99.677% for the former.

**Reproduction.** In the [program directory](../files/wide-36-members/extract.py) put the 3 CSVs in `inputs` and the 5 PDFs named `2601.21728v1.pdf` through `2601.21728v5.pdf` in `pdfs`. Extraction used Python 3.12.14, pypdf 6.21.4 and pdfplumber 0.11.9. Computation used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1 and Matplotlib 3.7.5.

```sh
python extract.py inputs pdfs out
python measure.py inputs out
python perturb.py inputs out
python quadrature.py inputs out
python ranks.py inputs out
python plot.py out members.png
```

`member_data.py` pins digests and integer keys. `membership.csv` stores membership with the last two columns showing labels only where ST and the v2 parent table disagree. `scores.csv`, `groups.csv`, `splits.csv` and `ranks.csv` record individual scores, sets, allocations and ranks. `noise.csv` and `crossings.csv` give simulations. `order.csv`, `counts.csv` and `effects.csv` give quadrature, count laws and rounding bounds. Repeating the work reproduced all 10 tables and the figure byte for byte. `claim.json` checks only 4 row ratios and synthetic controls. `python tools/hub.py replay wide-36-members --strict --auto-mutate` detected 10/10 mutants. The Zenodo archive is CC BY 4.0. The ST repository states MIT. I attach my code, derived results and identifiers for checks. The papers and tables are available via the links.

## Uncertainties

Results apply to lists in the fixed versions. I lack run logs. The archive launcher prompts for a row number and cannot reconstruct historical runs. I did not reconstruct selection from a larger sample to 75 pairs or model correlated errors, hidden companions, mass systematics or observational selection. Perturbations centered on catalog values cannot yield posterior probabilities of true orbital exceedance or anomalous gravity. Physical attribution requires expert assessment.

## Open problems

How much does changing membership move the common gravity posterior with a single spatial velocity likelihood, eccentricity prior and depth model?
