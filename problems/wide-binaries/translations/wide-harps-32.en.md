---
statement: In a normalized product of densities, holding all other pairs fixed and replacing one pair's densities at two points from a and b to u and v multiplies the joint density ratio of the first to the second point by ub/(va).
method_name: Change in a ratio after replacing one density
method_description: Divide the new two-point density ratio by the old ratio. The other curves at the corresponding points and both normalization constants cancel.
---

# How sensitive is the combined result for 32 HARPS binaries to the tails of two distributions?

## Method

[wide-harps-53](../entries/wide-harps-53.md) found a difference between archived and integrated distributions for one pair. [wide-harps-starts](../entries/wide-harps-starts.md) tested initialization effects for the same target. Here I ask **how much recomputing individual curves changes the high versus low acceleration comparison at fixed observations and membership.** I had seen the 8 low-group series and all printed values. Before reading the other 24 arrays I wrote down a local plan covering groups, omissions, smoothing, segments and integral comparisons. Joint replacements and tail bounds were exploratory additions after seeing the gaps. There was no public preregistration.

**Sample and sources.** Numbers here refer to [Chae's HARPS pilot paper v6](https://arxiv.org/abs/2508.11996v6). Following Section 3.2 and Figure 8, I fix $\log_{10}[g_{\rm N}/({\rm m\,s^{-2}})]<-9$ from the generalized gravity solution in Table 2. The low group comprises 1, 3, 5, 6, 9, 12, 24 and 31. The remaining 24 form the high group. A stricter $-9.5$ cut retains 1, 6, 9, 12, 24 and 31. The Newtonian solution in Table 1 adds pair 28 to the original low group. Text order and layout coordinates gave identical accelerations from both tables and $\Gamma$ from Table 2 across all 64 rows.

I used `gaia_purewb_3D_valueadded_harpscorr_perspective.csv` and 32 `Gam_*_HARPS_general_run2.npy` members of `HARPS.zip` from [Zenodo v2 dated 2025-09-13](https://doi.org/10.5281/zenodo.17113129), checking ordered Gaia IDs. I reused 8 members and read another 24 via byte ranges, giving 64000000 finite numbers. I checked sizes, CRCs and offsets per member and recorded the decompressed SHA-256. I did not fetch the entire archive or check its full MD5. I read the archive programs without executing them.

**Combination.** In $\Gamma=\log_{10}\sqrt{G/G_{\rm N}}$ coordinates, I normalized the product of densities within each group as in [Chae 2025, Equation 30](https://doi.org/10.3847/1538-4357/adce09). Each group shares one $\Gamma$, assuming independent pairs and a flat prior on $(-1,1)$. For disjoint groups I also convolved the two distributions to obtain that of $\Delta=\Gamma_{\rm low}-\Gamma_{\rm high}$, allowing different values across groups. For comparison with the paper I use half the distances from the median to the 2.3% and 97.7% quantiles. I also give the 16% and 84% quantiles.

- I binned the archive at 0.001 with Gaussian smoothing of standard deviation 0.0025 for the primary estimate, truncated at about 6 standard deviations with zero padding. I tried 5 bin widths (0.001, 0.002, 0.005, 0.010, 0.020), offsets of 0 or half a bin, and smoothing standard deviations of 0, 0.001, 0.0025, 0.005, 0.010, 0.020. I split each series in stored order into 20 segments of 100000 entries and recomputed using or deleting matching segment numbers. An empty common positive support after smoothing gives an undefined result.
- I used the thermal eccentricity integral in [wide-thermal-36](../entries/wide-thermal-36.md) and the pilot inputs, depth likelihood and additional 40 m/s radial error in `wide-harps-53`. I retained $0.001<e<0.999$, both projection signs, and a zero-mean normal $b=\log_{10} f_M$ of standard deviation 0.021 with $|b|<1$. Per pair I used 8 batches of $2^{17}$ scrambled Sobol points with mass convolution at spacing 0.00125. A cross-check sampled mass explicitly and changed the depth proposal, recomputing group distributions with 8 batches of $2^{15}$ points at spacing 0.001 on $[-0.50,0.60]$. I also drew from the Beta transformation with 8 batches of $2^{16}$ points per proposal per pair to check individual medians and tails. The algorithms share inputs and model.
- For replacements I linearly interpolated integrated densities onto archive bin centers. Replacing one pair's two-point densities $a,b$ with $u,v$ multiplies the joint density ratio by $ub/(va)$ by cancellation. Here $b$ denotes only the original density at the second point. I recomputed the median of the full curve after replacement without assuming additive shifts.

**Conservative bounds on two tails.** I use the scaling, 8 standard deviation box and exterior bound from `wide-harps-53`. Let $P=s/r=\sqrt{1-Z^2}$ with projected separation $s$, $S=|v|^2/v_c^2$, $R=S10^{-b}$, $F=R/(P10^{2\Gamma})$, with Newtonian circular speed $v_c$ at $s$ using the catalog mass. The direction cosine $Z$ is uniform and the base density of $F$ is $2\sqrt F(2-F)^{3/2}/\pi$, multiplied by $S^{-3/2}$, the depth likelihood and truncation indicators.

1. Rational calculations with outward rounding from the table verify $0.301<R<1.122$ and $0.0132<R<0.0453$ for pairs 17 and 22 respectively within the box, with $S<1$ for both. In each case the absolute sky velocity component perpendicular to the projected axis exceeds 0.7 times the speed, so the sine of the radius-velocity angle also exceeds this fraction.
2. Count only $P\ge1/4$. For $\Gamma\ge0$ take $[l,h]$ for pairs 17 and 22 as $[0.046,0.300]$ and $[0.0022,0.0131]$. For $\Gamma\ge0.10$ reduce the upper endpoints to 0.188 and 0.0082. Then $R/(100P)<F\le R10^{-2t}/P$ for the corresponding threshold $t$. By $1-e^2=F(2-F)\sin^2\delta$, with $\delta$ the radius-velocity angle, these intervals also pass the eccentricity limits.
3. In units of $s$, the observed depth $d$ satisfies $|d|<\sigma$ and $\sigma>40$. Write $\ell=Z/P$. The likelihood averaged over opposite depths relative to zero depth is $\exp[-\ell^2/(2\sigma^2)]\cosh(\ell d/\sigma^2)$, at most 1 everywhere by $\cosh x\le\exp(x^2/2)$. On the selected domain it is at least $1-15/3200$, and the selected fraction of $Z$ is $\sqrt{15}/4$. An upper bound on the in-box denominator uses the full untruncated mass times $S^{-3/2}L(0)$ integrated over speed and mass variables. This bound itself exceeds $0.99\times0.60$. The exterior adds at most $1.2\times10^{-8}$. The lower numerator includes the same integral. After cancellation I conservatively retain a factor of 0.95. Integration over $F$ gives the probability lower bound

$$0.95\,\frac{4}{3\pi}(2-h)^{3/2}(h^{3/2}-l^{3/2}).$$

## Evidence

**Fixed-group $\Gamma$ medians.** Parentheses and line segments in the plot give the 16% and 84% quantiles.

| Pilot group | Paper | Archive reconstruction | Integral |
|---|---:|---:|---:|
| Low 8 | 0.134 | 0.13352 (0.09345, 0.18355) | 0.12212 (0.08495, 0.16899) |
| High 24 | −0.002 | −0.00334 (−0.02079, 0.01020) | 0.02634 (0.00184, 0.05474) |
| Low without 24 | 0.063 | 0.06259 (0.01556, 0.12009) | 0.03169 (−0.00867, 0.08408) |
| Strict low 6 | 0.143 | 0.14246 (0.09633, 0.20117) | 0.12654 (0.08537, 0.18047) |
| Low without 1 and 24 | — | 0.03149 (−0.00940, 0.08612) | 0.03357 (−0.00863, 0.08944) |

![Combined intervals and replacements of two high-group curves](../files/wide-harps-32/pilot.png)

The archive half-distance errors are $-0.0360,+0.0559$ for the low group. For the high group they are $-0.0211,+0.0111$, close to $-0.021,+0.011$ in Figure 8, while the text in Section 3.2 gives $-0.018,+0.012$. Only pairs 4 and 17 have archived median differences from Table 2 exceeding 0.005 in magnitude, at −0.00539 and +0.00542. I could not exactly reconstruct the original binning, smoothing or rounding.

**Between groups.** Subtracting the high group from the full low group gives a median $\Delta$ of 0.14053 in the archive and 0.09577 in the integral. For the paper's additional omission of pair 24, the archive gives 0.06935 (0.01982 to 0.12925) and the integral gives **0.00536 (−0.04370 to 0.06250)**. The integrated low group remains distinctly positive with pair 24 included. Omitting just 24 brings the centers of the low and high groups close. Keeping the high group fixed and omitting 24 from the low group, replacing just pair 1 by its integrated density moves the low median from 0.06259 to 0.02978.

**Two tails in the high group.** The archived and integrated medians are −0.11458 and 0.02040 for pair 17 and −0.67552 and −0.68005 for pair 22. The latter medians differ by just 0.00453, but the group product uses this sparse tail.

| Pilot ID | Threshold $t$ | Archived count with $\Gamma\ge t$ / 2000000 | Integral probability | Beta draws | Conservative lower bound |
|---:|---:|---:|---:|---:|---:|
| 17 | 0 | 7441 | 0.546018 | 0.546017 | 0.13803086 |
| 17 | 0.10 | 0 | 0.343156 | 0.343063 | 0.07046275 |
| 22 | 0 | 2521 | 0.009055 | 0.009040 | 0.00157658 |
| 22 | 0.10 | 0 | 0.004617 | 0.004644 | 0.00072463 |

Replacing only 17 gives a high-group median of 0.00928, replacing only 22 gives −0.00772, and replacing both gives **0.02228**, near the fully integrated 0.02634. The direction of the change for 22 alone differs from its marginal direction with 17 already replaced. Multiplying densities at 0.0205 and 0.0005 by 10000 and rounding to integers, the two-point density ratio increases by a factor of about 5.256 for replacement of 17 and 1.561 for 22. Two points cannot determine the median.

**Robustness and controls.**

- For 24 settings with bin width and smoothing standard deviation both at most 0.005, archive median ranges are 0.13330 to 0.13374 for the low group and −0.00422 to −0.00278 for the high group. Deleting one segment at a time gives −0.00552 to −0.00064 for the high group. Taking just one segment produces empty common positive support in 1/20 cases for the high group and 10/20 for all 32 pairs. Segments are dependent. Only 9 segments of pair 22 contain nonnegative values.
- The largest absolute difference in 9 group medians between integrators is below 0.0000055. Direct draws and integration differ by less than 0.000247 for 32 individual medians and 0.00103 for 160 tail probabilities. The median absolute difference of individual medians between archive and integral is 0.01810, exceeding 0.05 for 1, 4, 9, 14, 17 and 21. The high group gives 0.02634 and 0.02634 with each projection sign fixed in turn, 0.02646 without eccentricity trimming, and 0.02951 without the depth likelihood.
- Regrouping by the individual posterior median of $\log_{10}(v_c^2/s)+b+2\log_{10}P$ in SI units retains the 8 low pairs. The strict low group becomes 6, 12, 24 and 31, giving 4 pairs with an explicit-mass integrated median of 0.15417. Setting $b=0$ only in the acceleration calculation preserves both new lists.
- For normals of means 0.1 and −0.1 and standard deviations 0.06 and 0.08, precision weighting gives product center 0.028, difference center 0.2 and difference probability below zero $\Phi(-2)$. Calculations agree. Substituting an equal mixture gives 0.01429. A disjoint-support example also triggered the expected detection.

**Reproduction.** Keep sibling directories `wide-harps-53`, `wide-thermal-36` and `wide-36-members`. In the [attachment directory](../files/wide-harps-32/pilot32.py), place the paper PDF and put the catalog and `HARPS.zip` under `inputs`, or use the catalog and decompressed arrays named by the `file` column of `members.csv`. I used the latter. Byte ranges are 0-based, inclusive and include the local ZIP header. The data source is CC BY 4.0. Only original code and derived quantities are included. The PDF step used Python 3.12.14, pypdf 6.21.4 and pdfplumber 0.11.9. Numerical work used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1, Numba 0.61.2 and Matplotlib 3.7.5. Use fresh output directories.

```sh
python extract.py 2508.11996v6.pdf paper
python model.py inputs main
python crosscheck.py inputs second
python empirical.py inputs paper samples
python tails.py inputs main samples tail
python lower.py inputs tail
python collect.py main samples second tail out
python plot.py out pilot.png
```

`pilot32.py` defines groups, combination and convolution. `extract.py` produces an intermediate table. `model.py` generates `systems.csv`, `single.csv`, `joint.csv`, `nets.csv`, `marginals.csv` and `combined.csv` for inputs, individuals, groups, batches and curves. `crosscheck.py` gives `verify.csv`, `verify_curves.csv` and `accelerations.csv` for the other integral. `empirical.py` gives `archive_individual.csv`, `archive_pdf.csv`, `archive_curves.csv`, `variants.csv` and `segments.csv` covering archived distributions, smoothing and segmentation. `tails.py` records tails and replacements in `tails.csv`, `influence.csv`, `two.csv` and `high_curves.csv`. `lower.py` gives `bounds.csv` with lower bounds scaled by $10^8$ and rounded down. `collect.py` checks products from the published curves and compiles `summary.csv`, `contrasts.csv`, `per_pair.csv`, `stability.csv` and `controls.csv`. `plot.py` draws the figure. `claim.json` tests only the ratio identity. `python tools/hub.py replay wide-harps-32 --strict --auto-mutate` detected 6/6 mutations.

## Uncertainties

Bounds are conditional on the specified continuous model and catalog values. The programs have no formal verification. Numerical agreement cannot rule out shared model errors. The archived series have dependence, so independent binomial trials cannot describe the frequency gaps from the bounds. Details of actual configurations, archival steps and original density estimation are incomplete. I did not establish the source of the differences. The group comparison depends on observations also used for grouping and on independence across pairs. It does not correct for selection or systematic errors in masses and radial velocities. I did not test the flat eccentricity prior or determine the significance of any theory of gravity.

## Open problems

Can particular inclination ranges explain the gaps in the joint orbital states of pairs 17 and 22 as for pair 1? Which states supply the sparse tails needed in the group product?
