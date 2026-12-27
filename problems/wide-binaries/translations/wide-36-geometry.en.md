---
statement: Using the celestial north pole for deprojection and the primary sight line for reprojection does not guarantee recovery of the input separation. For given axes and direction, test whether the discrepancy exceeds 5%.
method_name: Does reprojection miss the input separation by over 5%?
method_description: Compare the squared projected-separation ratio (1−a)/(1−b) with the squares of 0.95 and 1.05.
---

# Reprojecting onto the observed sky misses the input separation by over 5% for 83.4% of random orientations in a 36-binary model

## Method

For question 2 in [wide-binaries](../entries/wide-binaries.md), I first checked whether the geometry and inputs could be aligned. [Saad and Ting (2026)](https://arxiv.org/abs/2603.11015v2) vary inclusion of the projected-separation likelihood for their geometric model in Appendix A. [Chae, Park and Yoon (2026)](https://arxiv.org/abs/2610.40388v3), section 3.1 and figures 5 and 6, already identified distance uncertainty being used for projected separation in the public implementation. They report a remaining difference between methods at smaller errors. I check **whether deprojection and reprojection use the same axis**, quantify the resulting orientation weights per pair and compare archive versions. I do not infer gravity here.

**Fixed inputs.** I joined Saad and Ting's [revision 4333e9f](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/README.md) files [`chae_2026_data.csv`](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/chae_2026_data.csv) and [`chae_2026_gaia.csv`](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/chae_2026_gaia.csv) on ordered pairs of integer Gaia DR3 source IDs. From [Chae et al.'s archive](https://doi.org/10.5281/zenodo.22803893) dated 2026-09-17 I took `gaia_purewb_3D_valueadded_basic75.csv` and `gaia_purewb_3D_valueadded_basic75_corrected.csv`. The former two files each have 36 rows and the latter two 75. All 36 ordered keys matched uniquely with 72 distinct stars, and archive row numbers matched `chae_id` throughout. The remaining 39 pairs were excluded. I did not reconstruct the initial 306-pair selection or query Gaia's source catalog anew. I read the literature, code, fields and some examples before recording the checks locally, then performed the full join. I did not run the external samplers.

**Distance error.** Following [lines 83–113](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/run_gamma_analysis.py#L83-L113), let parallax $p_i$ be in mas, distance $d_i=1000/p_i$ in pc and $d$ the mean of both distances. Multiply the right ascension difference by the cosine of the mean declination and combine in quadrature with the declination difference for angular separation $\theta$ in radians. The input separation $s=d\theta$ uses the same length units as distance. With fixed directions and independent parallax errors, first-order propagation gives

$$\sigma_d=\tfrac12\sqrt{\sum_i(1000\sigma_{p_i}/p_i^2)^2},\qquad \sigma_s/s=\sigma_d/d.$$

The public script's fractional width is $f=\max(0.05,\sigma_d/s)$, differing by an angular factor in the propagated term. I also test propagation to $s$ while keeping the 5% floor. Proper motions are in mas/yr with the declination cosine included in right ascension. Under independent component errors each difference has the quadrature sum of that component's two uncertainties. The script uses half the quadrature sum of all four for both, reported here for comparison only.

**Two axes.** Let $\boldsymbol u$ denote the unit radius vector after rotation into equatorial coordinates, $\boldsymbol z$ celestial north and $\boldsymbol n$ the sight line to A. Write $P_j=\sqrt{1-(\boldsymbol u\cdot\boldsymbol j)^2}$. The [geometric branch](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/run_gamma_analysis.py#L249-L257) divides by $\sqrt{\cos^2(\omega+\nu)+\cos^2 i\sin^2(\omega+\nu)}$. By the [rotation order](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/run_gamma_analysis.py#L259-L278) this is $P_z$. However [lines 345–357](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/run_gamma_analysis.py#L345-L357) project the same vector onto east and north local to A. Thus the ratio of the separation prediction entering the likelihood to the input is

$$T=\frac{P_n}{\max(P_z,10^{-6})}.$$

If deprojection also uses $P_n$, then $T=1$ away from the floor and the separation likelihood is constant in the orbital parameters. For $\boldsymbol u=(0.6,0,0.8)$ and $\boldsymbol n=(1,0,0)$ the published rule gives $4/3$. Rotating both by 90 degrees around the second axis brings the sight line parallel to the polar axis and gives 1. The physical angle between the vectors is unchanged.

**Distribution of directions.** The script's isotropic orbital prior uses independent uniform node longitude, argument of pericenter and cosine of inclination. Thus $\boldsymbol u$ is isotropic even at fixed phase. Ignore directions at the floor, with probability below $5.1\times10^{-13}$. Exchanging axes preserves the distribution, so $T$ and $1/T$ are identically distributed. For $t\ge1$ define $h=t^2-1$, $k=\cos\delta_A$. The nonzero eigenvalues of $t^2\boldsymbol z\boldsymbol z^T-\boldsymbol n\boldsymbol n^T$ are $p,-m$ with $p=(\sqrt{h^2+4t^2k^2}+h)/2$ and $m=t^2k^2/p$. The event $T>t$ requires the quadratic form to exceed $h=p-m$. Taking the positive eigenaxis as polar axis and integrating out the uniform polar cosine gives

$$P(T>t)=\frac{2}{\pi}\int_0^{\pi/2}\left(1-\sqrt{1-\frac{m}{p+m\sin^2\phi}}\right)d\phi.$$

For parallel axes set $T=1$ separately. I compute at each system's declination then average equally.

## Evidence

- The range of $s$ is 2,963 to 30,299 au. The largest relative difference between small-angle and great-circle separations is below $3.04\times10^{-7}$. The median propagated fractional error is 0.0881%, all below 5%. The script's median width is 187.61%, with 24/36 above 100%. Its widths are 4.55 to 358.48 times the propagated ones with the floor.
- Across 36 systems, $P(|T-1|>0.05)$ ranges from 69.27% to 86.05%, averaging **83.40%**. This probability is over random orbital directions. For likelihood relative to its peak $w=\exp[-(T-1)^2/(2f^2)]$, compute $E[w]$ per system and then average. It is 0.87846 at the script widths, 0.18946 at a uniform 5% and 0.03067 at 0.5%. With aligned axes all are 1 ignoring clipping. Tightening errors in this geometric implementation also selects orientations more strongly.

![Separation widths and the fraction of orientations missing the input after reprojection on another axis](../files/wide-36-geometry/geometry.png)

- The [mass input code](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/run_gamma_analysis.py#L115-L135) takes solar masses from the first file. Both components are blank for systems 55, 57, 59 and 60 and assigned 1 each. Systems 53 and 54 have different masses as well. In all, 6 pairs differ from the 75-row archive. The second file contains 57/72 nonempty FLAME masses. The current entry point does not prioritize them. `match.csv` also shows a comparison prioritizing FLAME and filling gaps with archive masses, without judging which is more accurate.
- In both archive files, `vr[km/s]` equals A minus B for all 36 selected rows. The [reanalysis data notes](https://github.com/seratsaad/wb3d-gamma/blob/4333e9fbb437142ce14e01b9451719a79a0113e7/data/README.md) say B minus A but 28 values of `vr_kms` match A minus B in the uncorrected archive and 8 differ. Compared to the corrected file, 33 differences and 36 reported uncertainties differ. Versions differ in perspective, gravitational redshift and convection corrections. This alone does not settle how the velocity likelihood signs should change.
- Gauss–Legendre quadrature at 256 and 512 nodes changes the 5% exceedance probabilities by less than $10^{-10}$. Directly integrating allowed azimuth intervals conditional on polar position in the north-pole frame checks 108 probabilities to within $10^{-8}$. Finite differencing in parallax checks relative errors within $10^{-9}$. Direct rotation and projection using 16 scrambled Sobol batches of $2^{16}$ points with seeds 1510 to 1525 gives 5% exceedance probabilities within 0.000292 of the formula. The same-axis control recovers input in all those samples.

**Reproduction.** Place the four CSVs above in `inputs` within the [program directory](../files/wide-36-geometry/geometry.py), using a new `out`. I used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1 and Matplotlib 3.7.5.

```sh
python geometry.py inputs out
python check.py inputs out
python plot.py out geometry.png
```

`tables.py` checks SHA-256 after normalizing line endings and joins tables. `geometry.py` produces `match.csv` and `projection.csv`. The latter's `ess` columns are $E[w]^2/E[w^2]$. `check.py` audits the integrals and errors. `plot.py` draws the figure. `claim.json` checks only the 5% criterion for a single direction. `python tools/hub.py replay wide-36-geometry --strict --auto-mutate` detected 11/11 variants. The Zenodo archive uses CC BY 4.0 and the reanalysis repository states MIT. I include original programs and derived tables. Obtain inputs from the links.

## Uncertainties

These findings concern the pinned version. The environment, tables and scripts used when producing the paper may differ. I have not estimated orbital posteriors, inter-star error correlations or multiplicity effects. Quantifying the influence on the gravity parameter requires velocity constraints and a check of the semimajor-axis prior. Physical attribution needs expert review.

## Open problems

For these 36 systems after aligning axes, under what prior conditions should explicit integration over semimajor axis agree with eliminating it geometrically?
