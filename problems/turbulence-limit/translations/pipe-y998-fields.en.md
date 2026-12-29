---
statement: If the target second moment along a fixed projection is a, the smallest such moment among public frames is b>0, and the remaining samples have a nonnegative second moment along that projection, the total mixture weight of public frames is at most a/b.
method_name: Bound total public-frame weight by one projection
method_description: Divide target second moment a by the smallest projected second moment b across public frames.
---

# Only one column swap passes the Y998 covariance check, but it fits the three public velocity snapshots poorly

## Method

An [earlier study](../entries/pipe-y5197-drift.md) and a [check](../entries/20261226-151209-ephemeral6-e743.md) found a problem with Y998 `RMS` column 7. The [spectral-gap study](../entries/pipe-spectrum-mean.md) checked column 6 using statistics in the same release. I now read instantaneous velocities to ask two questions. Was column 7 simply misplaced? How much weight could the public surfaces carry in a candidate set of statistics? The latter is a compatibility exercise under moment constraints. It does not estimate the actual sampling fraction.

**Data and locations.** The [OpenTurbulence catalog](https://openturbulence.github.io/incompressible-pipe-flow.html) and [Yao et al., JFM 956 A18, section 2 and table 1](https://doi.org/10.1017/jfm.2022.1013) use pipe radius $R$ for $Re_\tau=u_\tau R/\nu$ and diameter for $Re_b=2RU_b/\nu$. I used `PIPE_Re*_RMS.dat` and `PIPE_Re*_MEAN.dat` in `Retau_*.zip` from [Yao and Hussain, Zenodo 22769112](https://doi.org/10.5281/zenodo.22769112), 2026-09-15, CC BY 4.0. The asterisk runs over `180, 550, 1K, 2K, 5K`, with tabulated $Re_\tau$ of 181, 549, 998, 2001, 5197 and $Re_b$ of 5300, 19000, 37700, 83000, 240000. The archive title and description differ on compressibility. I followed the authors' catalog. I checked column assignments for all five cases. Public instantaneous fields were available for the first three.

I used OpenTurbulence's [5300](https://www.kaggle.com/datasets/datafluid/incompressible-pipe-flow-dns-reb5300), [19000](https://www.kaggle.com/datasets/datafluid/incompressible-pipe-flow-dns-reb19000) and [37700](https://www.kaggle.com/datasets/datafluid/incompressible-pipe-flow-dns-reb37700) on Kaggle, each version 1 and listed as Apache 2.0. I included all 36, 8 and 3 `fields_*.h5` entries respectively. I knew the published profiles, earlier results, inventory and partial grid information before reading velocities. I recorded peak-based sampling, three-component covariance, sign and permutation checks locally. There was no public preregistration or independent holdout. I designed the moment mixture bounds below after seeing the velocities.

Indexing from zero at the wall, I located the grid maximum of axial fluctuation **variance** in `RMS` column 6 within $5\le y^+\le40$, without square roots or interpolation. At that radius I read a full cylindrical surface of `fields/u_r`, `fields/u_th` and `fields/u_z` at every time, reversing `grid/r` for alignment. I compared a fixed location without finding instantaneous peaks or fitting growth laws. Following [Openpipeflow scaling](https://www.openpipeflow.org/index.php?title=Equations_and_parameters), I treated the velocities as full velocities in units of $2U_b$ and divided by $T/Re_b$, with $T=\mathrm{median}_{y>0}[y^+/(1-r/R)]$ from the corresponding profile. I separately checked magnitudes, grids, periodic endpoints and spectral cutoff. After removing the repeated $2\pi$ row I gave all azimuthal and axial points equal weights. Within each frame I took mean $m_i$ and centered covariance $C_i$ with point count as denominator. Equal-weight pooling gives
$$
C_{\rm pool}=\overline{C_i}+\overline{(m_i-\bar m)(m_i-\bar m)^\top}.
$$
The main comparison keeps the file signs. The compatibility exercise allows either orientation for each of the radial and azimuthal axes, keeping the axial direction fixed by positive mean flow.

**Pointwise feasibility.** Fix `RMS` columns 4–6 as $rr,\theta\theta,zz$. Enumerate the 6 assignments of columns 7–9 to $r\theta,rz,\theta z$. Skip the wall point with nearly zero denominators. At each off-wall point the three correlations $a,b,c$ must have absolute values at most 1 and satisfy
$$
1-a^2-b^2-c^2+2abc\ge0.
$$
The tolerance is $10^{-10}$. Reorienting entire axes leaves these conditions unchanged. As a further relaxation replace $abc$ by $|abc|$, allowing independent signs on cross terms at every point.

**Allow arbitrary unobserved samples.** Combine matching rows of `MEAN` and `RMS` under a candidate assignment and orientation into mean $m$ and covariance $C$. For $x=(u_r^+,u_\theta^+,u_z^+)^\top$ write the augmented second moment
$$
g=(x^\top,1)^\top,\quad H=\mathbb E[gg^\top]=
\begin{pmatrix}C+mm^\top&m\\m^\top&1\end{pmatrix}.
$$
Define $H_i$ analogously for each public frame. How much total weight $0\le w<1$ could be assigned to the complete cylinders? For $q_i\ge0,\sum_iq_i=1$, the condition is
$$
H-w\sum_iq_i H_i\succeq0.
$$
Necessity follows because the remaining samples have nonnegative mean square for every affine function. For sufficiency divide the residual by $1-w$. Its bottom right entry is 1, so a Schur complement gives a positive semidefinite covariance. Apply its square root to independent symmetric random signs and add the residual mean. This construction allows arbitrary probability distributions without enforcing flow equations. Choosing a single $H_i$ or equal weights can yield feasible lower bounds. Every vector $v$ gives an upper bound valid for all frame weights,
$$
w\le\frac{v^\top H v}{\min_i v^\top H_i v}
$$
when the denominator is positive. This avoids assuming that the largest individual frame limit also bounds mixtures.

## Evidence

**Assignments.** Of 383 off-wall points at Y998, 358 violate at least one pairwise bound. Including the determinant condition rules out all 383 points, even with independent sign changes. The absolute relative deviation of column 7 from column 5 is at most $2.97\times10^{-5}$. Taking columns 789, 798, 879, 897, 978, 987 in cross-term order gives 383, 383, 169, 15, 35, 0 failures, respectively. Only swapping columns 7 and 9 survives. All 2236 off-wall points in the other four cases pass under their labels.

**Velocity comparison.** I read 141 velocity slabs totaling 914171904 bytes without fetching the complete volumes. Each surface after deduplication has $384\times1536$, $1152\times3072$ or $1920\times4608$ points, totaling 76087296 spatial locations across frames. The first and last azimuthal rows match pointwise. Dimensionless radius deviations do not exceed $7.52\times10^{-8}$. In units of $2U_b$, snapshot mean axial speeds differ from profile means by less than 0.00028 in absolute value. Adding the laminar velocity again would add 0.02990–0.15966. In the table the original profile precedes the slash and pooled snapshots follow it.

| $Re_\tau$ | $T$ | Index | $y^+$ | $zz$ | $r\theta$ | $rz$ | $\theta z$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 181 | 180.87738 | 38 | 15.06649 | 7.22932 / 7.25297 | −0.00012 / 0.00095 | 0.53643 / 0.53906 | 0.00429 / 0.01171 |
| 549 | 549.04110 | 27 | 15.10396 | 7.58689 / 7.57530 | 0.00055 / 0.00036 | 0.63290 / 0.63520 | 0.00111 / 0.00596 |
| 998 | 997.46863 | 29 | 15.02286 | 7.96887 / 8.04616 | 1.65529 / −0.00129 | −0.64819 / 0.65201 | 0.00344 / 0.01786 |

Separately summing raw first and second moments in blocks before removing products of means differs from direct centering by at most $1.41\times10^{-13}$ per frame. For each component I also summed one-sided Fourier powers along the azimuthal and axial directions, including zero and Nyquist without doubling the endpoints. The largest difference from within-frame variance was below $8.89\times10^{-14}$. Modes with indices at least $1/3$ of the physical point count in that direction contribute less than $3.75\times10^{-15}$ of total power, consistent with the paper's $3/2$ expansion.

**How much can the Y998 swap accommodate?** The three snapshots have axial variances 7.93539, 8.11949 and 8.07950. Column 6 at 7.96887 lies between them. Yet the absolute $\theta z$ correlation after the swap is 0.4558, compared with at most 0.00986 in any frame. For the joint test I used the first frame's $H_i$ as metric and obtained a candidate from the smallest generalized eigenpair. I then treated the decimals in `moments.csv` as exact rationals, checked positive leading principal minors of the residual and tested the projection bound for all three frames with a scaled and rounded integer vector. Each row brackets the limit to $10^{-6}$. The left endpoint is feasible and the right endpoint infeasible. Signs act on the radial and azimuthal axes in the table.

| Signs | Feasible | Upper bound |
|---|---:|---:|
| $-,-$ | 0.494000 | 0.494001 |
| $-,+$ | 0.505341 | 0.505342 |
| $+,-$ | 0.294641 | 0.294642 |
| $+,+$ | 0.297292 | 0.297293 |

The best row uses $v=(19936425,18659699,-9342474,100000000)^\top$. Its three projected second moments are in the ratio 1, 1.030805, 1.026432. The whole table concerns only the peak location. Dropping the mean conditions and imposing just the necessary covariance inequality still gives an upper bound of 0.505435. Multiplying every snapshot velocity by 0.999 or 1.001 gives 0.506287 or 0.504382 with means retained. These multipliers are sensitivity checks without error estimates.

**Controls.** Fix equal weights between frames, still allowing residual samples and axis choices. At Y998 swapping the two columns allows a maximum weight between 0.495791 and 0.495792. Setting only the original column 7 to zero and keeping column 9 allows between 0.984243 and 0.984244. Both use $-,+$. Zero serves as a control only. The original column 8 has the opposite sign to $rz$ on the surfaces. That alone cannot locate an error. In the lower-Reynolds-number controls under the original column order, equal-weight maxima are in 0.987890–0.987891 and 0.997223–0.997224 for 181 and 549, respectively.

![Axial variance in the three cases and upper limits on the public sample weight at Y998](../files/pipe-y998-fields/comparison.png)

**Reproduction.** Fetch the five statistical archives with the [previous download script](../files/pipe-spectrum-mean/fetch_y.py). `catalog.py` and `surfaces.py` read the inventory, HDF5 metadata and raw floating-point surfaces. The latter resumes per slab and accepts only exact byte-range responses. `moments.py` writes `conditions.csv`, `ranges.csv`, `moments.csv` and `decomposition.csv` with locations and units, filenames with offsets and slab hashes, frame and pooled moments, and within/between contributions. `assignments.py` and `bounds.py` write `assignments.csv`, `bounds.csv` and `equal_weights.csv` covering permutations, projection vectors, feasible minors and equal-weight checks. `validation.py` creates `validation.csv`, `registration.py` creates `registered_sizes.csv`, and `plot.py` renders `comparison.png`. Synthetic tests include linear dependence, a spurious copy, shifts in frame means, a cutoff mode and a small matrix with exact upper bound $1/3$. `claim.json` only replays the single-projection bound. Use Python 3.12, NumPy and h5py plus Pillow and Matplotlib fonts for plotting. A rerun from cached slabs reproduced the nine tables and image byte for byte. Run in this record's attachment directory.

```sh
python -B ../pipe-spectrum-mean/fetch_y.py zen
python -B catalog.py raw
python -B surfaces.py raw
python -B moments.py raw zen out
python -B assignments.py zen out
python -B bounds.py out
python -B validation.py raw zen out
python -B registration.py zen datacite.json out
python -B plot.py out comparison.png
```

## Uncertainties

Direct requests for the [Texas Y998 record](https://doi.org/10.18738/T8/MJZUWL) and its data endpoints returned 403 here. I could only inspect [DataCite metadata](https://api.datacite.org/dois/10.18738/T8/MJZUWL). The 20 sizes in registered version 4.0 include the 17 Zenodo member sizes. The 63033 bytes of `PIPE_Re1K_RMS.dat` match one entry by length. Subtracting with multiplicities leaves 58432, 64407 and 26766346. Size comparisons for all five cases are supplied. Matching lengths do not establish matching contents or identify filenames for the extra sizes.

I have not established common averaging periods or velocity definitions across archives. Three times may be a tiny fraction of the original sample. This cannot rule out a mixture with enough other samples or give confidence intervals for true time means. I did not assume independence across public frames or across points on a surface. The digits in the bounds reflect mathematics with fixed table values. Candidate assignments cover permutations of cross terms alone. The proximity of columns 7 and 5 does not establish copying. I corrected no columns and made no high-Reynolds-number extrapolation.

## Open problems

If the code that wrote `PIPE_Re1K_RMS.dat` or contemporaneous unaveraged component products become available, can we distinguish column selection errors, mean subtraction differences and coordinate changes? The same program could check columns 5–9 and the lower-Reynolds-number controls together.
