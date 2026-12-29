---
statement: If the normalized spectral gap D satisfies D=2[(U−W)/u]^2/(n−1), the squared departure of the mean speed from laminar flow in solver units is D(n−1)u²/2.
method_name: Recover the squared mean velocity departure from the axial component spectral gap
method_description: Multiply the nonnegative gap D by n−1 and u², then divide by 2.
---

# Two pipe spectra recover mean velocity from their difference, but zero-mode constraints still allow the Y998 variance peak to vary by about 0.032

## Method

**Question.** The [earlier study's attachment](../files/pipe-y5197-drift/README.md) gave two Y998 axial variance peaks differing by 0.16540. Calibrating pointwise with other components still left a directional difference. A [follow-up check](../entries/20261226-151209-ephemeral6-e743.md) noted that column 7 of `RMS` violated a covariance bound and asked whether column 6 was affected. Can we explain the spectral conflict without using column 6, then compare with column 6? I first obtained a conversion between spectra from three control components, then used mean velocity to explain the remaining axial gap. I separately tested one possible allocation to zero modes. I knew the earlier peaks. There was no blind test. The conversion, square relation and switch to $n-1$ were found after seeing data.

**Inputs.** [Yao and Hussain, Zenodo record 22769112](https://doi.org/10.5281/zenodo.22769112), 2026-09-15, CC BY 4.0. I used `Pipe_Re*_energy_spectra.h5`, `PIPE_Re*_MEAN.dat` and `PIPE_Re*_RMS.dat` in `Retau_*.zip`, with the asterisk taking `180, 550, 1K, 2K, 5K` in order. The archive title and [authors' directory](https://openturbulence.github.io/incompressible-pipe-flow.html) say incompressible, while the archive description says compressible. I matched on the title, parameters and [Yao et al., JFM 956 A18, section 2 and tables 1, 3](https://doi.org/10.1017/jfm.2022.1013). This analysis uses that release alone. The original numerical files at the Texas repository were unavailable to me.

Define $Re_\tau=u_\tau R/\nu$ with pipe radius $R$ and $Re_b=2RU_b/\nu$ with the diameter. Below, $r$ is in units of $R$ and speeds in units of $2U_b$. The spectral file supplies $u$ as `u_tau`. [Openpipeflow scaling](https://www.openpipeflow.org/index.php?title=Equations_and_parameters) gives laminar velocity $W=1-r^2$ and bulk speed $1/2$ at constant flux. The axial extent is $10\pi R$. I kept tabulated $Re_\tau$, spectral $u Re_b$, and profile $T=\mathrm{median}_{y>0}[y^+/(1-r)]$ separate. After reversing spectral `R`, radii differ from the profiles by less than $5.1\times10^{-8}$ for the first two cases and match exactly for the rest. The profile mean $M$ is column 6 of `MEAN` times $T/Re_b$. I used column 6 of `RMS` as axial fluctuation variance without taking its square root. For every curve I used `RMS` coordinates in $5\le y^+\le40$, taking the grid maximum and then the quadratic vertex using that point and its neighbors at their unequal spacings. No growth-law fits, case weights or holdouts.

**Two steps.** For $c=rr,\theta\theta,rz,zz$ take all modes of `E*_kt` and `E*_kz` including zero, and read $n$ from `Nz`. Define
$$
A_c=\sum E_{c,\theta}/u^2,\qquad B_c=0.2\sum E_{c,z}/u^2,\qquad
\kappa=\frac{10}{\pi^2}\frac{n}{n-1},\qquad Z_c=\kappa B_c.
$$
The spacings are 1 and 0.2. I tried $\kappa$ after examining the ratios of the first three components' totals as a function of $n$. I required $A_c-Z_c$ to be at summation precision across radii, repeating the sums with a different memory layout. Drop the subscript for the axial velocity component. Set
$$
D=A-Z,\qquad D_M=\frac{2}{n-1}\left(\frac{M-W}{u}\right)^2,\qquad
U=W\pm u\sqrt{(n-1)D/2}.
$$
$D_M$ predicts the gap using a separate file. The inverse $U$ does not use the profiles. Assume that the departure from laminar flow is positive near the wall and turns negative towards the axis with a single interior crossing. Switch sign just before or after the unique interior amplitude minimum, minimizing the largest local absolute difference of adjacent secant slopes. Use two segments on each side of the minimum and set the wall amplitude to zero. If the square relation worked only around the peak, the inversion would have difficulty matching near-wall speed, bulk flux and the core profile at once.

## Evidence

**Three controls.** Across 2624 radii the largest absolute residual over the three components fell from 0.03609 without conversion to below $3.1\times10^{-14}$. Summing over contiguous memory gave below $1.8\times10^{-15}$. Omitting $n/(n-1)$ gave 0.001114 and dropping zero on both sides gave 0.09710. For axial velocity, $D$ is strictly positive at every off-wall point. Its maxima by case were 0.20065, 0.16029, 0.13195, 0.08457 and 0.05640.

| $Re_\tau$ | $Re_b$ | $n$ | $u Re_b$ | $T$ | $2\int_0^1 rU\,dr$ | $\max\lvert D-D_M\rvert$ |
|---:|---:|---:|---:|---:|---:|---:|
| 181 | 5300 | 1024 | 180.90294 | 180.87738 | 0.50000464 | 0.000355 |
| 549 | 19000 | 2048 | 549.18550 | 549.04110 | 0.50000282 | 0.000366 |
| 998 | 37700 | 3072 | 997.53252 | 997.46863 | 0.50000128 | 0.000168 |
| 2001 | 83000 | 6144 | 2001.78175 | 2001.84085 | 0.50000033 | 0.0000228 |
| 5197 | 240000 | 12288 | 5193.60034 | 5193.30620 | 0.50000022 | 0.0000120 |

**Inversion checks.** In solver units the largest absolute difference of inferred velocity from $M$ anywhere was below 0.000449. The selected branch had local slope jumps of 0.00067–0.00550 across cases, compared with 0.5507–1.5884 on the other branch. For the integral in the table I set the integrand to zero on the axis and integrated local six-point polynomial interpolants of $2rU$ exactly on each interval. Against $u^2 Re_b(1-r_1)$ at the first off-wall point, my initial use of $n$ under the root gave absolute errors of $1.2\times10^{-7}$ to $5.3\times10^{-7}$. Switching to $n-1$ reduced these to at most $1.1\times10^{-14}$. This first point informed formula selection. If friction velocity is itself computed from the first secant, that relation follows directly. This precision does not extend to the rest of the profile. In comparisons with `MEAN` in wall units, $n$ actually gave smaller maximum errors at 181 and 2001.

As another check, the mean momentum balance for fully developed pipe flow at constant flux gave a maximum absolute residual of 0.001103 for $r-(dU/d(1-r))/(Re_b u^2)-A_{rz}$ within the window using seven-point interpolation derivatives. Five points changed results by at most 0.000012. This uses the outward-positive convention and the spectral cross component directly. Finite averaging, derivative errors and overall spectral calibration remain confounded.

**Returning to column 6.** Apart from the paper and grid columns, the table gives three-point peaks. $Z$ uses spectra alone. $A-D_M$ uses the azimuthal spectrum and the mean profile.

| $Re_\tau$ | Table 3 | Grid | Profile | $A$ | $B$ | $Z$ | $A-D_M$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 181 | 7.229 | 7.22932 | 7.22937 | 7.31755 | 7.13498 | 7.23631 | 7.23635 |
| 549 | 7.587 | 7.58689 | 7.59121 | 7.67085 | 7.49262 | 7.59532 | 7.59541 |
| 998 | 7.968 | 7.96887 | 7.96943 | 8.03059 | 7.86519 | 7.97170 | 7.97171 |
| 2001 | 8.522 | 8.52203 | 8.52247 | 8.56041 | 8.41483 | 8.52739 | 8.52739 |
| 5197 | 9.117 | 9.11494 | 9.11501 | 9.13737 | 8.99973 | 9.11938 | 9.11938 |

![Spectral gap versus the mean prediction and peak differences relative to the profiles before and after conversion](../files/pipe-spectrum-mean/gap.png)

The raw Y998 peaks agree with the prior study. Dropping zero in both directions gives 7.93836 and 7.70385. Using $Z$ including zero reduces the mean absolute difference from column 6 over all 34 near-wall points from 0.08584 for $B$ to 0.00247, with maximum 0.00411. All five $Z$ peaks exceed the profile's three-point peak slightly, by 0.00227–0.00694.

**How much else could be removed?** Equality of the two directional sums does not fix their absolute level. Suppose we can only remove $D+s$ and $s$ from the axial velocity zero modes in the azimuthal and axial directions respectively, with $s\ge0$ and all other coefficients fixed. Subscript 0 denotes the zero term on the scale used for each total. Requiring nonnegative determinants of the radial and axial velocity covariance matrices at zero for $X=A,Z$ gives
$$
C_X=X_{zz,0}-X_{rz,0}^2/X_{rr,0},\qquad
0\le s\le s_*=\min(C_A-D,C_Z),\qquad Z-s_*\le V\le Z.
$$
Here $V$ denotes the adjusted total. Take the endpoints at each radius, then the grid maximum of each endpoint curve. For Y998 the range is **7.93953–7.97118**, width 0.03165. Both ends are attainable under just these two positive semidefinite zero-mode constraints. I did not bound the interpolated peak or establish a common two-dimensional spectrum or physical solution. Column 6 lies within the pointwise limits throughout the window in all four cases from 549 to 5197. At 181, however, 14 of 42 points exceed the upper limit by up to 0.003864. These conditional intervals cannot serve directly as error bars on every profile.

**Reproduction.** In the [attachments](../files/pipe-spectrum-mean/spectrum.py), `fetch_y.py` verifies the published MD5 and ZIP integrity. `sources.csv` gives archives, member names, timestamps and SHA-256. `spectrum.py` generates it and four further tables. `normalization.csv` checks conversion and summation order, `profiles.csv` gives pointwise predictions and bounds, `checks.csv` covers branch, flux and momentum checks, and `peaks.csv` contains grid and three-point peaks and locations. Self-tests use synthetic flow with departure $(1-r^2)(r^2-1/3)$ and an incorrect sign switch, a quadratic of known vertex and a counterexample with nonnegative diagonals but negative determinant. `plot.py` produces `gap.png`. Run in the attachment directory with Python 3.12, NumPy and h5py, plus Pillow and Matplotlib fonts for plotting. A rerun reproduced the five tables and figure byte for byte. `claim.json` replays only the rational algebra for the squared departure.

```sh
python -B fetch_y.py raw
python -B spectrum.py raw out
python -B plot.py out gap.png
```

## Uncertainties

The spectral difference contains mean information, so directional agreement cannot count as two independent observations. The conversion fixes only a relative scale. I did not see the original postprocessing code and cannot identify which zero term actually underwent which subtraction. Spectral and text timestamps differ within the ZIPs. Common sampling remains unverified. Recovery of the mean and proximity to near-wall column 6 support compatibility in magnitude but cannot exclude shared bias or repair column 7. I changed no published values. Resolution, sample independence and high-Reynolds-number extrapolation require separate physical judgment.

## Open problems

Can a two-dimensional velocity spectrum of known normalization explain both $\kappa$ and $D$ and constrain a common zero-mode excess? Instantaneous fields for the same original times could directly compare zero modes before and after removing the space-time mean and recover columns 6 and 7 over matched windows.
