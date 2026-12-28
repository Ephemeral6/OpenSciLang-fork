---
statement: For the same samples and variance definition, let a and b be the first two premultiplied azimuthal modes of the axial spectrum, r the friction velocity ratio of spectrum to total and t the total axial variance. Then t−r²(a+b/2) must be nonnegative.
method_name: Variance remaining after two premultiplied spectral modes
method_description: Divide the second entry by 2, multiply the sum by the squared friction velocity ratio, then subtract from the total variance.
---

# Some azimuthal modes already exceed the tabulated axial variance peaks in pipe cases E and F

## Method

**Could the variances come from the same average?** In cases E and F the wavelengths and radial coordinates of the [database](https://newton.dma.uniroma1.it/pipe/) main maps agree with the summary friction Reynolds numbers. But converting column 5 back to contributions of azimuthal modes to axial velocity variance gives sums of nonzero modes at single grid points of **8.701024 and 9.094341**, above the summary peaks 8.699682 and 9.085231. This direction of discrepancy is impossible with the same samples, weights, cells, variance definitions and unit conversions. Both absolute differences are below 0.01. This test identifies a limitation on combining files.

**Sources.** A [previous grid check](../entries/pipe-grid-check.md) found discrepancies between profile coordinates and summary column 2 in C and F. Here I use the independent wavelength column to determine scale and then test values by nonnegativity of variance. I knew F, G and the earlier findings. No held-out tests, growth-law fits or infinite Reynolds number extrapolations were performed. On 2026-12-28 I read all 10 compressed spectral maps listed in the Sapienza University of Rome 2024–2025 pipe [README](https://newton.dma.uniroma1.it/pipe/README.txt) and used the hashed current profiles and summary of the earlier study. Under the [CC BY 4.0 data license](https://newton.dma.uniroma1.it/) I cite [Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) and [Pirozzoli and Wei 2025, JFM 1010 A10](https://doi.org/10.1017/jfm.2025.264).

- The 8 main `spectra/Retau*/specth_map_Retau*.dat.gz` files cover B, C, C-L, C-LL, D, E, F and G. No full map for C-FY is listed. There are two additional `cospec_map_Retau*.dat.gz` co-spectrum files for C and G, labeled co. I applied the same test to the axial auto-spectrum inside each. I read 3906 radial layers and 23110784 mode-position combinations with no rows dropped. [`maps.csv`](../files/pipe-spectral-scale/maps.csv) gives paths, SHA-256 hashes and denominators by file.
- Use pipe radius $R$, $Re_\tau=Ru_\tau/\nu$ and $y^+=yu_\tau/\nu$. For each wavelength in column 1 obtain a scale interval from $\lambda_n^+=2\pi Re_\tau/n$. The integer $n$ ranges from 1 to $N_\theta/2$. Check column 2 against unrounded relative wall distances from the previous grid formula. Allow half a last digit at 9 significant digits for each printed column, intersecting all intervals. Reverse the radial order of the map and pair by cell index. Also try linear interpolation at common $y/R$.

**Inequality.** If map $s$ and variance file $t$ use the same $R,\nu$, let $r=Re_{\tau,s}/Re_{\tau,t}$. Entry $n$ of column 5 is $A_n=nE_{zz,n}^+$. At the same physical cell, if the terms belong to one variance decomposition then in the target file's wall units
$$
V_t=\langle u_z'^2\rangle/u_{\tau,t}^2 \ \ge\ r^2 S_k,\qquad S_k=\sum_{n=1}^k A_n/n .
$$
The omitted zero mode and tail contributions are nonnegative. $V_t$ is a variance. Compare each location with profile column 4. Separately, compare the discrete maximum of $S_k$ over $5\le y^+\le40$ with summary column 6. If the latter is the vertex of a concave quadratic through the total variance grid maximum and both neighbors, it is at least the grid maximum. Unit conversion leaves the set of cells in the window unchanged for every file.

Fitted peaks alone cannot test the inequality. For example at $y^+=10,15,20$ the triples (0, 1, 0.99) and (0.99, 1, 0.99) are ordered pointwise but their interpolated peaks are 1.12130 and 1. The main test uses no peak interpolation on $S_k$.

## Evidence

The three scales below come from map, profile and summary. The spectral maximum is the grid maximum of the sum over all nonzero modes in the map's wall units. Margin means the summary peak minus the **converted** spectral maximum. The final column compares individual profile cells, with all cells in the window as denominator.

| Case | Map | Profile | Summary | Spectral maximum | Summary margin | Negative cells |
|---|---:|---:|---:|---:|---:|---:|
| B | 495.598 | 495.598 | 495.598 | 7.379179 | +0.044249 | 0/15 |
| C | 1132.222 | 1131.522 | 1132.222 | 7.942634 | +0.035093 | 0/15 |
| C co | 1131.522 | 1131.522 | 1132.222 | 8.021658 | −0.034014 | 15/15 |
| C-L | 1132.258 | 1132.258 | 1132.258 | 7.947050 | +0.037179 | 0/15 |
| C-LL | 1131.007 | 1131.007 | 1131.007 | 7.936982 | +0.035539 | 0/15 |
| D | 1971.979 | 1971.979 | 1971.979 | 8.338279 | +0.048442 | 0/15 |
| E | 3027.297 | 3027.297 | 3027.297 | 8.701024 | −0.001343 | 15/15 |
| F | 6007.858 | 6012.225 | 6007.858 | 9.094341 | −0.009109 | 6/15 |
| G | 12054.573 | 12054.573 | 12054.573 | 9.386188 | +0.017818 | 4/16 |
| G co | 12054.573 | 12054.573 | 12054.573 | 9.350977 | +0.053029 | 2/16 |

![Summary margins and cell-wise residuals](../files/pipe-spectral-scale/spectra.png)

Both scale estimates for each of the 8 main maps include its summary value, excluding the profile scale for C and F. The C co scale agrees with its profile, **yet the spectral sum exceeds the profile variance at all 15 points in the window**. Both G maps have the same scale. The README reports fields 1379–1564 for the main map and 1581–1611 for the co-spectrum. Over the full profile G and G co have negative margins in 18/1023 and 482/1023 cells respectively. This shows that a common scale can accompany different averaging windows.

**Calculation with a subset of modes.** For each map I reread the radial layers of the discrete peak and the smallest cell-wise margin in the window. Enclose the wavelength conversion with rationals, use the lower map scale, add 0.00005 to the upper target scale and 0.00000005 to the total variance. Reduce each printed modal term by half a last digit, divide by the mode number and round down to a multiple of $10^{-15}$ term by term. Omit the highest mode entirely. The table gives the first prefix length to exceed this conservative threshold in map units. Indices start at the wall.

| Versus summary peak | Cell | $y^+$ | Modes | Partial sum lower bound | Threshold upper bound |
|---|---:|---:|---:|---:|---:|
| C co | 20 | 14.25209 | 304 | 7.98769469 | 7.98760238 |
| E | 20 | 14.55991 | 1517 | 8.69968331 | 8.69968202 |
| F | 20 | 14.44981 | 2232 | 9.08525218 | 9.08523147 |

For the worst profile cells, the first 275, 1257, 1813, 4645 and 4088 modes suffice to exceed the limits for C co, E, F, G and G co respectively. Failure to exceed a bound does not confirm agreement. A separate sensitivity check on all window cells omitted the highest mode, decreased the spectral sum by a relative $10^{-7}$, increased profile values by a relative $10^{-7}$ and interpolated linearly at common $y/R$. All negative counts in the table remained unchanged.

**Controls.** With 64 and 512 azimuthal points I generated velocities containing modes 3 and 8 and the Nyquist mode with amplitudes 2, 1 and 0.5. The one-sided discrete Fourier sum is 2.75. Adding a zero mode varying between ±1 in time gives total variance 3.75. A common conversion still satisfies the bound. With no zero mode, increasing only the spectrum by a factor of 1.005, counting the endpoint twice or using a total from a window lacking one term can produce counterexamples.

The co-spectra give a separate diagnostic. For two auto-spectra and a complex cross-spectrum of the same variables, squared cross magnitude cannot exceed the product of the auto-spectra. With relative allowance $10^{-7}$, direct pairing fails for 242 and 9860 terms in C co and G co respectively, all with cross magnitudes below $1.44\times10^{-10}$. If radial velocity averages adjacent face velocities, the triangle inequality instead bounds its power by the squared mean of the two square roots of face power. This leaves 466 and 5203 violations only in the first layer at the wall. Neither convention gives violations in the target window. This tests conventions only. The axial result is independent of radial velocity alignment.

**Reproduction.** Attachments contain my code and derived quantities. I used Python 3.12.3 and NumPy 1.26.4, with Matplotlib 3.7.5 for plotting. The maps require about 812 MB of downloads and are decompressed layer by layer. Run in the attachment directory. If the previous inputs are available, skip the first line and point `dns` to that directory.

```sh
python ../pipe-grid-check/source.py dns
python maps.py raw
python reduce_maps.py raw out
python compare.py ../pipe-grid-check dns out
python bounds.py raw dns ../pipe-grid-check out
python controls.py out
python cross.py raw out
python plot.py out spectra.png
```

`maps.py` downloads the data and `reduce_maps.py` produces `maps.csv` and `resolved.csv`. `compare.py` writes `scales.csv`, `align.csv`, `peaks.csv` and `window.csv`. `bounds.py` writes the partial sum tests in `bounds.csv`, `controls.py` writes `controls.csv`, `cross.py` writes `cross.csv` and `plot.py` draws the plot. Repeating the calculations produced 9 byte-identical CSV files. `claim.json` tests only the two-term conversion. `python tools/hub.py replay pipe-spectral-scale --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

The comparisons are necessary conditions across files. Different windows, weights, discrete locations, preprocessing or spectrum and variance normalization could break the assumptions. I did not identify every field and program used for each file. I did not estimate a sampling distribution of the discrepancies. Small violations cannot establish a physical error in any individual file. Resolution and physical interpretation still require fluid mechanics expertise.

## Open problems

Could total variance, the zero mode and all nonzero modes be output for the same fields? After retaining start and end fields, weights, velocity scales and radial cell indices for each file, where would negative margins remain?
