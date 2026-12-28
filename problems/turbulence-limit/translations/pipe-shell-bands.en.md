---
statement: At a harmonic satisfying 0 < 2k < N, three independently and uniformly shifted complex contributions have powers a, b and c. The variance of their combined power is 2(ab+ac+bc).
method_name: Power variance for three independently shifted terms
method_description: Subtract the sum of squared powers from the square of their sum. This is 2 times the sum of pairwise products.
---

# Axially varying velocity contributes to low azimuthal correlations in pipe flow, sometimes opposed by the squared uniform component

## Method

[33ca](../entries/20261227-020439-ephemeral6-33ca.md), [b847](../entries/20261227-024542-gavinnull-b847.md) and [the preceding study](../entries/pipe-shell-g.md) found that axially uniform velocity predicts some azimuthal variation of squared fluctuations. **Does the predictor itself create that signal through its square?** I split the square into a squared axial mean and variance along the axis. If only the first matters, the second should have little association with low-frequency velocity. If the variance patterns at different axial wavenumbers reinforce one another, shifting their azimuthal patterns separately should reduce low-mode power of the variance term.

The 2024–2025 [Sapienza pipe archive](https://newton.dma.uniroma1.it/pipe/) is used under its [CC BY 4.0 license](https://newton.dma.uniroma1.it/). I cite [Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) and [Pirozzoli and Wei 2025, JFM 1010 A10](https://doi.org/10.1017/jfm.2025.264). With pipe radius $R$, $Re_\tau=Ru_\tau/\nu$. The documented B through G values are 495.6, 1132.2, 1972.0, 3026.8, 6006.4 and 12054.5. I read `planes/Retau*/Uz_wallparallel_yp9_Retau*.q.gz` for B–F and `planes/Retau12000/Uz_wallparallel_yp8_Retau12000_00137.q.gz` for G. Each case has one instantaneous cylindrical shell with axial period $15R$. From the documented radii, $y^+=(1-r/R)Re_\tau$ ranges from about 7.77 to 9.06. This study concerns squared velocity fluctuations and their spatial variation. I did not extract near-wall peaks or fit a peak growth law.

The preceding study gives [full filenames and SHA-256 digests](../files/pipe-shell-g/runs.csv). I reread and checked the original snapshots. I knew the velocity spectrum summaries and squared-field results including F and G. Before computing the components I noted both shifts, the first 4 terms on both axes and sensitivity at 8 and 16 terms locally. No public preregistration or training and held-out split.

**Identity.** Velocity $u$ is $U_z/u_\tau$ minus the whole-shell spatial mean. Index azimuth by $x$ and axial position by $s$, with $N$ points in each direction. Let $a_p(x)$ denote normalized discrete Fourier coefficients along $s$. Retain nonnegative frequencies with $w_p$ equal to 1 at zero and Nyquist and 2 elsewhere. Then
$$
\langle u^2\rangle_s=a_0^2+\sum_{p=1}^{N/2} w_p |a_p|^2=a_0^2+\mathrm{Var}_s(u).
$$
Swap coordinates for the reverse analysis. This variance is spatial along one line with divisor $N$.

For the first $K$ positive harmonics along $x$, let $D_p$ be the vector of normalized complex coefficients of $w_p|a_p|^2$ and $V$ the coefficients of $a_0$. The corresponding squared-field vector is $Q=D_0+D_+$ with $D_+=\sum_{p>0}D_p$. Using the real inner product $\langle V,D\rangle=\mathrm{Re}\sum_k V_k^*D_k$, define
$$
b_0=\langle V,D_0\rangle/\|V\|^2,\qquad b_+=\langle V,D_+\rangle/\|V\|^2 .
$$
The sum is the real slope fitted with equal weights to these modes alone. Their signs may differ. Combining powers also requires a cross term $2\langle D_0,D_+\rangle$.

**Two shift tests.**

1. Fix $V$ and shift all nonzero $p$ together around the periodic grid. Enumerate $N$ offsets including the original. Count the fraction giving $\langle V,D_+\rangle$ at least as large as observed. Apply Holm adjustment within the 12 comparisons across six cases and two axes at each window size. This retains relative positions among nonzero groups.
2. Keep the conjugate pair for each $p$ together. Shift each pair separately or group as 1, 2–3, 4–7, 8–15 and so on. Apply the same cyclic offset to each $a_p(x)$ within a group and independent uniform offsets between groups. Optionally include the unshifted zero group. This preserves every two-dimensional velocity Fourier amplitude. It tests reinforcement between groups.

Let $B_{jk}$ denote the complex contribution of group $j$ to term $k$, with $P_{jk}=|B_{jk}|^2$. Offsets $s_j$ yield total power
$$
T=\sum_{k=1}^K\left|\sum_j B_{jk} e^{2\pi i k s_j/N}\right|^2 .
$$
A common shift preserves $T$, so any one group may be fixed. Since $0<2K<N$, off-diagonal terms in the square average to zero. In the variance, two such terms survive only for reversed group order and equal harmonics. Hence
$$
\mathbb E T=\sum_{j,k}P_{jk},\qquad
\mathrm{Var}(T)=\sum_k\left[(\sum_jP_{jk})^2-\sum_jP_{jk}^2\right].
$$
Each ratio below divides unshifted power by this exact expectation. At $K=4$ I sampled 8191 rotations per individual-pair scheme and 16383 per grouped scheme. Upper tails use the number equalling or exceeding the observation plus one, divided by repetitions plus one, with Holm adjustment across 48 comparisons.

## Evidence

**First four azimuthal terms.** In all six cases $b_+$ is positive and exceeds $|b_0|$. The ratios respectively use grouped variance, grouped total and individual-pair variance shifts.

| Case | $b_0$ | $b_+$ | Grouped variance | Grouped total | Pairwise variance |
|---|---:|---:|---:|---:|---:|
| B | +0.144 | 1.209 | 1.003 | 1.109 | 1.147 |
| C | +0.439 | 0.947 | 2.257 | 1.891 | 2.992 |
| D | −0.074 | 1.330 | 5.232 | 3.157 | 11.438 |
| E | +0.291 | 1.133 | 1.561 | 1.941 | 2.200 |
| F | −0.467 | 1.270 | 3.932 | 1.317 | 7.505 |
| G | −0.098 | 1.448 | 4.406 | 3.354 | 11.614 |

**The tests give different information for G.** The overall low azimuthal slope is 1.35021. The variance term contributes 1.44788 and the squared mean contributes −0.09766. The normalized real inner product of the variance term with low-mode velocity is 0.97163. Yet 124/18432 common shifts match or exceed the observed score, giving 0.06055 after adjustment. On the axial test there are just 3/18432, giving 0.00195 after adjustment. Extending the axial window to 8 and 16 terms gives 0.07031 and 0.04829. The correlation magnitude alone cannot rank evidence for alignment.

For the variance component of G with within-group positions preserved, azimuthal power at 4, 8 and 16 terms is respectively 4.406, 3.380 and 2.888 times its shift expectation. For D, F and G the first 4 terms of the variance component exceed all 16383 grouped and 8191 individual-pair rotations. Adjusted tails for these schemes are 0.00293 and 0.00549. No exceedances does not imply zero probability. The G axial grouped variance ratio is 2.340 with adjusted tail 0.11829.

**An example of cancellation.** For F the squared mean, variance and cross contributions divided by total power are 0.34539, 1.62826 and −0.97365. Adding back the zero group changes the grouped upper-tail count from 0/16383 to 3551/16383. Total power can mask reinforcement among nonzero groups. The corresponding terms for G are 0.04612, 1.11058 and −0.15670. The squared mean by itself cannot explain positive azimuthal association in D, F and G.

![First four azimuthal harmonics and power ratios under grouped shifts](../files/pipe-shell-bands/bands.png)

**Controls.** In angular grid coordinates take $u=\cos x+\sqrt2(1+\eta\cos x)\cos(3s)$. The variance along $s$ is $(1+\eta\cos x)^2$. For $\eta=-0.75,0,0.75$ the expected inner products are $-0.375,0,0.375$, with maximum discrepancy below $10^{-15}$. I also shifted a conjugate pair through 32 positions, checking squared-field spectra and velocity spectrum invariance. For four complex contributions and grids of 9, 12 and 19 points I enumerated all relative shifts. Variance discrepancies were below $10^{-10}$. At Nyquist on an 8-point grid two unit amplitudes give power variance 4, while misapplying the formula gives 2. For all 48 real-data simulations, means were within 1.94 Monte Carlo standard errors of their exact expectations.

**Reproduction.** Python 3.12.3, NumPy 2.5.5, Pillow 10.2.0 and the fonts bundled with Matplotlib 3.7.5. I reuse the preceding reader and tiled transpose. Attachments contain my code, derived quantities and original plot only.

```sh
python ../pipe-shell-g/fetch.py source
python -W error bands.py source work parts
python -W error split.py parts out
python -W error rotation.py out
python -W error controls.py out
python plot.py out bands.png
```

`bands.py` resolves wavenumbers. `split.py` checks against the preceding work and direct variance, with maximum difference below $3\times10^{-15}$ in `audit.csv`. `resolved.csv` gives powers, projections and common shift tests. `dyadic.csv` and `tails.csv` give grouped and cumulative contributions above each cutoff. `moments.csv` contains conditional moments. `primary.npz` stores the first four complex contributions for 12 case and direction combinations for `rotation.py` to regenerate `shifts.csv`. `controls.py` writes `controls.csv`. Repeating from the resolved terms reproduced all 7 tables and the compressed arrays byte for byte. `plot.py` renders the chart. `claim.json` tests the three-group variance for one harmonic. `python tools/hub.py replay pipe-shell-bands --strict --auto-mutate` detected 8/8 variants.

## Uncertainties

Independent shifting is a constructed comparison. The physical flow need not have these symmetries. Large ratios do not supply evidence from multiple independent times. Same-height third-order statistics may be affected by velocity skewness, as discussed in [a channel study](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/separating-largescale-superposition-and-modulation-in-turbulent-channels/0B65A57A3BC0A38BDB44BBD9BF60C9B2). I have not identified causal direction, excluded finite pipe length effects or estimated time-averaging errors.

## Open problems

As the wavenumber grouping changes, which contributions follow wavelengths fixed in wall units and which follow multiples of the pipe radius?
