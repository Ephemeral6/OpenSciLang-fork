---
statement: A real carrier of amplitude square root of 2 times (1+e cos(kx)) has lower sideband, carrier and upper sideband amplitude gains l, c and h. With no aliasing and sufficient carrier separation the normalized complex coefficient of its filtered square at k is e c(l+h)/2.
method_name: Low-frequency coefficient of a squared filtered modulated carrier
method_description: Add the sideband amplitude gains, multiply by the carrier gain and modulation coefficient, and divide by 2.
---

# Wall gradients predict broad variations of short-wave energy on one pipe section, as does low-frequency velocity

## Method

The [wall gradient study](../entries/pipe-wall-gradient.md) tested velocity response. I use the same near-wall gradient to predict **squared high-pass velocity**. If the result came solely from leakage of low-frequency velocity into the target, removing those modes before squaring should substantially diminish performance. A local friction velocity interpretation also needs comparisons with amplitude scaling alone, reversed wavelength shifts and low-frequency velocity in place of the wall gradient.

**Data.** The 2024–2025 [Sapienza pipe archive](https://newton.dma.uniroma1.it/pipe/) is used under its [CC BY 4.0 license](https://newton.dma.uniroma1.it/). I cite [Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) and [Pirozzoli and Wei 2025, JFM 1010 A10](https://doi.org/10.1017/jfm.2025.264). Case G snapshot 00137 uses `planes/Retau12000/Uz_crosssection_Retau12000_00137.q.gz` and `radial_grid_Retau12000.dat` in that directory, with `stat_new/Pipe_profiles_Retau12000.dat` and `spectra/Retau12000/specth_map_Retau12000.dat.gz`. I checked [section and profile hashes](../files/pipe-wall-gradient/sources.csv) and the [spectral map hash](../files/pipe-shell-g/reference.csv). For radius $R$, documented $Re_\tau=Ru_\tau/\nu=12054.5$. Below $y$ abbreviates the wall-unit value $y^+=du_\tau/\nu$ with physical wall distance $d$. Rings 17 and 21 counted from the wall are at 7.77153 and 14.37166. The latter is the discrete maximum of axial variance in profile column 4 over $5\le y^+\le40$. No peak growth fit. I knew the velocity, ring variance and earlier shell results. Filtering, mode deletion and the two rings were recorded locally in advance without public preregistration. No independent held-out case.

**Measurement.** Each ring has $N=18432$ points after periodic deduplication. Subtract the mean and multiply azimuthal Fourier coefficients of axial velocity by $\sqrt{W_p}$. Here $s_p=|p|L/(2\pi Re_\tau)$, $W_p=s_p^4/(1+s_p^4)$ and half-weight wavelengths $L=50,100,200,400,800,1600$ use global wall units. Invert, square pointwise, then transform to obtain coefficient $Q_{Lk}$ at index $k$. Divide forward transforms by the point count. These are azimuthal variations at fixed axial position. The [shell analysis](../entries/pipe-shell-response.md) instead examined axial variations after averaging around the circumference.

**Prediction.** Use the shell study's conditional extension of [Chernyshenko et al. (12)–(13)](https://arxiv.org/pdf/1203.3714). Let $U$ denote long-time mean velocity and $E_p$ azimuthal spectrum column 5 divided by $p$. Use quadratic interpolation on the nearest point and its two neighbors in each source to obtain
$$
H=\sum_{p>0}W_p E_p,\quad Y=y\sum_{p>0}W_p E'_p,\quad J=4\sum_{p>0} W_p(1-W_p)E_p,\quad C=2H+Y+J .
$$
At the two closest wall samples divide velocity by wall distance and extrapolate linearly to the wall to estimate signed axial shear. Write $T_k$ for its low modes and $v_k$ for the original ring velocity modes, in wall units. Compare $HT_k$, $(2H+Y)T_k/2$, $CT_k/2$, $(C-2J)T_k/2$ and the velocity proxy $Cv_k/(U+yU')$. No slopes are fitted on the section for these predictions. Sum squared complex errors equally over six filters and $1\le k\le K$ and divide by $\sum|Q_{Lk}|^2$ over the same indices.

## Evidence

**Primary scores.** Lower is better, with 1 for predicting zero. The full wall prediction uses $CT_k/2$. Reverse flips the sign of $J$.

| Ring | K | Amplitude | Add height | Full wall | Reverse | Velocity proxy |
|---|---:|---:|---:|---:|---:|---:|
| 17 | 4 | 0.21333 | 0.09442 | **0.07988** | 0.13269 | 0.07612 |
| 17 | 8 | 0.24655 | 0.12695 | 0.11002 | 0.16599 | 0.10138 |
| 17 | 16 | 0.28062 | 0.17439 | 0.15855 | 0.21217 | 0.14597 |
| 21 | 4 | 0.17791 | 0.18774 | **0.17188** | 0.25791 | 0.16335 |
| 21 | 8 | 0.27891 | 0.28308 | 0.28674 | 0.33673 | 0.25366 |
| 21 | 16 | 0.44023 | 0.44098 | 0.45640 | 0.47997 | 0.38737 |

**Low-mode leakage.** Remove absolute wavenumbers 1 through 16 from the velocity being squared and from the long-time spectrum, retaining the low-frequency predictors. At $K=4$ the full wall scores become 0.07975 and 0.17141, the velocity proxy scores 0.07613 and 0.16319. Direct reuse of the same velocity modes cannot explain the result. Short waves can still generate low difference frequencies after this removal.

**Where do the differences lie?** At ring 21 and $K=4$, full wall and amplitude-only scores for the first three wavelengths are 0.11828 and 0.16179. The last three give 0.18806 and 0.18277. Changing filter order to 2 or 8 gives full scores 0.16128 and 0.18298. Using 1 through 4 wall points gives 0.17135 to 0.17214. Omitting one scoring harmonic at a time gives full scores from 0.10662 to 0.35214, with term 4 most influential. The velocity proxy has slightly smaller errors in every main row but loses that advantage after some omissions. For instance, dropping term 2 on ring 21 gives wall and velocity proxy scores 0.10662 and 0.13032.

**Offset diagnostic.** Multiply the wall prediction by $\exp(2\pi i k s/N)$ with a common integer shift for all wavelengths. At $K=4$ the two rings have respectively 211 and 199 shifts doing at least as well as the original, including zero. After seeing the results I tried the optimum offset from the other ring. A shift of 99 samples on ring 17 gives 0.06538 and 105 samples on ring 21 gives 0.15921. At $K=8$ using the ring 17 optimum of 79 samples on ring 21 increases error from 0.28674 to 0.28748. These rings share a section and cannot establish a universal phase shift.

![Energy patterns on two rings and errors at different cutoffs](../files/pipe-ring-energy/energy.png)

**Controls.** Start with $\sqrt2(1+e\cos(2x))\cos(25x)$ plus a constant and low-frequency velocity. Denote amplitude gains for the lower sideband, carrier and upper sideband by $l,c,h$. Two pairs of waves separated by 2 each contribute a product. The normalized complex coefficient at 2 after squaring should be $ec(l+h)/2$. Positive, negative and zero modulation agree. On a 128-point grid a unit cosine at 63 alone can give coefficient 0.25 at 2 by aliasing. For the real rings, direct circular convolution of full complex spectra differs from squaring before transformation by less than $7\times10^{-16}$ across 192 coefficients. Assigning Nyquist to the negative frequency, the largest wrapped amplitude is about $9.74\times10^{-7}$.

**Reproduction.** Python 3.12.3, NumPy 2.5.5, Pillow 10.2.0 and Matplotlib 3.7.5 bundled fonts. I reuse reading, differentiation and filtering routines from the two previous studies. Skip the first three lines if inputs are available.

```sh
python ../pipe-wall-gradient/source.py plane
python ../pipe-grid-check/source.py dns
python ../pipe-spectral-scale/maps.py maps G
python energy.py plane dns maps out
python controls.py plane dns out
python phase.py out
python plot.py out energy.png
```

`energy.py` produces `scores.csv`, `scales.csv`, `modes.csv`, `omit.csv`, `differences.csv` and `stencils.csv`. `controls.py` generates `controls.csv` and `direct.csv`. `phase.py` recomputes every shift with sines and cosines in `phase.csv`. `plot.py` makes the plot. Attachments contain only my code and derived results. A rerun reproduced 9 tables and the chart byte for byte. `claim.json` checks the sideband formula. `python tools/hub.py replay pipe-ring-energy --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

Low-frequency coefficients cover only part of the energy variation. The overlapping filters cannot count as independent measurements. The gradient estimates only axial shear and the reference spectra may span a different interval from the instantaneous section. No causal, temporal independence or peak error claim has been verified.

## Open problems

Ring 17 intersects the full shell. How representative is its velocity proxy performance of other axial positions?
