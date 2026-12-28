---
statement: Split target and residual into axial means and deviations. If the mean component holds fraction f of target power and component error ratios are a and b, the pooled error ratio is fa+(1−f)b.
method_name: Combining errors by mean and deviation power
method_description: Multiply the component errors by f and 1−f respectively, then add the products.
---

# A published pipe section lies among the roughly 4% of locations with smallest errors, and whole-period averaging masks local errors

## Method

**Is one ring representative?** The [preceding study](../entries/pipe-ring-energy.md) found a normalized squared error of 0.07612 when predicting azimuthal short-wave energy patterns from low-frequency velocity on one near-wall ring in case G. It intersects the shell at its first axial location. If typical, the distribution of single-ring errors should be centered near this value. I reread every axial position in B through G and examined how averaging along the pipe before scoring changes the conclusion.

**Data.** The 2024–2025 [Sapienza pipe archive](https://newton.dma.uniroma1.it/pipe/) is used under its [CC BY 4.0 license](https://newton.dma.uniroma1.it/). I cite [Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) and [Pirozzoli and Wei 2025, JFM 1010 A10](https://doi.org/10.1017/jfm.2025.264). With pipe radius $R$, $Re_\tau=Ru_\tau/\nu$. The documented B through G values are 495.6, 1132.2, 1972.0, 3026.8, 6006.4 and 12054.5. I read `planes/Retau*/Uz_wallparallel_yp9_Retau*.q.gz` for B–F and `planes/Retau12000/Uz_wallparallel_yp8_Retau12000_00137.q.gz` for G. Each case has one instantaneous cylindrical shell with axial period $15R$. From the documented radii, $y^+=(1-r/R)Re_\tau$ ranges from about 7.77 to 9.06. This study concerns squared velocity fluctuations and their spatial variation. I did not extract near-wall peaks or fit a peak growth law.

I used the [shell files and digests](../files/pipe-shell-g/runs.csv) and the [earlier shell reader](../entries/pipe-shell-g.md). There are 37888 locations with only one snapshot per case. The [response study](../entries/pipe-shell-response.md) supplied cached mean and azimuthal spectral inputs from `stat_new/Pipe_profiles_Retau*.dat` and `spectra/Retau*/specth_map_Retau*.dat.gz`, with [files and SHA-256](../files/pipe-shell-g/reference.csv). I knew the first ring in G, F and G statistics and shell-averaged velocity spectra. Before the line calculations I recorded scoring, first-ring ranks, segment averaging and mean removal locally without public preregistration. Signal-strength matching and the specific axial bands are retrospective. No independent case was held out.

**Fixed prediction.** At each axial position $z$, subtract the ring mean from axial velocity and transform in azimuth, dividing by the number of points. Denote the complex coefficients by $v_k(z)$. For $L=50,100,200,400,800,1600$ wall units, set
$$
s_p=|p|L/(2\pi Re_\tau),\quad W_p=s_p^4/(1+s_p^4).
$$
Multiply velocity coefficients by $\sqrt{W_p}$, invert, square, then take angular coefficients $Q_{Lk}(z)$. Predict nonzero $1\le k\le K$ by $b_L v_k(z)$, primarily at $K=4$, also 8 and 16. Use the preceding response slopes without ring-specific refitting. Denote wall distance in wall units by $y$, the long-time mean by $U$ and one-sided azimuthal energy of axial velocity by $E_p$, from column 5 divided by positive mode number. Evaluate levels and derivatives by local three-point quadratics. Set
$$
H=\sum_{p>0}W_pE_p,\quad Y=y\sum_{p>0}W_pE'_p,\quad J=4\sum_{p>0}W_p(1-W_p)E_p,\qquad b_L=(2H+Y+J)/(U+yU').
$$
Controls remove $J$, reverse its sign or use $2H/U$. For G I use documented shell height, about 0.00001 from the actual radial center used previously.

**Scoring.** Sum target power $P_z=\sum_{L,k}|Q_{Lk}(z)|^2$ and residual power $D_z=\sum_{L,k}|Q_{Lk}(z)-b_L v_k(z)|^2$ over filters and harmonics with equal weights within each ring. A single ring scores $D_z/P_z$. The pooled score $\sum_zD_z/\sum_zP_z$ weights by target power. Remove the axial mean from both target and predictor for the deviation calculation. With target power fraction $f$ in the mean, orthogonality gives the pooled score $f S_{\rm mean}+(1-f)S_{\rm other}$. Averaging the complex coefficients over the period before scoring retains just one component.

## Evidence

**Primary window.** First ring means the first axial location in each file. The median weights locations equally. No shift and amplitude only are pooled scores. The last column averages over the whole length first.

| Case | Locations | First | Median | Pooled | No shift | Amplitude only | Average first |
|---|---:|---:|---:|---:|---:|---:|---:|
| B | 768 | 0.66810 | 0.68755 | 0.70232 | 0.70939 | 0.69364 | 0.34823 |
| C | 1792 | 0.69550 | 0.59177 | 0.58812 | 0.59795 | 0.58411 | 0.07714 |
| D | 3072 | 0.59552 | 0.44726 | 0.45762 | 0.46994 | 0.46190 | 0.01290 |
| E | 4608 | 0.54218 | 0.46132 | 0.46178 | 0.47295 | 0.46788 | 0.05090 |
| F | 9216 | 0.43120 | 0.35278 | 0.35148 | 0.36542 | 0.36811 | 0.00682 |
| G | 18432 | 0.07612 | 0.22845 | 0.22033 | 0.23483 | 0.23175 | 0.00228 |

**Favorable first ring.** In G the 10th through 90th percentiles of single-ring errors span 0.10106 to 0.49646. Only **747/18432 (4.05%)** are no higher than at the first ring. With 8 and 16 terms the counts are 491 and 401. In the main window 18219 locations beat zero prediction. Thus prediction remains useful across many locations despite the optimistic first ring. Pooled scores in the two halves are 0.18488 and 0.27383. The 57-sample angular shift selected on the first ring helps only 8384 locations and changes the pooled error to 0.22224.

First-ring target power is 2.363 times average. Among locations with power within 10% of the first ring, 183/668 (27.40%) have error no higher. Take the 1843 closest in log power to that ring, then exclude its neighborhood at periodic distance less than 1/16 of the pipe length. The proportion is 97/884 (10.97%). This checks sensitivity to the denominator and spatial proximity without uniquely explaining the low error.

**Axial averaging.** In G the mean carries 23.83% of target power and has error 0.00228 versus 0.28853 for the rest. Splitting absolute axial mode numbers into 0, 1–4, 5–16, 17–64 and 65–9216 gives errors 0.00228, 0.01429, 0.13372, 0.41804 and 0.69052. The last band carries only 22.37% of target power but 70.12% of residual power. Retaining only axial modes up to 4 preserves 56.31% of target power with error 0.00921.

For each periodic starting point, take moving averages of target and prediction separately before pooling. Segment lengths of 0.11719, 0.93750, 1.875, 7.5 and 15 pipe radii in G give scores 0.07684, 0.01436, 0.00851, 0.00319 and 0.00228 respectively. Monotonic improvement is not guaranteed. E rises from 0.04692 at half length to 0.05090 over the full period. In the main window the full model beats no shift in all six cases, but amplitude alone slightly outperforms it in B and C. This does not imply strict ordering by Reynolds number.

![Single-ring error distributions and scores over varying averaging lengths](../files/pipe-ring-coverage/coverage.png)

**Independent checks.** Averaging $w$ consecutive rows first multiplies power at axial mode $m$ by
$$
\left[\frac{\sin(\pi m w/N)}{w\sin(\pi m/N)}\right]^2,
$$
where $N$ counts axial lines and the zero-frequency value is 1. This follows by a finite geometric sum and agrees with directly computed moving scores to within $2\times10^{-15}$. Expanding pooled scores using real inner products differs by less than $9\times10^{-15}$. Controls include a known modulated carrier, constant and random arrays and 7 windows. Exact and opposite-sign predictions score 0 and 4. The 96 recomputed energy coefficients on the first G ring differ from the preceding results by less than $2\times10^{-16}$.

**Reproduction.** Python 3.12.3, NumPy 2.5.5, Pillow 10.2.0 and Matplotlib 3.7.5 bundled fonts. Skip the first four lines if inputs and spectral cache are available.

```sh
python ../pipe-grid-check/source.py dns
python ../pipe-spectral-scale/maps.py maps B C D E F G
python ../pipe-shell-response/archive.py dns maps cache
python ../pipe-shell-g/fetch.py raw
python lines.py raw cache parts
python summarize.py parts cache out
python controls.py out
python independent.py cache parts out
python axial.py parts cache out
python conditional.py parts cache out
python plot.py out coverage.png
```

`lines.py` processes snapshots in strips. `summarize.py` generates `scores.csv`, `windows.csv`, `halves.csv`, `split.csv`, `audit.csv` and `blocks.csv`. The `below_zero` field counts locations beating zero prediction. `independent.py` generates `checks.csv`, `filters.csv` and `nonoverlap.csv`. `axial.py` writes `axial.csv`, `sharp.csv` and `ranks.csv`. `conditional.py` creates `condition.csv`. `controls.py` produces `controls.csv`. `plot.py` makes the figure. A rerun from the ring coefficients reproduced 14 tables and the plot byte for byte. Attachments contain original code and derived quantities only. `claim.json` checks the orthogonal pooling identity. `python tools/hub.py replay pipe-ring-coverage --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

Neighboring rings, overlapping segments and nested filters are correlated. Ranks describe a single spatial snapshot and cannot be interpreted as independent trial probabilities. Only the first G location has a matching radial section. I cannot compare wall gradients elsewhere. I did not measure time-averaging error or assess mesh convergence or an asymptotic limit.

## Open problems

Would the mean component remain easier to predict than the deviations across multiple independent snapshot times?
