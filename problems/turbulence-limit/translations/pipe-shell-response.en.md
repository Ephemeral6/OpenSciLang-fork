---
statement: Let H be filtered variance, Y its wall-distance derivative contribution, J the wavenumber scale contribution, and U and V the mean velocity and its wall-distance derivative contribution. Under local friction velocity rescaling the first-order response slope is (2H+Y+J)/(U+V).
method_name: Local response slope under filtered variance rescaling
method_description: Add the wall-distance and wavenumber responses to 2 times the variance, then divide by the sum of mean velocity and its wall-distance response.
---

# Wavelength changes reduce errors in six pipe cases but do not establish an advantage over simple amplitude scaling

## Method

**Question.** The [preceding study](../entries/pipe-shell-bands.md) split squared velocity into squared mean and variance along the other coordinate. Can long-time azimuthal spectra and mean velocity profiles predict how this variance changes along the pipe? Adding wavelength changes to a model with effective wall-distance shifts reduces error in all six cases. Scaling just the amplitudes of both mean and variance gives a similar and slightly lower average error.

**Source and assumptions.** [Chernyshenko, Marusic and Mathis, preprint section 3](https://arxiv.org/pdf/1203.3714) expand velocity under changes of local friction velocity in (12) and note after (10) that scale changes affect spectra. I derive the filtered slope below under additional assumptions. Approximate local reference quantities by the long-time dimensionless mean axial velocity $U(y)$ and one-sided azimuthal modal variances $E_p(y)$. In the formulas $y$ stands for $y^+$. Write $a$ for the ratio of local to global friction velocity. Assume slow variation, a local mean of $aU(ay)$, physical wavenumbers increasing in proportion to $a$, and energy scaling as squared velocity. For a fixed physical filter take
$$
H(a)=a^2\sum_{p>0} W(a^g s_p) E_p(ay),\quad
s_p=\frac{pL}{2\pi Re_\tau},\quad W(s)=\frac{s^r}{1+s^r}.
$$
$L$ is the half-weight wavelength in global wall units and $W$ weights variance. This shifts the contribution to the filter without giving discrete modes fractional indices. Put $H=H(1)$, $Y=y\sum W E'_p$ and $J=\sum r W(1-W)E_p$. The derivative ratio of the two local quantities at $a=1$ is
$$
b_g=\frac{2H+Y+gJ}{U+yU'} .
$$
Compare no wavelength shift $g=0$, forward $g=1$, reverse $g=-1$ and the amplitude-only alternative for both quantities $b_A=2H/U$. If adding $J$ merely raises the response, other slope-increasing choices may do as well.

**Input.** The 2024–2025 [Sapienza pipe archive](https://newton.dma.uniroma1.it/pipe/) is used under its [CC BY 4.0 license](https://newton.dma.uniroma1.it/). I cite [Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) and [Pirozzoli and Wei 2025, JFM 1010 A10](https://doi.org/10.1017/jfm.2025.264). With pipe radius $R$, $Re_\tau=Ru_\tau/\nu$. The documented B through G values are 495.6, 1132.2, 1972.0, 3026.8, 6006.4 and 12054.5. I read `planes/Retau*/Uz_wallparallel_yp9_Retau*.q.gz` for B–F and `planes/Retau12000/Uz_wallparallel_yp8_Retau12000_00137.q.gz` for G. Each case has one instantaneous cylindrical shell with axial period $15R$. From the documented radii, $y^+=(1-r_{\rm shell}/R)Re_\tau$ ranges from about 7.77 to 9.06. This study concerns squared velocity fluctuations and their spatial variation. I did not extract near-wall peaks or fit a peak growth law.

Here I use `modes.csv` from the [shell study](../entries/pipe-shell-g.md) and `primary.npz` from the preceding study. I also checked 6 `stat_new/Pipe_profiles_Retau*.dat` files and 6 `spectra/Retau*/specth_map_Retau*.dat.gz` files against [paths and SHA-256 digests](../files/pipe-shell-g/reference.csv). Use profile column 2 for $U$ and spectrum column 5 divided by $p$ for $E_p$. Use a quadratic through each nearest wall-distance sample and its two neighbors for values and derivatives. I knew the snapshot summaries including F and G and earlier sharp-cutoff results. I recorded the smooth filters and primary scoring locally before calculation, with no public preregistration or wholly unseen case.

**Scoring.** Let $V_k$ be axial coefficient $k$ of the snapshot azimuthal mean velocity. $D_{pk}$ is the corresponding coefficient of one-sided velocity energy in azimuthal mode $p$ computed at each axial position. Use $L=50,100,200,400,800,1600$, filter order $r=4$ and axial modes $k=1,\ldots,4$. The per-case score is
$$
S=\frac{\sum_{L,k}|\sum_{p>0} W(s_p)D_{pk}-b(L)V_k|^2}
{\sum_{L,k}|\sum_{p>0} W(s_p)D_{pk}|^2}.
$$
Lower is better relative to predicting zero. Average cases equally. Primary predictions fit no parameters on snapshots. A separate reference uses the best real slope for each filter fitted to that same snapshot.

## Evidence

| Case | No shift | Forward | Reverse | Amplitude only |
|---|---:|---:|---:|---:|
| B | 0.50753 | 0.49275 | 0.52987 | 0.44894 |
| C | 0.65967 | 0.65164 | 0.67287 | 0.61658 |
| D | 0.37886 | 0.35985 | 0.41063 | 0.32811 |
| E | 0.70886 | 0.70659 | 0.72407 | 0.74724 |
| F | 0.08977 | 0.08836 | 0.12427 | 0.14691 |
| G | 0.04496 | 0.02506 | 0.08861 | 0.03128 |
| Equal mean | 0.39827 | 0.38737 | 0.42506 | 0.38651 |

**Nonunique improvement.** Forward shifts lower the mean score by about 0.01090 compared with no shift. Amplitude alone does better for B, C and D and worse for E, F and G, lowering the average by another 0.00086. Per-filter same-snapshot fitting averages 0.34475. The forward slopes at G, shortest to longest, are 0.2645, 0.6479, 0.9683, 1.1450, 1.2589 and 1.3551. Best real slopes on the snapshot are 0.2975, 0.6849, 0.9995, 1.1750, 1.3269 and 1.4935.

**Robustness.** Using actual shell circumference gives 0.38763 and 0.39850 for forward and no shift. Removing the top 20% of azimuthal wavenumbers gives 0.38742 and 0.39830. Filter orders 2 and 8 coupled with three-point quadratic, flanking secant or five-point quartic derivatives still favor the forward shift on average across six cases. With 8 and 16 axial terms the forward scores are 0.42080 and 0.47657 against 0.43490 and 0.48844 without the shift. At 16 terms E goes against this trend. Omitting one axial harmonic at a time prevents improvement over no shift in 5 of 24 comparisons. These are C omitting 4, E omitting 1 or 4, and F omitting 3 or 4.

**Retrospective checks.** The six filters are nested. Using only the first three gives 0.34769, 0.30966 and 0.32109 respectively for no shift, forward and amplitude only. Using only the last three gives 0.40745, 0.40250 and 0.40155. Scoring differences between adjacent filters yields only a small forward improvement from 0.68807 to 0.68484. Subtracting the across-filter means from the six complex responses and predictions worsens the score from 0.56374 to 0.57133. Optimizing continuous $g$ gives 1.1864 for the original score versus −0.0387 after centering. Minimizing the original score on 5 cases to predict the remaining case averages 0.38922. **These data cannot identify a unique wavelength scaling law.**

![Normalized errors and scale response in G](../files/pipe-shell-response/response.png)

**Independent calculation and controls.** Vary velocity, position and spectral weights directly at $a=1\pm10^{-5}$. Lagrange interpolation and the ratio of two-sided increments checked 108 derivative ratios with maximum difference below $2\times10^{-10}$. For synthetic $U=1+y$ and only $E_2=1+y^2$ nonzero, at $y=1,s_2=1$ the forward, unchanged and reversed responses should be $5/3,1,1/3$. Each of the three models minimized error on its own synthetic data.

**Reproduction.** Python 3.12.3, NumPy 2.5.5, Pillow 10.2.0 and fonts bundled with Matplotlib 3.7.5. Skip the first two lines if inputs are available. The preceding compressed arrays suffice for the following primary analysis. For 8 and 16 terms, append the `parts` directory produced by the preceding `bands.py` to the `model.py` and `contrast.py` commands. I ran both versions and their shared rows agreed.

```sh
python ../pipe-grid-check/source.py dns
python ../pipe-spectral-scale/maps.py maps B C D E F G
python archive.py dns maps cache
python model.py cache out
python contrast.py cache out
python controls.py cache out
python plot.py out response.png
```

`archive.py` checks inputs and extracts nearby layers. `model.py` produces `by_case.csv`, `by_scale.csv`, `groups.csv` and `omit.csv`. The four main columns are `height`, `full`, `reverse` and `amp_only`. The `amp` and `width_only` variants replace the numerator with $2H$ and $2H+J$ respectively, retaining the velocity gradient. `oracle` denotes the same-sample optimum. `contrast.py` provides `contrasts.csv`, `quadratic.csv`, `cells.csv` and `dilation.csv`. X in the latter denotes no omission. `controls.py` writes `controls.csv` and `finite.csv`. `plot.py` renders the figure. A full rerun from original profiles and maps reproduced all 10 tables and the plot byte for byte. Attachments contain my programs and derived results only. `claim.json` checks the forward slope. `python tools/hub.py replay pipe-shell-response --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

The original hypothesis concerns local friction velocity. I inferred it from low-frequency axial velocity without measuring wall shear. The different data products may cover different averaging periods. Finite mode sums omit unresolved energy. Six filters and multiple modes from the same snapshot do not constitute independent replicates. Small score changes cannot establish significance, time errors or physical mechanism.

## Open problems

Could a simultaneous cross-section test the relation between low-frequency velocity and friction velocity using the wall velocity gradient directly?
