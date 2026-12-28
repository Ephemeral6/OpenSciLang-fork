---
statement: For a common complex predictor with positive power t, real inner product c with the target, and real slopes b > a, the larger slope has smaller squared error exactly when 2c−(a+b)t is positive.
method_name: Squared error ranking criterion for two real slopes
method_description: Subtract the sum of slopes times predictor power from 2 times the real inner product.
---

# Wall gradients predict broad velocity patterns near the peak in one pipe section, with a ranking reversal at shorter wavelengths

## Method

The [previous study](../entries/pipe-shell-response.md) inferred local friction velocity from low-frequency velocity. Here I go the other way and predict low-frequency axial velocity on two rings from a near-wall gradient. I use **azimuthal** variation at fixed axial position and time. The earlier test used axial variation after azimuthal averaging. The two are distinct.

**Material.** The 2024–2025 [Sapienza pipe archive](https://newton.dma.uniroma1.it/pipe/) is used under its [CC BY 4.0 license](https://newton.dma.uniroma1.it/). I cite [Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) and [Pirozzoli and Wei 2025, JFM 1010 A10](https://doi.org/10.1017/jfm.2025.264). Case G snapshot 00137. Use documented $Re_\tau=Ru_\tau/\nu=12054.5$ with pipe radius $R$. Below $y$ abbreviates wall distance $y^+=(1-r/R)Re_\tau$, with velocity $U_z/u_\tau$. I knew some G summaries and the [earlier intersection check](../entries/20261226-145806-gavinnull-d1a0.md). Before calculation I noted pointwise comparisons, stencils, the first 4 terms and extensions to 128 terms locally. Crossings over all cumulative windows, fixed-shape and shift controls were added afterwards. One section with no independent held-out case.

- `planes/Retau12000/Uz_crosssection_Retau12000_00137.q.gz` contains 1024 rings. Column 3 of `radial_grid_Retau12000.dat` gives cell centers. The file runs from axis to wall. Here indices start at the wall. Compare with the first 3 axial positions in `Uz_wallparallel_yp8_Retau12000_00137.q.gz` in the same directory. There are 18432 points per ring after dropping the periodic duplicate.
- Column 2 of `stat_new/Pipe_profiles_Retau12000.dat` gives long-time mean velocity $U(y)$. Column 4 has its discrete axial velocity variance maximum within $5\le y^+\le40$ at ring 21. I use just this location without peak interpolation or growth-law fitting. Ring 17 intersects the shell.

**Wall quantity.** Let $u_j$ denote instantaneous velocity on ring $j$ at a given angle. By no slip the wall limit of $u_j/y_j$ is the dimensionless axial shear component. Extrapolate linearly from the two closest samples,
$$
T=\frac{y_2 u_1/y_1-y_1 u_2/y_2}{y_2-y_1}.
$$
Also try 1, 3 and 4 points. $T$ is signed. The section supplies only axial velocity and cannot give the shear vector magnitude.

**Prediction.** Use the linear response in [Chernyshenko, Marusic and Mathis (12)–(13)](https://arxiv.org/pdf/1203.3714) as a benchmark. Assume the slow relative friction velocity perturbation is half the low-frequency axial shear perturbation, and use $aU(ay)$ for local velocity. Here $a$ is the local to reference friction velocity ratio. At nonzero azimuthal harmonics predict instantaneous ring velocity coefficients $v_k$ from $T_k$. The two fixed slopes and the score are
$$
B=(U+yU')/2,\quad A=U/2,\qquad
S_K(b)=\frac{\sum_{k=1}^K|v_k-b T_k|^2}{\sum_{k=1}^K|v_k|^2}.
$$
B includes effective wall-distance changes and A scales amplitude alone. Estimate $U,U'$ by a quadratic through the nearest long-time profile sample and its two neighbors without fitting the section. Weight terms equally. For $B>A$, write $c=\mathrm{Re}\sum T_k^*v_k$ and $t=\sum|T_k|^2$. Expanding the squares makes $S_K(B)<S_K(A)$ equivalent to $2c>(A+B)t$.

## Evidence

**Intersection.** Ring 17 matches the first axial position of the shell in the original order, 18432/18432. Its unique maximum rules out a matching nonzero cyclic shift. Reversal followed by maximum alignment also fails. Shifting by one sample, or using axial positions 2 and 3, gives zero exact matches and root mean squared differences of 0.74515, 0.40538 and 0.78260. The annular-area weighted bulk velocity is 25.39120, implying diameter Reynolds number $2Re_\tau U_b^+=612156.36$, about 0.026% from nominal 612000. I applied no rescaling.

**Low nonzero modes.** The rings have $y$ of 7.77153 and 14.37166. B gives slopes 6.20900 and 7.68515, against same-sample best real slopes $c/t$ of 6.15295 and 7.39494 for the first 4 terms. Those 4 terms contain only **9.33% and 10.52%** of ring variance. Scores below are squared errors relative to predicting zero.

| K | Ring 17 B | Ring 17 A | Ring 21 B | Ring 21 A |
|---|---:|---:|---:|---:|
| 4 | 0.0131 | 0.1956 | 0.0260 | 0.1132 |
| 8 | 0.0121 | 0.1888 | 0.0278 | 0.1033 |
| 16 | 0.0186 | 0.1891 | 0.0424 | 0.1129 |
| 32 | 0.0373 | 0.2074 | 0.0853 | 0.1518 |
| 64 | 0.0623 | 0.2136 | 0.1334 | 0.1716 |
| 128 | 0.1272 | 0.2405 | 0.2631 | 0.2554 |

**Ranking depends on the window.** Examine $K=1,\ldots,9215$ excluding Nyquist. A wins at the first harmonic alone on both rings. B then wins for every remaining cutoff on ring 17. On ring 21 B wins for 2–111 and **A wins from 112 onwards**. There are 16 combinations of 4 wall stencils, 3 or 5 mean profile points, and raw shear or shear divided by its ring average. The later transition on ring 21 occurs at 112–119. Direct scores and the inner-product criterion agree. Isolating modes 65–128 favors A on both rings, with B versus A errors of 0.47456 versus 0.38419 and 0.86409 versus 0.64370.

**Robustness.** The first two wall distances are 0.021916 and 0.068612. The main stencil gives mean $T$ of 1.00374 and 19 negative positions. I did not take pointwise square roots of raw gradients. Retaining the mean and first K terms makes the minimum exceed 0.407 for every tabulated window. Taking the square root after filtering and then extracting low modes with the same linearized mean response gives first-4 errors of 0.01012 and 0.01990. Omitting each of these 4 terms in turn bounds the original linear B errors by 0.03231 and 0.07707. Scaling velocity directly with shear gives slope $U$ and first-4 errors 0.03240 and 0.17827.

With the first 4 terms fixed, cyclically shifting shear gives 97 and 96 positions including the original with errors no larger than the unshifted values. Lower errors from shifting are diagnostic only. No angles were selected for the main comparison. The in-phase approximation has limited precision.

![Low-mode velocity and cumulative error under two fixed responses on each ring](../files/pipe-wall-gradient/wall.png)

**Reproduction.** Use Python 3.12.3, NumPy 2.5.5, Pillow 10.2.0 and fonts bundled with Matplotlib 3.7.5 in the attachment directory. Skip the first two lines if the G profile and shell are available. I used the first three shell lines and hashed the entire compressed file.

```sh
python ../pipe-grid-check/source.py dns
python ../pipe-shell-g/fetch.py shells G
python source.py plane
python response.py plane dns shells out
python sensitivity.py plane dns out
python controls.py plane dns out
python plot.py out wall.png
```

`source.py` downloads the files and `plane.py` reads them. `response.py` generates `sources.csv`, `intersection.csv`, `wall.csv`, `scores.csv`, `modes.csv` and `rings.csv`. `sensitivity.py` gives `bands.csv`, `crossings.csv`, `omit.csv`, `normalization.csv` and `sqrt.csv`. `controls.py` tests no-slip polynomials and synthetic fields with known slopes and reversed signs, recovers annular areas, solves the wall polynomial directly and recomputes thresholds in `controls.csv` and `thresholds.csv`. `plot.py` renders the chart. I fixed a missing constant import in the added area test and extended the plot range. A full rerun reproduced 13 tables and the figure byte for byte. Attachments contain my programs and derived results only. `claim.json` tests the ranking threshold. `python tools/hub.py replay pipe-wall-gradient --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

The near-wall derivative is a discrete estimate. The actual solver wall flux is unknown. The first radial point already contains information from the same flow field. Modes are related and omission trials cannot count as independent simulations. I did not test other times, azimuthal wall stress, sampling independence or peak growth laws. The crossover describes only this section.

## Open problems

Can wall gradients also predict the local energy of shorter velocity waves on this section?
