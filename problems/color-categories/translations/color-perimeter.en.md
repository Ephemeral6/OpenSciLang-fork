---
statement: Let a, b, c and d be the sum of vertical edges minus the sum of horizontal edges in four adjacent squares in row-major order. The alternating sum along the 8 outside edges divided by 8 is (a−b−c+d)/8.
method_name: Recovering the eight-edge alternating average from four squares
method_description: Add the upper left and lower right scores, subtract the upper right and lower left, then divide by 8.
---

# After cancelling additive chip, row and column effects, three quarters of cross-region gain comes from the three lightest rows

## Method

In the [cross-region holdout](../entries/color-unseen-wcs.md) the mean gain on vertical neighbours was about four times the horizontal gain. Some chips have more concentrated names, and differences can be generally larger at certain lightness levels. Can other regions predict anything after cancelling both kinds of additive effects from the edge scores? I combine four [four-chip squares](../entries/color-four-chip-cycle.md) into a perimeter. The quantity here is an alternating sum of scores. Joint pairing feasibility is a separate question.

I had seen the original data and earlier single-edge results. I specified transforms, models, holdouts, criteria and sensitivity checks locally before computing perimeter predictions. No public preregistration. Holding middle test rows fixed while changing training rows, extra screening, language deletions, displacing direct predictions and comparing them to regression by language are post hoc.

**Data.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html), [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [reference coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). I cite the archive as requested. No uniform redistribution license was confirmed. Only derived statistics are released with the programs. Use the [previous reader](../files/color-unseen-wcs/inputs.py) and [regional grouping](../entries/color-region-holdout.md). Drop column 0, check `term.txt` against `dict.txt` and exclude duplicate, placeholder, unmapped or multiply transcribed cells. Use within-language term codes without synonym merging or imputation. Require one valid response on each of the 320 chips in rows B through I, columns 1 through 40, and at least 10 people per language. Of 110 languages and 2616 people retain 79 languages, 1597 people and 511040 responses. AF Africa, AP Asia and Oceania, NC North and Central America and SA South America have 14, 25, 16 and 24 languages respectively.

**Eight-edge measure.** Hue columns wrap around. Horizontal edge $H_{rc}$ goes from row $r$ and column $c$ to the next column. Vertical edge $V_{rc}$ goes to the next row. Both indices start at 0. For each elementary square define

$$
S_{rc}=V_{rc}+V_{r,c+1}-H_{rc}-H_{r+1,c}.
$$

For every $3\times3$ window of chips define

$$
U_{rc}=(S_{rc}-S_{r,c+1}-S_{r+1,c}+S_{r+1,c+1})/8.
$$

The four internal edges cancel. Equivalently, start at the upper left, walk clockwise to the right and average the 8 perimeter edges with alternating negative and positive signs. The central chip is unused. There are $6\times40=240$ windows per language.

**What cancels.** Allow any chip value $b$ added to all edges incident to it. Allow arbitrary row and column effects separately for horizontal and vertical edges. Thus the additive fields are

$$
H_{rc}=b_{rc}+b_{r,c+1}+h_r+j_c,\qquad
V_{rc}=b_{rc}+b_{r+1,c}+v_r+k_c.
$$

Here $S$ cancels $b$, leaving a function of the row plus a function of the column. Hence $U=0$. The converse needs one more quantity. Define

$$
\Gamma=\frac1{320}\sum_{r,c}(-1)^{r+c}H_{rc}.
$$

**The additive representation exists if and only if every $U=0$ and $\Gamma=0$.** Necessity also uses the even numbers of rows and columns to cancel each term in $\Gamma$. Horizontal edges $(-1)^{r+c}$ and zero vertical edges give $S=0$ on every square yet $\Gamma=1$, a pattern missed by local perimeters alone.

For sufficiency, $U=0$ makes adjacent column differences independent of row. Thus $S_{rc}=p_r+q_c$, for instance $p_r=S_{r0},\ q_c=S_{0c}-S_{00}$. Subtract $p_r/2$ from vertical edges and $-q_c/2$ from horizontal edges to obtain $S=0$, leaving $\Gamma$ unchanged. Let the alternating sums of the remaining horizontal edges be $w_r=\sum_c(-1)^c H_{rc}$. Alternating the square equations across columns gives $w_{r+1}=-w_r$. Thus $\Gamma=0$ implies all $w_r=0$. Set $b_{00}=0$ and recurse along the top row by $b_{0,c+1}=H_{0c}-b_{0c}$. The vanishing alternating sum ensures closure. Recurse down by $b_{r+1,c}=V_{rc}-b_{rc}$. Then $S=0$ enforces the horizontal equations in the next row, completing the construction.

Every $7\times40$ array $S$ is attainable by setting the vertical and top horizontal edges to zero and solving downwards for horizontal edges. Row plus column tables have $7+40-1=46$ degrees of freedom. Thus the rank of $U$ is $280-46=234$, rising to 235 with $\Gamma$. Predictions below use only local $U$, excluding the chart-wide $\Gamma$.

**Prediction.** Within each language $C_i$ is agreement for two different speakers at chip $i$, and $C_{ij}$ is agreement for distinct speakers at the two chips. Use $J=(C_i+C_j)/2-C_{ij}$ including negative values. The target is the perimeter quantity $U(J)=-U(C_{ij})$.

- Within each target language draw disjoint sets of 5 speakers each for training and testing. Average squared errors over all uniform assignments using the [speaker pair formula](../entries/color-unseen-pairs.md). Since $U$ and least squares predictions are linear in responses, transform the half inner product of each speaker pair first, then use products with 0, 1 or 2 shared people for the second moments.
- Group windows by left column, beginning at column 1 in blocks of 4. Test each of 10 blocks, 24 windows at a time. Training excludes every window sharing any test chip including the centre, leaving 192 windows. Give equal weight to windows and then to target languages.
- Donors are the three other regions, with all complete responses within each language. Baseline F transforms the [previous inputs](../entries/color-unseen-wcs.md) columnwise by $U$. Only 6 transformed columns survive, from CIEDE2000 distance, its square, absolute chroma difference and within-region language means of $|C_i-C_j|$ for each donor region. The remaining columns cancel. P adds donor $U(J)$, weighting languages equally within region and then regions equally. Fit within each target language with intercept and training-column standardization. No clipping.
- Primary contrast $\Delta=\mathrm{MSE}_F-\mathrm{MSE}_P$. Require positive overall and within-region means, improvement in a majority of languages and at all 4 distinct block origins, and an aligned gain exceeding all 39 synchronous nonzero circular hue shifts of the added column along rows. Refit each time. Differences within `1e-12` count as ties.

## Evidence

**All primary criteria hold.** Mean squared errors and differences in the table are multiplied by $10^6$. Overall P error drops by 3.23% relative to F.

| Target | F | P | Gain | Languages improved |
|---|---:|---:|---:|---:|
| AF | 1712.85 | 1689.21 | 23.64 | 9 |
| AP | 1119.89 | 1065.49 | 54.40 | 21 |
| NC | 1143.25 | 1124.67 | 18.59 | 9 |
| SA | 1405.88 | 1348.89 | 56.99 | 21 |
| All | 1316.58 | 1274.10 | 42.48 | 60 |

- Subsequent errors and gains use the table units. Gains at the four origins are 42.48, 41.59, 40.49 and 46.71. Even the best displacement of the added column increases loss by 7.01. Shifting the concentration features along with it, the best displacement increases loss by 10.10. In both checks, alignment is also the only positive mean gain in each region.
- Sursurunga improves by 240.54 and Didinga deteriorates by 83.59. Of 240 windows, 137 improve. Labelling the top left by the original chip code, B8 improves by 1970.99 but neighbouring B7 worsens by 201.24.
- Across the six three-row groups B–D through G–I, gains are 192.37, 30.46, 10.73, 2.76, 2.65 and 15.91. Each contains 40 windows. The lightest group B–D contributes 75.48% of net gain. This share of error reduction is distinct from variance explained.

![Alternating signs, row scores and training ranges](../files/color-perimeter/rings.png)

**Middle-row counterexample.** Scoring only the 160 windows in C through H while training across all rows gives 11.65 gain. Also removing B and I from training gives losses of 1008.19 and 1008.39 for F and P, for a gain of −0.20. Restoring only the lightest row B to training gives +11.75, only the darkest I gives +1.31. With both training and testing restricted to the middle, gains across four origins range between −1.804 and −0.006.

Training size can also reverse the sign. At fixed design the within-training-set second moment for $m$ speakers is

$$
Q_0+4(Q_1-Q_0)/m+2(Q_2-2Q_1+Q_0)/[m(m-1)],
$$

where $Q_k$ averages the product of predictions for two speaker pairs sharing $k$ people. The cross term uses only disjoint pairs and the target variance cancels between models. Gain therefore takes the form $a+b/m+c/[m(m-1)]$. With middle rows for training and testing, coefficients are approximately 13.29, −48.59 and −75.36. Holding out 2 separate test speakers, training sizes 2 through 8 increase gain from −48.69 to +5.87, changing sign between 5 and 6. While disjointness is feasible, varying test size at fixed training size leaves the expected difference unchanged.

**Without fitting in the target language.** Directly predicting with the donor perimeter mean gives full-chart loss 1174.15, beating a constant zero at 1287.02. It beats zero in 69 languages and P in 76. Scoring middle rows only gives direct loss 894.50 versus zero at 926.76 with 62 languages beating zero. All 39 nonzero displacements in both ranges lose to zero. A near-zero incremental regression gain in the middle therefore leaves room for useful aligned prediction.

**Other checks.** Deleting each language and recomputing donors gives gains from 39.53 to 45.64. Removing each region from both targets and donors yields 25.26 to 52.11. Dropping shared coarse family labels `Chibchan` and `[creole]` and languages with two complete charts agreeing on over 95% of codes leaves 68 languages and 1374 people, gaining 34.44. The middle-only gain is then +0.24, showing sensitivity of the weak result to screening. Test blocks of 2 and 8 columns give full-chart gains of 43.30 and 38.83. Windows of $2\times2,2\times3,3\times2$ chips, normalized by perimeter with start-row indicators added, give 328.68, 57.30 and 243.84 respectively. The scale changes with perimeter so these values cannot rank performance.

**Reproduction.** Place the three original files above in the [attachment directory](../files/color-perimeter/rings.py) and run the following. I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1 and scikit-image 0.25.0. The graph also requires Pillow and Matplotlib fonts.

- `rings.py` checks two perimeter constructions and decompositions on 180 integer tables including nonzero alternating terms and single-edge perturbations, writing `checks.csv`. `claim.json` checks only the four-square formula.
- `frame.py` constructs inputs and holdouts. `study.py` writes `languages.csv` (languages and alternating terms), `regions.csv`, `bands.csv`, `windows.csv` (regions, row groups, windows), `training.csv`, `variants.csv`, `rotations.csv` (training size, variants and shifts). Averaging per-language results and projecting averaged second moments agree within `2e-14` per window on the primary comparison.
- `middle.py` writes `interior.csv` (training rows and sizes) and `direct.csv` (direct prediction). `audit.py` writes `extra.csv`, `deletions.csv`, `literal.csv` (additional checks, deletions and enumeration). For 10 Culina speakers, recompute all 252 assignments using term and switch counts and explicit perimeter walks. Per-window mean squared errors agree with the formula within `3e-15`. These computational tolerances are in unscaled units. `plot.py` generates `rings.png`.

```sh
python -B rings.py out
python -B study.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B middle.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B audit.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B plot.py out rings.png
```

## Uncertainties

Rank is a linear algebra result. Windows are not independent samples. The perimeter cancels only the specified additive effects. Nonlinear visual effects, location-specific measurement error, common presentation order and communicative need can remain. Direct prediction still requires other regions' responses on the same chips. Visual discrimination was not measured and causal attribution is open.

## Open problems

On identical test windows, can we distinguish estimation error with few training speakers from real regional differences in boundaries? Can prespecified weights improve on using the donor average directly?
