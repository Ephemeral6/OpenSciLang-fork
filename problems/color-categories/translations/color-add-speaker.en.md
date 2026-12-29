---
statement: When the test group stays fixed and a training speaker is added uniformly, loss of both-task success per transition is computed from extensions of old joint wins minus transitions retaining a joint win.
method_name: One-step joint-win loss with the test group fixed
method_description: Multiply old joint wins by the number of available additions, subtract retentions, and divide by the new split count times the new training size.
---

# Adding a training speaker can undo a joint gain on two colour predictions in all 79 languages

## Method

The [shared-panel study](../entries/color-shared-panels.md) asked what happens when a training speaker is added with the test panel fixed. The [training-size study](../entries/color-training-sizes.md) found strictly increasing **mean gains** for both predictions in every language. The [five-person split study](../entries/color-one-split.md) measured the **probability** of both improving. I tested its monotonicity and tracked outcomes before and after adding a speaker to the same split.

Draw disjoint training and test groups uniformly, using the same split for both tasks. A joint win means the extended model reduces test mean squared error by more than `1e-12` relative to baseline in each task. The comparison is between models on a given split. Ties and gains not exceeding the threshold are nonwins. After an old joint win, draw a speaker uniformly from outside both groups and add them to training without redrawing the test group. If joint-win probability never decreases, new wins cannot be fewer than lost ones at any adjacent step. Retention on every split further requires zero losses.

I had seen the earlier data, sizes, mean-gain curves and the split table with 5 in each role. Before seeing other census results I recorded test size 5 as primary, size 2 as control, fixed language cohorts and the counterexample criteria locally, without public preregistration. Stratification by mean-gain signs over the common range is post hoc. All responses come from the original survey. There is no independent new sample.

**Data.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html), [20110316 version](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [20120228 location table](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html). I used the [regional partition](../entries/color-region-holdout.md) and followed citation requirements. I did not establish a common redistribution licence for raw answers. Only code and aggregates are provided. Check `term.txt` against `dict.txt`, retaining distinct within-language term codes, without synonym merging or imputation. Exclude column 0, duplicate cells, placeholders and codes with absent or ambiguous transcriptions. Require exactly one valid response on each of 320 chips in rows B through I, columns 1 through 40, and at least 10 speakers per language. From 2616 speakers in 110 languages this retains 1597 speakers in 79 languages, totalling 511040 answers.

**Scoring.** Keep [edge E](../entries/color-unseen-wcs.md) and [perimeter U](../entries/color-perimeter.md) definitions. Let $x_i$ be the difference of the one-hot term vectors at an edge's two endpoints. Average $x_i\cdot x_j/2$ over unordered pairs of distinct speakers within a group. E has 320 horizontal edges wrapping around hue and 280 vertical edges. U has 240 windows of size $3\times3$. Starting to the right from the upper left, average the 8 perimeter edges clockwise with alternating signs starting negative.

- The E baseline includes CIEDE2000 distance and its square, means and absolute differences of lightness and chroma, means of $a^*,b^*$, orientation, and the language averages of the mean and absolute difference of endpoint naming concentrations in each of the three outside regions. Concentration is the probability of two distinct speakers using the same term. Add one outside-region edge score column, weighting languages equally within regions and then regions equally. The outside regions use complete samples. U transforms each column by the same perimeter operation, retaining 6 nonzero baseline columns and the added column.
- Fit separate least squares per language with intercept and no clipping. Starting with column 1, form 10 folds of 4 columns each by edge start or left window column. Exclude from training every edge or window touching test chips, including window centres. Each fold trains on 517 edges and tests on 60 for E, and trains on 192 windows and tests on 24 for U. Weight all held-out positions equally.

**Counting adjacent panels.** Let $n$ be the number available, $t$ the test size and $m$ the training size. For $2\le m\le n-t$ enumerate all $D_m=\binom nt\binom{n-t}m$ splits. Write $W_m$ for joint wins. With the same test group there are $J_m=mD_m=(n-t-m+1)D_{m-1}$ directed transitions from training size $m-1$ to $m$. Let $H_m$ count joint wins at both ends. Divide losses and new wins by all transitions to get

$$L_m=\frac{(n-t-m+1)W_{m-1}-H_m}{J_m},\qquad G_m=\frac{mW_m-H_m}{J_m}.$$

The marginal split at each end is uniform, so $G_m-L_m=W_m/D_m-W_{m-1}/D_{m-1}$. Old wins and nonwins can switch. Compute rates within each language and then average equally. I also give two conditional probabilities. Write $p=W_{m-1}/D_{m-1}$. Conditioning on old wins within each language before averaging gives $\mathrm{mean}(L_m/p)$, restricted to languages with $p>0$. Choosing a language uniformly, then a transition uniformly and finally conditioning on old wins gives $\mathrm{mean}(L_m)/\mathrm{mean}(p)$. The latter gives more weight to languages with high previous joint-win rates.

**Enumeration.** For each task over all held-out positions, each column of $Y$ is the score of a speaker pair. The corresponding baseline and extended predictions are $F,P$. With $K$ positions, write $A=(F-P)^\top(F+P)/K$, $B=2(F-P)^\top Y/K$. For sets $R,S$ of unordered pairs within the training and test groups let $l=|R|,b=|S|$. Linearity of least squares and the difference of squares give

$$\Delta=\sum_{i,j\in R} A_{ij}/l^2-\sum_{i\in R,j\in S}B_{ij}/(lb).$$

Collect $A_{ij}$ by the union of the two pairs, involving at most 4 people. A subset sum transform then gives all training sums. For each test group average the corresponding columns of $B$ first and share partial sums across blocks of training subsets of the remaining people. Store each training split's joint outcome in a bit. Compare labels differing by one training speaker with the same test group to obtain $H_m$. The statistics retain no individual rosters.

## Evidence

**Test size 5.** The 1123 rows cover 1054603556097 splits and 10255785058470 additions. The table holds 79 languages fixed. The first four numeric result columns show joint-win rate at the new size, losses and new wins among all transitions and net change in percentage points. The last two show conditional losses as defined above.

| Train | Joint % | Lost % | New % | Net change | Condition within each language % | Condition last % |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 40.91 | — | — | — | — | — |
| 3 | 52.18 | 4.44 | 15.70 | +11.26 | 21.42 | 10.85 |
| 4 | 57.55 | 3.72 | 9.10 | +5.37 | 15.12 | 7.14 |
| 5 | 60.56 | 3.04 | 6.05 | +3.01 | 11.99 | 5.28 |

In each of the first three steps all 79 languages had some lost wins, and 4 languages had lower joint-win rates at each step. The means increased stepwise within all four regions. For the fixed 70 languages with at least 15 speakers, joint-win rate rose stepwise from 39.91% with 2 training speakers to 64.49% with 10. For the fixed 44 languages with at least 20 it rose from 42.57% at 2 to 68.39% at 15.

![Losses and new wins at each addition and every language with a decline](../files/color-add-speaker/transitions.png)

**Counterexamples.** Across all possible sizes, 1041 of 1044 within-language steps had some loss, with 86 net declines across 12 languages. The largest decline occurred in Didinga from 2 to 3 training speakers, from 13.09% to 8.99%. Of the 86 declines, 3 occurred while both mean gains were positive at both sizes and increasing.

| Language | Train | Previous joint % | New joint % |
|---|---|---:|---:|
| Aguacateco | 15→16 | 83.4482 | 83.4193 |
| Kuku-Yalanji | 12→13 | 67.4792 | 67.4603 |
| Nafaanra | 18→19 | 98.9184 | 98.8895 |

For example, Aguacateco had 325584 transitions with 269139 retained wins, 2555 lost and 2461 new, a net loss of 94. Mean gain on E increased from 0.00095908 to 0.00096104 and on U from 0.000072709 to 0.000072940. Each of these three declines is below 0.03 percentage points.

**Test size 2.** The 1360 rows cover 51886332714 splits and 579742611411 transitions. From 2 to 8 training speakers the equally weighted joint-win rate across 79 languages increased stepwise from 36.73% to 51.97%. Across all available sizes there were 195 declines in 51 languages, of which 127 had both mean gains positive before and after.

The feasible training ranges differ between test sizes. On only the 1044 shared steps, testing on 5 versus 2 gave 86 versus 108 declines, with 49 in common. Further restricting to the 765 steps with both mean gains positive before and after gave 3 versus 57, only 1 in common. This compares marginal probabilities at matched sizes. Individual test samples were not nested across the two test sizes.

**Checks.**

1. With $A,B$ fixed at double-precision inputs, mark candidates with $|\Delta-\mathrm{cut}|\le 10^{-14}$ during the scan. Here $\mathrm{cut}$ is the double-precision value of `1e-12`. Weight the two sums and the threshold by $b,-l,-bl^2$ respectively and recompute the sign in integer units of $2^{-1152}$. Equality is a nonwin. Testing on 5 flagged 17 and 205 cases for E and U, and testing on 2 flagged 1 and 3. Even arbitrary relabelling of all flagged outcomes can shift a step's net change by at most the sum of the flagged fractions for both tasks at both ends. Over all declining steps the largest bound was `1.376e-7` in probability, rounded up. All 86 and 195 declines survive.
2. Reversing speaker numbering and changing subset block width from 64 to 32 reproduced all counts in 2483 rows, including flags. With 5 in each group the E, U and joint-win counts for each language across 20539777860 splits matched the earlier table. Tests included 25 synthetic inputs such as all wins, all losses, opposite directions or random data and 6 boundary inputs involving equality, immediate neighbours, cancellation or subnormals, totalling 1068807 splits.
3. For all 9 languages with at most 14 speakers I directly fitted fold-wise QR regressions to each subset's mean response and used squared residual differences on 5163673 splits and 24319329 transitions, without the pair-matrix formula or enumerator above. All 143 rows agreed on E, U, joint and retained wins. The smallest distances to the threshold were about `1.32e-10` for E and `6.06e-12` for U.
4. Separately calculate the mean gains. Average ordered combinations of speaker pairs in $A$ by whether they have 0, 1 or 2 speakers in common. Fixing the first pair in the training group, the respective counts of second pairs are $\binom{m-2}{2},2(m-2),1$. Take that weighted average and subtract the mean of $B$ for disjoint pairs. By uniform sampling this expression is invariant to feasible test size. Over 1360 rows the maximum absolute difference from the existing means was below `2.61e-18`. Both means increased strictly at every adjacent training size.

**Reproduction.** `driver.py` and `panels.cpp` generate `t5.csv` and `t2.csv`. `describe.py` gives `averages.csv`, `language.csv`, `declines.csv` and, when the reverse run is supplied, `reverse.csv`. `common.py` produces the size-matched comparison `matched.csv`. `plot.py` draws the figure. `control.py`, `direct.py` and `expect.py` give synthetic checks `controls.csv`, small-panel direct regressions `direct.csv` and mean gains `expectation.csv`, respectively. `claim.json` tests only the transition counting formula.

From the attachment directory keep the dependencies in sibling record directories and download the 3 inputs above. To recompute summaries alone, run `python -B describe.py . .. report` and `python -B common.py . .. report`. A full example follows. I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1, scikit-image 0.25.0, Numba 0.61.2, G++ 16.1.0 and Matplotlib. I limited OpenBLAS to 1 thread and Numba to 4 threads, using 2 or 4 OpenMP threads for the primary enumeration.

```sh
mkdir out reversed
g++ -std=c++17 -O3 -march=native -fopenmp -ffp-contract=off panels.cpp -o panels
g++ -std=c++17 -O3 -march=native -fopenmp -ffp-contract=off -DBLOCK32 panels.cpp -o alt
python -B control.py ./panels out
python -B driver.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ./panels out 5
python -B driver.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ./panels out 2
python -B driver.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ./alt reversed 5 --reverse
python -B driver.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ./alt reversed 2 --reverse
python -B describe.py out .. out reversed
python -B common.py out .. out
python -B direct.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out out
python -B expect.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-training-sizes out
python -B plot.py out transitions.png
```

## Uncertainties

- Enumeration eliminates the error of drawing only some panels from the retained sample. Splits reuse speakers extensively and are dependent. Probabilities apply only to these complete responders, fixed external data, chip folds and models. A joint win only means both test errors improved beyond the threshold. It need not be practically important and does not identify individual colour perception or causal effects.
- Sign recomputation takes the fitted double-precision inputs as given. The flagging range is a numerical sensitivity check, with no formal error proof covering the entire floating-point computation and regression. Direct fitting shares cleaning and features with the main calculation. Small declines may change with coordinates, fold origin or estimator.
- Here enlarging training holds test size fixed and uses more people overall. Varying test size preserves mean gains but changes the test score distribution. I did not separate the contributions of marginal variability and dependence to joint-win probability.

## Open problems

With total recruitment fixed, which allocation maximizes joint-win probability when a test speaker switches to training? Does the same allocation work best for obtaining a majority of winning assignments after first fixing the roster?
