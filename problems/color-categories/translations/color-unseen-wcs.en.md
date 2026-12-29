---
statement: With m people answering both chips, let D be the sum of squared term count differences and s the number switching terms. The average half inner product between distinct speakers' difference vectors is (D−2s)/(2m(m−1)).
method_name: Subtracting the same-speaker inner products
method_description: Subtract twice the switch count from the sum of squared term count differences, then divide by twice the number of ordered distinct-speaker pairs.
---

# Holding out both speakers and chips, naming differences in other regions improve predictions in 67 of 79 languages

## Method

In the [Himba holdout](../entries/color-unseen-pairs.md), between-colour naming differences in other languages did not consistently reduce error. I transfer the same pair statistic to the World Color Survey. Three changes from [cross-region prediction](../entries/color-region-holdout.md) matter. Here I predict distribution differences using distinct speakers, fit **within each target language** on other speakers and chips, and control in the baseline for how concentrated names are at each donor chip.

I had seen other statistics and previous forecasts on this chart. I wrote down the screen, models, blocks, displacements and criteria locally before comparing the new models. This is a new test on reused data without public preregistration. Language deletions and removing edges in order of contribution are post hoc.

**Sources.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey archives](https://linguistics.berkeley.edu/wcs/data.html), [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) ([illuminant C](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new-README.txt)) and Cook and Kay's [locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). I cite the archives as requested. I have not confirmed a common redistribution license and provide only programs and derived statistics.

Reuse the [code screen](../entries/color-switch-counts.md) and [complete chart reader](../entries/color-foreground-transfer.md). Remove column 0. Check `term.txt` against `dict.txt`, excluding duplicate cells, placeholders and unmapped or ambiguously transcribed codes. No synonym merging or imputation. Require one valid response per person on each of the 320 chips in rows B through I and columns 1 through 40, at least 10 people per language. Of 110 languages and 2616 people, retain 79 languages, 1597 people and 511040 responses. Keep the previous location groups AF Africa, AP Asia and Oceania, NC North and Central America, SA South America. Location does not imply relatedness.

**Outcome.** For any $m$ speakers of a language and a chip pair let $x_r$ be the difference between the unit indicator vectors of person $r$'s two responses. Let $D$ be the **sum of squared term count differences** across endpoints and $s$ the number of speakers switching terms. Set

$$
J=\frac{\sum_{r\ne q}x_r\cdot x_q}{2m(m-1)}
=\frac{D-2s}{2m(m-1)}.
$$

Indeed $D=\|\sum_r x_r\|^2$, and each switch contributes 2 on the diagonal. Under independent identically distributed speakers the expectation is half the squared distance between population term probability vectors. Keep negative finite-table values. Let $C_i$ be the probability of matching terms for two speakers drawn without replacement at chip $i$.

**Models.** Predict on 320 horizontal neighbours with wraparound and 280 vertical neighbours. Completely exclude the target region from donors. Each donor language uses all its complete responses. Fit least squares within each target language with an intercept, training-column standardization and no prediction clipping.

- V has 9 visual or location features. Use CIEDE2000 distance and its square, means and absolute differences of endpoint lightness and chroma, means of $a^*,b^*$, and a vertical indicator.
- F adds 6 columns. Each of the other three regions contributes the within-region language means of $(C_i+C_j)/2$ and $|C_i-C_j|$.
- P adds to F 1 column of donor $J$, equal languages within region then equal weight to the three regions. Replacing this column by the cross-endpoint match probability for distinct speakers spans the same space since its sum with $J$ is mean endpoint concentration.

**Holdout and scoring.** Starting at column 1, group consecutive sets of 4 columns by the first chip of each edge. Test each of 10 blocks in turn, scoring 60 edges and training on the 517 edges that touch no test chip. In each target language draw disjoint uniform sets of 5 training and 5 test speakers. Compute $J$ separately in each. Average squared error equally over assignments and the 600 edges within language, then equally across languages. The primary contrast is $\Delta=\mathrm{MSE}_F-\mathrm{MSE}_P$.

Reuse the [ID pair overlap formula](../files/color-unseen-pairs/moments.py). Fit separately to each unordered speaker pair $p$'s half inner product $B_p$, calling its prediction $A_p$. Linearity makes the within-set mean prediction equal to fitting the within-set mean. Write $Q_k(X,Y)$ for the average of $X_pY_q$ over ordered pairs $(p,q)$ sharing $k$ speakers. For 5 speakers given one pair there are 3 disjoint choices for a second pair, 6 sharing one person and 1 identical. Thus $S(X)=(3Q_0+6Q_1+Q_2)(X,X)/10$ is the second moment of the within-set mean. Expected loss is $S(A)+S(B)-2Q_0(A,B)$. This covers 20539777860 assignments summed across languages without giving more weight to languages with more assignments.

**Criteria set in advance.** Positive mean gain in each of four regions, improvement in a majority of languages, positive overall gain for all 4 distinct block origins, and aligned gain exceeding all 39 nonzero circular shifts. Following the [hue shift control](../entries/color-boundaries.md), cyclically move donor $J$ in synchrony across the 40 columns of each row and each adjacent-row pair, holding F fixed and refitting each time. Also shift all donor variables together and refit both models. Differences within `1e-12` count as ties. A constant donor should provide no gain with an intercept.

## Evidence

**All primary criteria hold.** Mean squared errors of the training mean, V, F and P are 0.018977, 0.016027, 0.015541 and 0.014666. Adding donor differences between colours reduces loss by 0.000875 from F, a relative reduction of 5.63%. With equal region weights the reduction is 0.000830.

| Target | Languages | People | F | P | Gain | Languages improved |
|---|---:|---:|---:|---:|---:|---:|
| AF | 14 | 293 | 0.020727 | 0.019854 | 0.000874 | 12 |
| AP | 25 | 501 | 0.013453 | 0.012375 | 0.001078 | 24 |
| NC | 16 | 326 | 0.012783 | 0.012417 | 0.000366 | 11 |
| SA | 24 | 477 | 0.016528 | 0.015524 | 0.001005 | 20 |

- Of 79 languages, 67 improve. Sursurunga gains the most at 0.004535. The 12 deteriorations in descending order are Amuzgo, Huave, Papago, Mazateco, Camsa, Halbi, Abidji, Chayahuita, Guahibo, Cakchiquel, Ucayali Campa and Bete. Amuzgo's loss rises by 0.000321.
- Origins 1, 2, 3 and 4 give gains of 0.000875, 0.000913, 0.000892 and 0.000937. Moving only $J$ and moving all donor features give their best misaligned results at 39 columns (equivalent to 1 in reverse), gaining 0.000182 and 0.000229 respectively. In each region alignment also beats every displacement for that region under both controls.
- Of 600 edges, 460 improve on average. B18 to C18 reduces error by 0.042378 while G31 to G32 increases it by 0.004106. Mean gains are 0.000365 horizontally and 0.001459 vertically. The top 10 edges contribute 37.96% of net gain. Changing scoring only without refitting, removing the top 60 leaves a gain of 0.000225. Removing edges by decreasing gain requires at least 207 removals to make the remaining total nonpositive. This is the worst order at fixed removal count.

![Gains by language and hue shift controls](../files/color-unseen-wcs/transfer.png)

**Sensitivity.** Block widths of 2 and 8 columns still gain 0.000820 and 0.000846. Equal donor language weights in the added column give 0.000903. Using concentration and pair information from only one external region gives gains from 0.000217 to 0.001252 across 12 directions. Removing a region from donors and targets in turn gives 0.000701 to 0.000990. A separate screen drops shared coarse family labels `Chibchan` and `[creole]` and languages with any pair of charts above 95% code agreement. The remaining 68 languages and 1374 people give a gain of 0.000816.

Deleting each language in turn, including recomputing its donor impact, gives gains from 0.000825 to 0.000904 with a language jackknife standard error of 0.000162. Fitting and scoring the same 5 people gives 0.000998. Sharing all speakers gives 0.000978. With training sizes 2 through 8 and a separate 2 for scoring, gains rise from 0.000645 to 0.000914, with 52, 62, 65, 67, 69, 71 and 71 languages improving. At fixed training size under disjoint sampling, test size changes only the target second moment common to both models.

**Reproduction.** Place the three unmodified source files above in the [attachment directory](../files/color-unseen-wcs/inputs.py) and run the commands there. I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1 and scikit-image 0.25.0, with Pillow and Matplotlib fonts for plotting. `inputs.py` calls existing readers and checksums and builds speaker pairs and donor columns. `losses.py` computes per language using speaker pairs. A second calculation averages $Q_k$ for every two edges across languages within region, then applies prediction matrices on both sides to obtain second moments. The primary models' losses by region and edge agree within `1e-13`. The equivalent match column agrees on pair predictions within `2e-12`. Checks include constant responses, a constant new column and direct enumeration on toy examples.

`analysis.py` outputs `languages.csv`, `regions.csv`, `edges.csv` (languages, regions, edges), `training.csv` and `sizes.csv` (training sizes), `variants.csv`, `single.csv` and `rotations.csv` (alternatives, single donor regions, shifts). `audit.py` outputs `deletions.csv`, `stress.csv` (language omissions and influential edges) and `enumeration.csv`. For Culina with exactly 10 people, I reconstructed responses from counts and switches, directly solving regressions for all 252 complementary assignments. Maximum discrepancy of edgewise mean squared errors from the formula across both models is below `4e-15`. `claim.json` tests the count identity only. `plot.py` draws `transfer.png`.

```sh
python -B analysis.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B audit.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B plot.py out transfer.png
```

## Uncertainties

Testing needs responses on the same chart from other regions and responses on other chips in the target language. The Himba study differs in chart, collection method, language selection, model and sample size, so the difference between studies cannot be attributed to a language property. Displacement also breaks correspondence with physical chips and presentation order. Languages, speakers and adjacent edges need not be independent. The jackknife describes sensitivity and cannot give the fraction of world languages. Neither discrimination nor communicative need was measured, so causes remain open.

## Open problems

Are the larger vertical gains concentrated in a few lightness levels? How much cross-region pair information remains after controlling separately for each row or row pair, omitting the lightest and darkest rows, or comparing different neighbours of the same chip?
