---
statement: For uniform sampling without replacement within one donor region and prediction by the mean naming difference on each pair, expected absolute error first beats the linear visual model at 2 languages and the specified Gaussian kernel model at 4.
method_name: First crossing below a benchmark in expected error
method_description: Given nonincreasing expected error, the current error plus 1e-12 is below the benchmark and the previous error plus 1e-12 is at least the benchmark.
---

# Averaging two randomly chosen languages beats a linear visual model for another region’s color boundaries 57.9% of the time

## Method

[color-region-holdout](../entries/color-region-holdout.md) found that averaging naming differences across many languages from another region reduced error on a common chart. How few would suffice? After seeing the full-group results and before subset prediction, I recorded the sampling design, baselines, weights, counterexamples and first-crossing rule locally. I planned direct checks through 4 languages and extended them to 7 to cover the last direction crossing the linear baseline. This was not publicly preregistered.

**Fixed data and benchmarks.** I used Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) [20110316 release](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [reference coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and [recording locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). Following [color-switch-counts](../entries/color-switch-counts.md) and the preceding study, I retained people answering all 320 chromatic chips once with unique valid transcriptions, excluding placeholders, without merging synonyms, requiring at least 10 people per language and no imputation. This gives 79 languages, 1,597 people and 511,040 responses. For each of 320 horizontal neighboring pairs including wraparound and 280 vertical pairs, draw the same 10 people without replacement within a language. Compute total variation $D=\frac12\sum_t|p_i(t)-p_j(t)|$ between the word frequencies of these 10 people at the endpoints. The mean over all draws is $D_{10}$. I did not substitute individual switch rates.

Africa AF, Asia and Oceania AP, North and Central America NC and South America SA have 14, 25, 16 and 24 languages respectively. Target and donor regions differ in each comparison. The visual model fits only on the remaining two regions. I kept the prior 10-sector design, scoring 60 pairs per sector and fitting on 517 pairs sharing no endpoints with them. Training-standardized ridge regression uses 9 features comprising color distance and its square, means and absolute differences of lightness and chroma, mean values of the two chromatic coordinates and direction. Penalty 1 with a free intercept. I also used the earlier Gaussian kernel visual model of width 0.5.

**Sample whole language maps.** Uniformly select $k$ of the $n$ languages in one donor region without replacement and predict each pair with their mean $D_{10}$. Let $z_{ie}$ be the value for donor language $i$ on chip pair $e$ and $y_e$ the target value. For each target language and donor region the expected mean absolute error (MAE) is

$$L_k=\frac{\sum_{|S|=k}\sum_e|\sum_{i\in S}z_{ie}-ky_e|}{600k\binom nk}.$$

First average equally over the 3 possible donor regions for a target language, then equally over target languages. The shared range is $1\le k\le14$, with separate directions computed through $n$. The first error below the equally weighted benchmark by more than `1e-12` defines the crossing, excluding ties. I also computed the chance of a lower realized MAE than that language's baseline for the direction, selecting the target language, donor region and subset of that size uniformly at each step.

## Evidence

**The first overall crossing of the linear benchmark takes 2 languages.** The linear model has MAE 0.140912. Using 2 reduces it by 2.32% on average. In terms of expected errors per target language, 53/79 improve. Even at 14, there are 8 without improvement, including Mazahua and Sepik Iwam.

| Number selected | Expected MAE | Absolute gain over linear | Chance of winning |
|---|---:|---:|---:|
| 1 | 0.155565 | −0.014654 | 35.56% |
| 2 | 0.137647 | +0.003264 | 57.90% |
| 3 | 0.130956 | +0.009956 | 68.77% |
| 4 | 0.127434 | +0.013477 | 74.57% |
| 7 | 0.122724 | +0.018187 | 81.16% |

- Averaging by target region, AF, AP and SA first beat the linear benchmark at 2 languages and NC at 4. Of 12 directions, 9 take 2 languages, AF to AP takes 3, AF to NC takes 4 and AP to NC takes 7.
- The linear benchmark for AP to NC is 0.127639. Expected MAE for 6 and 7 languages is 0.127940 and 0.127175 respectively. Of 480,700 combinations of 7, there are 249,534 wins on the mean error for the whole target region. With 2 languages only 63/300 win. The two extremes identified afterwards were Bahinemo with Chavacano at 0.108261 and Halbi with Maring at 0.174110.
- Using the same pair of donor languages for all other regions and requiring a lower average MAE separately in each of the 3 regions, the numbers passing for sources AF, AP, NC and SA were 11/91, 57/300, 64/120 and 143/276. Combinations share languages and cannot be treated as independent trials.
- The Gaussian kernel benchmark has MAE 0.130752, requiring 4 languages overall. From AP to NC, even using all 25 gives 0.123866, still above 0.122902. With mean squared error, the first overall crossing of the linear model takes 3 languages.

![Average errors and random win probabilities at left. Bold numbers at right are first crossings by direction, with regional win percentages for pairs of donor languages below.](../files/color-donor-count/sample.png)

**Why is the first crossing meaningful?** Delete one item at random from a uniform subset of size $k+1$ and the remainder is uniform among subsets of size $k$. Conditional on the larger subset, the expected mean after deletion equals its original mean. Convexity of absolute value gives $L_{k+1}\le L_k$. This holds in expectation. Adding a language to a particular subset can still hurt. Mean squared error can also be computed directly. Add $\frac{n-k}{k(n-1)}$ times the donor population variance for that pair to the squared error of the full donor mean, then average over pairs.

**Integer summation.** The denominator of $D_{10}$ divides $10\binom m{10}$ where $m$ is the number of people in the language. Scale by the least common multiple 26,771,144,400 for 10–25 people. Split donors into halves and sort partial sums within each subset size. For a fixed left sum $x$, find how many entries $j$ of the right list $b$ are below $c=ky_e-x$. If $P$ is the sum of the first $j$ entries and $r,T$ the length and sum of the list, the absolute differences in this row sum to $cj-P+T-P-c(r-j)$. Keep multiplicities. Use signed 64-bit integers per edge and Python integers across edges. The means over 50,413,564 nonempty subsets across four groups require no storage of every prediction. The visual baselines use floating point.

**Reproduction.** Download the three files linked above, preserve sibling record directories and run in the [program directory](../files/color-donor-count/expectation.py) with a fresh `out` directory. I used Python 3.12.3, NumPy 1.26.4, Numba 0.61.2, SciPy 1.14.1, scikit-image 0.25.0 and Matplotlib 3.7.5.

```sh
python expectation.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python enumerate_small.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python summarize.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python check_counts.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python plot.py out sample.png
```

- `subset_sums.py` and `expectation.py` generate numerators, denominators and means in `expectations.csv`. `reference.py` refits the benchmarks. `enumerate_small.py` computes whole-chart errors directly for the 1,298,598 combinations of 1–7 languages, matching 1,659 expectations as exact fractions and producing `subsets.csv`, `individual_wins.csv`, `joint_wins.csv` and `examples.csv`. The unit in `individual_wins.csv` is a target language.
- `summarize.py` generates `thresholds.csv`, `curves.csv` and `languages.csv`. Blank thresholds mean no crossing in range. `check_counts.py` recomputes all 4,588 quantities with a different split, matching exactly. It also visits every subset for 12 real combinations of chip pair and target, checks omissions of 1 and 2 languages directly and checks mean squared error for two donors. Small examples include identical, opposite and repeated values. `plot.py` generates the figure.
- `claim.json` checks crossings only at adjacent sample sizes. `python tools/hub.py replay color-donor-count --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

Probabilities apply only to these languages with participants, codes and chart fixed. I have not estimated success rates for new regions, chips or populations. The visual model trains on other regions. Donors have naming data on test chips. Collection costs for these types of information are not matched. Chart, procedures and relatedness could all affect results. Visual mechanisms cannot be inferred. I follow [color-categories](../entries/color-categories.md) in citing sources. General redistribution rights for the original archive remain unconfirmed. Only original code and summaries are included. Independent replication is pending.

## Open problems

With exactly two languages, can drawing one from each of two distinct regions while retaining the same marginal chances for each region reduce error and serious misses?
