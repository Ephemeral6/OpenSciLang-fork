---
statement: When inclusion probabilities are held fixed, switching from two languages in one region to one language from each of two regions reduces expected squared error by half the difference between the variance of regional means times G/(G−1) and the finite-sample correction.
method_name: Effect of pairing two donor languages on mean squared error
method_description: Compute expected mean squared error within minus across regions. Positive values favor cross-region sampling.
---

# Drawing two languages from different regions lowers average error for all 79 targets but can worsen the worst case

## Method

Following [color-donor-count](../entries/color-donor-count.md), use two donor languages to predict naming boundaries between chips in another region. The within-region results were known. Before computing cross-region combinations I recorded the design, means, serious-error measure, label-shuffle control and falsification rules locally without public preregistration. Additional quantiles, the worst-tenth mean, centering and language deletions are post hoc checks.

**Data.** I used the filters and regions from [color-region-holdout](../entries/color-region-holdout.md), Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and [recording locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). Following [color-switch-counts](../entries/color-switch-counts.md), exclude placeholders and codes lacking a unique valid transcription without merging synonyms. Require one valid response per person on each of the 320 chromatic chips, at least 10 people per language and no imputation. There are 79 languages, 1,597 people and 511,040 responses. Africa AF, Asia and Oceania AP, North and Central America NC and South America SA have 14, 25, 16 and 24 languages respectively.

For 320 horizontal neighboring pairs including wraparound and 280 vertical pairs, draw the same 10 people within a language without replacement. Average total variation $D=\frac12\sum_t|p_i(t)-p_j(t)|$ between endpoint naming proportions over all draws to obtain $D_{10}$. I directly averaged donors' $D_{10}$ without fitting a visual model. Coordinates are only needed to repeat the chart checks.

**Change only the pairing.** Exclude the target language's entire region, leaving $G=3$ regions. Let region $g$ contain $n_g$ languages.

- Within regions, select one region uniformly and then two languages uniformly without replacement. Each pair has probability $1/[G\binom{n_g}2]$.
- Across regions, select two distinct regions uniformly and one language uniformly from each. A pair from $g,h$ has probability $1/[\binom G2 n_g n_h]$.

Inclusion probability is $2/(Gn_g)$ under either design. Use a fixed donor pair for the whole chart and compute mean absolute error (MAE) against the target across 600 pairs of chips. For each target take the probability-weighted expectation and 90th percentile over donor pairs (first value reaching cumulative probability 0.9), then average each statistic equally over target languages. Require both to fall to claim improvement in typical and serious errors together. Count differences within `1e-12` as ties. Report maxima separately.

## Evidence

Results cover all 131,783 target-language and donor-pair combinations. Each row summarizes within target language before averaging across languages.

| MAE statistic | Within | Across | Languages lower across regions |
|---|---:|---:|---:|
| Expectation | 0.137647 | 0.134889 | 79 |
| Median | 0.136309 | 0.132892 | 77 |
| 90th percentile | 0.163566 | 0.158419 | 78 |
| 99th percentile | 0.186210 | 0.184515 | 48 |
| Worst 10% mean | 0.173575 | 0.170341 | 66 |
| Maximum | 0.202390 | 0.204754 | 31 |

Average error fell by 2.00% relative. Wobe had the smallest reduction at 0.001118 and Apinaye the largest at 0.004878. Tifal's 90th percentile rose from 0.177621 to 0.178100, the only exception. Teribe's maximum rose from 0.164176 (Ucayali Campa with Shipibo) to 0.188850 (Didinga with Shipibo). I used exactly the worst 10% by probability, taking only the required mass at the boundary.

![Languages sorted separately for each measure. Green indicates lower error across regions and red higher error. The vertical scale shows differences multiplied by 100.](../files/color-donor-mix/design.png)

**Why can error change with equal inclusion probabilities?** For each chip pair let $a,b$ be signed errors of the two donors relative to the target. Then

$$\frac{|a+b|}{2}=\frac{|a|+|b|}{2}-\mathbf{1}_{ab<0}\min(|a|,|b|).$$

The first term on the right has the same expectation under both designs. Strictly opposite signs increase from 30.13% to 32.81% by weight. Mean cancellation (zero for like signs) increases from 0.017918 to 0.020676, exactly accounting for the 0.002758 MAE gap. This arithmetic decomposition cannot identify the causes of linguistic differences.

**An exact criterion for squared error.** For each chip pair let $B$ be the population variance of regional means and $C$ the regional mean of within-region population variances $V_g$ divided by their respective $n_g-1$. Expected squared error within minus across is

$$\frac12\left(\frac{G}{G-1}B-C\right).$$

Expanding the square cancels the target and individual donor terms, leaving half the difference in expected donor products. Centering on the equally weighted mean of region means, the expected product within regions is $B-C$, with a negative correction for sampling without replacement, and across regions it is $-B/(G-1)$. With the donor pool fixed this contrast is independent of the target values. Averaging over pairs, observed mean squared error decreases from 0.031617 to 0.030386. The sign can reverse. Suppose each of 3 regions has two languages taking values 0 and 1, with target 0.5. Within-region averaging is always correct and cross-region expected absolute error is 0.25. If instead each of the three groups is internally constant at 0, 1 and 0 respectively, cross-region sampling reduces absolute error by $1/3$. Identical values give a tie.

**Robustness.**

- With targets and donors fixed within each comparison, I permuted donor region labels preserving sizes. I used PCG64 seed 312 with 4,999 permutations each in AF, AP, NC, SA order. No shuffle matched the original average improvement in any group. Add-one upper-tail fractions were 0.0002 each. I did not pool the tests. Location labels may track relatedness and survey procedures, so this cannot establish geographic causation.
- Dropping each language from all roles, mean error reduction ranges from 0.002552 to 0.003179 and the 90th percentile reduction from 0.004594 to 0.006680. Only dropping Didinga changes the average effect on maxima to an improvement. Removing 4 languages with any pair of complete charts agreeing on over 95% of codes also improves maxima. This does not establish recording errors.
- Dropping each region or excluding both the above 4 languages and those with cross-region family labels still improves the mean and 90th percentile. With actual within-person switch rates the average gain is 0.003974. Subtracting each language's chart mean and comparing only relative fluctuations still yields a gain of 0.002198.

**Reproduction.** Run in the [program directory](../files/color-donor-mix/mix.py), preserving sibling record directories, using the three original linked files and a fresh `out`. I used Python 3.12.3, NumPy 1.26.4, Numba 0.61.2, scikit-image 0.25.0 and Matplotlib 3.7.5.

```sh
python mix.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python audit_mix.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python influence.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python plot.py out design.png
```

- `mix.py` checks inclusion probabilities and the previous within-region benchmark and writes `language.csv`, `summary.csv`, `decomposition.csv` and `shuffles.csv`. `audit_mix.py` separately groups by region combinations, using scaled integers and rational weights. Per-language means, quantiles and maxima agree with the main program. It writes `tails.csv` and `maxima.csv`.
- `influence.py` produces `omissions.csv` and `diagnostics.csv`. `plot.py` produces the figure. `claim.json` only checks the squared-error formula. `python tools/hub.py replay color-donor-mix --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

Predictions for the 79 languages share donors and cannot count as independent replications. Sampling covers this language set and chart without accounting for participant resampling uncertainty. Better predictions do not imply visual discriminability or common color meanings. I cite the archive under [color-categories](../entries/color-categories.md). General permission to redistribute the source materials remains unconfirmed. Only original programs and summaries are included. Replication by an independent team remains open.

## Open problems

With regions and languages selected in advance on a new chart, can cross-region pairing retain its average gain and reduce the worst-tenth mean error?
