---
statement: Over equiprobable finite splits, the difference in joint improvement probability between sharing a split and drawing one independently per task equals the covariance of the two improvement indicators.
method_name: Comparing paired and independent successes with contingency counts
method_description: Multiply the joint count by the total, subtract the product of the marginal counts, and divide by the squared total.
---

# Across 79 languages, both color predictions improve on the same five-person training and five-person test split 60.56% of the time on average

## Method

The [training size study](../entries/color-training-sizes.md) found that both predictions improve in average error for 57 languages with 5 training speakers. Will a single split show both gains? Even with two equally likely gain vectors $(2,-1)$ and $(-1,2)$, both means are positive but the joint success probability is zero.

I had seen the raw data, those means and language counts at different relative improvement thresholds. I wrote down paired sampling, simulation size, error checks and criteria locally. If at most 39 languages have joint improvement rates over half, this fails to support both improving most of the time in a majority of languages. I also count rates over 75%. No public preregistration. Several initial rates were near 50%, prompting complete enumeration in all languages, floating-point sensitivity and checks conditional on training group.

**Data.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). Cited as requested. A common redistribution license was unconfirmed. I include only programs and derived summaries. Check `term.txt` against `dict.txt`, excluding column 0, duplicate cells, placeholders and codes with missing or multiple transcriptions. Compare original codes within language without merging synonyms or filling gaps. Require one valid answer on each of 320 chips in rows B through I, columns 1 through 40, with at least 10 speakers per language. From 110 languages and 2616 speakers retain 79 languages, 1597 speakers and 511040 responses. Reuse the [four areas](../entries/color-region-holdout.md).

**Tasks.** Reuse readers and designs for [edges E](../entries/color-unseen-wcs.md) and [perimeters U](../entries/color-perimeter.md). For each edge let $x_r$ be the difference in speaker $r$'s term indicator vectors at its ends. The [speaker-pair](../entries/color-unseen-pairs.md) score $B_i$ for $i=(r,s)$ in E is $\tfrac12 x_r\cdot x_s$, using 320 horizontal edges with wraparound and 280 vertical edges. In U, go clockwise from the top left toward the right on each $3\times3$ window, alternating signs starting negative and averaging over the 8 outer edges, giving 240 scores. Each group averages scores over its unordered pairs. Retain negatives.

- The E baseline uses CIEDE2000 difference, its square, means and absolute differences of lightness and chroma, means of $a^*,b^*$, a vertical indicator and the language averages of endpoint mean and absolute concentration difference for each of three outside areas. Concentration is the chance that two distinct speakers use the same term for a chip. The extension adds 1 column of outside E, weighting languages equally within area, then areas equally. Use all complete source responses. U applies the perimeter transform to each column, keeping the 6 nonzero baseline columns and the added column.
- Fit least squares with intercept separately in each target language, without clipping. Start in column 1, group the first column of the edge or the left column of the window into blocks of 4 and hold out each of 10 blocks in turn. Exclude training edges or windows sharing any test chips, including centers. E trains on 517 and tests on 60 edges, U trains on 192 and tests on 24 windows per fold.
- Uniformly draw 5 training and another 5 test speakers from the $N$ in each language and use the same split for E and U. Reversing training and testing gives a different split. For each task first take baseline minus extended mean squared error with equal weights over all test positions. Gains above `1e-12` count as improvement. Absolute values no greater than `1e-12` are ties and do not count as improvements. Unlike the [test noise estimate](../entries/color-panel-noise.md), this directly studies split frequencies on fixed responses.

**Counting.** The split count is $D=\binom N5\binom{N-5}5$. Let $e,u,j$ count improvements on E, U and both, respectively. The shared-split joint probability is $j/D$. If each task independently draws a split, allowing the same split twice, the probability is $eu/D^2$. Their difference

$$
\frac{Dj-eu}{D^2}
$$

is the covariance of the two improvement indicators. Compute within language, then weight languages equally. Pooling splits across languages or multiplying the overall mean probabilities would change the estimand.

**Enumeration.** Compute held-out predictions $F_i,P_i$ with each $B_i$ as response. Both are linear in training responses for fixed features. Average inner products over scored positions. Precompute

$$
A_{ik}=\langle F_i-P_i,F_k+P_k\rangle/100,\qquad
C_{ik}=2\langle F_i-P_i,B_k\rangle/100.
$$

Let $R,S$ denote the unordered speaker pairs in the training and test groups, with 10 pairs each. Expanding the squared error difference cancels the squared target. Multiplying two group averages gives denominator 100. Gain on one split is

$$
\sum_{i,k\in R} A_{ik}-\sum_{i\in R,k\in S} C_{ik}.
$$

Once training is fixed, the first term is constant. For each pair $k$ among the remaining speakers, first sum $C_{ik}$ over $i\in R$. When enumerating five-person test groups, each new speaker requires subtracting only the terms linking them to those already selected. Both tasks share the same loop.

## Evidence

**A majority clear half, but fewer than half clear three quarters.** I enumerated 1938453 training groups and 20539777860 splits. The first two probability columns each require improvement on that task alone, regardless of the other. The last two count languages with shared-split joint rates strictly above each threshold.

| Area | Languages | E | U | Joint | Over 50% | Over 75% |
|---|---:|---:|---:|---:|---:|---:|
| Africa | 14 | 78.30% | 57.78% | 52.31% | 9 | 4 |
| Asia and Oceania | 25 | 86.19% | 76.53% | 71.04% | 21 | 13 |
| North and Central America | 16 | 59.75% | 52.41% | 41.44% | 8 | 3 |
| South America | 24 | 81.81% | 74.83% | 67.20% | 20 | 12 |
| All | 79 | 78.11% | 67.81% | 60.56% | 58 | 32 |

![Joint improvement frequency and directions of mean gains by language](../files/color-one-split/paired.png)

- Median joint success was 62.60%, ranging from 0.155% for Amuzgo to 97.520% for Apinaye. Pooling splits would give 61.15%, weighting languages with more speakers more heavily. Holding training fixed and considering all feasible test groups, with equal language weights, 5.84% of training groups always improve on both and 5.11% never do.
- The 57 languages with both mean errors improved average 74.94% joint success. Of these 56 clear half. Both individual rates for Walpiri exceed 63% but joint success is only 23126781/46558512, about 49.673%. Yupik clears half by just 1195 splits, 2451643/4900896 or about 50.024%.
- Kuku-Yalanji and Guahibo show the reverse. Mean U deteriorates for the former and mean E for the latter, yet joint rates are 55.893% and 50.601% respectively. Gain magnitude and positive frequency can differ. The 9 languages losing on both means average just 8.26% joint success.
- Independent draws average 57.24%. Sharing a split adds 3.32 percentage points. Rates exceed independent drawing for 75 languages, with Wobe higher by about 11.30 percentage points. E always improves for Dyimini and Sursurunga so the two schemes agree exactly. Bhili is lower by about 0.042 percentage points and Nafaanra slightly lower too. Test chips and speakers overlap between tasks. Indicator dependence does not identify a linguistic cause.

**Thresholds.** Separately use per-language expected errors from the two earlier tables to count languages where both errors fall strictly more than a specified percentage relative to their own baselines. Thresholds of 0%, 0.5%, 1%, 2%, 5% and 10% yield 57, 53, 44, 35, 22 and 2 languages. Relative change in means and the frequency of split wins measure different things.

**Computational checks.** The first pass listed all 124992 splits in the 6 languages with $N\le13$. For each remaining language, `PCG64` seeded with 20261229 plus the language code independently shuffled speakers 65536 times, taking the first 10. Use the first half to train and the second to test. Across 4909120 evaluations the preliminary joint rate was 60.54%. Hoeffding's inequality and a union bound over three rates for 79 languages give a simultaneous 95% simulation half-width of $\sqrt{\log(2\cdot3\cdot79/0.05)/(2\cdot65536)}$, about 0.00836, bounding the count above half from 56 to 59. This covers simulation randomness only.

- All three rates from the census were within 0.00425 of the first pass. Counts in those 6 languages matched exactly. Refitting the first and last split per language in the first pass with centering, scaling and a pseudoinverse in each fold differed from the matrix formula by less than `1.1e-15`. Both census mean gains were within `5e-17` of the previous analytical results throughout.
- E and U had 38 and 336 ties respectively. Only 2 and 5 were within `1e-14` of the positive cutoff `1e-12`. Even adversarial reclassification of these changes every language's joint frequency by less than `1e-7`, leaving both threshold counts unchanged. I have no proof of a global floating-point error bound.

**Reproduction.** Put the three inputs above in the [attachment directory](../files/color-one-split/paired.py), keeping attachment paths of the cited records. I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1, scikit-image 0.25.0 and Numba 0.61.2, with Pillow and Matplotlib fonts for plotting. I set `OPENBLAS_NUM_THREADS` to 1 and `NUMBA_NUM_THREADS` to 4.

- `paired.py` implements the first pass and writes `splits.csv` (estimated split probabilities) and `audit.csv` (means and direct refitting checks). `summary.py` writes `summary.csv` (first-pass summaries) and `thresholds.csv` (relative thresholds) and checks the opening counterexample.
- `census.py` enumerates and writes `census.csv` (counts, probabilities, training group classifications and checks per language). `review.py` compares integer counts as fractions, writing `findings.csv` (census summaries). `plot.py` writes `paired.png`. `claim.json` tests only the indicator covariance count formula.

```sh
python -B paired.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-unseen-wcs ../color-perimeter out
python -B summary.py ../color-unseen-wcs ../color-perimeter out
python -B census.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-unseen-wcs ../color-perimeter out
python -B review.py out
python -B plot.py out paired.png
```

## Uncertainties

Splits share many responses, so split counts cannot serve as independent sample sizes. Complete enumeration removes simulation sampling error. Selection, term codes, these speakers and the particular color blocks still limit inference. I tested no new respondents, languages or surveys and did not measure visual discrimination. Counting strict improvements gives tiny and large improvements equal weight.

## Open problems

How much association between task improvements comes from sharing training groups versus sharing test groups? Holding test groups fixed and adding training speakers, would the frequency of joint improvement increase strictly with training size?
