---
statement: For a predictor trained without test speakers, let a be observed mean squared error, b the test target second moment and c the mean product of disjoint speaker pairs. Under independent identically distributed sampling, a−b+c is unbiased for population target risk.
method_name: Removing finite test panel variation
method_description: Subtract the test target second moment from observed mean squared error and add back the average product for disjoint pairs of speakers.
---

# Five-speaker test variation accounts for about 79% of cross-region perimeter error, and the common pattern for about 37% of signal

## Method

In the [perimeter study](../entries/color-perimeter.md), direct prediction by averaging other regions beat fitting on the target language. Yet the five-speaker test target fluctuates itself. I separate three questions. How much does changing test speakers matter? How much reproducible variation can other regions predict relative to always predicting zero? What fraction of signal lies in the mean pattern across languages?

I had seen the data and previous predictions. I wrote down the correction, decomposition, region reallocation and sensitivity checks locally before comparing products from four disjoint speakers. No public preregistration. The primary domain is the full chart, with light, middle and dark windows as secondary domains. Supporting both improvement and a majority common component requires direct prediction to beat zero and the extended regression, and the grand mean pattern to exceed half the signal. A threshold crossing under single-language deletion is called fragile. Reusing training speakers and duplicating responses serve as methodological counterexamples.

**Data and score.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey archives](https://linguistics.berkeley.edu/wcs/data.html), [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). I cite the archive as requested and have not confirmed a uniform redistribution license. Only programs and derived statistics are provided. Use the [complete response screen](../entries/color-unseen-wcs.md) and [four-region grouping](../entries/color-region-holdout.md). Compare `term.txt` against `dict.txt`, excluding column 0, duplicate cells, placeholders and unmapped or multiply transcribed codes. Retain original within-language codes with no imputation or synonym merging.

Require one valid response on each chip of rows B through I and columns 1 through 40, with at least 10 people per language. Of 110 languages and 2616 people, retain 79 languages, 1597 people and 511040 responses. Africa, Asia and Oceania, North and Central America and South America have 14, 25, 16 and 24 languages. Use all 240 windows of $3\times3$ chips, wrapping hue. The lightest B–D and darkest G–I have 40 windows each. The middle C–H has 160.

On each edge let $x_r$ be the difference between person $r$'s response indicator vectors at the endpoints. For distinct speakers $r,s$ use $\tfrac12 x_r\cdot x_s$. Starting at the upper left, walk rightward clockwise around the window, starting negative and alternating signs, then average the 8 edges. Denote the resulting window vector for speaker pair $p$ by $B_p$. Average all unordered pairs in a panel to obtain $Y$. Inner products average over the scored windows and languages have equal weight.

**Test variation.** Assume complete charts in a language are independent identically distributed draws, with independent sampling errors across languages. Allow arbitrary dependence across chips within a speaker. The estimand for each of these languages is $\theta=E B_p$. Conditional on the full sample, use the [pair overlap method](../entries/color-unseen-pairs.md) and let $Q_j$ be the mean inner product of vectors for two pairs sharing $j$ speakers. Since disjoint pairs are independent,

$$
E Q_0=\|\theta\|^2,\qquad
S_5=(3Q_0+6Q_1+Q_2)/10,\qquad
N_5=S_5-Q_0.
$$

$S_5$ is the conditional mean of $\|Y\|^2$ for 5 speakers drawn without replacement. $N_5$ estimates the mean squared variation of such fresh test panels without bias. If predictor $f$ uses no test speaker, independence gives

$$
E\|f-Y\|^2=E\|f-\theta\|^2+E N_5.
$$

Subtracting the same $N_5$ from observed mean squared error thus estimates population target risk, preserving rankings. Keep negative finite-sample estimates. The ratios below are ratios of estimates with no claim of unbiasedness for ratios.

The direct predictor uses mean perimeters from the three other regions, weighting languages equally within region and then weighting regions equally. F and P reuse full-chart fitting. Hold out blocks of 4 left columns, dropping training windows touching any test chip, training on 5 speakers and scoring on another 5 with all disjoint assignments equally weighted. F uses perimeter transforms of CIEDE2000 distance, its square, absolute chroma difference and mean absolute difference in naming concentration for each external region. Concentration is agreement for two distinct speakers. P adds the direct predictor column. Both use intercepts without clipping. Subdomain summaries change scoring only.

**Common and regional components.** For $n=79$ languages construct a matrix of inner products $K$. Use each language's $Q_0$ on the diagonal and inner products of full-sample $Y$ vectors for distinct languages. Each entry estimates $\langle\theta_i,\theta_j\rangle$ without bias. Let $g$ count regions and $n_a$ count languages in region $a$. Define

$$
T=\frac{\operatorname{tr}K}n,\quad
G=\frac{\sum_{ij}K_{ij}}{n^2},\quad
R=\frac1n\sum_a\frac{\sum_{i,j\in a}K_{ij}}{n_a}-G,\quad
L=T-G-R.
$$

Write each population vector as the grand mean, regional departure from that mean and language departure from its regional mean. Cross terms sum to zero. Thus $G,R,L$ estimate the mean squares of the grand pattern, between regions and within regions, while $T$ estimates total signal mean square. This describes the given languages. To replace the donors too with their population values, let each row of $W$ give direct prediction weights for a target. Estimated risk is $\operatorname{tr}[(I-W)K(I-W)^T]/n$. Equivalently, subtract from each target-corrected risk the sum of squared donor weights times the respective full-sample $\|Y\|^2-Q_0$, then average across targets.

**Reallocating languages at fixed region sizes.** Write $P_{ij}=\mathbf1\{a_i=a_j\}/(nn_{a_i})-1/n^2$. Apply a common uniform random permutation to the rows and columns of P. The expectation of $R_\pi=\sum K_{ij}P_{\pi(i)\pi(j)}$ is $(g-1)(T-G)/(n-1)$ since the trace is fixed, off-diagonal entries are exchangeable and P has zero row sums.

For exact permutation variance, take any symmetric matrix $X$ with diagonal vector $d$, off-diagonal row sums $r$ and respective totals $u,v$. Classify $X_{ij}X_{kl}$ by index equalities. Compute in order

$$
A=d^Td,\ B=d^Tr,\ C=u^2-A,\ D=\sum_{i\ne j}X_{ij}^2,\quad
E=uv-2B,\ F'=r^Tr-D,\ H=v^2-4F'-2D.
$$

These are representative sums for all equal, three equal, two distinct diagonal entries, the same undirected off-diagonal entry, one diagonal with a disjoint off-diagonal entry, two off-diagonals sharing one index, and four distinct indices. Let $s(X)$ collect these seven sums. The classes have $c=(1,4,1,2,2,4,1)$ position patterns and $k=(1,2,2,2,3,3,4)$ distinct indices. Uniform permutation images for each pattern give $\mathbb E R_\pi^2=\sum_j c_j s_j(K)s_j(P)/(n)_{k_j}$, with falling factorial denominator. Subtract the squared expectation for variance.

## Evidence

**Prediction improves but the common component falls short of half across the chart.** Mean squares in the tables are multiplied by $10^6$. Estimated test variation shared by the four predictions is 925.66.

| Prediction | Original loss | Target corrected |
|---|---:|---:|
| Zero | 1287.02 | 361.35 |
| F | 1316.58 | 390.92 |
| P | 1274.10 | 348.44 |
| Direct external mean | 1174.15 | 248.49 |

Test variation accounts for 78.84% of direct loss. The 112.86 reduction from zero is 31.23% of signal. Also replacing donors with population means gives estimated risk 245.06, a 32.18% reduction from zero. Using the actual donor samples directly, Ocaina gains 327.96 against zero while Yacouba loses 83.06. Djuka has target-corrected loss −11.57. This is estimator variability. True mean squared error cannot be negative.

| Domain | Total signal T | Grand mean share | Between regions | Within regions | Direct gain / T |
|---|---:|---:|---:|---:|---:|
| Full | 361.35 | 37.37% | 6.38% | 56.25% | 31.23% |
| B–D | 1026.35 | 54.10% | 4.42% | 41.48% | 49.86% |
| C–H | 195.75 | 24.49% | 8.20% | 67.31% | 16.48% |
| G–I | 358.77 | 17.60% | 8.05% | 74.35% | 10.14% |

Full-chart $R$ is 23.07. Random reallocation at fixed region sizes gives expectation 8.70 and standard deviation 1.90. The observed value exceeds expectation by 7.55 permutation standard deviations. The regional difference stands out against this comparison while accounting for a small share of signal. This statistic cannot substitute for predictive gain from other regions.

![Test variation and estimated component shares](../files/color-panel-noise/panel.png)

Omitting each language and recomputing means and weights gives full-chart grand mean shares of 36.77% to 44.73%, direct gain shares of 30.50% to 37.80% and test variation shares of 78.61% to 82.90%. The B–D grand mean share spans 53.54% to 57.24%, while its direct gain share spans 49.19% to 52.67%, a fragile majority for the latter. A separate screen removes languages sharing coarse family labels `Chibchan` and `[creole]` across regions or containing a pair of charts with over 95% code agreement. Among 68 languages and 1374 people after refitting, the grand mean share is 47.97%, between-region share 9.61% and direct gain share 38.59% on the full chart.

**Controls and reproduction.** On an edge suppose each speaker switches in direction $x=\pm1$ with probability $3/4$ of the positive direction. The kernel is $x_ix_j$ and the target is $1/4$. Predict $1/8+x_1x_2/3$ from the first two and score on the other three. Enumeration gives raw loss $313/576$, subtracting $7/16$ gives $61/576$, matching risk against the true target. Scoring on the training pair itself with the analogous correction gives $-299/576$. When all five are copies of one response the estimate is $169/576$ while risk against the original population target is only $25/576$. These are unscaled units.

Put the three original files in the [attachment directory](../files/color-panel-noise/signal_parts.py). I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1 and scikit-image 0.25.0. Plotting requires Pillow and Matplotlib fonts.

- `reallocation.py` implements the permutation moment formula. Rational enumeration of 17712 permutations for sizes 4 to 7 with arbitrary symmetric matrices, region groups and constant controls confirms means and variances in `permutations.csv`.
- `signal_parts.py` reuses earlier programs. Original losses by language reproduce the [previous table](../files/color-perimeter/languages.csv) within `1e-17`. Outputs are `signal.csv`, `language.csv` (decomposition and languages), `blocks.csv` (regional mean inner products), `screen.csv` and `omissions.csv` (alternate screen and deletions). Deletions recompute only direct predictions and decompositions.
- `verify.py` writes `examples.csv` (including constant and balanced controls) and `partitions.csv`. Across languages directly multiplying over each four-person set and its three pairings gives 1541247 pairings per window and agrees throughout with the fast computation. `claim.json` tests the correction expression. `plot.py` generates `panel.png`.

```sh
python -B signal_parts.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-perimeter out
python -B verify.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B plot.py out panel.png
```

## Uncertainties

These responses cannot establish independent sampling. Similar charts, coordinated recording, completeness selection and common presentation order could change the interpretation. Test variation includes differences in speaker composition and cannot quantify individual instability. Permutation is a fixed-matrix comparison. Languages were not randomly assigned to regions. Windows overlap substantially and permutation standard deviations are not population sampling errors. The grand pattern could reflect shared materials. Neither visual discrimination nor communicative need was measured.

## Open problems

Given substantial differences within regions, can donor weights be chosen in advance without using any target test answers to improve the mean prediction while avoiding larger losses for a minority of languages?
