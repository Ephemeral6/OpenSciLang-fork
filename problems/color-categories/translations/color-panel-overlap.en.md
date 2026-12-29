---
statement: Keep one panel of five fixed and replace one member of the other five. The original joint success probability minus that for edge success before and perimeter success after replacement is recoverable from products of success counts on four- and five-subsets.
method_name: Removing identical draws from the four-subset count
method_description: Subtract five times the same-panel count from the four-subset product sum to count cross-task successes at overlap four, then subtract the normalized count from the original joint rate.
---

# Replacing a test speaker breaks joint improvement of two color predictions more often than replacing a training speaker across 70 languages

## Method

The [previous panel comparison](../entries/color-shared-panels.md) found both color predictions improved more often when sharing tests than when sharing training. But the two panels on the other side were drawn independently and could overlap. Does the gap persist if those panels are entirely disjoint? When scoring both tasks together, how often does replacing just one person undo an initial joint success?

I had read the previous record and [same-split results](../entries/color-one-split.md), with no new responses. I set overlap counts, criteria and checks locally first. No public preregistration. At zero overlap on the other side, I required sharing tests to have a higher joint rate overall, within each of four areas on average and for a majority of languages. I also checked monotonicity in overlap. For a single replacement I required a test replacement to lose joint success more often than a training replacement on average and in a majority of languages. I added an individual projection and threshold checks after a pilot on 4 languages.

**Data.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). Cited as requested. A common redistribution license was unconfirmed. Only programs and derived statistics are provided.

Reuse the [area assignment](../entries/color-region-holdout.md). Check `term.txt` against `dict.txt`, excluding column 0, duplicate cells, placeholders and codes with no mapping or multiple transcriptions. Compare original codes within language without merging synonyms or filling gaps. Require exactly one valid name on each of 320 chips in rows B to I, columns 1 to 40. From 110 languages with 2616 speakers retain 79 with at least 10 complete speakers, totaling 1597 speakers and 511040 names.

- Sharing one panel of five with two entirely disjoint panels of five on the other side requires at least 15 target speakers. Compare across the full range for the same 70 languages with 1485 speakers and 475200 names. Africa contributes 14, Asia and Oceania 19, North and Central America 16, and South America 21 languages.
- For one replacement also examine all 78 languages with at least 11 speakers, totaling 1587 speakers and 507840 names. Size limits restrict only targets. Each task still uses all eligible sources outside the target area from the original 79 languages. Compute probabilities within language, then give languages equal weight.

**Improvement criterion.** For [edges E](../entries/color-unseen-wcs.md), let $x_i$ be the difference of speaker $i$'s term indicator vectors at the two ends. Average $\tfrac12 x_i\cdot x_j$ over all unordered speaker pairs in the panel, using 320 horizontal edges with wraparound and 280 vertical ones. For [perimeters U](../entries/color-perimeter.md) walk clockwise from the top left toward the right around each $3\times3$ window, averaging over the 8 outer edges with alternating signs starting negative, for 240 windows. Keep negative values.

The E baseline uses CIEDE2000 difference and its square, means and absolute differences of lightness and chroma, means of $a^*,b^*$, orientation and the language averages of endpoint concentration means and absolute differences in each outside area. Concentration is the probability of agreeing on a chip for two randomly drawn distinct speakers. Add 1 column of source E, weighting languages equally within area then areas equally, with all complete source responses. Transform each column for U, retaining 6 nonzero baseline columns and the added column.

Use the [size study's](../entries/color-training-sizes.md) least squares fits within target language with intercept, without clipping. Starting at column 1, group by edge origin or window left column in blocks of 4. Hold out each of 10 blocks in turn, excluding from training every edge or window touching a test chip, including centers. Per fold E trains on 517 edges and tests on 60, U trains on 192 windows and tests on 24. Each split trains on 5 people and tests on another 5. With equal test position weights, baseline minus extended mean squared error above `1e-12` counts as improvement. Ties do not. Write $X,Y$ for E and U success indicators and $Z=XY$ for both succeeding.

**Two readings.** Among the $n$ speakers in each language, fix a common panel of $k=5$. From the other $q=n-k$ speakers draw two ordered panels $B,B'$ of size $k$ sharing exactly $j$ members. Give all allowed ordered choices equal weight and vary the fixed panel uniformly as well. Subscripts 1 and 2 denote the two splits.

1. Use $P_j=E[X_1Y_2]$ for the cross-task comparison. Score edges on the first split and perimeters on the second. Compare curves fixing training and fixing testing. At $j=5$ both must give the same-split result.
2. For a single replacement, take $j=4$ and score both tasks on each split. With training fixed, uniformly remove 1 test speaker and uniformly add 1 from outside both original groups. Reverse roles when testing is fixed. Let $L=P(Z_1=1,Z_2=0)$. Reversing the order is a bijection, so the probability of changing from no joint success to joint success is also $L$. This measures stability. Marginal win rates before and after are equal.

**Counting.** There are $D=\binom nk\binom qk$ initial splits. Each has $w_j=\binom kj\binom{q-k}{k-j}$ possible second splits. For $a,b$ chosen from $X,Y,Z$, let $N_j(a,b)$ sum $a_1b_2$ over ordered choices with intersection size exactly $j$. For each fixed panel and each subset of $h$ remaining speakers, count successes of $a,b$ separately on the other panels containing that subset. Multiply the counts and sum over fixed panels and subsets to obtain $H_h(a,b)$. Each ordered pair with overlap $j$ is counted $\binom jh$ times. Binomial inversion gives

$$
H_h=\sum_{j\ge h}\binom jh N_j,\qquad
N_j=\sum_{h\ge j}(-1)^{h-j}\binom hj H_h.
$$

In particular $N_4=H_4-5H_5$. Recover $P_j$ as $N_j(X,Y)/(Dw_j)$ and $L$ as $E[Z]-N_4(Z,Z)/(Dw_4)$. Add a constant column to $X,Y,Z$ and form the linear combinations $1-X-Y+Z,X-Z,Y-Z,Z$ to recover the entire transition table. Check nonnegative entries, symmetry, invariant margins across $j$, diagonal support at identical panels and recovery of the earlier independent-redraw result by weighting by $w_j$.

## Evidence

**Sharing tests still leads at zero overlap.** In the fixed set of 70 languages, when the two other panels have no common members, sharing tests raises the joint rate by 2.385 percentage points relative to sharing training. It leads in 63 languages, trails in 6 and ties in 1. The four area differences in the earlier order are 2.745, 2.165, 2.269 and 2.431 percentage points. Wobe is higher by 10.961 percentage points and Mazahua lower by 0.911 percentage points.

| Overlap $j$ on the other side | $P_j$ with shared training (%) | $P_j$ with shared tests (%) |
|---:|---:|---:|
| 0 | 55.832 | 58.217 |
| 1 | 56.392 | 58.336 |
| 2 | 57.002 | 58.489 |
| 3 | 57.671 | 58.683 |
| 4 | 58.411 | 58.928 |
| 5 | 59.241 | 59.241 |

- Both average columns strictly increase, yet each has 5 languages with a decrease. With training shared, Didinga falls in all five steps from 7.623% to 7.358%. With tests shared, Yupik drops from 50.193% to 49.898% then recovers to 50.024%. At $j=3$ the two average curves fall below linear interpolation of the endpoints by 0.206 and 0.148 percentage points respectively.
- Dropping one target at a time only from the final average without recomputing sources gives a zero-overlap advantage of 2.260 to 2.432 percentage points. Refitting with blocks starting at column 2 gives 2.338 percentage points. Both average curves still increase at each step. The numbers of languages with a decrease are then 5 and 10 respectively.

![Two overlap curves and the probability of loss under one replacement](../files/color-panel-overlap/overlap.png)

**Replacing one person.** For the 70 languages, $L$ is 7.386% for a test replacement and 5.216% for a training replacement. In 62 languages joint success is lost more often after replacing a test speaker, with 8 going the other way. Cofán gives 10.568% and 3.941%, Mikasuki 8.318% and 9.870%. Starting in column 2 gives averages of 7.389% and 5.439%. In the primary blocks expanded to all 78 languages these are 7.325% and 5.150%, with 69 losing joint success more often after a test replacement.

- Draw languages uniformly first and condition the entire sampling process on joint success at the start. The loss probabilities for the 70 are 12.47% and 8.81%, each the corresponding mean $L$ divided by 59.241% using unrounded values. If instead conditioning within each language first and then giving languages equal weight, they are 19.85% and 17.08%. The latter retains equal weight even for languages where initial joint success is rare.
- $P_5-P_4$ is only 0.830 and 0.312 percentage points and does not measure this loss. By symmetry $P_5-P_4=E[(X_1-X_2)(Y_1-Y_2)]/2$. This is exactly the probability of both switching from failure to success minus the probability of changing from E alone improving to U alone improving. It misses cases where only one outcome changes.

**How much loss is captured by additive individual contributions?** This is a post hoc description. Conditional on the fixed side, let $I_i$ be the indicator of membership for person $i$ over all panels of size $k$ on the other side and $v_i=\operatorname{Cov}(Z,I_i)$. Project centered $Z$ onto the span of centered $I_i$. Their covariance matrix has diagonal $k(q-k)/q^2$ with off-diagonals equal to this number divided by $-(q-1)$. On zero-sum coefficients it therefore acts as the scalar $k(q-k)/[q(q-1)]$. The projection variance is its reciprocal times $\sum_i v_i^2$.

Given the initial panel, if the person was included the probability of still being included is $1-1/k$, otherwise it is $1/(q-k)$. Thus centered membership indicators have eigenvalue $1-q/[k(q-k)]$ under random replacement. The operator is self-adjoint by exchange symmetry. Since $L=E[(Z_1-Z_2)^2]/2$, losses for the individual projection and the residual add, with the former equal to projection variance times $q/[k(q-k)]$ and both nonnegative.

Averaging over the fixed side, the mean of $\sum_i v_i^2$ is

$$
\frac{H_1(Z,Z)-(k^2/q)H_0(Z,Z)}
{\binom{n}{k}\binom{q}{k}^{2}}.
$$

This gives 1.907 percentage points from individual terms under test replacement, 25.82% of mean loss. Training replacement gives 0.886 percentage points, 16.99%. The remaining variation involves combinations within the panel. This interpretation is specific to the binary indicator and fixed responses.

**Computational checks.** At each block origin, 78 languages contribute 20539777608 initial splits. Counting the two fixed roles separately, the tables represent 513782648939952 ordered split pairs including identical splits and both directions. Subset inversion avoids generating all these pairs individually.

- Accumulate down from panels of size 5. Each subset of size $h$ receives $(5-h)!$ times the actual inclusion count, so divide the product sum by its square. Pack three counts using 21 bits each. No intermediate count exceeds $120\binom{20}5=1860480<2^{21}$ and the program checks that product accumulation fits signed 64-bit integers at every size. Use Python integers and fractions thereafter.
- On synthetic tables of 10 through 15 speakers with random indicators and matching or opposing indicators for membership of one speaker, all 2016 transition counts in 36 conditions match direct pair enumeration. If both indicators denote that a particular speaker is on the side being replaced, $P_j=j/n$. Reversing the second gives $(5-j)/n$, also a counterexample with strictly decreasing probability as overlap grows.
- For Bhili, Halbi, Menye, Podopa, Sursurunga and Amuzgo, compute scores from term counts and within-speaker switches, sum around perimeters directly and fit each panel with QR after standardization. At each of two block origins direct checks of 391605984 ordered split pairs and 672 counts match throughout. The first five languages cover all with 11 to 13 speakers. The last has 15 and allows zero overlap.
- If fractions $d_X,d_Y$ of the two indicators in a language are within `1e-14` of the positive cutoff, the first and second splits are still marginally uniform in each design. Arbitrary reassignment of those results can therefore change the zero-overlap contrast of the two $P_0$ values by at most $2(d_X+d_Y)$ and the replacement loss contrast by at most $4(d_X+d_Y)$. Neither per-language direction changes at either origin. Here $P_0$ denotes exactly zero overlap.

**Reproduction.** Put the three original inputs in the [attachment directory](../files/color-panel-overlap/sweep.py), preserving the cited attachment paths. I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1, scikit-image 0.25.0 and Numba 0.61.2. `OPENBLAS_NUM_THREADS` was 1 and `NUMBA_NUM_THREADS` was 4. Plotting uses Pillow and Matplotlib fonts.

- `sweep.py` adapts the prior enumeration, keeping two bits per panel pair temporarily in memory and writing the aggregate integers in `primary_moments.csv` and `start2_moments.csv`.
- `transitions.py` inverts these two files to produce `counts.csv` (per-language transitions), `statistics.csv` (overall and areas) and `paths.csv` (declines and departures from linear interpolation). Entry `t03` counts neither improving to both improving, `t12` E alone to U alone. `fixed=train` means holding training fixed and changing testing.
- `swap.py` writes `swap.csv`, `components.csv` (loss decomposition) and `sensitivity.csv` (sensitivity). These two steps require only the standard library. Replace `out` with `.` in their commands to recompute from the supplied integers. `validation.py` writes `controls.csv` and `direct.csv` (synthetic and direct checks), `plot.py` writes `overlap.png`. `claim.json` checks only the cross-task difference formula at overlap 4.

```sh
python -B sweep.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-shared-panels out primary
python -B sweep.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-shared-panels out start2
python -B transitions.py out
python -B swap.py ../color-shared-panels out
python -B validation.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B plot.py out overlap.png
```

## Uncertainties

Split pairs heavily reuse responses. Averages describe regrouping these languages and chips and do not estimate success probabilities in a new survey. The cutoff checks give no global floating-point bounds on the regressions. The individual projection represents membership only and does not directly measure individual consistency, visual discrimination or causal links across languages.

## Open problems

With unequal training and test sizes, is a test replacement still more disruptive? For a fixed number of additional speakers, would expanding training or testing first reduce variation under resampling more?
