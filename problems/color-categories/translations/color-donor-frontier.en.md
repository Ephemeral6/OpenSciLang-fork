---
statement: If the mean inner product of the prediction change with the original residual is s and the mean squared change is q, the original mean squared error minus the new one equals 2s−q.
method_name: Linear term and cost in mean squared error reduction
method_description: From twice the mean inner product of the update with the original residual, subtract the mean squared update.
---

# In the World Color Survey, reweighting external regions to improve every regional mean worsens predictions for at least 10 languages

## Method

The [test variation study](../entries/color-panel-noise.md) asked whether reweighting donors could improve mean predictions of naming differences without making any language worse off. I fix the rule class. Each target region uses means from the other three regions with nonnegative coefficients summing to 1. All languages and windows of a target region use the same three numbers. Coefficients can differ between target regions. The reference weights each donor region by one third.

I had seen the original responses, [perimeter predictions](../entries/color-perimeter.md) and adjusted results. Before comparing weights I wrote down the rules, feasibility test, minimum loss count, mean optimum and variants locally without public preregistration. I specified two rules requiring no target responses. Separately I used target results to compute mathematical limits. Optimizing the mean conditional on the fewest losses is post hoc.

**Data.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html), [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [reference coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). I cite these as requested. No common redistribution license was confirmed, so I provide programs and derived statistics only.

Keep the [complete-chart screen](../entries/color-unseen-wcs.md) and [regional grouping](../entries/color-region-holdout.md). Check `term.txt` against `dict.txt`, dropping column 0 and duplicated, placeholder, unmapped or ambiguously transcribed cells. Compare within-language codes with no synonym pooling or imputation. Require one valid response at each of the 320 chips in rows B through I and columns 1 through 40, at least 10 people per language. Of 110 languages and 2616 people retain 79 languages, 1597 people and 511040 responses. AF Africa, AP Asia and Oceania, NC North and Central America and SA South America have 14, 25, 16 and 24 languages.

**Scoring.** Use 240 windows of $3\times3$ chips with hue wraparound. For each neighbouring edge let $x_r$ be the difference of endpoint term indicator vectors for person $r$. For distinct speakers $r,s$ compute $\tfrac12 x_r\cdot x_s$. Walk clockwise around a window starting rightward at the upper left, alternating signs starting negative. Average the 8 edges to obtain the speaker pair's window vector. Average over unordered pairs within a panel. Donor languages use all complete responses, with equal weight to languages in each region. For each target language average squared error over all without-replacement subsets of 5 people. Give equal weight to windows and then target languages. Inner products also average over windows.

The two prespecified rules weight donor regions by their language counts and by inverse estimated sampling variances respectively. The former weights all external languages equally. The latter estimates variance for a region of $n$ languages by $\sum_i(\|Y_i\|^2-Q_{0i})/n^2$, with $Y_i$ the full-sample vector of language $i$ and $Q_{0i}$ the mean inner product for two disjoint speaker pairs. Fall back to equal regions for any nonpositive variance. The variance interpretation requires independent sampling.

**Exact criterion.** Write the three donors as $z_1,z_2,z_3$ and the original forecast $z$ as their mean. Change the first two weights by $d=(d_1,d_2)$ and the third by $-d_1-d_2$. Write $X=(z_1-z_3,z_2-z_3)$, $H=X^TX$, $v_i=X^T(Y_i-z)$ with transpose products using the stated inner product. The mean of the test subset vectors is exactly $Y_i$, so original minus new loss is

$$
g_i(d)=2v_i^Td-d^THd.
$$

This requires no independence assumption. Subtracting the same test variation from both predictions preserves the difference. Classify positive, zero and negative values by rational arithmetic. Even a tiny increase counts as deterioration. I checked that $H$ is positive definite in each case.

**Minimum number of losses.** For a nonzero move, keeping language $i$ no worse requires $v_i^Td>0$. Conversely, if all inner products for a set of languages are strictly positive in a direction, a sufficiently small positive step from equal weights improves every one of them. Include the regional average vector $\bar v$ with a required positive inner product to ensure mean improvement.

- Partition directions into open sectors by the perpendiculars to all these vectors and the coordinate axes. Signs are constant within sectors. A language with zero projection on a boundary must lose, while slight perturbation preserves existing strictly positive signs. A zero vector never benefits. Thus it suffices to check the open sectors. For each eligible direction $r$ take a positive step no larger than the simplex boundary and $v_i^Tr/(r^THr)$ for every positive projection, including $\bar v$. This attains the count of positive signs.
- A second approach needs no angular ordering. If the origin is a nonnegative weighted average of a subset of vectors, those vectors cannot all have positive projections. If the origin is outside their convex hull, its nearest point in the hull provides a direction of strictly positive projections. In the plane, at most three vectors suffice to witness containment by triangulating the convex polygon. Enumerate the forbidden combinations. At least one language in each must be sacrificed, and the mean cannot be sacrificed. Recursively find the smallest set hitting every forbidden combination and compare independently with the sector count.

## Evidence

**Improving every regional mean costs at least 10 languages an increase in error.** Each region admits positive weights on three languages averaging their $v_i$ to zero. For any nonzero adjustment the corresponding weighted gain of those languages is $-d^THd<0$. Column three gives one example per region with coefficients in the attachments. Column four gives the minimum losses under strict regional mean improvement. The last column gives the maximum mean improvement at that minimum. Gains below are original minus new mean squared error multiplied by $10^6$.

| Region | Languages | Three that cannot all be protected | Minimum worse | Best gain at minimum |
|---|---:|---|---:|---:|
| AF | 14 | Didinga, Mundu, Murle | 1 | 1.32164 |
| AP | 25 | Bauzi, Chavacano, Kwerba | 2 | 1.56821 |
| NC | 16 | Mikasuki, Papago, Tlapaneco | 2 | 4.97234 |
| SA | 24 | Chácobo, Chayahuita, Ticuna | 5 | 2.70854 |

**Attaining the upper bound.** Fix the list of losses and require $g_i(d)\ge0$ for the other languages. Adding nonnegative multiples of these constraints to regional mean gain $\bar g$ yields the upper bound function

$$
\bar g(d)+\sum_i\lambda_i g_i(d)
=2b^Td-kd^THd,\qquad
b=\bar v+\sum_i\lambda_i v_i,\quad k=1+\sum_i\lambda_i.
$$

Its unrestricted maximum is $b^TH^{-1}b/k$ at $d=H^{-1}b/k$. If these weights are feasible, protected languages are no worse and those with positive multipliers tie, the bound is the optimum for this list.

There are 6 minimum lists, with 1, 1, 2 and 2 by region. I found two positive multipliers for each. Set $g_i,g_j$ to zero together. Subtraction determines a direction, either equation gives the nonzero step and the stationarity equation above gives the multipliers. Rational arithmetic verifies equality of feasible value and bound for every list. The other NC list gains at most 2.67686 and the other SA list at most 1.25739. This does not assume that two active constraints suffice for other datasets.

| Rule | Mean reduction | Relative reduction | Worse |
|---|---:|---:|---:|
| Equal donor languages | 2.80523 | 0.2389% | 23 |
| Sampling precision weights | 2.33732 | 0.1991% | 20 |
| Best mean with fewest losses | 2.56038 | 0.2181% | 10 |
| Best mean alone | 5.56649 | 0.4741% | 28 |

Reference loss is 1174.15. The first two rows require no target responses to choose weights and both improve all regional means. Múra Pirahã loses 6.64 and 11.77 respectively, while Cofán gains 15.77 and 15.52. The last two rows use target outcomes to give upper limits on this table. Without the loss count constraint, directly maximize the concave quadratic and check the first-order bound at every vertex.

At the best mean with fewest losses, 61 improve and 8 tie. Those worse off are Mundu, Chavacano, Yakan, Mikasuki, Yupik, Ucayali Campa, Camsa, Chayahuita, Múra Pirahã and Saramaccan. Mikasuki loses the most at 8.31. Moving only partway from equal weights to this solution also strictly improves the ties, at a lower mean gain.

![Two prespecified rules and limits using target outcomes](../files/color-donor-frontier/weights.png)

**Counterexamples and scope.** Optimizing weights separately, the 40 B–D windows give minimum loss counts of 3, 3, 2 and 7 in table order. The 160 C–H windows give 0, 4, 2 and 2. The 40 G–I windows give 2, 3, 0 and 7. Excluding languages sharing coarse family labels `Chibchan` and `[creole]` across regions and those with two complete charts agreeing on over 95% of codes leaves 68 languages and 1374 people. Recomputing donor means and the full-chart minimum counts gives 0, 1, 1 and 4. Thus the conclusion that every region must incur losses is sensitive to screening and window range.

**Reproduction and files.** Place the three original files in the [attachment directory](../files/color-donor-frontier/weights.py) before running. I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1 and scikit-image 0.25.0, with Pillow and Matplotlib fonts for the chart.

- `cone.py` implements sector counting and hull witnesses, checking feasible improvement for all, three-way conflict, opposite collinear directions, a zero vector, degeneracy and boundary optima. `weights.py` multiplies the previous speaker pair scores by 16 to recover integers, then uses fractions for `regions.csv` (quadratics), `languages.csv` (vectors and gains), `certificates.csv` (origin witnesses) and `strategy.csv` (the two rules, a construction attaining fewest losses and the unconstrained mean optimum). Here `fewest` only shows count attainability.
- `audit.py` reconstructs scores from term counts, switch counts and direct perimeter walks, compares the [earlier table](../files/color-panel-noise/language.csv) and checks loss counts with a minimum hitting set algorithm in `audit.csv`. Across 20 area and sample combinations, direct loss differences and floating conversions of the rational values agree within `2e-18` (original units).
- `bounds_frontier.py` produces `bounds.csv` (multipliers, feasible moves and upper bounds per list) and `frontier.csv` (optimal mean at the minimum count). `replay_bounds.py` enumerates all candidate lists at the minimum and one below, checks ties, stationarity and rational bounds and produces `attained.csv`. Use fraction columns for verification, since rounding weights can change ties. `claim.json` checks only the gain identity, including a rational example for AF. `plot.py` draws `weights.png`.

```sh
python -B weights.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B audit.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-panel-noise out
python -B bounds_frontier.py out
python -B replay_bounds.py out
python -B plot.py out weights.png
```

## Uncertainties

If only the overall mean must decrease, some regions can be left unchanged and the sum of four lower bounds no longer applies. These results also do not cover per-language or per-window weights or nonlinear models. Exactness concerns this finite response table. Losing languages need not be the same after resampling. Relatedness, shared materials and recording differences may matter. Visual discrimination, communicative need and causal effects were not measured.

## Open problems

How does the mean bound change if only deteriorations above a prespecified magnitude count? Can we anticipate which languages will suffer under reweighting before observing target outcomes?
