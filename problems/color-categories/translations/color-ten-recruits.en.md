---
statement: For a fixed roster with independent uniform role draws and joint-win probability p per draw, the probability of at least three successes in five draws is p³(10−15p+6p²).
method_name: Five-vote majority on a fixed roster
method_description: For a per-vote joint-win probability p, compute the probability of at least three passes in five independent assignments.
---

# With ten speakers, five training and five testing lead on one draw, six and four on every odd majority vote from five draws onward

## Method

The [previous study](../entries/color-add-speaker.md) recruited an additional training speaker. Here the total stays at 10 and a test speaker moves to training. The candidates train on 2 through 8 people and test on the rest, sharing roles between the tasks. “Best” below means highest on the specified criterion in this table with equal weight for the 79 languages.

Before enumeration I had seen the [balanced split](../entries/color-one-split.md), [mean gains](../entries/color-training-sizes.md), [shared participants](../entries/color-shared-panels.md) and earlier results in preparation, including some results with eight training and two testing. I wrote a local plan using column 1 as the primary origin, comparing single-draw success, majority and unanimity on fixed rosters, role changes, variance and regions. If more training were always better, 8 in training would have to beat every smaller size. If objectives favoured the same allocation their maximizing sets should intersect. I include tied maxima and exclude exactly half from strict majority. After seeing these results I added finite votes, sensitivity to ties and a proof for every sufficiently large odd count. No public preregistration or independent new sample.

**Material and selection.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html), [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [20120228 location table](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html). I cite the archive as requested. I could not confirm a common redistribution licence for raw responses. I include only code and aggregates. Check `term.txt` against `dict.txt` and preserve distinct within-language codes without merging synonyms or imputing missing values. Exclude column 0, duplicate cells, placeholders and codes with missing or ambiguous transcriptions. Require exactly one valid answer for each of 320 chips in rows B through I, columns 1 through 40, and at least 10 people per language. This retains 1597 speakers in 79 languages from 2616 people in 110 languages, totalling 511040 responses. [Location groups](../entries/color-region-holdout.md) are Africa AF, Asia and Oceania AP, North and Central America including Panama NC, and South America SA.

**One vote.** Keep [edge E](../entries/color-unseen-wcs.md) and [perimeter U](../entries/color-perimeter.md). For an edge, $x_i$ is the speaker's difference of one-hot term vectors at the endpoints. Average $x_i\cdot x_j/2$ over unordered pairs of distinct speakers in a group. E has 320 horizontal edges wrapping around hue and 280 vertical edges. U averages the 8 perimeter edges of each of 240 windows of size $3\times3$, starting rightwards from the top left and alternating signs clockwise starting negative.

The E baseline includes CIEDE2000 distance and its square, means and absolute differences for lightness and chroma, means of $a^*,b^*$, orientation, and language averages of the mean and absolute difference of endpoint naming concentrations separately for each outside region. Concentration is the fraction of pairs of distinct speakers giving the same term. Add one outside-region edge score column to the extended model. Weight languages equally within regions, then regions equally, retaining complete outside samples. U transforms every column by the same perimeter operation, retaining 6 nonzero baseline columns and the added column.

Use 10 folds of 4 columns by edge start or left window column. Exclude from training every edge or window touching test chips, including window centres. Each fold trains on 517 edges and tests on 60 for E, and trains on 192 windows and tests on 24 for U. Per language, fit least squares with intercept to training speaker means, without clipping, and score against test speaker means, weighting all held-out positions equally. A vote is a joint win if both test mean squared errors decrease by more than `1e-12` relative to baseline. All other votes fail. Also rotate to start from columns 2, 3 and 4. A pilot incorrectly treated the origin number as starting at 0. Comparison with the old table exposed the offset and I recomputed after correction.

**Draw the roster, then assign roles.** Choose a language uniformly and draw a uniform roster of 10 from its $n$ people. For training size $m$, select $m$ members uniformly. The roster has $d_m=\binom{10}m$ allocations and $g_m$ joint wins. Put $p_m=g_m/d_m$. The one-draw success rate is $\mathbb E p_m$. For each vote redraw roles independently on that same roster, allowing repeated assignments. The probability of passing by strict majority over $2b+1$ draws is

$$
V_m(b)=\mathbb E F_b(p_m),\qquad F_b(p)=\sum_{j=b+1}^{2b+1}\binom{2b+1}j p^j(1-p)^{2b+1-j}.
$$

The binomial calculation is conditional on the roster. Applying $F_b$ to an average across rosters would answer a different question. Taking a strict majority over all possible allocations gives $\Pr(p_m>1/2)$. In the limit of repeated draws the success probability additionally includes half the mass of tied rosters since $F_b(1/2)=1/2$.

**Enumeration.** Use the previous score matrix notation. Each column of $Y$ is a pair's score at $K$ held-out positions. Let $F,P$ be the respective baseline and extended column predictions and set $A=(F-P)^\top(F+P)/K,\ B=2(F-P)^\top Y/K$. The sets of unordered pairs within training and test are $R,S$ of sizes $l,h$. Regression linearity and the difference of squares give the error reduction

$$
\Delta=\sum_{i,j\in R}A_{ij}/l^2-\sum_{i\in R,j\in S}B_{ij}/(lh).
$$

Use 10 indicator bits $z$ for the training members of a roster. In the first sum the coefficient contains the product of indicators over the union of both pairs. In the second the pairs must be disjoint and the product is $z_i z_j(1-z_k)(1-z_l)$. Expand and group by union again. A subset sum transform gives both outcomes for all 1002 assignments together. At each $m$ save a histogram of $g_m$ without retaining rosters. Moving one test speaker into training can be enumerated backwards by removing any training speaker from the new assignment. Given joint-win counts $W_{m-1},W_m$ at the two ends and $H_m$ wins retained across the move, losses and new wins number $(11-m)W_{m-1}-H_m,\ mW_m-H_m$, respectively, both with denominator $m\binom n{10}d_m$.

**Checking all odd vote counts.** Compare 6 with another training size $m$. Write $X_m=2p_m-1$ and $\psi_b(x)=F_b((1+x)/2)-1/2$. Differentiating the [binomial tail](https://dlmf.nist.gov/8.17.E5) and cancelling terms shows that $\psi_b$ is odd with derivative a positive constant times $(1-x^2)^b$ and $\psi_b(1)=1/2$. For $0<t\le1$ define

$$
T_m(t)=\mathbb E[\operatorname{sgn}(X_m)\mathbf{1}_{\{|X_m|\ge t\}}],\qquad
A_j(x)=\int_0^x(T_6(t)-T_m(t))\psi'_j(t)\,dt .
$$

Then $A_j(1)=V_6(j)-V_m(j)$. Over all positive possible values of $|X|$ for the two allocations calculate

$$
c=\min_x \frac{A_j(x)}{2\psi_j(x)}.
$$

Between consecutive values $A_j(x)-2c\psi_j(x)$ is affine in $\psi_j(x)$ and its value at the origin is 0, so it is nonnegative throughout. For every $b\ge j$ the ratio $\psi'_b/\psi'_j$ is nonnegative and nonincreasing after continuous extension to the endpoint. Integrating by parts against the differential of the nonnegative function above gives

$$
V_6(b)-V_m(b)-c=\int_0^1\frac{\psi'_b}{\psi'_j}\,d(A_j-2c\psi_j)\ge0 .
$$

The primary check uses $j=2$ and $\psi_2(x)=(15x-10x^3+3x^5)/16$. A supplementary check uses $j=3$ and $\psi_3(x)=(35x-35x^3+21x^5-5x^7)/32$. Counts and comparisons use integers or rationals. If $c\le0$ this bound cannot rule out a later reversal.

## Evidence

**Different roster objectives favour different training sizes.** At each origin I enumerated 81507055 rosters, 81670069110 assignments and 401014710600 moves. The table gives origin 1 with equal language weights in %. The first three results vary the vote count. The next two examine all assignments on each roster. The last two give the limit for repeated votes and the fraction of rosters with unanimous wins.

| Train | 1 vote | 3 votes | 5 votes | More than half | At least half | Limit | Unanimous |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 42.516 | 42.050 | 41.976 | 42.307 | 42.307 | 42.307 | 1.076 |
| 3 | 54.363 | 55.781 | 56.487 | 58.473 | 58.975 | 58.724 | 3.139 |
| 4 | 59.060 | 61.494 | 62.618 | 65.235 | 65.502 | 65.368 | **3.224** |
| 5 | **60.560** | **63.698** | 65.194 | 68.989 | 69.227 | 69.108 | 2.066 |
| 6 | 59.997 | 63.502 | **65.283** | **70.682** | **71.008** | **70.845** | 0.856 |
| 7 | 57.552 | 60.906 | 62.770 | 69.501 | 70.317 | 69.909 | 0.193 |
| 8 | 51.967 | 53.751 | 54.945 | 62.042 | 62.042 | 62.042 | 0.005 |

At all four origins, the single vote peaks at 5 training speakers, strict majority at 6, unanimity at 4 and both mean error reductions at 8. For individual languages at origin 1, 26 have their highest single-draw rate at 4 and only 18 at 5. At all four origins, mean single-vote rates within AF and NC peak at 6, those within AP and SA at 5.

Moving from 5 to 6 at origin 1 raises the joint-win rate in 33 languages and lowers it in 46. All 79 have moves with losses and moves with new wins. Averaging rates over languages, losses account for 7.8291% of all moves and new wins for 7.2657%. With 5 training speakers the probability of a change in the joint label after redrawing roles on the same roster is $2\mathbb E[p_m(1-p_m)]$, giving 27.7876%. Decompose the within-language single-vote variance into between-roster variance and mean within-roster variance. After averaging each over languages, the latter accounts for 85.6937% of the sum.

![Vote success by training size and the difference between six and five training speakers](../files/color-ten-recruits/votes.png)

**Majority transition.** The first three contrasts are the success rate with 6 training speakers minus that with 5, in percentage points. The last column is a uniform lower bound against all 6 other allocations, valid for all odd vote counts of at least 5. It allows for the numerical flags below and rounds down.

| Origin | 1 vote | 3 votes | 5 votes | Uniform bound |
|---:|---:|---:|---:|---:|
| 1 | −0.56341 | −0.19640 | +0.08837 | 0.088 |
| 2 | −0.40492 | −0.03166 | +0.24993 | 0.249 |
| 3 | −0.49509 | −0.12298 | +0.16422 | 0.164 |
| 4 | −0.38934 | +0.04960 | +0.35161 | 0.351 |

- Dropping one language at a time across four origins gives 316 cases. All favour 5 for one vote and 6 for all odd vote counts of at least 5. The smallest conservative bound exceeds 0.015 percentage points.
- Omitting each whole region from the language average still favours 5 on one vote. At origin 1, omitting AF or NC changes the 5-vote winner to 5 training speakers, beating 6 by about 0.02545 and 0.02074 percentage points, respectively. Repeating with $j=3$ gives 6 as the winner in all 16 region-omission cases at every odd vote count of at least 7. Omitting regions changes only the aggregation weights. I did not refit outside-region features.
- Comparing only 5 votes can mislead. Synthetic distribution A gives $p=1$ with probability $1/4$ and $p=103/210$ otherwise. B always gives $p=129/252$. A leads at 5 votes by $194506427107/2178187200000$, yet the limits are $1/4$ versus $1$. Two fixed success rates above half can have identical limits even with a strict advantage at every finite odd count.

**Two further controls.**

- Keep the roster fixed and use each assignment at most once. Use a hypergeometric tail. The minimum $d_m$ is 45. At every odd count from 5 to 45, for which all allocations are feasible, training on 6 still leads at all four origins. For 5 votes at origin 1 it beats 5 training speakers by about 0.11430 percentage points.
- Hold the language fixed and redraw both roster and roles per vote. Now average $p_m$ within the language, apply the binomial tail, then average languages equally. I compared 1, 3, 5 and 7 votes exactly. For 5 votes at origin 1, training on 5 beats 6 by about 0.05707 percentage points. For 7 votes, 6 leads by about 0.12811 percentage points. At origin 3, training on 5 or 6 gives 57 languages with single-vote probability above half in each case and no ties, so their limits agree. A post hoc double-precision incomplete beta scan suggested a further reversal at high counts for origin 3. I did not use that scan to establish a rigorous boundary.

**Numerical checks.**

- At origin 1 the counts with 5 and 8 in training matched the corresponding earlier tables by language. On all four origins, absolute differences in double precision against the [training curve](../entries/color-training-sizes.md) mean-gain coefficients were below `1e-13`. Reversing the order within every roster and the order of subset summation reproduced all integer counts in 2212 rows. Mean gains changed by less than `5.43e-18`. At origin 1 a further run from raw inputs with the submitted code reproduced the table byte for byte.
- Let $a,b$ be the maximum absolute entries of $A,B$ respectively across both tasks. Flag gains within $128\cdot2^{-53}\max(1,a+85b)$ of the threshold. The 85 bounds the absolute expanded cross weights per selected training pair. With 8 in training this is $28+2\cdot21+15$ and there is 1 test pair. Recompute flagged signs using integer representations of the double-precision inputs and count equality as a nonwin. The four origins flagged 18, 14, 19 and 17 outcomes respectively. Even arbitrary relabelling affects at most one roster per flag, changing its probability by at most 1. Divide flags by rosters within each language, then average equally to bound the error at any vote count. Add the bounds for two allocations in a comparison.
- Use 21 synthetic inputs including all wins, all losses, opposite outcomes, random data, exact threshold, adjacent values, cancellation and subnormals. On survey data I also fitted direct QR regressions for all 79 languages and 4 origins. Enumerate every roster for the 5 languages with at most 12 speakers, otherwise the first 3 in combination order, giving 432 rosters per origin. I fitted group means, computed prediction residuals and moved speakers individually over 1731456 assignments across four origins. All tested counts matched.
- `verify.py` does not call the tail aggregation program. It uses Bernoulli convolution and clips $X_m$ to $[-x,x]$ before differencing the probabilities. This independently checks the 3420 rational values of $A_2(x)$ and the synthetic reversal above. `claim.json` replays only the conditional 5-vote formula. For instance at $p=1/4$, $10\cdot9+5\cdot3+1=106$ of $4^5$ sequences pass. Strict replay with automatic mutations detected 8/8 errors.

**Attachments and reproduction.** `ten.cpp` and `rosters.py` generate `origin1.csv` through `origin4.csv`. Reverse runs give `hist1.csv` through `hist4.csv`. Each row's `distribution` lists the roster frequencies by joint-win count from 0 to $d_m$. `control.py` produces `controls.csv`. `describe.py` gives language rates `rates.csv`, group means `averages.csv`, maximizing sizes `optimal.csv` and pairwise differences `contrasts.csv`. `votes.py` gives vote counts `votes.csv`, bounds `margins.csv`, integer inputs at each threshold `prefix.csv` and language and region omissions `subsets.csv`. `alternatives.py` produces `alternatives.csv`. `plot.py` produces `votes.png`. I regenerated the 9 analysis tables and the chart byte for byte.

Keep the earlier studies as sibling directories and download the 3 inputs above. In the attachment directory I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1, scikit-image 0.25.0, Numba 0.61.2, G++ 16.1.0, Pillow and Matplotlib fonts. OpenBLAS used 1 thread, Numba and OpenMP 4 each. For summary calculations alone skip compilation and raw data processing. In the last 5 commands replace the input paths pointing to `out` by `.` and use a new directory for outputs.

```sh
mkdir out summary
g++ -std=c++17 -O3 -march=native -fopenmp -ffp-contract=off ten.cpp -o ten
g++ -std=c++17 -O3 -march=native -fopenmp -ffp-contract=off -DRECHECK ten.cpp -o rev
python -B control.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ./ten out
for j in 1 2 3 4
do
  python -B rosters.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ./ten out "$j"
  python -B rosters.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ./rev out "$j" --recheck
done
python -B describe.py out .. summary
python -B votes.py out .. summary
python -B verify.py out summary
python -B alternatives.py out summary
python -B plot.py summary summary/votes.png
```

## Uncertainties

- The result for all odd counts applies only to the computed fixed-roster histograms, equal language weights and independent role draws with replacement. The gap proof is exact for these integer tables. Flagging checks numerical sensitivity. I have no formal error proof covering the entire cleaning, regression and floating-point implementation. Direct regressions share cleaning and features.
- Reusing these answers does not add independent observations. The gap at 5 votes for origin 1 is less than 0.1 percentage points and does not establish a general recruiting recommendation. Naming tasks do not directly measure visual discrimination or determine the causes of differences.

## Open problems

When the ten people are redrawn per vote, can the best allocation be classified for every finite odd vote count? In particular, can the final reversal be rigorously located when two allocations share the same limit?
