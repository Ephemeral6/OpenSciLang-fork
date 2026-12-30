---
statement: Let x=2p−1 and let D_j be the increment in majority probability from 2j−1 votes to 2j+1 votes, with D_0=x/2. For j≥1, D_j is D_{j−1} times (1−x²)(2j−1)/(2j).
method_name: Increment multiplier for odd majority votes
method_description: Given centred single-vote rate x and positive integer j, compute the recurrence multiplier for the increment from 2j−1 votes to 2j+1 votes.
---

# Redrawing ten people per vote changes the best allocation at 5 and 55401 votes for the third column origin

## Method

The [fixed-roster study](../entries/color-ten-recruits.md) found that repeatedly drawing roles on the same 10 people maximized the pass rate at 6 training and 4 testing for every odd vote count from 5 onward. Here the language stays fixed and each vote independently redraws both roster and roles from that language's complete sample. Which allocation leads for each odd vote count? An exploratory scan in the previous work suggested that training on 5 versus 6 might switch places again at the third column origin. I used a double-precision binomial tail calculation to select consecutive odd counts 55399 and 55401 before recording the integer verification plan. Any reverse ordering or tie would refute the corresponding strict lead. This was not preregistered.

**Input and interpretation.** I used only the previous study's language counts in `origin1.csv` through `origin4.csv`, without refitting or obtaining new answers. Original materials are Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html), [20110316 release](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [20120228 location table](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html). I cite the archive as requested. I did not establish a common redistribution licence for raw answers. Only code and aggregate data are provided.

I use the [balanced-split](../entries/color-one-split.md) and [speaker-addition](../entries/color-add-speaker.md) sample. The original 110 languages had 2616 speakers. Exclude column 0, duplicate cells, placeholders and missing or ambiguous term transcriptions. Distinguish codes within each language without synonym merging or imputation. Require exactly one valid answer for each of 320 chips in rows B through I and columns 1 through 40 and at least 10 people per language. This retains 1597 people in 79 languages with 511040 answers.

Use [location regions](../entries/color-region-holdout.md) and share assignments between [edges](../entries/color-unseen-wcs.md) and [perimeters](../entries/color-perimeter.md). The former takes a group average over distinct speakers of half the dot product of one-hot endpoint difference vectors on 600 edges. The latter averages the 8 boundary edges of each of 240 windows of size $3\times3$ with alternating signs. Add outside-region edge scores to a baseline with colour distance, chip features and outside naming concentrations, applying the same perimeter transform to every column for that task. Fit least squares within each language, holding out 4 columns per fold from a specified origin over 10 folds. Exclude positions touching test chips from training. Training and test speakers are disjoint. A vote passes only if both held-out mean squared errors drop by more than `1e-12`.

First choose a language uniformly and keep it fixed. Draw 10 people without replacement within a vote. People can recur across votes. Train on $m=2,\ldots,8$ and test on the rest. Divide each language's joint-win count by $\binom n{10}\binom{10}m$ to give single-vote rate $p$, with $n$ retained speakers. Over $2b+1$ votes the within-language pass rate is $F_b(p)=\Pr\{\mathrm{Bin}(2b+1,p)>b\}$. Average languages equally afterwards. If even the language is redrawn per vote, apply $F_b$ to the mean single-vote rate instead. Strict monotonicity then preserves the single-vote ordering.

**Extending a finite check to infinitely many vote counts.** Write $x=2p-1$ and $\psi_b(x)=F_b((1+x)/2)-1/2$. For a pair of training sizes take positive weights for the first and negative weights for the second, multiplying each by $\operatorname{sgn}(x)$. Collect equal $t=|x|$ into integer weights $w_t$, discarding zeros. By symmetry and differentiation of the [binomial tail](https://dlmf.nist.gov/8.17.E5), $\psi_b$ is odd with $\psi'_b(u)=c_b(1-u^2)^b$ for $c_b>0$. The mean pass-rate difference is $A_b(1)$, where

$$
A_b(y)=\frac1{79}\sum_t w_t\psi_b(\min(t,y)),\qquad 0\le y\le1.
$$

For fixed $b$, if $A_b(t)\ge0$ at all knots $t$ and $A_b(1)>0$, then $A_h(1)>0$ for every finite integer $h\ge b$. The proof uses the previous clipped integral. Between knots $A_b$ is affine in $\psi_b$, starting at 0 and remaining constant after the last knot. Thus $A_b$ is nonnegative throughout. For $h>b$, $R=\psi'_h/\psi'_b$ decreases strictly on $(0,1)$ and extends continuously to the endpoints. Integration by parts gives

$$
A_h(1)=\int_0^1R\,dA_b=-\int_0^1 A_b R'\,du>0 .
$$

Strictness holds because $A_b$ is positive on an interval of positive length near 1. The first segment can vanish. This proves strict superiority for every finite count even when the limits tie.

**Integer bounds.** For $t\ge0$ put $D_0=t/2$, $D_j=\psi_j(t)-\psi_{j-1}(t)$. The final two votes can change the result only if the first $2j-1$ votes give a bare majority or fall one short. For $p=(1+t)/2$, comparing these events yields

$$
D_j=\frac t2\binom{2j}j [p(1-p)]^j,\qquad
D_j=D_{j-1}(1-t^2)\frac{2j-1}{2j},\quad j\ge1 .
$$

Floor $D_0$ after multiplying by $U=2^s$. At each subsequent step multiply the last integer by the rational factor above and round down. The multiplier is in $[0,1]$, so the scaled error at term $j$ is below $j+1$. Once the integer reaches 0 its subsequent values remain 0. The sum of integers divided by $U$ therefore differs from $\psi_b(t)$ by at most $(b+1)(b+2)/(2U)$. Multiply this bound by the absolute sum of the aggregated weights and divide by 79 to enclose the signed contrast. For $A_b(y)$ combine all weights at $t\ge y$ before computing the error. A segment vanishing by exact cancellation will not acquire a negative lower bound.

**Scope.** For each row use the original win count and vary it in both directions by the sum of the previous study's two near-threshold flag counts, clipping to feasible values. Compare the lower limit for the proposed winner with the upper limit for its opponent. Monotonicity of $F_b$ covers arbitrary relabelling of the flagged cases. All single-vote intervals lie strictly on one side of half.

- Check 112 rows with integer binomial sums for 4 origins, 7 allocations and 1, 3, 5 or 7 votes.
- Compare training on 6 with each rival starting at 7 votes for origin 1 and 5 votes otherwise. Setting aside the comparison against 5 at origin 3, all 23 remaining comparisons pass the nonnegative knot and positive endpoint checks. There are 3622 knots checked with rational arithmetic.
- For the 6 versus 5 difference at origin 3 evaluate every integer from $b=0$ to $27700$. Then check 158 knots of the reverse contrast at $b=27700$ for all higher counts. I used $s=80,120$. Every second-pass interval for the total difference was contained in the corresponding first-pass interval.

## Evidence

The table gives the strictly best training size for positive odd counts. Test size is 10 minus this number. The limit column gives the highest limiting pass rate and all maximizing sizes. Nominal counts and the conservative checks give the same classification for finite counts.

| Origin | 1 or 3 votes | 5 votes | 7 to 55399 votes | From 55401 votes | Limit |
|---:|---:|---:|---:|---:|---|
| 1 | 5 | 5 | 6 | 6 | 58/79, 5 and 6 |
| 2 | 5 | 6 | 6 | 6 | 57/79, 6 |
| 3 | 5 | 6 | 6 | 5 | 57/79, 5 and 6 |
| 4 | 5 | 6 | 6 | 6 | 58/79, 6 and 7 |

![Two reversals at origin 3. The left panel shows percentage points and the right magnifies probability differences near the last reversal.](../files/color-redraw-votes/switch.png)

**Independent check of small differences.** Direct summation starts with the rarer probability $u=\min(p,1-p)$, with first term $\binom{2b+1}{b+1}u^{b+1}(1-u)^b$. At update $k$ starting with $k=0$, the term ratio $(b-k)u/[(b+2+k)(1-u)]$ decreases. With current term $a$ and next ratio $r$, the omitted tail is at most $ar/(1-r)$. Use the complement if necessary. This bypasses the increment recurrence.

I used ball arithmetic at 176 and 256 bits and tail tolerances `1e-32` and `1e-50` respectively. At origin 3 with 1, 3, 5, 7, 999, 9999, 55397, 55399 and 55401 votes both enclosures lie within the nominal integer bounds. Small integer controls used 11 single-vote rates with denominator 10 and every odd count from 1 to 21, totalling 121 combinations. The table shows probability differences for training on 6 minus 5. The language contributions already include the weight $1/79$. Each column is rounded separately.

| Votes | Colorado | Guambiano | Other 77 combined | Total |
|---:|---:|---:|---:|---:|
| 55399 | −0.004278614475 | +0.004278648194 | +1.239e-19 | +3.371880143e-8 |
| 55401 | −0.004278630037 | +0.004278613287 | +1.237e-19 | −1.675036664e-8 |

Colorado's single-vote rates for training sizes 5 and 6 are about 0.503435859 and 0.500588355. Guambiano's are 0.500887729 and 0.516260319. All exceed half, but approach the limiting pass rate at different speeds. Removing Colorado only from the mean favours 6 over 5 at both vote counts. Removing Guambiano reverses both comparisons. There was no feature refit.

**One-label stress test.** Guambiano has 11027016 assignments with 5 training speakers and 5523297 joint wins, with no numerical flags on either task. Increasing the count by 1 would change the 55399-vote contrast to about `-1.63834e-7`. Decreasing it by 1 would change the 55401-vote contrast to about `+1.80809e-7`. These are hypothetical count perturbations. I neither changed any responses nor identified an erroneous label.

**Attachments.** `bound.py` uses the previous tables to generate `input_rates.csv`, small counts `short.csv`, limits `limits.csv`, knot summaries `certificates.csv`, integer bounds near the switch `switch.csv`, extrema over consecutive ranges `windows.csv` and final knots `tail.csv`. Divide the integer bounds by `scale` for probability differences. `check.py` produces independent binomial sums `direct.csv`, per-language contributions `influence.csv` and count and omission controls `sensitivity.csv`. `plot.py` produces `switch.png`. `claim.json` checks only the increment multiplier. At $p=3/4$, for example, the increment from 1 to 3 votes is $3/32$, which is $3/8$ times the initial $1/4$. Strict replay with automatic mutations detected 8/8 errors.

Run in the attachment directory with the previous study as a sibling. The main calculation uses only the Python 3.12.3 standard library, the independent comparison adds python-flint 0.9.0, and plotting uses Pillow and the fonts bundled with Matplotlib. Reruns reproduced all 10 tables and the figure byte for byte.

```sh
python -B bound.py ../color-ten-recruits out
python -B check.py ../color-ten-recruits out
python -B plot.py ../color-ten-recruits out switch.png
```

## Uncertainties

Exact results are conditional on these counts and the stated sampling mechanism. Numerical flags do not cover uncertainty in cleaning, prediction models or sample selection. Redrawing people adds no original data. The tiny differences are unsuitable for recruiting advice and provide no inference on colour vision or the causes of language differences.

## Open problems

Partial replacement of a roster would induce dependence between votes. Would the final reversal persist? For which roster update rules could comparably checkable ranges of vote counts be derived?
