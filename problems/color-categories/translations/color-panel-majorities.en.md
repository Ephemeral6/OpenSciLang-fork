---
statement: If ten-person lists give single-role success rates x and y with equal probability, holding the list fixed for a majority of three increases the pass probability over redrawing by 3*(1-x-y)*(x-y)**2/4, a signed difference.
method_name: Fixed minus redrawn pass probability for a majority of three
method_description: Multiply 3/4 by 1-x-y and the square of x-y.
---

# With panel majorities in color prediction, the last switch at the third origin depends on whether the panel changes internally

## Method

The [preceding study](../entries/color-redraw-votes.md) found that with ten people redrawn per vote the best allocation at the third color origin returns to 5 training speakers at 55401 votes. Fix one language. In each panel take a strict majority of $r=3,5$ role draws for a panel vote, then a strict majority of $K$ independent panels. For each positive odd $K$, which of 2 to 8 training speakers maximizes the pass rate? The rest test. Include all ties.

I knew all preceding and [fixed-list](../entries/color-ten-recruits.md) results. I first chose independent ten-person draws between panels, fixed membership within each panel and the two internal counts locally, then explored limiting counts for 7, 9, 15, 31, 101. I classify only the original two counts here. After seeing the third origin I added the same nested majorities with ten people redrawn on every internal vote. No public preregistration or new sample. If the switch comes solely from nesting majorities, changing internal membership rules should not affect whether it occurs.

**Input.** I read only `hist1.csv` through `hist4.csv` and `votes.csv` from the fixed-list study. Original sources are Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) [20110316 release](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [20120228 location table](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html). Cited as requested by the archive. I did not establish a common redistribution license for raw responses. Attachments use only preceding CC BY 4.0 summaries and derived values.

- Keep the [even-split study](../entries/color-one-split.md) filter. Of 110 languages and 2616 speakers retain 79 languages and 1597 speakers with 511040 responses. Exclude column 0, duplicate cells, placeholders and unmapped or ambiguously transcribed codes. Distinguish within-language term codes without synonym merging or imputation. Require exactly one valid response on each of the 320 chips in rows B through I and columns 1 through 40, and at least 10 speakers per language.
- Keep the [regional](../entries/color-region-holdout.md), [edge](../entries/color-unseen-wcs.md) and [perimeter](../entries/color-perimeter.md) methods. For 600 edges average half the dot product of endpoint one-hot code differences over distinct speakers. For 240 windows of $3\times3$ chips average the 8 perimeter edges with alternating signs. Add an out-of-region edge score to a baseline including color differences, chip features and out-of-region naming concentrations. Apply the same perimeter transform to each column for the perimeter task. Fit least squares within language with 4 columns per fold starting at the chosen origin, 10 folds total. Remove training positions touching test chips. Training and test speakers are disjoint with the same split for both tasks. Both held-out mean square errors must decrease by more than `1e-12` for success. I did not refit.

**Two sampling rules.** Give languages equal weight, averaging only after both levels within language. Draw a list uniformly without replacement within language. Independent lists can repeat. Draw $m$ training speakers uniformly within each list with independent role redraws allowing repetition. Let $P$ be the conditional pass rate given ten people, the number of successful splits divided by $d=\binom{10}m$. Define

$$
F_b(p)=\Pr\{\mathrm{Bin}(2b+1,p)>b\},\quad j=(r-1)/2,\quad b=(K-1)/2.
$$

A fixed internal list gives panel rate $p=\mathbb E F_j(P)$, while redrawing the list each time gives $p=F_j(\mathbb E P)$. Both yield final within-language probability $F_b(p)$. With three internal votes, fixed less redrawn equals

$$
3(1-2\mu)\operatorname{Var}(P)-2\mathbb E[(P-\mu)^3],\qquad \mu=\mathbb E P.
$$

Expand $F_1(x)=3x^2-2x^3$. The mean alone loses between-list variation.

The inherited numerical flags number 18, 14, 19, 17 at the four origins. Under fixed membership each relabeling changes the successful count in one list by 1. Bound its effect by the largest difference of $F_j$ between consecutive $k/d$, multiplied by the flag count and divided by the number of lists. For redrawing, adjust the mean by plus or minus the flag count divided by all splits before the monotone transform. Compare the leader's lower endpoint to each opponent's upper. No interval touches half.

## Evidence

**Unique best training size for every positive odd panel count.** Both levels require a majority. Ranges count panels, with internal votes in the first column.

| Votes per panel | Membership | Origin | Panel counts led by 5 training speakers | Panel counts led by 6 training speakers |
|---|---|---|---|---|
| 3 | Fixed | 1, 2, 3 | 1 | From 3 |
| 3 | Fixed | 4 | None | All |
| 5 | Fixed | 1 through 4 | None | All |
| 3 | Redrawn | 3 | 1 and from 24623 | 3 through 24621 |
| 5 | Redrawn | 3 | From 15759 | 1 through 15757 |

With internal redraws at the third origin, the **probability difference** for 6 minus 5 at 24621 and 24623 panels is about $+6.437\times10^{-8}$ and $-4.919\times10^{-8}$ (three internal votes), and at 15757 and 15759 panels about $+8.927\times10^{-8}$ and $-8.816\times10^{-8}$ (five internal votes). With fixed membership both allocations have limit $57/79$ at the third origin, but 6 strictly leads at sufficiently large finite counts.

The rates closest to half explain this. With three fixed-list votes, Guambiano for 5 is about 0.509689 and Colorado for 6 about 0.510650. The former approaches its limit from below more slowly. Under redrawing the single-vote rates are about 0.500888 and 0.500588 respectively, the latter closer. The symmetric increasing transform for three or five votes preserves that order of distances. Across four origins, 7 sizes and 79 languages, the two rules with three internal votes cross half in 14 of 2212 entries. Neither 5 nor 6 crosses half at the third origin. Counting only rates above half therefore misses the last switch.

**Integer enclosures and tail proof.** Write $q=\min(p,1-p)$ and $T_b(q)=F_b(q)$. By symmetry each difference times 79 is an integer limiting difference $D$ plus $\sum_q c_q T_b(q)$ with signed multiplicities $c_q$. Combine identical parameters and drop zeros. For the finite part start from $T_0=q$. The two counts that can switch after adding two votes give

$$
T_{b+1}=T_b-h_b,\quad h_0=q(1-q)(1-2q),\quad
h_{b+1}=h_b\,2q(1-q)\frac{2b+3}{b+2}.
$$

Round endpoints outward separately with denominators $2^{112}$ and $2^{160}$. Factors are nonnegative. Subtract using opposite endpoints and clip probability lower bounds at zero. Compare every candidate pointwise.

- If $D>0$, each majority summand has probability factor at most $q[q(1-q)]^b$, giving $T_b(q)\le[4q(1-q)]^b$. It suffices that the sum of absolute upper bounds for negative terms is below $D$.
- If $D=0$, take the largest remaining parameter $t$ with $c_t>0$ as required here. Comparing terms with the same number of successes, their ratio decreases with successes for $q<t$, giving

$$
T_b(q)/T_b(t)\le(q/t)[q(1-q)/(t(1-t))]^b.
$$

Dropping $q/t$ preserves an upper bound. Sum bounds for all negative terms relative to the leading tail probability with multiplicities and require the sum below $c_t$. Both bounds are nonincreasing in $b$. Use binary powering with upward rounding after each step at denominator $2^{80}$. A strict inequality covers the rest. The 8 fixed-list conditions check 9680 panel counts pointwise in total. Third-origin redraw checks run through 46901 and 30017 panels respectively. Both precisions give identical winners, ranges and minimum gap locations.

**Second proof and controls.** For fixed membership also use the preceding clipped integral. Let $x=2p-1$ and $\psi_b(x)=F_b((1+x)/2)-1/2$. Assign positive signs for 6 and negative signs for its rival, multiplying each by $\operatorname{sgn}(x)$. Cap $|x|$ at $y$ and take this signed sum of $\psi_b$ values, denoted $A_b(y)$. At the first panel count led by 6 in the table, 48 comparisons cover 7584 knots with nonnegative exact rational sums and strictly positive final values. Between knots the sum is linear in $\psi_b(y)$. For $a>b$, the derivative ratio $\psi'_a/\psi'_b$ is a positive constant times $(1-y^2)^{a-b}$. Integration by parts gives $A_a(1)$ as the integral of $A_b$ against the negative derivative of that ratio, strictly positive. A single panel is also compared directly. At redraw boundaries a separate 68-digit decimal sum upward from the first majority term gave 9 comparisons inside the enclosures or within $10^{-25}$, a numerical check only.

**Attachments.** `panels.py` writes panel probabilities `rates.csv`, limits `limits.csv`, finite ranges `finite.csv`, tails `tails.csv` and selected points `points.csv`. `redraw.py` gives the membership control in `redraw.csv`, `boundary.csv` and `later.csv`. `audit.py` recomputes 4424 panel rates by cubic and quintic polynomials and compares single-panel averages with prior work, producing `moments.csv`, `clipping.csv` and `direct.csv`. `claim.json` checks only the majority-of-three identity for two equally probable lists. Initial automatic errors divided by zero in zero controls. Equivalent expansion allowed detection of 9/9 manual and automatic errors. Included enclosures use 112 bits. Run in the attachment directory with Python 3.12.3 standard library. Append `160` to the first two commands to change precision.

```sh
python -B panels.py ../color-ten-recruits out
python -B redraw.py ../color-ten-recruits out
python -B audit.py ../color-ten-recruits out
```

## Uncertainties

Results are conditional on the existing histograms, equal language weights, independent whole-panel redraws and nested votes. The numerical flags do not cover all original cleaning and regression errors. Tiny differences may be sensitive to relabeling. Reusing responses does not increase actual sample size. This does not directly measure color vision or explain the causes of naming.

## Open problems

If one person is retained and the other nine redrawn per vote, does a last switch persist on these responses? This needs counts conditional on the retained person.
