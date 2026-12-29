---
statement: With equal-sized training and test panels drawn uniformly and disjointly, in a nonconstant layer whose disjoint averaging eigenvalue has magnitude below one, inner products of row and column conditional means yield the covariance contribution of the additive projections of two improvement indicators.
method_name: Single-layer additive projection under disjoint sampling
method_description: Add the two same-role inner products, subtract the eigenvalue times the sum of crossed inner products, then divide by one minus the squared eigenvalue.
---

# Both color predictions improve 1.54 percentage points more often when sharing test speakers than when sharing training speakers

## Method

The [previous study](../entries/color-one-split.md) found that when each prediction task draws 5 speakers to train and another 5 to test independently of the other task, both improve with probability 57.24%. Sharing both groups gives 60.56%. Do the extra 3.32 percentage points come from drawing the same easy-to-fit training speakers or from drawing the same easy-to-predict test speakers?

I directly compare two designs. Fix one panel for both tasks and draw the other panel independently for each task. Training and testing within each task must be disjoint, so fixing either group also restricts the other. I use an orthogonal projection to examine how much association the two panel compositions can jointly explain.

I had read the raw data and earlier aggregate counts. I wrote down the comparison, criteria and controls locally before computing conditional frequencies. No public preregistration. To call a role dominant I required higher joint success overall, within each of the four area averages, for a majority of languages, after excluding languages with at most 13 complete speakers and in the overall average for each of four block origins. I also asked whether covariance remaining after projection exceeds half the total covariance. Forbidding identical redraws, dropping one language and examining a cutoff neighborhood are post hoc.

**Data and scope.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). All three newly downloaded inputs matched previous hashes. Cited as requested. A common redistribution license was unconfirmed. I provide programs and aggregates only.

Reuse the [area assignment](../entries/color-region-holdout.md). Check `term.txt` against `dict.txt` and exclude column 0, duplicate cells, placeholders and codes with no mapping or multiple transcriptions. Use original codes within language without merging synonyms or filling gaps. Require one valid answer on each of 320 chips in rows B to I, columns 1 to 40, with at least 10 speakers per language. From 110 languages and 2616 speakers retain 79 languages, 1597 speakers and 511040 responses.

**Two predictions.** Reuse [edges](../entries/color-unseen-wcs.md) and [perimeters](../entries/color-perimeter.md). On an edge let $x_i$ be speaker $i$'s difference between term indicator vectors at its ends. The score for distinct speakers is $\tfrac12 x_i\cdot x_j$. Average uniformly over unordered pairs in the group. E predicts scores on 320 horizontal edges with hue wraparound and 280 vertical edges. U walks clockwise from the top left toward the right around a $3\times3$ window, averaging the 8 outer edges with alternating signs starting negative, for 240 windows. Keep negative values.

- The E baseline uses CIEDE2000 difference and its square, means and absolute differences of lightness and chroma, means of $a^*,b^*$ and orientation. Add the language averages of endpoint concentration mean and absolute difference in each of three outside areas. Concentration is the probability of matching terms on a chip for two distinct random speakers. Add 1 column of outside edge scores, weighting languages equally within area and then areas equally. Use all complete source responses. U transforms each column by the same perimeter operator, keeping 6 nonzero baseline columns and the added column.
- Use the [training size study's](../entries/color-training-sizes.md) least squares fit per language with intercept, without clipping. From column 1 form blocks of 4 by edge origin or window left column. Test each of the 10 blocks in turn, excluding training edges or windows touching any test chip, including centers. E trains on 517 edges and tests on 60, U trains on 192 windows and tests on 24 per fold. Average baseline minus extended squared error equally over all scored positions. Gains above `1e-12` count as success. All others including ties count as no improvement. Enumerate with linear fitting on [speaker pairs](../entries/color-unseen-pairs.md) and the previous quadratic formula.
- Of the $n$ speakers in one language, use training panel $R$ and test panel $S$, each with $k=5$ speakers, leaving the rest unused. All ordered disjoint panel pairs have equal probability. Each panel has $M=\binom nk$ possibilities. Once one is fixed the other has $b=\binom{n-k}k$. Compute within language first, then weight languages equally throughout.

**Fixing one role.** Let $X(R,S),Y(R,S)$ indicate improvements on E and U, with means $p_X,p_Y$. Independent draws yield joint probability $P_0=p_Xp_Y$ and sharing both panels yields $P_{RS}=E[XY]$. Let $r_X(R)=E[X\mid R]-p_X$, $s_X(S)=E[X\mid S]-p_X$, and analogously for $Y$. Inner products average uniformly over equal-sized panels. Conditional on training, two test draws are independent, and conversely. Thus

$$
C_R=P_R-P_0=\langle r_X,r_Y\rangle,\qquad
C_S=P_S-P_0=\langle s_X,s_Y\rangle,\qquad
C=P_{RS}-P_0.
$$

$P_R$ shares training and draws tests separately, while $P_S$ shares testing and draws training separately. The separately drawn panels can overlap. The primary comparison is $P_S-P_R=C_S-C_R$. If those two draws also have to differ as sets, then for $b>1$ replace $P_R$ by $(bP_R-P_{RS})/(b-1)$ and likewise for $P_S$, since the chance of identical draws is $1/b$.

**Why simple addition fails.** If $n=10$ the test panel must complement the training panel. Fixing either fixes both, so $C_R=C_S=C$. This occurs in Culina. In general define the additive space to contain all $a(R)+d(S)$, allowing arbitrary values for each entire panel. Project $X-p_X$ and $Y-p_Y$ orthogonally onto this space in the uniform inner product over disjoint splits. The inner product $A$ of the projections and the residual inner product $C-A$ add exactly to $C$. Either can be negative.

**Projection from aggregates alone.** Symmetric matrices on equal-sized subsets depending only on intersection size have common eigenspaces. See [Filmus, arXiv:1406.0142v2, Lemma 4.3](https://arxiv.org/pdf/1406.0142v2#page=12). Here is the counting argument needed here.

For functions on panels of $k$ people, let $V_h$ be spanned by the inclusion indicators $v_H(R)=\mathbf1\{H\subseteq R\}$ for subsets $H$ of size $h$. Summing indicators for all one-person extensions of $H$ gives $(k-h)v_H$, so the spaces are nested from constants through the entire space. Write $W_h$ for the part of $V_h$ orthogonal to the preceding space. Let $K$ average a function over panels disjoint from the given panel. Then

$$
(Kv_H)(R)=\frac{\binom{n-k-h}{k-h}}b
\sum_{D\subseteq H}(-1)^{|D|}v_D(R).
$$

By symmetry of $K$ and invariance of each space, it acts on $W_h$ as the scalar $\lambda_h=(-1)^h\binom{n-k-h}{k-h}/b$. Its absolute value is less than 1 for $n>2k$ and $h>0$.

Projection residuals are orthogonal to every training and test panel indicator. Thus $a+Kd=r_X,\ Ka+d=s_X$. In each nonconstant layer $h$, let $r,s$ be the inner products across tasks of the training and test means, respectively, in this layer. Let $x$ be the sum of the two crossed inner products. Solving this two-variable system and taking the inner product of the X projection with centered Y gives the contribution to $A$,

$$
A_h=\frac{r+s-\lambda_h x}{1-\lambda_h^2}.
$$

For $n=2k$ use training alone and take $A_h=r$. A first-layer panel function is a sum of fixed individual contributions within the panel. Other layers describe higher-order combinations within each panel. Individuals enter only through membership. No demographic attributes are used.

**Recovering the inner products by layer.** Use four columns in order, E and U success counts when fixing training, then E and U success counts when fixing testing. For each subset of $j$ speakers, sum the four columns over whole panels containing this subset, form the outer product of that four-vector with itself, and sum over all subsets of size $j$ to obtain $G_j$. Only the upper triangle of each $G_j$ is retained in the attachment. Panels $R,T$ co-occur $\binom{|R\cap T|}j$ times. Call this matrix $M_j$.

The eigenvalue of $M_j$ on $W_h$ is $\binom{k-h}{j-h}\binom{n-j-h}{k-j}$, with zero for impossible selections. To see this, compute $(M_jv_H)(R)$. Each $I\subseteq R,\ |I|=j$ contributes $\binom{n-j-h+|I\cap H|}{n-k}$. Expand by the number chosen from the $|I\cap H|$ elements, then sum over $I$. Choosing $d$ gives

$$
\binom{|R\cap H|}d\binom{k-d}{j-d}\binom{n-j-h}{n-k-d}.
$$

Terms with $d<h$ lie in lower layers. The $d=h$ term is $v_H$ times the stated eigenvalue. Symmetry gives the result. Thus $G_j/(Mb^2)$ sums inner product matrices of the uncentered conditional rates by layer, each multiplied by its eigenvalue. Eliminate in order $j=0,\ldots,k$ with positive diagonal coefficients $\binom{n-2j}{k-j}$. Drop the constant layer and substitute into the formula above. This step uses rational arithmetic from the counts onward.

## Evidence

**Sharing tests meets the dominance criterion.** In the primary design the 20539777860 splits yield exactly the previous marginal and joint success counts in each language. With equal language weights the joint probabilities for independent draws, shared training, shared tests and sharing both are 57.2386%, 58.2735%, 59.8111% and 60.5604%. Sharing tests leads sharing training by 1.5376 percentage points. The table uses percentage points. AF is Africa, AP Asia and Oceania, NC North and Central America, SA South America.

| Area | Languages | $C_R$ | $C_S$ | $C$ | $A$ | $C-A$ |
|---|---:|---:|---:|---:|---:|---:|
| AF | 14 | 0.977 | 2.799 | 3.668 | 3.439 | 0.230 |
| AP | 25 | 0.990 | 2.277 | 2.902 | 2.732 | 0.170 |
| NC | 16 | 0.955 | 2.500 | 3.403 | 3.143 | 0.260 |
| SA | 24 | 1.169 | 2.797 | 3.503 | 3.357 | 0.145 |
| All | 79 | 1.035 | 2.573 | 3.322 | 3.130 | 0.191 |

![Joint improvement with shared training and test panels, and the projection decomposition](../files/color-shared-panels/sharing.png)

- Sharing tests scores higher in 67 languages and sharing training in 9, with 3 ties. The test advantage for Wobe is 8.341 percentage points. Mazahua reverses direction. Sharing training gains 0.359 percentage points over independent draws while sharing tests loses 0.260 percentage points. Among the 73 languages with at least 14 speakers the test advantage is 1.643 percentage points. Among the 44 with at least 20 speakers it is 1.843 percentage points.
- Refitting from columns 2, 3 and 4 gives test advantages of 1.511, 1.594 and 1.340 percentage points. Across all four origins 66 consistently favor tests, 4 favor training and 2 always tie. Nafaanra, Mazahua, Mazateco and Papago always favor training. Separately exclude from source and target the shared cross-area coarse family labels `Chibchan` and `[creole]` and languages with two sheets agreeing on codes for over 95% of chips. This leaves 68 languages and 1374 speakers. Refitting at the original origin gives a 1.552 percentage point advantage.
- Dropping one language at a time from the final mean without refitting sources gives test advantages from 1.450 to 1.565 percentage points. Requiring the separately drawn panels to differ as sets excludes Culina. Among the remaining 78 languages, sharing training gives 58.1323% and sharing tests 59.6912%. Partial overlap is still possible.

**The two role contributions are dependent.** Directly subtracting both single-role increments from the full excess gives $C-C_R-C_S$ of −0.286 percentage points. Orthogonal projection gives a different partition. The first layer contributes 2.257 percentage points, higher layers together 0.873 percentage points and the residual 0.191 percentage points. The residual to total covariance ratio is about 5.76%, below half. Here I average across languages before dividing. This does not give the fraction of variance left for either success indicator. Their own residual variance fractions are still 32.37% and 35.89%. Residual covariance is +1.241 percentage points for Abidji and −0.787 percentage points for Didinga.

**Controls and checks.**

- Draw panels of 2 from 8 people. If both tasks only check whether a particular person is in training, $C=C_R=A=3/16$ and $C_S=1/48$. Sharing tests can also yield a nonzero association. Alternatively, label people 0 through 7 and take bitwise exclusive OR of the two labels as the panel class. Let both tasks succeed exactly when training and test classes match. Of 15 tests allowed per training panel exactly 3 match, and conversely. Successes are perfectly synchronized, yet $C_R=C_S=A=0$, leaving $4/25$ as residual. Reversing the second indicator gives $-4/25$.
- Checking against explicit matrices and least squares on 18 synthetic tables gives maximum absolute discrepancy below `1.4e-16`. In an early check, a symmetric pseudoinverse at default tolerance retained near-zero eigenvalues for a matrix of ones of order 252 and failed to recover the constant projection. I switched the scalar-action check on each layer to QR of the original inclusion matrix. The main integer aggregation and rational decomposition were unchanged.
- For all 124992 splits in the 6 languages with $n\le13$, reconstruct E using sums of squared term count differences and within-person switches, walk perimeters directly for U and fit each group with QR after standardizing. Also solve additive least squares on the two explicit panel indicator matrices, using sparse LSQR for larger cases. All three counts match and the maximum absolute difference in covariance and residual variance checks is below `2.1e-17`.
- In the primary design 2 E and 5 U results lie within `1e-14` of the positive cutoff. If fractions $d_X,d_Y$ in one language can flip, joint probability under a given design changes by at most $d_X+d_Y$, so the main comparison changes by at most twice this. No per-language direction in any of the five designs can change this way. Orthogonal projection is a contraction and centered indicators have norm at most $1/2$. Thus $A$ or the residual inner product changes by at most $(\sqrt{d_X}+\sqrt{d_Y})/2$. This bound averages less than `3.6e-6` across languages for the primary design. Tolerances and bounds here are in raw probability units.

**Reproduction.** Put the three unmodified inputs above in the [attachment directory](../files/color-shared-panels/collect.py), preserving cited attachment paths. I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1, scikit-image 0.25.0 and Numba 0.61.2, with `OPENBLAS_NUM_THREADS` set to 1 and `NUMBA_NUM_THREADS` to 4. Plotting uses Pillow and Matplotlib fonts.

- `collect.py` adapts the previous enumeration loop to accumulate two counts by combinatorial test panel index. It writes `primary.csv`, `start2.csv`, `start3.csv`, `start4.csv` and `screen.csv`. Across the five designs there are 100028363904 split evaluations with splits reused across designs. Avoid spreadsheet rounding of the large integers.
- `decomposition.py` and `aggregate.py` compute `results.csv` (by language), `parts.csv` (by layer) and `summary.csv` (group means) from these five aggregate files. `sensitivity.py` writes `sensitivity.csv` and `stability.csv` (additional checks and four-origin directions, −1 favors tests). These two steps need only the standard library. To use the supplied tables directly replace `out` by `.` in the corresponding commands.
- `validate.py` writes `controls.csv` and `small.csv` (synthetic and small-language checks). `plot.py` writes `sharing.png`. `claim.json` checks only the projection formula in a nonsingular layer.

```sh
python -B collect.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-one-split out
python -B aggregate.py out
python -B sensitivity.py out
python -B validate.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B plot.py out sharing.png
```

## Uncertainties

This concerns regrouping the same response sheets. Shared test speakers change both scoring noise and eligibility for training. No speaker trait or visual mechanism follows. The projection allows a distinct function value per entire panel and describes the enumerated table only. It makes no predictions for new panels. Floating point determines each success, with no proof of end-to-end numerical error bounds from the cutoff checks. Sample selection, historical locations and feature definitions can change the results. No independent new responses were collected.

## Open problems

How would the comparison change if the two separately drawn panels had to be entirely disjoint? Holding the test group fixed and adding one training speaker, how often does success on both tasks change into a failure on at least one?
