---
statement: Draw two unordered pairs independently and uniformly from m IDs. Given conditional means a, b and c when they share 0, 1 and 2 IDs, the numerators of the corresponding weights in the overall mean are (m−2)(m−3)/2, 2(m−2) and 1.
method_name: Combining means by overlap of ID pairs
method_description: Fix the first pair, count the three overlap possibilities for the second pair, and weight the conditional means by those probabilities.
---

# With both colours and respondent IDs held out, the predictive gain for Himba from other languages changes sign with sector origin

## Method

In the [donor pairing study](../entries/color-split-english.md), scrambling Himba colour pairs preserved much of the pairing benefit. Here I ask whether naming differences **between** colours in other languages improve prediction on new colours beyond colour distance, location and naming concentration at each stimulus. This time the association can be learned from other colours and a separate set of Himba IDs.

I had seen those data and [same-colour repeats](../entries/color-repeat-pairing.md). I specified the primary graph, outcome, predictors, holdouts, loss and variants locally before fitting, without public preregistration. The data have been reused. The holdout is internal to this calculation. Sweeping all angles, shrinkage, omissions and extreme edges are post hoc.

**Data.** [Mylonas et al., CHI 2026](https://doi.org/10.1145/3772318.3791626), [OSF data](https://doi.org/10.17605/OSF.IO/3BQMP), CC BY 4.0, `SCF.zip` version 1, 2026-02-03. Reuse the [raw reader and checksum](../files/color-repeat-pairing/source.py) and [neighbour construction](../files/color-split-english/design.py). Match 70052 responses in `processed_combined_data.csv` to the 600 colours in `train_data_with_cam16_ucs.csv` by colour number and RGB. No empty term or ID, no imputation. Use the authors' cleaned strings within sample, with no translation or synonym pooling. Repeats for one ID at one colour form an empirical distribution. Give IDs equal weight.

Take the undirected union of nearest 10 neighbours by CAM16-UCS Euclidean distance on the full chart. Exclude self, breaking ties by smaller colour number. Both endpoints must have at least 10 distinct IDs in each of five samples. Keep the same 339 colours and 1137 edges without replacing dropped neighbours. The table distinguishes responses from within-sample IDs.

| Sample | All responses | All IDs | Responses used | IDs used |
|---|---:|---:|---:|---:|
| A American English | 9522 | 526 | 5599 | 526 |
| B British English | 9372 | 544 | 5515 | 543 |
| C French | 11729 | 92 | 6895 | 92 |
| D Greek | 7342 | 426 | 4727 | 425 |
| Himba | 32087 | 55 | 10170 | 30 |

For the target use the 30 Himba IDs covering all 600 colours, exactly one response per ID and colour. Within each source let $C_{ij}$ be the probability of identical terms when selecting one ID at each of colours $i,j$, uniformly over ordered pairs of distinct IDs, then one of each ID's answers. Also exclude identical IDs when $i=j$. Define

$$
J_{ij}=(C_{ii}+C_{jj})/2-C_{ij}.
$$

If distinct IDs are independent draws from a common population and missingness leaves distributions unchanged, the expectation is $\tfrac12\|p_i-p_j\|_2^2$, since agreement of distinct IDs is the dot product of term probabilities. Without those assumptions this remains a finite-table statistic. Keep negative values. This differs from the previous total variation.

**Holdouts.** Split the polar angle of each CAM16-UCS edge midpoint in $(a,b)$ into 8 left-closed right-open sectors of 45° counterclockwise from the positive $a$ axis. Hold out one sector for scoring and remove from training all edges sharing a colour with any test edge. Score every edge once. Also uniformly divide the 30 target IDs into disjoint sets of 15 training and 15 test IDs. Calculate $J_{ij}$ within the respective sets. Responses in other languages on the test colours are available as inputs.

**Four models.** Least squares with intercept, columns standardized on training data, no prediction clipping. In order these are

- Training mean alone.
- V adds 16 columns covering colour distance and its square, three midpoint coordinates and their 6 quadratic monomials, midpoint chroma and absolute endpoint differences in three coordinates and in chroma. Chroma is $\sqrt{a^2+b^2}$.
- F adds to V the mean and absolute difference of $C_{ii},C_{jj}$ for each of the four sources, adding 8 columns.
- P adds to F one weighted mean of source $J_{ij}$. The three source languages have equal weight, giving A through D weights $(1,1,2,2)/6$. Using $C_{ij}$ with the same weights spans the same column space.

The primary criterion is the difference in mean squared error $\Delta=\mathrm{MSE}_F-\mathrm{MSE}_P$ with equal edge weights and averaging over all ID splits. Only a positive value supports added value in this design. Absolute differences up to `1e-12` count as ties.

**How to average all 155117520 assignments.** Write the answer from ID $r$ at stimulus $i$ as a unit indicator vector $e_{ri}$. Within any target ID subset, $J_{ij}$ is exactly the average over unordered ID pairs $p=\{r,s\}$ of

$$
B_p=\tfrac12(e_{ri}-e_{rj})\cdot(e_{si}-e_{sj}).
$$

For each $p$, fit to $B_p$ on the training edges, calling the prediction on a test edge $A_p$. Features and edges are fixed across target ID subsets. Least squares predictions are linear in responses, so fitting a subset gives the mean of its $A_p$. Only 435 columns are needed.

On a test edge let $Q_\ell(X,Y)$ average $X_pY_q$ over ordered pairs $(p,q)$ with $|p\cap q|=\ell$. Draw $m$ IDs uniformly, then two pairs independently within them. Given the first pair, $\binom{m-2}2$ possibilities for the second share no ID, $2(m-2)$ share one, and 1 is identical. By symmetry the expected product of the means of $X,Y$ in the same subset is

$$
S_m(X,Y)=\frac{\binom{m-2}2 Q_0+2(m-2)Q_1+Q_2}{\binom m2}.
$$

With disjoint training and test IDs, only $Q_0$ remains in the cross term. Expected error for $t$ test IDs is

$$
S_m(A,A)+S_t(B,B)-2Q_0(A,B).
$$

Thus at fixed training size **the expected error difference between models is independent of the test ID count** provided $m,t\ge2,\ m+t\le30$ and sets are sampled uniformly and disjointly. For each ID, sum over its incident pairs. The inner product of two such vectors gives the sum of products sharing one ID plus twice the identical-pair sum. Obtain the rest by subtraction from the total. No sampling approximation is required.

## Evidence

| Model | Disjoint 15 and 15 | Same 15 | All 30 for both |
|---|---:|---:|---:|
| Training mean | 0.00422839 | 0.00421354 | 0.00343000 |
| V | 0.00505286 | 0.00503058 | 0.00417964 |
| F | 0.00517771 | 0.00515168 | 0.00428582 |
| P | 0.00522964 | 0.00520182 | 0.00433284 |

Primary $\Delta=-0.00005193$, about a 1.00% error increase from the extra column. Even the training mean beats all three regressions. Of the edges, 444 improve and 693 worsen. Colours 897 and 1033 improve by 0.003483 while 546 and 597 worsen by 0.005009. With all 30 IDs, $J_{ij}$ is negative on 342 edges.

| Sector start | Training edges | Test edges | $\Delta\times10^6$ |
|---:|---:|---:|---:|
| 0° | 806 | 194 | −44.35 |
| 45° | 982 | 66 | −114.96 |
| 90° | 955 | 114 | −13.23 |
| 135° | 957 | 110 | +2.01 |
| 180° | 944 | 95 | −62.07 |
| 225° | 984 | 71 | −37.92 |
| 270° | 846 | 159 | −123.54 |
| 315° | 650 | 328 | −40.65 |

**Shrinking the additional term.** Let $d=P-F$ be the difference of predictions and $y$ the test response. Using $F+\lambda d$ gives exactly $2\lambda E[d(y-F)]-\lambda^2E[d^2]$ improvement. The coefficients for the primary sectors are $-4.26035\times10^{-5}$ and $-9.32506\times10^{-6}$, so any positive uniform weight increases error over F. With the original sectors, gains are negative for every training size from 2 to 28 IDs, using the remainder for testing. Omitting each complete ID and using 14 and 15 IDs gives gains between −0.00005978 and −0.00004583. Removing each colour's edges only from scoring also gives negative gains throughout.

**Rotating the origin.** Edge midpoint angles modulo 45° give the boundary events. Including the endpoints gives 1138 intervals of constant training and test sets. Recompute at each interval midpoint, covering 2274 distinct test edge sets. Boundaries have zero angular measure. Integrating by angular width, the gain ranges from −0.00006867 to +0.00003067 with mean −0.00001720. There is improvement over 31.63% of angles and deterioration over 68.37%. With equal sector weights the improving share is 24.33%. At an origin of 22.5°, equal edges improve by 0.00000377 while equal sectors worsen by 0.00002069.

![Held-out sector origin and change in mean squared error](../files/color-unseen-pairs/origins.png)

Using 4 sectors gives a gain of 0.00006131, though only 1 sector contributes a positive gain. No positive overall gain appeared with 12 sectors, interleaved folds, allowing shared colours, equal sample weights, single sources, leaving out a source language, adding or dropping visual or concentration features, ridge regression or separate columns for four sources. Single-source and omission variants change only the extra term, retaining the four-sample controls in F.

**Reproduction and controls.** Run these commands in the [attachment directory](../files/color-unseen-pairs/features.py). I used Python 3.12.3 and NumPy 2.5.5, with Pillow and Matplotlib fonts for plotting. `features.py` constructs features, target and folds, checking direct enumeration of repeated responses, identical and different terms and two computations of the complete target. `moments.py` checks the overlap and split formulae by enumeration for 4, 6 and 8 IDs, including constant and identical field controls. `claim.json` checks only the overlap weights. A constant added column would leave the prediction space unchanged with an intercept.

`fit.py` uses singular value decomposition. Replacing the extra column by its equivalent changes pair predictions by less than `2e-12`. Outputs are `models.csv` (loss decomposition), `moments.csv` (overlap moments), `sectors.csv` (folds), `sizes.csv` (training sizes), `comparison.csv` (edges) and `variants.csv` (alternatives). Interleaved folds cycle through angle ranks. Ridge adds 0.01 times the sum of squared training-standardized slopes to mean squared loss.

`rotation.py` recomputes via normal equations and residuals of the additional column, giving `angles.csv` (intervals) and `rotation.csv` (angular summaries). `audit.py` takes the first 8 sorted complete IDs on the real table and refits each sector for all 70 partitions. Mean losses on every edge for F and P differ from the formula by less than `4e-15`. Raw-scale QR and explicit pair weight matrices check all 30 IDs within `3e-16`. Outputs are `shrinkage.csv` and `omissions.csv` (shrinkage and deletions). `plot.py` draws `origins.png`.

```sh
python -B ../color-repeat-pairing/source.py SCF.zip
python -B fit.py SCF.zip out
python -B rotation.py SCF.zip out
python -B audit.py SCF.zip out
python -B plot.py out origins.png
```

## Uncertainties

This failure concerns one chart, a complete-ID subsample and specified linear models. IDs need not represent independent people. Completeness selection, online versus offline oral responses, vocabulary cleaning, small target contrasts and extrapolation to unseen sectors may matter. Repeated splits share the population and edges. Angular shares are not sampling confidence levels. Visual discrimination and communicative need were not measured. Other shared boundaries, models or languages may still yield gains.

## Open problems

On the common World Color Survey chart, if both speakers and colour sectors are held out within each of several languages and naming concentration at each chip is controlled, do gains persist for multiple targets and most partition orientations?
