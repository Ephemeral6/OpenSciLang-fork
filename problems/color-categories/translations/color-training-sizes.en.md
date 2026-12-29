---
statement: With fixed designs and linear prediction on speaker pairs, the expected squared error gain between two models under disjoint sampling times m(m−1) is a polynomial of degree at most two.
method_name: Reducing gain as a function of training size to a quadratic
method_description: Multiply the expected gain by m(m−1) and evaluate the quadratic, linear and constant terms.
---

# Both color predictions improve in 57 languages with five training speakers and in 26 at every feasible size

## Method

Adding naming data from other areas reduced average error for both [adjacent chips](../entries/color-unseen-wcs.md) and [eight-edge perimeters](../entries/color-perimeter.md). Do the same languages benefit? Can more training speakers resolve all losses? I first joined the earlier tables and saw counts of 57, 10, 3 and 9 languages gaining on both, edges only, perimeters only and neither with 5 training speakers. I then wrote down the size sweep, block and screening plan locally. I required gains on both tasks throughout each language's feasible range in a majority of languages to call this broadly stable. No public preregistration. The sign-change examples and minimum margins are post hoc.

**Data.** Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), [chip coordinates](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) and Cook and Kay's [locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228). Cited as requested. A common redistribution license was unconfirmed. I include only programs and derived results. Reuse the [area assignment](../entries/color-region-holdout.md). Exclude column 0. Check `term.txt` against `dict.txt` and remove duplicate cells, placeholders and codes with missing or multiple transcriptions. Compare codes within language only, without merging synonyms or filling gaps.

Require one valid name on each of 320 chips in rows B through I, columns 1 through 40, with at least 10 speakers per language. Of 110 languages and 2616 speakers retain 79 languages, 1597 speakers and 511040 responses. Africa, Asia and Oceania, North and Central America, and South America contribute 14, 25, 16 and 24 languages respectively. The complete count $N$ ranges from 10 to 25 per language.

**Two tasks.** Let $x_r$ denote the difference of speaker $r$'s indicator vectors for the terms at the two ends of an edge. Each unordered speaker pair $p=(r,s)$ scores $\tfrac12 x_r\cdot x_s$. Edge task E uses that score on 320 horizontal edges with hue wraparound and 280 vertical edges. Perimeter task U takes 240 windows of $3\times3$ chips. Walk clockwise from the top left toward the right, alternating signs starting negative and averaging over the 8 outer edges to cancel additive chip, row and column effects. The prediction target averages over all speaker pairs in a group. Retain negative scores.

- Baseline F for E uses CIEDE2000 difference and its square, means and absolute differences of lightness and chroma, means of $a^*,b^*$ and a vertical indicator. Add two columns for each of the three areas outside the target area. Define concentration on a chip as the probability of matching terms for two speakers drawn without replacement. Average the endpoint mean and absolute difference of concentration across languages in each area. Extended model P adds one column of source edge scores, weighting languages equally within areas and then the three areas equally. Use all complete responses in each source language.
- For U, apply the perimeter operator to each E input. The 6 remaining baseline columns transform color difference and its square, absolute chroma difference and the absolute concentration difference for each of three areas. Add the source perimeter score.
- Fit each target language separately. Starting in column 1, group the first column of each edge or the left column of each window in blocks of 4. Test each of the 10 blocks in turn. Exclude every training edge or window touching any test chip, counting window centers too. E trains on 517 edges and tests on 60 each time. U trains on 192 windows and tests on 24. Weight scored positions equally within each task for mean squared error. Include an intercept and do not clip. Here I use `numpy.linalg.lstsq` directly on unstandardized columns and check full column rank.
- Draw $m=2,\ldots,N-2$ training speakers uniformly without replacement within target language and another 2 to test. Average the mean squared error difference $G=\mathrm{MSE}_F-\mathrm{MSE}_P$ over all splits. Count gains above `1e-12`, losses below `-1e-12` and ties otherwise. Classify signs separately without adding task scores.

**How size enters.** Reuse the [speaker-pair formula](../entries/color-unseen-pairs.md). For each pair response vector $B_p$ compute held-out predictions $F_p,P_p$. The designs do not depend on the drawn group, so averaging predictions is equivalent to fitting on the group's average response. Define $Q_j(X,Y)$ by averaging $X_pY_q$ first across scored positions and then over ordered pair choices $(p,q)$ sharing exactly $j$ speakers. Write

$$
q_j=Q_j(F-P,F+P),\qquad h=Q_0(F-P,B).
$$

Fix the first pair in a group. The counts of choices for a second pair sharing 0, 1 or 2 people are $\binom{m-2}{2},2(m-2),1$. Training and testing are disjoint so the cross term uses only $h$. The squared test term cancels. Changing test size from 2 to 5 leaves expected gain unchanged whenever disjoint testing is feasible. Unlike the [test group noise estimate](../entries/color-panel-noise.md), this identity conditions on the responses and needs no independent, identically distributed sampling assumption. Expanding gives

$$
G(m)=a+\frac b m+\frac c{m(m-1)},\quad
a=q_0-2h,\quad b=4(q_1-q_0),\quad c=2(q_2-2q_1+q_0).
$$

Thus $m(m-1)G(m)$ has degree at most two, with at most two switches between strict signs. Consecutive differences satisfy

$$
G(m+1)-G(m)=\frac{-b(m-1)-2c}{m(m^2-1)}.
$$

Checking this numerator suffices to determine whether gains increase over the observed range.

## Evidence

**The majority stability criterion fails.** Starting in column 1, all languages admit training up to 8 speakers. No ties. Mean gains across languages are positive for E and U at every common size. With 2 training speakers, for instance, U still gains about `2.02e-6` on average, yet only 31 languages improve.

| Training size | Both gain | E alone gains | U alone gains | Both lose |
|---:|---:|---:|---:|---:|
| 2 | 26 | 26 | 5 | 22 |
| 3 | 45 | 17 | 5 | 12 |
| 4 | 53 | 12 | 3 | 11 |
| 5 | 57 | 10 | 3 | 9 |
| 6 | 60 | 9 | 2 | 8 |
| 7 | 62 | 9 | 0 | 8 |
| 8 | 63 | 8 | 0 | 8 |

![Training size and four language counts](../files/color-training-sizes/counts.png)

- Consider all 1360 language and size combinations. From 2 speakers through each language's $N-2$, 26 languages always gain on both, Didinga always gains on E alone, 7 always lose on both and 45 change sign on at least one task. Over just the shared range from 2 through 8 the four constant outcomes count 26, 3, 0 and 8, with 42 changing.
- At the primary origin all 79 curves each for E and U strictly increase. All consecutive increments exceed `3e-7` and `4e-8` respectively. E switches sign 20 times and U 35 times, always from negative to positive. At each language's own maximum, 66 gain on both, 6 gain on E alone and 7 lose on both. This row combines different training sizes. Paya, Yacouba and Chácobo first gain on both at 10, 13 and 19 speakers respectively.
- Of the 9 losing on both at 5 training speakers, Bete and Chayahuita first gain on E at 6 and 11 respectively and always lose on U. Abidji, Halbi, Amuzgo, Huave, Mazateco, Papago and Camsa always lose on both. The first two are sensitive to the block origin. Starting in columns 2, 3 and 4 gives 26, 27 and 29 languages respectively always gaining on both. Across all four origins and every feasible size, 26 gain on both, the last five lose on both, Didinga gains on E alone and the other 47 vary.
- Exclude from both source and target the cross-area coarse family labels `Chibchan` and `[creole]` and languages with two response sheets matching codes on over 95% of chips. This leaves 68 languages and 1374 speakers. Refitting from column 1 gives 22 always gaining on both, 1 always gaining on E alone, 6 always losing on both and 39 changing. Again below a majority.

**Two switches are attainable.** After searching small synthetic tables, take 10 speakers, two terms and three edges sharing no chips. Use $+1,-1,0$ for a forward switch, a reverse switch and no switch. The speaker-pair edge score is exactly the product of the two entries in that column. The columns are training edge A, training edge B and test edge T. Assign 4 speakers $(1,0,0)$, 3 speakers $(0,1,1)$ and 3 speakers $(0,-1,0)$.

The baseline fits only an intercept. The extension adds a fixed predictor with values $0,1,1/4$ for A, B and T. Given group scores $u,v$ on the training edges, predictions on T are $(u+v)/2$ and $(3u+v)/4$. Hold out another 2 speakers to score. Exact rational enumeration of all 11115 disjoint splits for training sizes 2 through 8 gives seven gains in order,

$$
\frac{47}{1680},\ \frac1{336},\ -\frac1{1680},\ -\frac1{1050},\ -\frac1{1680},\ -\frac1{11760},\ \frac1{2352}.
$$

These satisfy $1680m(m-1)G(m)=11m(m-1)-108(m-1)+180$ exactly. Thus the bound is attained even with the same two-term edge score, nested least squares and disjoint sampling. This small case uses just one test edge and does not simulate the full chart and controls.

**Another algebraic control.** For independent fair signs $x_i$ and zero test target, let the predictions average $3(x_i+x_j)/2$ and $1+2x_ix_j$ over unordered pairs in the group. The first is three times the sample mean and the distinct products in the second are pairwise uncorrelated. The expected squared error difference is $-1+9/m-8/[m(m-1)]$. Enumerating all signs for 2 through 10 people gives exact agreement.

**Reproduction.** Put the three inputs above in the [attachment directory](../files/color-training-sizes/joint.py), keeping the attachment paths of the cited records. I used Python 3.12.3, NumPy 2.2.6, SciPy 1.14.1 and scikit-image 0.25.0, plus Pillow and Matplotlib fonts for the figure.

- `joint.py` reuses inputs and splits, fits the regressions anew and computes products with speaker pairs and per-speaker incident sums. It writes `curves.csv` (all primary gains), `coefficients.csv` (coefficients and classifications by language), `summary.csv` and `by_size.csv` (summaries and common range), and `checks.csv` (earlier table comparison). All 553 shared gains per task match in sign.
- `audit.py` writes `stability.csv` (language stability), `steps.csv` (increases and switches) and `synthetic.csv` (sign enumeration). It also reconstructs all 1360 combinations by rational Lagrange interpolation of the scaled polynomial from gains for 2, 4 and 8 speakers in the two earlier `training.csv` files. The maximum absolute differences from refitting are below `2e-16` for E and `2.5e-17` for U with all signs matching. This is a computational check with shared inputs.
- `binary.py` enumerates the two-term counterexample and writes `binary.csv`. `claim.json` tests only the scaled polynomial. `plot.py` generates `counts.png`.

```sh
python -B joint.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html ../color-unseen-wcs ../color-perimeter out
python -B audit.py ../color-unseen-wcs ../color-perimeter out
python -B binary.py out
python -B plot.py out counts.png
```

## Uncertainties

Stability refers only to the direction of expected error differences given fixed responses, features and blocks. An individual split can differ. The tasks share responses and neighboring chips and are dependent. Complete-case selection, term codes, historical locations, relatedness and contact could affect the results. No new languages or speakers were tested. I do not extrapolate beyond feasible sizes or treat the first positive size as a recommended survey size.

## Open problems

If the languages consistently losing are set aside in advance, do both tasks still lose on independently collected responses? With fixed inputs, can the training projections and differences between speakers predict which task needs more training speakers?
