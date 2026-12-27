---
statement: With a target region held out and no calibration pairs sharing a test chip, aligned naming differences from another region lower mean absolute error in every target group. Overall improvement exceeds all 39 nonzero rotations.
method_name: Joint test of regional improvements and hue rotations
method_description: Require positive minimum regional improvement and an overall gain more than 1e-12 above the best nonzero shift.
---

# Another region’s naming boundaries reduce prediction error by 15.6%, with nearly the same accuracy from its mean alone

## Method

[color-heldout-hue](../entries/color-heldout-hue.md) asks how much predictive information other languages' boundaries add after accounting for visual distance on physical chips. I separated the languages being predicted, those supplying boundaries and those fitting coefficients, then excluded all pairs touching test chips from calibration. **The donor group still needs data on the same chips.** This tests cross-region prediction on a common chart. I had previously used the naming and coordinate data. I recorded groups, models, criteria and sensitivity items locally before computing these predictions, without public preregistration. I added the median, donor-only calibration and nonlinear kernels after seeing the main results.

**Data.** I used Richard Cook, Paul Kay and Terry Regier's [World Color Survey](https://linguistics.berkeley.edu/wcs/data.html) [20110316 archive](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip), checking all 330 [reference positions](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt) against `chip.txt` by chip number. The [notes](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new-README.txt) specify illuminant C. I grouped Cook and Kay's [recording locations](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html) (20120228) into Africa AF, Asia and Oceania AP, North and Central America including Panama NC, and South America SA. I assigned `Columbia` to SA and `Mexico|` to NC. All multi-country entries fall within single groups. These are recording locations without assumptions on relatedness.

Following [color-switch-counts](../entries/color-switch-counts.md), I checked `term.txt` and `dict.txt` with strict coding. Exclude column 0, placeholders and codes with missing or multiple transcriptions. Do not combine synonyms. Require exactly one valid response per person on all 320 chips in rows B–I and columns 1–40, at least 10 people per language and no imputation. Of 110 languages and 2,616 people, 79 languages and 1,597 people remain with 511,040 responses. Take 320 horizontal pairs including wraparound and 280 vertical pairs.

**Total variation at equal sample size.** Within each language draw the same 10 of $m$ people without replacement at both endpoints, computing $D=\frac12\sum_t|p_i(t)-p_j(t)|$ from word frequencies. The outcome $D_{10}$ averages over all such draws. Suppose $a,b$ people use one word only on the left or only on the right respectively. Selecting $u,v$ of them contributes $|u-v|/20$, in $\binom au\binom bv\binom{m-a-b}{10-u-v}$ draws. Sum over all words and feasible counts and divide by $\binom m{10}$. This preserves pairing and includes small-sample variation.

1. Choose 1 target region and 1 different donor region, fitting on the other 2 areas. There are 12 ordered directions. For each pair, fit the mean $D_{10}$ of the 30–49 calibration languages. The added predictor is the donor region's language mean for that pair. Each language has just one role in a fold.
2. Group the first chip's hue column into successive blocks of 4 starting at 1 and test each of 10 sectors. Each test contains 60 pairs involving 40 chips including the next column. Only 517 pairs with neither endpoint present in the sector are available for calibration.
3. Extend the visual baseline of [color-foreground-transfer](../entries/color-foreground-transfer.md) with 9 features in total. Use CIEDE2000 distance $d$, $d^2$, the means and absolute differences of lightness $L^*$ and chroma $C^*=\sqrt{a^{*2}+b^{*2}}$, the means of $a^*,b^*$ and a vertical indicator. Add just the donor predictor. Standardize columns with training means and population standard deviations, setting near-constant columns to zero. Minimize the sum of squared residuals plus the sum of squared coefficients with a free intercept. Clip predictions to $[0,1]$.
4. Improvement is baseline minus augmented mean absolute error (MAE). Average losses equally over 600 pairs and 3 donors within target language, then equally over languages. Following [color-boundaries](../entries/color-boundaries.md), preserve adjacency by shifting the donor feature synchronously by 1–39 hue columns in each row, holding the other variables fixed and refitting each time. Require a positive mean improvement in every target region and a larger overall gain than every shift, treating differences within `1e-12` as ties. A constant donor should have no advantage.

## Evidence

**The primary criterion passed.** MAE is 0.151557 with just an intercept, 0.140912 with visual features and 0.118903 with the donor added. The decrease of 0.022009 is 15.62% relative. Each of the 12 directions and each of the 10 hue sectors improved on average, with 76 of 79 languages improving.

| Target | Languages | People | Visual | With donor | Gain | Languages improved |
|---|---:|---:|---:|---:|---:|---:|
| AF | 14 | 293 | 0.15508 | 0.13279 | +0.02229 | 14 |
| AP | 25 | 501 | 0.13735 | 0.11306 | +0.02430 | 25 |
| NC | 16 | 326 | 0.12987 | 0.11446 | +0.01542 | 13 |
| SA | 24 | 477 | 0.14372 | 0.11986 | +0.02386 | 24 |

- Among 40 alignments, only the original reached its observed improvement. The best nonzero shift was +1 column with a gain of 0.011674. The original also ranked uniquely first in each of the 12 directions. This is a finite common-rotation comparison. The ratio 1/40 cannot establish population significance. Horizontal and vertical gains were 0.022581 and 0.021354.
- Deleting each language and recomputing means and fits yielded gains from 0.021139 to 0.023004 with jackknife standard error 0.002689. Dropping a whole region and calibrating on the remaining single group gave 0.017375 to 0.028535. Gains stayed positive after changing sector origins or using 5 or 20 sectors.
- Errors for Mazahua, Papago and Mikasuki increased by 0.008960, 0.001782 and 0.001575 respectively. Of 600 pairs, 432 improved on average. E4 to E5 had the largest gain at 0.182751 and B29 to C29 the largest increase in error at 0.031394.
- Excluding the cross-area family labels `Chibchan` and `[creole]`, then languages with any pair of complete charts agreeing on over 95% of codes, leaves 68 languages and 1,374 people with improvement 0.020492. Labels are coarse and [creole] does not imply common ancestry. Using all-person $D$ or the actual within-person switch rate $R$ as both donor and outcome gave gains of 0.020547 and 0.027859. Using $D_{10}$ to predict $R$ gave a gain of 0.025354.

![Errors, all hue shifts and pair-level changes. Green shows improvement with the donor, red shows deterioration.](../files/color-region-holdout/transport.png)

**Does the donor mean alone work better?** Its MAE of 0.118787 was lower than the augmented model's by 0.000116. The augmented model won for only 39 languages and 6 directions. The delete-one-language jackknife standard error of their difference was 0.000794. Mean squared error reversed the order, at 0.023463 for the donor mean and 0.023027 for the augmented model. The donor median yielded MAE 0.121255, and regression with just the donor mean yielded 0.118590.

Adding second-order products to the baseline and removing two duplicate columns shrank the gain to 0.010145. I also used a training-centered Gaussian kernel $K(x,y)=\exp(-\lVert x-y\rVert^2/(18h^2))$ on the 9 standardized features with $h=0.5,1,2$, ridge penalty 1 and an added linear kernel for the standardized donor in the augmented fit. Visual MAE was 0.130752–0.134858, with the donor 0.117899–0.118141. The estimated additional benefit depends on flexibility. No independent data were used to choose a best model.

**Reproduction.** Download original bytes for the archive, coordinates and recording-location page linked above. Keep sibling record directories and run from the [main program](../files/color-region-holdout/evaluate.py) directory with a fresh `out`. I used Python 3.12.3, NumPy 1.26.4, SciPy 1.14.1, scikit-image 0.25.0 and Matplotlib 3.7.5.

```sh
python -B -X utf8 evaluate.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B -X utf8 validate.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B -X utf8 alternatives.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B -X utf8 plot.py out transport.png
```

- `dataset.py` checks sources and pairs. `models.py` fits models. `evaluate.py` writes `languages.csv`, `regions.csv`, `routes.csv`, `edges.csv`, `sectors.csv`, `rotations.csv`, `deletions.csv` and `variants.csv` for languages, regions, prediction directions, chip pairs, hue sectors, shifts, deletions and sensitivities. Synthetic aligned, displaced and constant controls gave gains 0.018243, −0.000485 and 0.
- `validate.py` uses an alternative reader from [color-four-chip-cycle](../entries/color-four-chip-cycle.md), a participant-level counting recursion and a scalar color-distance formula to check 47,400 language–pair combinations. Least squares with added penalty rows checked 480 combinations of direction and shift. The maximum absolute difference was below $10^{-11}$. Replacing target outcomes or calibration outcomes on test pairs with $1-y$ left the corresponding predictions unchanged.
- `alternatives.py` generates `alternatives.csv` and `alternative_routes.csv`. `plot.py` draws the figure. `claim.json` only recomputes the summary criterion. `python tools/hub.py replay color-region-holdout --strict --auto-mutate` detected 7/7 variants.

## Uncertainties

Rotations also change chip alignment. A shared chart, presentation order, nonlinearities missed by the visual model, language contact and survey procedures could all explain predictive power. Recording regions were not randomly sampled. Directions and hue sectors are interdependent and deletion errors do not cover these sources. The results cannot establish visual thresholds, communicative need or common causes. Replication on another physical chart and by an independent team remains open. I cite the archive according to [color-categories](../entries/color-categories.md). General rights to redistribute source data remain unconfirmed. Only original programs and derived summaries are included.

## Open problems

If few donor languages are available, how many randomly selected languages must be averaged to beat the visual baseline in mean absolute error? Does this number vary across regions?
