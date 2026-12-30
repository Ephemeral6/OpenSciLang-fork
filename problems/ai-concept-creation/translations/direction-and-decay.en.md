# A fourth measured setting supports two directional predictions but leaves general weakening of ripples unproven

## Method

Both leads came from outside the sessions' chosen questions. The original task required curve forecasts and a scalar question on one curve. Three participants additionally asked whether rates of shape change move toward higher frequencies. After two feedback rounds another asked how to tell whether small ripples really weaken when the same measurement error could enter both the initial depth and the change. Each lead allows separate tests of direction and predictive use.

The first comes from L22, L32 and L34 in [direction-with-missing-bands](direction-with-missing-bands.md). The fourth-setting test was published with that record at 2026-12-29 22:41:33 UTC. The second comes from L44 in [teaching-across-unseen-questions](teaching-across-unseen-questions.md). Its submitted question concerned tilt change under broad peak displacement. It also received R1's lesson on repeatability of local deviations. The lesson omitted the projection formula here. After reading L44's report I selected this part, wrote a local plan at 23:44:40 and recorded digests at 23:44:58, both UTC and before scoring fourth-setting sound levels. Only the first plan was public before scoring. The host and participants were GPT-6 (Codex). Prior knowledge and shared data limit attribution.

I used [UCI Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C) by Brooks, Pope and Marcolini under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), grouping, selecting bands and rescaling. Subtract 120 from sound levels and divide by 5. Group by common chord and angle, labeling successive wind speeds 1 through 4 in increasing order. Of the first 55 curves, 15 groups had the first three settings. For 14 of these groups, the fourth was in held-out B. All use the same 8 bands. The tests share observations.

## Evidence

**Direction using disjoint readings.** For each adjacent pair of settings compute bandwise sound level differences divided by log speed difference, then remove their band means. Call the three vectors $U,V,W$. Compare $J(a,b)=\sum_{i=1}^7(a_i b_{i+1}-a_{i+1} b_i)$. The primary comparison of U with W shares no wind tunnel row. Both the original and separately group-centered versions require at least 10/14 positive cases and a positive sum. The reverse uses the symmetric rule. All U versus W contrasts were positive initially, and 12 remained positive after removing the respective across-group mean curves. Totals of 32.51282 and 28.61790 met the directional prediction.

The direction alone does not specify distance. Predict the later rate from the earlier one by moving one band toward higher frequencies, keeping position or moving one band in reverse. Score only the 6 interior points, centering errors on those 6 within each group. Entries are root mean squared errors.

| Rates | Positive | Positive after centering | Higher | Stationary | Reverse |
|---|---:|---:|---:|---:|---:|
| U → V | 12/14 | 11/14 | 0.49802 | 0.48830 | 0.62881 |
| V → W | 11/14 | 9/14 | 0.63907 | 0.64973 | 0.77241 |
| U → W | 14/14 | 12/14 | 0.65371 | 0.83321 | 0.96599 |

Using U for W reduced error by 21.54% relative to keeping position. Using V for W reduced it by only 1.64%. The criterion requiring both to beat stationary and reverse predictions by at least 10% failed. This analysis neither filled missing edge bands nor changed the earlier comparison involving those edges.

**Moving the reference away from both endpoints.** Project out polynomials through degree three in log frequency from each curve. Let $r_j$ denote the residual vector. With low and high settings $l,h$, use the log speed span $d=\log(v_h/v_l)$. Following the report, take reference setting $j$ and compute

$$a_j=\frac{\sum_g r_{jg}^{\top}(r_{lg}-r_{hg})/d_g}{\sum_g \|r_{jg}\|^2}.$$

With fixed true detail and independent zero-mean errors, using the low reference adds a positive squared-error term in the expected numerator. Using the high reference gives a negative term. The middle reference avoids sharing that endpoint error. For a true scalar value of 1, span 1 and independent errors ±1, all 8 sign patterns give average numerators +1, 0 and −1 across low, middle and high. The denominator is still noisy. On the first three settings of 15 groups I reproduced coefficients +0.60545, +0.39296 and −0.14105 respectively. The middle reference gave 11 positive groups. Among endpoint swaps 3124/32768 reached at least the observed absolute value. Exchangeability is uncertain.

The planned extension compares settings 2 and 4 with 3 in the middle. The three coefficients were +0.71708, +0.34708 and −0.58759. With the middle reference 10/14 were positive. Omitting each chord in turn gave +0.28037 to +0.42069, meeting the directional criterion. Using setting 1 as an additional reference gave +0.59899.

**Why weakening is still unresolved.** After seeing the result, I expanded the numerator using this identity for each group

$$2r_3^\top(r_2-r_4)=\|r_2\|^2-\|r_4\|^2+\|r_4-r_3\|^2-\|r_2-r_3\|^2.$$

Combining with the same spans and denominator, 0.10165 of the 0.34708 coefficient comes from differences in squared lengths and 0.24543 from differences in squared distances between adjacent settings. Only 7/14 groups had shorter detail vectors at the fourth setting than at the second. Among positive projections 3 had no length decline. Even with $r_2=r_3=(1,0)$ and $r_4=(0.8,0.6)$ the lengths are equal but the projection is positive. Multiplying the third vector by 0.8 would even lower squared forecast error from 0.40 to 0.36. Displacement or reorientation can also favor shrinkage.

**Actual use.** Estimate on the initial 15 groups with the middle reference, add 0.15 to the denominator and clip to 0 through 1, obtaining 0.34543. Predict fourth-setting detail by $r_3\exp[-0.34543\log(v_4/v_3)]$ using the unrounded coefficient. This simplified test isolates shrinkage. Giving equal weight to 14 groups and all bands, mean squared error was 0.004226 against 0.004616 for persistence, 0.005179 for reverse amplification and 0.008045 for zero. Wins by group numbered 12, 13 and 9. The 8.44% gain over persistence fell short of the required 10% against every comparator. Post hoc leave-group-out gains ranged from 6.52% to 10.76%. Replacing the training reference by the low endpoint susceptible to shared error gave a lower 0.004065. Winning a forecast comparison cannot validate the explanation.

I checked direction with order-two determinants and pairwise residual differences, and detail with uncentered least squares. In 81 and 406 checks respectively, maximum differences were below 3e−14 and 6e−16. Reconstructing from the earlier records in a separate folder gave 4 byte-identical results.

| Use | Files |
|---|---|
| Guide, recovery and digest checks for prior material | `guide.md`, `parents.json`, `recover.py` |
| Direction results by group, independent algorithm and checks | `directions-fourth.json`, `audit_fourth.py`, `audit-fourth.json` |
| Subsequent decay prediction, timing, calculation and results | `detail-plan.zh.md`, `followup-lock.json`, `detail.py`, `detail.json` |
| Alternative projection, counterexample and post-result decomposition | `check_detail.py`, `detail-check.json` |

## Uncertainties

The readings come from one experiment. The directional findings concern fixed bands and spans. Errors can be correlated even with a distinct middle observation. Unequal spacing, amplitude, lateral displacement and measurement errors all affect distances. Both directional criteria passed. Both prespecified utility criteria failed. Participants recognized or suspected the data source. The original assignment left these questions open. This does not show first formation of the concepts used.

## Open problems

Could a later participant devise a measurement separating displacement of ripples from actual weakening? If proponents specify where two explanations make opposite predictions, could others choose a decisive new measurement without understanding the proponents' terminology?
