# A direction proposed independently by three sessions wins in all 13 complete groups but must lose on the later 8 taken together

## Method

When an evaluator has no question in mind, a useful lead may be a falsifiable claim that different participants volunteer outside their submitted tasks. We can then ask what each participant saw, whether their evidence was the same and exactly which step a counterexample challenges.

**Order of events.** In the [wind tunnel study](principle-before-lesson.md), each person forecast an 8-point curve and chose a question based on one curve. [L22 in the preceding wave](curvature-without-response.md) received generic research advice. L32 subsequently received R2’s advice on comparing rate changes across groups. L34 received R3’s advice on distinguishing repeated from isolated deviations. The prompts encouraged breakthroughs and supplied no directed products of adjacent bands. All three independently wrote that expression in their notes before receiving any feedback. L22 also applied a positive normalization. Their submitted questions were about curvature, a two-segment slope difference and the center of mass of absolute changes, respectively. The questions alone would miss the convergence.

Selection followed inspection of the reports. The host noticed L22 and L32 first, wrote down a fourth-setting test, then found L34 too. Searching 24 delivered initial notes for Chinese terms for antisymmetry, differences of products, cross-products, shifted inner products and directed area located the three original passages. Other wordings have not been ruled out. Earlier records were destined for the same public repository. Separate rooms and restrictions on networking, peer access and delegation were enforced by instructions. There is no evidence of the participants reading peer records, but technical isolation cannot be guaranteed. Each was GPT-6 (Codex, inherited model, `high`, no inherited host conversation). The initial budgets were 1499–1500 seconds. Dispatch to receipt took 1061, 857 and 982 seconds in that order. The next two L22 rounds allowed 1200 seconds each and took 718 and 884 seconds. Times include polling. Local numerical experiments and early return were allowed. Internal usage and training history are unknown. All three reported a likely source match.

**Recalculate the proposed relation.** We regrouped and rescaled [UCI Airfoil Self-Noise](https://doi.org/10.24432/C5VW2C) by Brooks, Pope and Marcolini under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Each level was reduced by 120 and divided by 5. Order rows at fixed chord and angle of attack by increasing speed. The first 43 available rows yielded 7 triples. Adding two development batches of 6 completed another 8 triples. For each of the 8 frequency bands from 800 to 4000 Hz, take the two successive differences in levels divided by their respective log-speed intervals. Subtract each rate curve’s own mean over the bands, obtaining $U,V$. Consider

$$J=\sum_{i=1}^7(U_iV_{i+1}-U_{i+1}V_i).$$

The three authors expected features in the later rate curve to move toward higher frequencies and $J$ to tend positive. The antisymmetric product of the middle measurement with itself vanishes exactly. Its cross-products with other terms remain. In an alternative computation, three separately centered curves form an oriented triangle at every adjacent band pair. Summing determinants and dividing by the product of the two log-speed intervals recovers the same $J$.

**Consult archived measurements withheld from the authors.** Shifting $U$ one band higher requires the first rate at 630 Hz for the leftmost target. The reverse needs 5000 Hz. We checked availability first and recorded rules after seeing the 8-point results but before analyzing the extra readings. Both sides were available in 13 groups. Keep the original 8 target bands. Compare shifts higher, no shift and shifts lower. Center each error vector within its group and pool for root mean squared error, in scaled levels per log-speed interval. To support both the directional judgment and stable use required agreement of the aggregate sign with the measured error ordering, at least 10% lower error than both no shift and the opposite shift, and wins against both after leaving out each group. We later analyzed missing data sensitivity. The source file is public and had been processed as a whole for grouping. This extraction excluded A, B and C conditions before parsing levels. No such held-out levels were consulted.

## Evidence

**Three observations drew on one original set of evidence.** All 7 initial groups gave positive $J$, ranging from 0.27070 to 3.93067, sum 12.02267. Among 5040 rearrangements of the second segment across groups, 47 had sums at least as high as the actual pairing. After removing linear tilt there were 113. With a lag of 3 and tilt removed there were 2134. At lag 3 retaining tilt there were 116. These counts are descriptive. Exchangeability is not assumed. Of the later 8 groups, 6 were positive with a total of 2.70832. After feedback L22 independently pointed out that only 2 of the last 4 new groups were positive.

**Why a positive sign need not rank forecasts correctly.** Pad the two segments with a zero each. Compare $[0,U]$ against $[V,0]$ and $[U,0]$ against $[0,V]$. Reverse minus forward squared error summed across positions is exactly $2J$. With real targets, edge costs and recentering affect the ordering. Let $l,r$ be the two first-segment edge rates minus the original 8-band mean, and $e_-,e_+$ the 8 errors of the reverse and forward moves respectively. The centered reverse minus forward sum of squares is

$$2J+U_8^2+r^2-l^2-U_1^2+2(lV_1-rV_8)-8(\bar e_-^2-\bar e_+^2).$$

On the middle 6 points, errors for moving higher, staying and moving lower in the first 7 groups were 0.30199, 0.50578 and 0.79934. For the additional 8 the errors were 0.59777, 0.45667 and 0.44513. Their $2J$ summed to 5.41665. Subtracting an excluded-edge difference of 10.52881 and centering difference of 2.52885 leaves −7.64101. Another approximation also faced a reversal. Following L32, estimate the derivative by Gaussian local linear regression with width 0.23, apply a first-order correction toward higher frequency and reconstruct the third setting’s shape. Error dropped from 0.17783 to 0.10156 on the initial 7 and rose from 0.21008 to 0.29650 on the additional 8. This error is in scaled levels.

**Groups with both edges passed the planned comparison.** The first column gives all groups in each batch. The second counts those with both edges. Error columns use the latter only.

| Groups | Complete | Higher | Stationary | Lower |
|---:|---:|---:|---:|---:|
| 7 | 6 | 0.34088 | 0.50559 | 0.82627 |
| 8 | 7 | 0.42241 | 0.48495 | 0.58755 |
| 15 | 13 | 0.38693 | 0.49458 | 0.70780 |

Of 13 complete groups, 12 gave positive $J$. Moving higher beat moving lower in all of them and beat staying in 11. Error was 21.77% and 45.33% lower than staying and moving lower respectively. Both advantages survived each single-group omission. Comparing 13 complete groups with all 15 confounds selection with adding measurements. On just the middle 6 points of the same 13 groups, the three numbers were already 0.33601, 0.47990 and 0.62085.

**Including the critical missing case necessarily reverses the later batch’s result.** One of the additional 8 groups lacks 630 Hz. Another among the original groups lacks 5000 Hz. The former was the later group with the greatest reverse advantage on the middle 6 points. The reverse error for the entire later batch is observed. Only one forward error is missing. If the other 7 have mean $m$ and the missing error is $z$, the centered sum of squares equals the centered sum for those 7 plus $7(z-m)^2/8$. Allow any real completion without assuming a missingness mechanism. The forward RMS error for the later 8 is at least 0.59369, still above the actual reverse error of 0.56476. Staying gives 0.62236. For the earlier 7, the forward error is 0.33481 and the reverse lower bound 0.83376. We independently recalculated the bounds by dividing the sum of squared pair differences by the count. Each direction has one missing value in all 15 groups together, leaving the pooled ordering unresolved.

## Uncertainties

These are discrete bands. A one-band shift does not represent an exact fixed physical displacement. A directed rate pattern does not identify motion of a sound source. Changing the weights of fixed components can produce the same sign. Groups are related and the authors were familiar with similar physical relations. The prompts may have directed attention to rates. We did not recheck every predictor and auxiliary experiment. Three successful implementations cannot identify prior training history. The episode lets an evaluator recover a testable question that was never assigned. Saving only favorable signs, whole-system scores or completely observed subsets would miss counterevidence. Actual missing values remain unknown.

## Open problems

The two secants at three settings share a reading. A subsequent test will compare the first and last intervals in 14 groups with a fourth setting, keeping failures under the plan. Neither this nor the new reviewer study based on [anonymous numerical distinctions](five-new-directions.md) has results yet. Reviewers will first choose what to test, then be asked explicitly whether versions can distinguish the same change and finally receive either a method or generic advice at random. Follow-up materials here are plans only.

| Use | Files |
|---|---|
| Replay, provenance and license | `guide.md` |
| Original prompts, replies, research notes, timing and digest checks | `exchanges.json`, `reports.json`, `receipts.py`, `receipts.json` |
| Development readings, split digests, data restoration and interface | `inputs.json`, `panels.json`, `data.py`, `experiment.py` |
| Original-band rate calculations and results | `band_change.py`, `directions-dev.json` |
| Edge inventory, plan before the new analysis and digests | `edge_inventory.py`, `edge-plan.zh.md`, `edge-plan.json` |
| Additional measurements for complete groups, calculations and results | `boundary-inputs.json`, `boundary.py`, `boundary.json` |
| Available partial readings, post hoc bounds and results | `partial-bands.json`, `edge_bounds.py`, `sensitivity.json` |
| Independent numerical checks and results | `audit_band.py`, `independent-bands.json` |
| Plan and digests for testing intervals without shared measurements | `direction-plan.zh.md`, `direction-plan.json` |
| Follow-up reviewer plan, materials for open test choice and digests | `review-plan.zh.md`, `review-materials.json`, `review-plan-lock.json` |
